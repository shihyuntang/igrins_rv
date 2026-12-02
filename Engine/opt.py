from collections import OrderedDict

import sys
import matplotlib
import matplotlib.pyplot as plt
import nlopt
import numpy as np
from numpy.polynomial import chebyshev

from scipy.interpolate import splrep,splev #, interp1d
from Engine.classes import FitObjs,InParams
from Engine.rotint import rotint
from Engine.macbro_dynamic    import macbro_dyn
from Engine.rebin_jv import rebin_jv

# Indices that can change the spectrum before the fitted continuum and
# A-beam blaze adjustment. See _make_objective for the full index map.
_PRE_CONTINUUM_PARAMETERS = [*range(10), 13, 14]
_BINARY_PRE_CONTINUUM_PARAMETERS = [*_PRE_CONTINUUM_PARAMETERS, 24, 25, 26, 27]


def _cached(cache, key, calculate, *args):
    """Return the cached value or calculate it, keeping the 32 most recent keys.

    Callers build each key from the exact bytes of the relevant parameters.
    A hit skips ``calculate(*args)``. Both hits and new entries count as
    recent uses, so the first entry in the OrderedDict is the least
    recently used and is the one we discard when the cache fills up.

    This two-entry example shows the ordering and eviction:

    >>> recent = OrderedDict([("A", "spectrum A"), ("B", "spectrum B")])
    >>> recent.move_to_end("A")  # Reuse A, so it becomes the most recent.
    >>> recent["C"] = "spectrum C"
    >>> list(recent)
    ['B', 'A', 'C']
    >>> recent.popitem(last=False)
    ('B', 'spectrum B')
    """
    if key not in cache:
        cache[key] = calculate(*args)
        if len(cache) > 32:
            cache.popitem(last=False)
    cache.move_to_end(key)
    return cache[key]


def _fit_mask(fitobj):
    """Select pixels used in chi-square for the current fit."""
    mask = np.ones_like(fitobj.s, dtype=bool)
    mask[(fitobj.s < .0)] = False

    if len(fitobj.mask) != 0:
        for maskbounds in fitobj.mask:
            mask[(fitobj.x > maskbounds[0]) \
                 & (fitobj.x < maskbounds[1]) ] = False

    if len(fitobj.molmask) > 0:
        for mb in fitobj.molmask:
            mask[(fitobj.x >= mb[0]) & (fitobj.x <= mb[1])] = False

    if len(fitobj.CRmask[1]) > 0:
        for mb in fitobj.CRmask[1]:
            mask[(fitobj.x >= fitobj.CRmask[0][mb]-1) \
                    & (fitobj.x <= fitobj.CRmask[0][mb]+1)] = False
    return mask


def _make_objective(fitobj, optimize, binary):
    """Build the reduced chi-square callback for one NLopt fit.

    The callback receives ``par``, a 28-element vector shared by Steps 1–3.
    The data, templates and masks come from ``fitobj``. The callback takes
    a gradient argument for NLopt's interface. Nelder–Mead uses only the
    objective value.

    Parameter indices
    -----------------
     0: Primary stellar template velocity shift (km/s).
     1: Primary stellar template power (exponent applied to flux).
     2: Telluric template velocity shift (km/s).
     3: Telluric template power (exponent applied to transmission).
     4: Primary projected rotation speed, vsini (km/s).
     5: Instrumental profile (IP) FWHM constant term (pixels).
     6: Wavelength correction constant term (angstroms).
     7: Wavelength correction linear term (angstroms).
     8: Wavelength correction quadratic term (angstroms).
     9: Wavelength correction cubic term (angstroms).
    10: Continuum constant term.
    11: Continuum linear term.
    12: Continuum quadratic term.
    13: IP FWHM linear coefficient.
    14: IP FWHM quadratic coefficient.
    15: Blaze dip center (pixels, A beam only).
    16: Blaze dip full width (pixels, A beam only).
    17: Blaze dip depth (A beam only).
    18: Secondary blaze dip width (pixels, A beam only).
    19: Additional depth of the secondary blaze dip (A beam only).
    20: Continuum cubic term (when enabled for the order).
    21: Continuum quartic term (when enabled for the order).
    22: Continuum fifth-order term (when enabled for the order).
    23: Continuum sixth-order term (when enabled for the order).
    24: Secondary stellar template velocity shift (km/s, binary only).
    25: Secondary stellar template power (binary only).
    26: Secondary projected rotation speed, vsini (km/s, binary only).
    27: Secondary-to-primary stellar flux ratio (binary only).

    The wavelength correction uses Chebyshev coefficients on a normalized
    wavelength coordinate. The IP and continuum polynomials use detector
    pixel coordinates.

    The callback returns reduced chi-square, or ``(model, chi_square)``
    when ``optimize=False``. A trial that fails the model validity checks
    returns the penalty ``1e10``.
    """
    c = 2.99792458e5  # km/s
    # These inputs stay fixed while NLopt varies the parameter vector.
    x = fitobj.x
    x2, x3, x4, x5, x6 = (x**power for power in range(2, 7))
    initwave = fitobj.initwave.copy()
    xgrid = (initwave-np.median(initwave)) / (np.max(initwave)-np.min(initwave))
    mask = _fit_mask(fitobj)
    observed = fitobj.s[mask]
    variance = fitobj.u[mask]**2.
    degrees_of_freedom = len(observed) - fitobj.npar

    # Caches live for one optimizer call. Creating another callback also
    # prepares its mask and templates, including any changes between stages.
    pre_continuum_cache = OrderedDict()
    primary_rotation_cache = OrderedDict()
    secondary_rotation_cache = OrderedDict()
    telluric_projection_cache = OrderedDict()
    pre_continuum_indices = (
        _BINARY_PRE_CONTINUUM_PARAMETERS if binary else _PRE_CONTINUUM_PARAMETERS
    )
    # Use the primary grid unless the binary model rebins star 1 onto star 2.
    projection_rv_index = 24 if binary and not fitobj.rebin2to1 else 0

    def broaden(wave, flux, vsini):
        if vsini >= 0.5:
            return rotint(wave, flux, vsini)
        return wave, flux

    def model_before_continuum(par):
        """Build the model on detector pixels before the fitted continuum adjustment."""
        # Set the trial wavelength solution and shift the telluric template.
        dx = chebyshev.chebval(xgrid, par[6:10])
        w = initwave + dx
        if not np.all(np.diff(w) > 0):
            return None

        watm = fitobj.watm_in*(1.+par[2]/c)
        satm = fitobj.satm_in**par[3]
        if w[0] < watm[0] or w[-1] > watm[-1]:
            return None

        if fitobj.mwave_in is not None:
            wspot = fitobj.mwave_in*(1.+par[0]/c)
            sspot = fitobj.mflux_in**par[1]
            if w[0] < wspot[0] or w[-1] > wspot[-1]:
                return None

            # Rotation depends only on the star's RV, template power and vsini.
            primary_key = par[[0, 1, 4]].tobytes()
            wspot1, rspot1 = _cached(primary_rotation_cache, primary_key, broaden,
                                     wspot, sspot, par[4])
            if binary:
                wspot2 = fitobj.mwave_in2*(1.+par[24]/c)
                sspot2 = fitobj.mflux_in2**par[25]
                wspot2, rspot2 = _cached(secondary_rotation_cache, par[24:27].tobytes(),
                                         broaden, wspot2, sspot2, par[26])
                # Apply the flux ratio to a copy so it cannot change cached rotation.
                rspot2 = rspot2.copy()
                rspot2 *= par[27]
                if fitobj.rebin2to1:
                    if wspot2[0] > wspot1[0] or wspot2[-1] < wspot1[-1]:
                        return None
                    rspot2n = rebin_jv(wspot2, rspot2, wspot1, True)
                    rspot = rspot1 + rspot2n
                    wspot = wspot1.copy()
                else:
                    if wspot2[0] < wspot1[0] or wspot2[-1] > wspot1[-1]:
                        return None
                    rspot1n = rebin_jv(wspot1, rspot1, wspot2, True)
                    rspot = rspot2 + rspot1n
                    wspot = wspot2.copy()
                rspot /= (1+par[27])
            else:
                rspot, wspot = rspot1, wspot1

            if wspot[0] < watm[0] or wspot[-1] > watm[-1]:
                return None
            # The projected transmission depends on telluric shift and power,
            # plus the destination star's RV. Rotation leaves that grid unchanged.
            projection_key = par[[2, 3, projection_rv_index]].tobytes()
            satm2 = _cached(telluric_projection_cache, projection_key, rebin_jv,
                            watm, satm, wspot, False)
            smod2 = rspot*satm2
        else:
            # Step 1 fits the telluric template without stellar broadening.
            smod2 = satm.copy()
            wspot = watm.copy()

        # Evaluate the instrumental profile on the model grid before broadening.
        mnw = np.mean(w)
        dw = (w[-1] - w[0])/(len(w)-1.)
        vel = (wspot-mnw)/mnw*c
        fwhmraw = par[5] + par[13]*x + par[14]*x2
        try:
            spl = splrep(w, fwhmraw)
        except Exception:
            return None
        fwhm = splev(wspot, spl)

        # Extend the instrumental profile as a constant beyond the data.
        fwhm[wspot < w[0]] = fwhm[wspot >= w[0]][0]
        fwhm[wspot > w[-1]] = fwhm[wspot <= w[-1]][-1]
        if np.min(fwhm) < 1 or np.max(fwhm) > 8:
            return None

        vhwhm = dw*np.abs(fwhm)/mnw*c/2.
        nsmod = macbro_dyn(vel, smod2, vhwhm)
        smod = rebin_jv(wspot, nsmod, w, False)
        # The baseline continuum is fixed. The fitted adjustment comes later.
        smod *= fitobj.continuum
        return smod

    def fmodel_chi(par, grad):
        # The fitted continuum and A-beam blaze dip only scale the final
        # detector-grid spectrum. Apply them below so that changing a
        # continuum coefficient such as par[10] leaves this cache key unchanged.
        #
        # On a miss, model_before_continuum can still reuse parts of the model.
        # Stellar rotation and telluric projection have separate keys because
        # they depend on different parameters. Changing vsini (par[4]) changes
        # the stellar rotation but leaves the telluric projection reusable.
        # Changing the IP width (par[5]) leaves both reusable. The rebuilt
        # model applies instrumental broadening and rebins the result in either case.
        key = par[pre_continuum_indices].tobytes()
        pre_continuum_model = _cached(pre_continuum_cache, key, model_before_continuum, par)
        if pre_continuum_model is None:
            return 1e10

        continuum_adjustment = (par[10] + par[11]*x + par[12]*x2 + par[20]*x3
                                + par[21]*x4 + par[22]*x5 + par[23]*x6)
        if fitobj.masterbeam == 'A':
            blaze_dip = np.zeros_like(continuum_adjustment)
            blaze_dip[(x >= (par[15]-par[16]/2))
                      & (x <= (par[15]+par[16]/2))] = par[17]
            blaze_dip[(x >= (par[15]+par[16]/2-par[18]))
                      & (x <= (par[15]+par[16]/2))] += par[19]
            continuum_adjustment -= blaze_dip
        # Scale a copy so each trial starts from the same cached spectrum.
        smod = pre_continuum_model.copy()
        smod *= continuum_adjustment
        chisq = np.sum((observed - smod[mask])**2. / variance)
        chisq = chisq / degrees_of_freedom
        return chisq if optimize else (smod, chisq)

    return fmodel_chi


def fmod(par,fitobj,binary=False):
    """Evaluate a fitted model for outputs and plots.

    Return the model, reduced chi-square, wavelength and total continuum.
    See ``_make_objective`` for the parameter indices.
    """

    watm_in = fitobj.watm_in
    satm_in = fitobj.satm_in
    mwave = fitobj.mwave_in
    mflux = fitobj.mflux_in
    if binary:
        mwave2 = fitobj.mwave_in2
        mflux2 = fitobj.mflux_in2

    #Make the wavelength scale
    initwave = fitobj.initwave.copy()
    xgrid = (initwave-np.median(initwave)) / (np.max(initwave)-np.min(initwave))
    dx = chebyshev.chebval(xgrid, par[6:10])
    w = initwave + dx

    if np.all(np.diff(w) > 0) == False:
        sys.exit('WAVE ERROR 1 - Hitting negative wavelength solution ',
                    'for some reason - pars: {}'.format(par[6:10]))
        return 1e10

    # Define the speed of light in km/s and other useful quantities
    c = 2.99792458e5
    npts = len(w)

    # Apply velocity shifts and scale
    watm = watm_in*(1.+par[2]/c)
    satm = satm_in**par[3]

    #Verify that new wavelength scale is a subset of old telluric wavelength scale.
    if (w[0] < watm[0]) or (w[-1] > watm[-1]):
        sys.exit('WAVE ERROR 2: w subset of watm, w goes from ' +
                    str(w[0]) + ' to '+str(w[-1]) +
                    ' and watm goes from ' + str(watm[0]) +
                    ' to ' + str(watm[-1])
                    )
        return 1e10

    if mwave is not None:

        wspot1 = mwave*(1.+par[0]/c)
        sspot1 = mflux**par[1]

        #Verify that new wavelength scale is a subset of stellar wavelength scale.
        if (w[0] < wspot1[0]) or (w[-1] > wspot1[-1]):
            sys.exit('WAVE ERROR 3:  w not subset of wspot, w goes from '
                        + str(w[0]) + ' to '+str(w[-1]) +
                        ' and wspot goes from ' + str(wspot1[0]) +
                        ' to '+str(wspot1[-1])
                        )
            return 1e10

        vsini = par[4]

        # Rotationally broaden stellar template
        if vsini >= 0.5:
            wspot1,rspot1 = rotint(wspot1,sspot1,vsini)
        else:
            wspot1 = wspot1
            rspot1 = sspot1


        if binary:

            wspot2 = mwave2*(1.+par[24]/c)
            sspot2 = mflux2**par[25]

            vsini2 = par[26]
            # Rotationally broaden stellar template
            if vsini2 >= 0.5:
                wspot2,rspot2 = rotint(wspot2, sspot2, vsini2)
            else:
                wspot2 = wspot2
                rspot2 = sspot2

            rspot2   *=  par[27]

            if fitobj.rebin2to1:
                # Verify that new wavelength scale is a subset of stellar wavelength scale.
                if (wspot2[0] > wspot1[0]) or (wspot2[-1] < wspot1[-1]):
                    sys.exit('WAVE ERROR 4: wspot1 not subset of wspot2, wspot2 goes from '
                                + str(wspot2[0]) + ' to ' + str(wspot2[-1]) +
                                ' and wspot1 goes from ' + str(wspot1[0]) +
                                ' to ' + str(wspot1[-1]))
                    return 1e10

                rspot2n = rebin_jv(wspot2,rspot2,wspot1,True)
                rspot   = rspot1 + rspot2n
                wspot   = wspot1.copy()
            else:
                # Verify that new wavelength scale is a subset of stellar wavelength scale.
                if (wspot2[0] < wspot1[0]) or (wspot2[-1] > wspot1[-1]):
                    sys.exit('WAVE ERROR 4: wspot2 not subset of wspot1, wspot2 goes from '
                                + str(wspot2[0]) + ' to ' + str(wspot2[-1]) +
                                ' and wspot1 goes from ' + str(wspot1[0]) +
                                ' to ' + str(wspot1[-1]))
                    return 1e10

                rspot1n = rebin_jv(wspot1,rspot1,wspot2,True)
                rspot   = rspot2 + rspot1n
                wspot   = wspot2.copy()

            rspot /= (1+par[27])

        else:
            rspot = rspot1; wspot = wspot1

        #Verify that stellar wavelength scale is a subset of telluric wavelength scale.
        if (wspot[0] < watm[0]) or (wspot[-1] > watm[-1]):
            sys.exit('WAVE ERROR 5: wspot not subset of satm, wspot goes from '
                        + str(wspot[0]) + ' to ' + str(wspot[-1]) +
                        ' and watm goes from ' + str(watm[0]) +
                        ' to ' + str(watm[-1]))
            return 1e10

        #Now rebin the telluric spectrum onto the stellar wavelength scale
        satm2 = rebin_jv(watm, satm, wspot, False)

        #Mutliply rotationally broadened spot by telluric to create total spectrum
        smod2 = rspot*satm2

    else:
        smod2 = satm.copy(); wspot = watm.copy()

    #Find mean observed wavelength and create a telluric velocity scale
    mnw = np.mean(w)
    dw = (w[-1] - w[0])/(npts-1.)
    vel = (wspot-mnw)/mnw*c

    fwhmraw = par[5] + par[13]*(fitobj.x) + par[14]*(fitobj.x**2)
    try:
        spl = splrep(w, fwhmraw)
    except:
        sys.exit(
            'IP ERROR 1 {} {} {} {} {}'.format(
                par[5], par[13], par[14], np.min(fwhmraw), np.max(fwhmraw)
                ))
        return 1e10
    fwhm = splev(wspot, spl)

    # Have IP extend as constant past wave bounds of data
    fwhm[(wspot < w[0])]  = fwhm[(wspot >= w[0])][0]
    fwhm[(wspot > w[-1])] = fwhm[(wspot <= w[-1])][-1]
    if (np.min(fwhm) < 1) or (np.max(fwhm) > 8):
        sys.exit(
            'IP ERROR 2 {} {} {} {} {}'.format(
                par[5], par[13], par[14], np.min(fwhm), np.max(fwhm)
                ))
        return 1e10

    #Handle instrumental broadening
    vhwhm = dw*np.abs(fwhm)/mnw*c/2.
    nsmod = macbro_dyn(vel, smod2, vhwhm)

    #Rebin model to observed wavelength scale
    smod = rebin_jv(wspot, nsmod, w, False)

    # Load saved continuum
    c2 = fitobj.continuum
    smod *= c2

    # Apply continuum adjustment
    cont = par[10] + par[11]*fitobj.x + par[12]*(fitobj.x**2) \
            + par[20]*(fitobj.x**3) + par[21]*(fitobj.x**4) \
            + par[22]*(fitobj.x**5) + par[23]*(fitobj.x**6)
    if fitobj.masterbeam == 'A':
        bucket = np.zeros_like(cont)
        bucket[(fitobj.x >= (par[15]-par[16]/2)) \
                    & (fitobj.x <= (par[15]+par[16]/2))] = par[17]
        bucket[(fitobj.x >= (par[15]+par[16]/2-par[18])) \
                    & (fitobj.x <= (par[15]+par[16]/2))] += par[19]
        cont -= bucket
    smod *= cont

    mask = _fit_mask(fitobj)

    # Compute chisq
    chisq = np.sum((fitobj.s[mask] - smod[mask])**2. / fitobj.u[mask]**2.)
    chisq = chisq / (len(smod[mask]) - fitobj.npar)

    return smod,chisq, w, cont*c2





def optimizer(par0, dpar0, hardbounds_v_ip, fitobj, optimize, binary=False):
    '''
    Prepares and applies NLOpt optimization to find spectral model that
    best fits data

    Inputs:
    par0            : Initial guesses for the 28 parameters listed in _make_objective
    dpar0           : Amount optimizer can vary spectral model parameters from
                        initial guesses
    hardbounds_v_ip : List of absolute upper and lower boundaries for vsini
                        and IP width
    fitobj          : Class containing spectral data to be fit and templates
                        to be used for fitting
    optimize        : Boolean specifying whether optimization will occur or not

    Outputs:
    parfit   : Best-fit spectral model parameters
    '''

    opt = nlopt.opt(nlopt.LN_NELDERMEAD, 28)
    opt.set_min_objective(_make_objective(fitobj, optimize, binary))
    lows  = par0-dpar0
    highs = par0+dpar0

    for frg in [1,3]:
        if dpar0[frg] != 0 and lows[frg] < 0:
            lows[frg] = 0

    if dpar0[4] != 0:
        lows[4] = hardbounds_v_ip[0]; highs[4] = hardbounds_v_ip[1]
        if highs[4]-par0[4] < 1e-4:
            par0[4] = par0[4] - 1e-4
        if par0[4] -lows[4] < 1e-4:
            par0[4] = par0[4] + 1e-4

    if dpar0[5] != 0:
        lows[5] = hardbounds_v_ip[2]; highs[5] = hardbounds_v_ip[3]
        if highs[5]-par0[5] < 1e-4:
            par0[5] = par0[5] - 1e-4
        if par0[5] -lows[5] < 1e-4:
            par0[5] = par0[5] + 1e-4

    if fitobj.masterbeam == 'A':
        if dpar0[15] != 0:
            lows[15] = hardbounds_v_ip[4]; highs[15] = hardbounds_v_ip[5]
            if highs[15]-par0[15] < 1e-4:
                par0[15] = par0[15] - 1e-4
            if par0[15] -lows[15] < 1e-4:
                par0[15] = par0[15] + 1e-4

        if dpar0[16] != 0:
            lows[16] = hardbounds_v_ip[6]; highs[16] = hardbounds_v_ip[7]
            if highs[16]-par0[16] < 1e-4:
                par0[16] = par0[16] - 1e-4
            if par0[16] -lows[16] < 1e-4:
                par0[16] = par0[16] + 1e-4

        if dpar0[17] != 0:
            lows[17] = hardbounds_v_ip[8]; highs[17] = hardbounds_v_ip[9]
            if highs[17]-par0[17] < 1e-4:
                par0[17] = par0[17] - 1e-4
            if par0[17] -lows[17] < 1e-4:
                par0[17] = par0[17] + 1e-4

        if dpar0[18] != 0:
            lows[18] = hardbounds_v_ip[10]; highs[18] = hardbounds_v_ip[11]
            if highs[18]-par0[18] < 1e-4:
                par0[18] = par0[18] - 1e-4
            if par0[18] -lows[18] < 1e-4:
                par0[18] = par0[18] + 1e-4

        if dpar0[19] != 0:
            lows[19] = hardbounds_v_ip[12]; highs[19] = hardbounds_v_ip[13]
            if highs[19]-par0[19] < 1e-4:
                par0[19] = par0[19] - 1e-4
            if par0[19] -lows[19] < 1e-4:
                par0[19] = par0[19] + 1e-4

    if binary:
        if dpar0[25] != 0 and lows[25] < 0:
            lows[25] = 0
        if dpar0[26] != 0:
            lows[26] = hardbounds_v_ip[-2]; highs[26] = hardbounds_v_ip[-1]
            if highs[26]-par0[26] < 1e-4:
                par0[26] = par0[26] - 1e-4
            if par0[26] -lows[26] < 1e-4:
                par0[26] = par0[26] + 1e-4

    opt.set_lower_bounds(lows)
    opt.set_upper_bounds(highs)

    maxruntime = 1200 #seconds
    opt.set_maxtime(maxruntime)
    # Stop on relative improvement in the objective.
    opt.set_ftol_rel(1e-11)
    parfit = opt.optimize(par0)
    return parfit
