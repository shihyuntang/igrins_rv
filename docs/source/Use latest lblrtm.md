# Update LBLRTM, LNFL, or the AER line database

For a first-time TelFit setup, follow {doc}`Installation` for the versions
used by IGRINS RV. Use this guide when you want to try a newer release or
switch between profiles.

## 1. Choose the releases

Check the [LBLRTM releases](https://github.com/AER-RC/LBLRTM/releases),
[LNFL releases](https://github.com/AER-RC/LNFL/releases), and
[AER line database releases](https://github.com/AER-RC/AER_Line_File).
The line database is released separately. When you update only one component,
you can keep the versions of the other two. Check the release notes for any
changes in build dependencies, the line file layout, or required data files.

Keep each version combination in its own directory under
`~/.TelFit/profiles/`. This lets you build and test a new combination while
your existing installation stays available. TelFit reuses a `TAPE3` if one is
already present, so use a fresh profile when changing the LNFL version or
the line database.

## 2. Download the releases into a new profile

Activate `igrins_rv` and install the {ref}`telfit-build-dependencies` if needed.
Replace the four example values below with the release tags, the extracted
AER line file name, and the archive download URL for your chosen versions.
Run the following steps in the same shell.
For a second build of the same versions with Intel Fortran, append `-ifort`
to `profile_name` before creating the profile directory.

```bash
conda activate igrins_rv
lblrtm_tag=v12.17
lnfl_tag=v3.2
aer_name=aer_v_3.9
aer_url=https://zenodo.org/api/records/18881607/files/aer_v_3.9.tgz/content

profile_name="lblrtm-${lblrtm_tag#v}_lnfl-${lnfl_tag#v}_aer-${aer_name#aer_v_}"
profile="$HOME/.TelFit/profiles/$profile_name"

(
    set -e
    mkdir -p "$HOME/.TelFit/profiles"
    mkdir "$profile"
    cd "$profile"
    git clone --recursive --branch "$lblrtm_tag" https://github.com/AER-RC/LBLRTM.git lblrtm
    git -c url.https://github.com/.insteadOf=git@github.com: clone --recursive --branch "$lnfl_tag" https://github.com/AER-RC/LNFL.git lnfl
    curl -fL --retry 3 -o "$aer_name.tgz" "$aer_url"
)
```

Use the checksum from the AER download page to verify the archive. On macOS,
run `md5 "$profile/$aer_name.tgz"`. On Linux, run
`md5sum "$profile/$aer_name.tgz"`. The checksum for AER 3.9 is
`2364f426c98eb21de820a5e704a791c5`. After the checksum matches, extract the archive:

```bash
tar -xzf "$profile/$aer_name.tgz" -C "$profile"
```

The recursive clones keep the submodules at the revisions selected by each
release. The HTTPS rewrite lets Git fetch the LNFL submodules without an SSH key.

## 3. Build and test the new profile

From the updated `Telluric-Fitter` source directory containing `setup.py`, run:

```bash
(
    export TELLURICMODELING="$profile/"
    export TELFIT_LINE_FILE="$profile/$aer_name/line_file/$aer_name"
    python setup.py build && python -m pip install --no-build-isolation .
)
```

If the release changes the archive layout, set `TELFIT_LINE_FILE` to the
extracted ASCII line file. LBLRTM 12.14 and later require the NetCDF libraries
and the continuum data file `absco-ref_wv-mt-ckd.nc`. With a custom NetCDF
installation, make `nc-config` and `nf-config` available on `PATH` or set the
library and include paths in LBLRTM's `build/addlibs.inc`.

Test the new profile before selecting it for Step 1:

```bash
TELLURICMODELING="$profile/" python - <<'PY'
import numpy as np
from telfit import Modeler

model = Modeler().MakeModel(lowfreq=4300, highfreq=4320)
assert model.y.size and np.all(np.isfinite(model.y))
print(f"Generated {model.y.size} transmission samples")
PY
```

For an LNFL error, check `lnfl/lnfl_run.log` inside the profile. For an LBLRTM
modeling error, check `TAPE6` or `TAPE6_ex` in the run directory. To keep a
record of the build, save the release tags, AER archive checksum, and compiler
version in the profile's `manifest.txt`.

## 4. Switch profiles

Wait for any active Step 1 jobs to finish. After the new profile passes the
model check, point `current` to it:

```bash
ln -sfn "profiles/$profile_name" "$HOME/.TelFit/current"
```

TelFit follows `current` by default. If you set `TELLURICMODELING` to a
specific profile in your environment, that setting takes precedence. To roll
back, point `current` to the previous profile. For example,
to return to the versions in the Installation guide:

```bash
ln -sfn profiles/lblrtm-12.17_lnfl-3.2_aer-3.9 "$HOME/.TelFit/current"
```

To see which profile is selected, run `(cd "$HOME/.TelFit/current" && pwd -P)`.
