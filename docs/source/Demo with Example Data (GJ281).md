# Demo with Example Data (GJ281)

This is a step by step walkthrough of **IGRINS RV** using the example data provided with the package installation.

For the sake of efficiency, **IGRINS RV** is broken up into several different steps. The purpose of this page is to provide an example of how one user might run these steps to go from raw data to final RV measurements. Input commands and their resultant printouts are provided for illustration. 

As you go through this demo, navigate to the other document pages as they are linked to get a more detailed description of how each step works and why you're running it. Once you've finished the demo and would like to begin analyzing your real science targets, these other pages will also provide explain what options you have for modifying the code's default inputs to best suit the needs of your science.

Make sure you have all the packages installed before you begin. If not, please visit {doc}`Installation` first.


**Example data**:
1. Under `plp/indata/`. Contain raw spectral images for testing all `plp` related steps.
2. Example data is stored on google drive [link](https://drive.google.com/drive/folders/1hICnCA71HEsz-EsJ0FBGvSif_hClgJAS?usp=sharing) under `./GJ281/`.
> If you are only testing the function of **IGRINS RV**, and not the `plp` package it makes use of, please skip all steps related to `plp`.

## AN IMPORTANT NOTE
GJ281 is an RV standard (STD) in reality, but for the sake of demonstration, we treat GJ281 as a normal target (TAR) in this demo! If you want to see how the input commands would be different if we were treating GJ281 as an RV standard, that information can be found throughout the **MAIN RV PROGRAM** section (Step1 -- Step4).


If you are only testing the function of **IGRINS RV** -- and not that of the `plp` package it makes use of -- please go to {ref}`Demo for IGRINS RV` section directly.


***

## Demo for getting the 1D spectra with `plp v2.2.0`
### Step 1: Making the bash run script

Make sure you are in the `/plp(-master)` directory.

Input:
```shell
~/plp$ python plp_main_step1.py GJ\ 281 -c 6
```

Output:
```
Step 1...
-------------------------------------
process dates:
 20170216 
-------------------------------------
Making A/B/AB recipes under plp read folder: ./recipe_log
Clearing dir ./recipe_log/ 
done
 processing: 20170216, 100.00% 1/1 -------------------------------------
Making .sh file
Step 2 Ended, please run --> bash GJ281_run_igrins.sh manually
```

### Step 2: run `plp v2.2.0` with the bash script
Now `cd` to `./run_sh`, and run
```shell
~/plp/run_sh $ bash GJ281_run_igrins1.sh
...
```
> While the code is running, visit {doc}`Setup Input 1D spectra (plp)` to learn more about what is going on here. You might want to pay special attention to the section about making the **recipe** for `plp`.

### Step 3: 
Now `cd ..` to get back to the directory `./run_sh/`. Then run:
```shell
~/plp $ python plp_main_step2.py GJ\ 281
```
Output:
```
Step 2...
-------------------------------------
process dates:
 20170216 
20170216
-------------------------------------
Now overwrite the fits header from RAW to get the right JD time for each nodding...

Step 2 Ended. You are now ready for running IGRINS RV
Please copy the reduced 1D spectra target folder under "./final_A_B_spec" to the "input" folder in the "igrins_rv-master"
```
You can find the reduced 1D spectra under `./plp/final_A_B_spec/GJ281`. Copy this folder to `./igrins_rv/Input/`, where **IGRINS RV** will look for it. 
***
## Demo for IGRINS RV
### Input data
For this example, we have 6 nights of reduced data ready for you to use. Simply move the `GJ281` folder you downloaded from google drive under `igrins_rv/Input/`. If you completed the `plp` demo above, you should already done this step.
*(Example data is stored on google drive [link](https://drive.google.com/drive/folders/1hICnCA71HEsz-EsJ0FBGvSif_hClgJAS?usp=sharing) under `./GJ281/`.)*

All users now move `igrins_rv/Example/Prepdata_A0_GJ281.txt` and `igrins_rv/Example/Prepdata_targ_GJ281.txt` to `igrins_rv/Input/Prepdata/`. 

> These files tell **IGRINS RV** what data are available for the science target and its associated A0 standards, as well as some information about the observations (e.g. time, barycentric velocity correction, observing conditions). Read {doc}`Setup PrepData Files` to learn how to make your own `PrepData Files` for your science targets (you may want to wait until you begin running Step 1, below). 

Download the `syn_template` folder from [Google Drive](https://drive.google.com/drive/folders/1hICnCA71HEsz-EsJ0FBGvSif_hClgJAS?usp=sharing) and place it under `igrins_rv/Engine/`. If you only want to run this demo, create `Engine/syn_template/` and download just `syntheticstellar_kband_T4000_logg4.5_0.0kG.csv.gz` into it. Keep the `.csv.gz` file compressed.

The folder structure should now look like:
```
igrins_rv(-master)
├── Engine
│   └── syn_template
│       └── syntheticstellar_kband_T4000_logg4.5_0.0kG.csv.gz
├── Input
│   ├── Prepdata
│   │   ├── Prepdata_A0_GJ281.txt
│   │   └── Prepdata_targ_GJ281.txt
│   ├── GJ281
│   │   ├── 20170106
│   │   ├── 20170128
│   │   └── ...
│   └── UseWv
│       └── ... 
├── Output
│   └── ... 
└── ... 
```

Activate the **igrins_rv** environment.
```shell
~/igrins_rv $ source activate igrins_rv
```
or 
```shell
~/igrins_rv $ conda activate igrins_rv
```

### Step 1: Telluric Modelling
```shell
(igrins_rv) ~/igrins_rv $ python main_step1.py GJ281 -HorK K -Wr 1 -c 6 -plot
```
While the code is running, visit {doc}`Step 1 Telluric Modelling` to learn about what you've just started. And if you're curious about how what you've done so far fits into the larger overall structure of the pipeline, check out {doc}`Overview and Workflow` (you may want to skim this and return to it once you've finished the demo).

After a while, you should get this final info:

```
A0 Fitting Done!
A0 Fitting using TelFit finished, Duration: 0:10:39.516759
The synthetic telluric templates have been saved under ./Output/GJ281_K/A0Fits
If you chose to generate plots, they are saved under ./Output/GJ281_K/A0Fits/figs_K
####################################################################################
You can now run main_step2.py to produce RV and vsini initial guess(es)
####################################################################################
```

> Tip: All important printouts are also saved under the `.log` file, e.g., `/igrins_rv(-master)/Output/GJ281_K/A0Fits/GJ281_K_A0Fits.log`


### Step 2: Initial Convergence
#### Step 2 - Run No. 1

Input:
```shell
(igrins_rv) ~/igrins_rv $ python main_step2.py GJ281 -HorK K -Wr 1 -i 10 -v 5 -g 25 -t synthetic -temp 4000 -logg 4.5 -c 6 -plot -l_use 6
```
Output:
```
####################################################################################

---------------------------------------------------------------

Input Parameters:
    Tartget             =  GJ281
    Filter              =  K band 
    WaveLength file     =  WaveRegions_1 
    S/N cut             >  50 
    Order Use           =  Order 6 
    Initial vsini       =  10.0 km/s 
    vsini vary range    ±  5.0 km/s 
    RV initial guess    =  25.0 
    Stellar template use=  synthetic 
    syn template temp   =  4000 
    syn template logg   =  4.5 
    Threads use         =  6
    
Press [Y]es to continue, [N]o to quit...
 --> y
---------------------------------------------------------------
Running Step 2 for GJ281...
This Will Take a While..........
Writing output to ./Output/GJ281_K/Initguesser_results_1.csv
Analyze with 6 nights
Using K-band synthetic stellar template...
synthetic stellar template with T4000 logg4.5!!!!!
Stellar template resolution is ~0.03 Angstrom, rebinning to 0.045 Angstrom...

Fitting nights: 100%|████████████████████████████████████████| 6/6 [00:54<00:00,  9.01s/it]
 
```
While the code is running, visit {doc}`Step 2 Initial Convergence` to learn more about what is going on here.

After a while, you should get this final printout:
```
--------!Initial Guess!--------
RV results:    mean= 20.0441 km/s, median= 20.0466 km/s, std= 0.0527 km/s
vsini results: mean= 5.0000 km/s, median= 5.0000 km/s, std= 0.0000 km/s

RV Initial Guess DONE... Duration: 0:01:07.190147
Output saved under ./Output/GJ281_K/Initguesser_results_1.csv
---------------------------------------------------------------
You can now try to get a better RV initial guess with by rerunning Step 2 with -gX set to the run number you just completed.
OR, you can go on to the full RV analysis in Step 3.
####################################################################################
```

#### Step 2 - Run No. 2 (This is optional and we do it here for demonstration purposes)
Let's rerun `Step 2: Initial Convergence` again, but with each observation's initial RV guess taken from `./Output/GJ281_K/Initguesser_results_1.csv`.

> The command will be different from the previous one in that:
> 1. -i 10 --> -i 5
> 2. -g 25 --> -gX 1

> Tip: add `-sk_check` to your command to skip the [Y]es and [N]o Input Parameters checking process. This is useful when running a sequence of commands in a script.

Input:
```shell
(igrins_rv) ~/igrins_rv $ python main_step2.py GJ281 -HorK K -Wr 1 -i 5 -v 5 -gX 1 -t synthetic -temp 4000 -logg 4.5 -c 6 -plot -l_use 6 -sk_check
```

Output:
```
####################################################################################

---------------------------------------------------------------
Running Step 2 for GJ281...
This Will Take a While..........
Writing output to ./Output/GJ281_K/Initguesser_results_2.csv
Analyze with 6 nights
Using K-band synthetic stellar template...
synthetic stellar template with T4000 logg4.5!!!!!
Stellar template resolution is ~0.03 Angstrom, rebinning to 0.045 Angstrom...


Fitting nights: 100%|████████████████████████████████████████| 6/6 [00:54<00:00,  9.06s/it]
--------!Initial Guess!--------
RV results:    mean= 20.0560 km/s, median= 20.0575 km/s, std= 0.0551 km/s
vsini results: mean= 3.2157 km/s, median= 3.2093 km/s, std= 0.1740 km/s

RV Initial Guess DONE... Duration: 0:01:04.304367
Output saved under ./Output/GJ281_K/Initguesser_results_2.csv
---------------------------------------------------------------

You can now try to get a better RV initial guess with by
rerunning Step 2 with -gX set to the run number you just completed.
OR, you can go on to the full RV analysis in Step 3.
####################################################################################
```


### Step 3: Full Analysis
#### Step 3 - Run No. 1 (get better vsini value with -v 5)
The input parameters for Step 3 are based on the results from step 2. \
For the starting vsini guess (`-i`), use the printout from Step2: `vsini results: mean= 3.2157 km/s` from step2 (command: `-i 3.2157`).\
For the starting guesses for the RVs, use the `./Output/GJ281_K/Initguesser_results_2.csv` from Step 2 (command: `-gS init -gX 2`).

Input:
```shell
(igrins_rv) ~/igrins_rv $ python main_step3.py GJ281 -mode TAR -HorK K -Wr 1 -nAB 2 -i 3.2157 -v 5 -gS init -gX 2 -t synthetic -temp 4000 -logg 4.5 -c 6 -plot -sk_check
```
Output:
```
####################################################################################

---------------------------------------------------------------
Running Step 3 for GJ281...
This will take a while..........
Writing output to ./Output/GJ281_K/RV_results_1
Analyze with 6 nights

 Loading stellar template...

Using K-band synthetic stellar template...
synthetic stellar template with T4000 logg4.5!!!!!
Stellar template resolution is ~0.03 Angstrom, rebinning to 0.045 Angstrom...


Collecting order 4 (01/03)
Collecting order 5 (02/03)
Collecting order 6 (03/03)
Fitting nights and orders: 100%|███████████████████████████| 18/18 [16:58<00:00, 56.60s/it]


RV mean = 20.0650 km/s, std = 0.0426 km/s
vsini mean = 3.2801 km/s, std = 0.2820 km/s

**********************************************************************************
WARNING!! you got warning message during this run. Please check the log file under:
          ./Output/GJ281_K/GJ281_K.log
**********************************************************************************

Whole process DONE!!!!!!, Duration: 0:15:38.257214
Output saved under ./Output/GJ281_K/RV_results_1
The final RV estimates you are looking for are in the RVresultsSummary files!
####################################################################################
```
You can visually check how the fitting went by looking at the plots saved under `./Output/GJ281_K/figs/main_step3_K_1/`


#### Step 3 - Run No. 2 (fix vsini with -v 0)
> The command differences from the previous one are:
> 1. -i 3.2157 --> 3.2801 (start the mean vsini output by the previous run)
> 2. -gS init -gX 2 --> -gS rvre -gX 1 (start from the output RVs from the previous run, e.g., `./Output/GJ281_K/RVresultsSummary_1.csv`)

Input:
```shell
(igrins_rv) ~/igrins_rv $ python main_step3.py GJ281 -mode TAR -HorK K -Wr 1 -nAB 2 -i 3.2801 -v 0 -gS rvre -gX 1 -t synthetic -temp 4000 -logg 4.5 -c 6 -plot -sk_check
```
Output:
```
...
RV mean = 20.0710 km/s, std = 0.0414 km/s
vsini mean = 3.2801 km/s, std = 0.0000 km/s

**********************************************************************************
WARNING!! you got warning message during this run. Please check the log file under:
          ./Output/GJ281_K/GJ281_K.log
**********************************************************************************

Whole process DONE!!!!!!, Duration: 0:14:36.001118
Output saved under ./Output/GJ281_K/RV_results_2
The final RV estimates you are looking for are in the RVresultsSummary files!
####################################################################################
```

#### Step 3 - Run No. 3 (vsini fixed at its best fit plus 1 sigma)
> Difference in the terminal command from the previous one is:
> 1. -i 3.2801 --> 3.5621 (Use RV_results_1's mean vsini plus the standard deviation of that estimate, vsini mean = 3.2801 + 0.2820 = 3.5621)

Input:
```shell
(igrins_rv) ~/igrins_rv $ python main_step3.py GJ281 -mode TAR -HorK K -Wr 1 -nAB 2 -i 3.5621 -v 0 -gS rvre -gX 1 -t synthetic -temp 4000 -logg 4.5 -c 6 -plot -sk_check
```
Output:
```
...
RV mean = 20.0696 km/s, std = 0.0415 km/s
vsini mean = 3.5621 km/s, std = 0.0000 km/s

**********************************************************************************
WARNING!! you got warning message during this run. Please check the log file under:
          ./Output/GJ281_K/GJ281_K.log
**********************************************************************************

Whole process DONE!!!!!!, Duration: 0:15:01.870891
Output saved under ./Output/GJ281_K/RV_results_3
The final RV estimates you are looking for are in the RVresultsSummary files!
```

Why would you purposefully try to calculate RVs with vsini offset from your best estimate? Read about {doc}`Step 4 vsini Uncertainty Calculation`.

### Step 4: Calculating the impact of vsini uncertainty on your RVs
Input:
```shell
(igrins_rv) ~/igrins_rv $ python main_step4.py GJ281 -run1 2 -run2 3 -HorK K
```
Output:
```
####################################################################################

---------------------------------------------------------------
Input Parameters:
    Tartget             =  GJ281
    Filter              =  K band 
    Run 1               =  RV_results_2    <------- Should be run where vsini = best guess
    Run 2               =  RV_results_3    <------- Should be run where vsini = best guess +- sigma
    
Press [Y]es to continue, [N]o to quite...
 --> y
---------------------------------------------------------------
Running Step 4 for GJ281...
Writing output to ./Output/GJ281_K/RV_results_2_3_combined
Combined RV results: mean=20.0710 km/s, std=0.0414 km/s


Whole process DONE!!!!!!, Duration: 0:00:03.273163
Output saved under ./Output/GJ281_K/RV_results_2_3_combined
####################################################################################
```

Voilà, you are ready to run **IGRINS RV** with your science data!
> It might be useful to take a look at {doc}`Overview and Workflow` again before you try to run the pipeline with your science data.
