# Spatial priorities for noise management at urban metro entrances by day and night

**Data availability.** The analysis on this branch uses a revised 11-sheet workbook. Its release on [Mendeley Data](https://doi.org/10.17632/7rwt35tchz) is pending. To reproduce the analysis with the currently available eight-sheet dataset, use the [code for the public version 2 workbook](https://github.com/SJZU-Acoustics/metro-entrance-noise/tree/6804786cb76051aa4b81166ff7b84876ae759aa2).

## Reproduction

Use R 4.5 or later with tidyverse, patchwork, scales, digest and ragg. Use Python 3.11 or later with openpyxl, numpy, pandas, scipy, scikit-learn, statsmodels, libpysal, esda and spreg. The plots use Helvetica. Other fonts and graphics environments can give different PNG bytes.

1. Place the revised Shenyang_metro_entrance_integrated_data.xlsx in data/. The loader checks for the recording dates, weekday profiles and matched activity before running any analysis.
2. Run `Rscript run_all.R` from this directory. The default interpreter is python3 on PATH. Set P11_PYTHON to select another interpreter. No network access or additional survey files are needed.
3. Look in output/figures/ for seven main and two supplementary figures. The three main and nineteen supplementary table bodies are in output/tables/. The si/ subdirectories contain the supplementary material.

The code reproduces the analyses from the deposited hourly levels, event labels, activity indices, contextual indicators, validation labels and collocation pairs. It does not reconstruct the original audio classification or the location-service grids. The background road cache in data/osm_roads_shenyang.csv derives from OpenStreetMap (© OpenStreetMap contributors, [ODbL](https://www.openstreetmap.org/copyright)). The code uses the MIT licence. Deposited data use CC BY 4.0.

## Calculations

The loader in code/load_data.py extracts the numerical workbook cells. The recording_dates sheet supplies 24 start-date groups, with 24 July for M_99. The original station register remains in station_master. The 24 levels at M_101 are already assigned to their recording start hours. Do not shift them again. A nominal hour can have less than 60 minutes of integration.

The modules in code/analysis/ and routines in code/shared/ calculate scores, select entrances and evaluate coverage, source composition, contextual associations, measurement scenarios and omissions. Source labels describe the selected places. They do not enter the rankings. Error frequencies are conditional on the specified scenarios. The script code/build_displays.R and its helpers generate the displays.

In intermediate/priority_checks/, objectives.csv gives 13 selection rules at sizes 1–30. short_lists.csv compares equal counts, matched.csv gives comparisons within the 43 date-matched entrances, profiles.csv and frequency.csv cover the four weekday substitutions, and alignment.csv covers both sets of 99 excluded candidates. delete_five.csv records each draw with five start dates omitted (seed 20261215). Every coverage comparison uses the eligible entrances and profile for that calculation. Deletion ranges measure changes in the observed lists under reselection. They cannot estimate uncertainty across future surveys.

## Verification

Each run regenerates intermediate results and logs data reads in verification/input_reads.txt. The 13 checks in code/verify_integrated.R write integrated_verification.csv under intermediate/analysis_39_persistent_error/outcome/ if all assertions pass. The additional analysis checks the weekday mean, matched hours, alignment bounds, ordering, list sizes and coverage against the separate selection analysis. A clean run with the revised workbook reproduced all nine PNGs and 22 LaTeX table bodies byte for byte in the manuscript build environment.
