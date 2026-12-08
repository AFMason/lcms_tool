# LC-MS tool

This tool turns SCIEX Analyst `.wiff` files into concentrations, QC flags and reports. It runs offline on a lab PC. It does not need a SCIEX licence.

The first method preset is `atRA_06` (all-*trans* retinoic acid, QTRAP 5500).

Raw instrument data and filled sample tables are never stored in this repository.

## Start the tool

You need Python 3.11 or later (python.org; tick "Add python.exe to PATH" when you install it).

1. Download this repository: click **Code**, then **Download ZIP**. Unzip it.
2. Double-click **Start LCMS tool.bat** in the folder. The first start installs the tool. This takes a few minutes.
3. Your web browser opens the tool. The tool runs only on this PC.
4. Keep the black window open while you work. Close it when you finish.

## Process a run

1. Copy `Name.wiff` and `Name.wiff.scan` from the LC-MS facility. Copy the calibration run and the sample run.
2. In **1. Data files**, type the folder path. Select the calibration file and the sample file.
3. In **2. Sample table**, check each vial:
   - Leave **role** empty to use the role from the Analyst name (shown in **auto_role**).
   - Type the **dilution_factor** for each sample. Empty means 1.
   - For an EE or release experiment, fill in the experiment columns (see below).
   - You can fill the table in Excel instead. Click **Download the table as Excel**, fill it in, then load it again.
4. Click **Analyse**.
5. Open the **Calibration** tab. Check the back-calculated accuracy of each calibrant.
   - To exclude a calibrant, tick **exclude**, type a reason, then click **Apply**.
6. Open the **QC flags** tab. Read each flag. The **Flag help** sheet in the Excel file explains them.
7. Open the **Export** tab. Click **Export**. The tool writes:
   - `report.xlsx`: Summary, Samples, Calibration, Carryover, EE, Release, Run info, Flag help.
   - `report.html`: open it in a browser and print it to PDF.
   - `report_settings.json`: use it to make the same report again.
   - `chromatograms/`: one CSV file for each injection (time and intensity of each channel).

## The sample table

There is one row for each vial. The **vial** position links the row to the injections. If two data files use the same vial number for different samples, fill in **data_file**.

You can fill in the table before the run (vial positions and experiment details). Load it after the run. The tool merges it with the injections.

Hover over a column name in the tool, or read the **Help** sheet in the Excel template, for the meaning of each column.

Type the formulation details (for example the particle grade) as values in the table. Do not put them in the code. Keep filled sample tables out of git. The `.gitignore` file excludes `sample_table*.xlsx` and `sample_table*.csv`.

### Encapsulation efficiency (experiment_type = EE)

Fill in `particle_batch`, `particle_mass_mg`, `extract_volume_ml`, `drug_loading_wt_pct` and `dilution_factor`.

- drug mass (ug) = C_injected x dilution_factor x extract_volume_ml / 1000 / (recovery_pct / 100)
- loading (wt%) = drug mass / particle mass x 100
- EE (%) = measured loading / nominal loading x 100

The internal standard is added after filtering. It corrects injection and ionisation only. It does not correct extraction losses. To correct them, measure a spiked control and type the result in `recovery_pct`.

### Release (experiment_type = release)

Fill in `experiment_id`, `replicate`, `cells`, `bead_mass_mg`, `particle_loading_wt_pct`, `drug_loading_wt_pct`, `particle_batch`, `medium_volume_ml`, `medium_replaced` and `dilution_factor`. For the time, give `start_datetime` and `sampling_datetime`, or give `time_point_h`.

- `medium_replaced` = full: all medium is exchanged at each sampling.
- `medium_replaced` = partial: `sample_volume_ml` is taken and replaced with fresh medium.
- `medium_replaced` = none: `sample_volume_ml` is taken and not replaced.

The tool calculates cumulative release in ng and in % of the loaded drug. It uses the measured EE loading of the same `particle_batch` when it exists. Otherwise it uses the nominal `drug_loading_wt_pct`. Results < LOD count as 0. Replicates with the same condition (particle grade, size, particle loading, drug loading, cells) are averaged at each time point.

## Rules that the analysis uses (preset atRA_06)

- Quantifier 301 > 123. Qualifier 301 > 283 (expected ratio 0.044 to 0.055, +/- 30 %).
- Internal standard quantifier 306 > 127.
- All-*trans* apex: searched in 10.17 to 10.40 min only.
- Windows: all-*trans* apex - 0.09 to + 0.12 min. Isomers apex - 0.29 to - 0.09 min.
- Baseline: median of 0.3 min flanks on each side of each window.
- Calibration: linear, weighting 1/x², 0.25 to 32 ng/ml. Above 32 ng/ml: quadratic in log-log space.
- LOD = 3.3 x SD(blank areas) / slope. LOQ = 10 x SD / slope. Blanks that follow a high injection (more than 100 x higher) are carry-over blanks. They are not used for the LOD.
- Results above the top calibrant are reported as `ABOVE_RANGE (extrapolated)`. Results below the LOD are reported as `< LOD`.
- Isomer fraction = isomer area / (isomer area + all-*trans* area), on the quantifier.
- Carry-over: predicted = carry-over fraction x concentration of the previous injection. The fraction is measured from the carry-over blanks in the run when they exist.

## Command line

```
.venv\Scripts\lcms dump  path\Dataset.wiff --csv out
.venv\Scripts\lcms template path\Ranges.wiff path\Dataset.wiff --out sample_table.xlsx
.venv\Scripts\lcms analyse path\Ranges.wiff path\Dataset.wiff --table sample_table.xlsx --exclude "Ranges#10=Preparation error" --out output
.venv\Scripts\lcms analyse ... --settings output\report_settings.json
.venv\Scripts\lcms validate path\Dataset.wiff Dataset.mzML --sample 1
```

Injection labels are `<file>#<sample index>`, for example `Ranges#10`.

## Install on a new PC

Python 3.11 or later is needed.

```
python -m venv .venv
.venv\Scripts\python -m pip install -e .
```

## Tests

```
set TEST_DATA_DIR=C:\path\to\LCMS
.venv\Scripts\python -m pytest
```

The reference tests compare with the Oct 2026 prototype values. They are skipped when the data folder is not available. The raw data is never stored in git.

## Validation of the decoder

The decoder is validated for Analyst 1.6.2 `.wiff` files from the QTRAP 5500 only (not `.wiff2`, not SCIEX OS). Before you use a new instrument or a new Analyst version, ask the facility for an mzML export (ProteoWizard msconvert, vendor build) of the same file. Then run `lcms validate`. See `docs/FORMAT.md`.
