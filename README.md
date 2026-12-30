# Antibiotic acquisition linked to the common cold and bronchitis among US adults, MEPS 2018–2024

Analysis code for:

> Johnson VK, Odhiambo E. Household-reported antibiotic acquisition linked to the common cold and bronchitis among US adults, 2018–2019 versus 2021–2024: a repeated cross-sectional analysis of the Medical Expenditure Panel Survey.

## Data

MEPS Household Component public-use files from the Agency for Healthcare Research and Quality (<https://meps.ahrq.gov>). No data are included here. `run_all.R` downloads the 37 files listed in `meps_files.csv` (about 153 MB) into `data/`.

## Running the analysis

Open `meps-antibiotic-acquisition.Rproj` and source `run_all.R`. Tables are written to `output/` and compared with `expected_output/`.

Results were produced with R 4.6.1, survey 4.5, data.table 1.18.6.1 and haven 2.6.1.

`python/make_figure1.py` draws Figure 1 and `python/crosscheck_main.py` checks Table 1 separately. Both use the output of `run_all.R` and need numpy, pandas, pyreadstat and matplotlib.

## Definitions

- **Sample:** adults (AGELAST 18 or older) with a J00/J06 (cold or URI) or J20/J40 (bronchitis) record linked to an office-based, outpatient, emergency or inpatient event in the same year.
- **Outcome:** at least one systemic antibiotic fill linked to the same condition record. Antibiotics are Multum category 1 with an antibacterial subclass in any of the three class paths. Local dosage forms and fills with masked classes are not counted; fills with no recorded form are kept.
- **Periods:** 2018–2019 and 2021–2024. 2020 appears only in the annual estimates and some sensitivity analyses.
- **Variance:** Taylor-series linearization with the pooled strata and PSUs (HC-036); subgroups are domains of the full sample.

## Output

| File | Manuscript |
|---|---|
| `table_1.csv` | Table 1 |
| `table_S1_characteristics.csv` | Table S1 |
| `table_S2_sensitivity.csv` | Table S2 |
| `table_S3_antibiotic_classes.csv` | Table S3 |
| `table_S4_model_terms.csv` | Table S4 |
| `table_S5_annual.csv` | Table S5, Figure 1 |
| `text_estimates.csv`, `sample_and_event_counts.csv` | Results text |

Proportions and differences are on the 0–1 scale. `imprecise` marks estimates with fewer than 60 unweighted persons or a relative standard error of 30% or more.
