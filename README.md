# Physical health and health care expenditures among adults purchasing levothyroxine in the United States (MEPS 2021–2023)

Analysis code for the manuscript *"Physical health and health care expenditures among adults purchasing levothyroxine in the United States: a cross-sectional analysis of the Medical Expenditure Panel Survey, 2021–2023"* (submitted to *Clinical Endocrinology*).

Author: Alae-Eddine Abbassi, MSc, independent researcher, Lyon, France ([ORCID 0000-0002-2692-5162](https://orcid.org/0000-0002-2692-5162))

## What the code does

- Pools the MEPS 2021, 2022 and 2023 public-use files (Full-Year Consolidated, Prescribed Medicines, Medical Conditions).
- Compares adults who purchased levothyroxine with adults taking no thyroid hormone (users of liothyronine, desiccated thyroid or liotrix excluded).
- Outcomes: VR-12 physical and mental component scores, low energy, self-rated health, PHQ-2, Kessler-6, annual health care expenditures and use, work days missed; dental expenditure as a negative control outcome.
- Design-based analysis with the R `survey` package: Taylor linearisation with the annual variance strata and PSUs (AHRQ HC-036 guidance for pooling 2019 and later years), weights divided by 3, subpopulation analysis.
- Expenditures in 2023 US dollars: PCE-Health (total, non-prescription) and CPI medical care (out-of-pocket) from AHRQ; BEA PCE pharmaceutical products (FRED DPNPRG3A086NBEA) and dental services (FRED DDENRG3A086NBEA), vintage of 30 September 2026, for prescription and dental expenditure. Values are archived in `results/price_indices.csv`.
- Three nested models; nine sensitivity analyses (thyroid diagnosis in comparators, thyroid cancer/pregnancy, any expenditure, no antidepressants, no physical inactivity, by year, BMI 2022, undetermined thyroid hormone purchase, expenditure below own levothyroxine cost).
- Two-part model (logit + gamma) with survey bootstrap (`NBOOT`, default 1000, seed 2026); convergence of every replicate is recorded in `results/two_part_diagnostics.csv`.
- Holm correction (secondary family and the two co-primary outcomes), E-values (PCS; low energy via standardised prevalence ratio), calibration by decile, missing-data and selection checks.

## How to run

1. Download the following Stata (`.dta`) files from https://meps.ahrq.gov/mepsweb/data_stats/download_data_files.jsp and put them in a folder `data/`:
   `h233`, `h229a`, `h231` (2021); `h243`, `h239a`, `h241` (2022); `h251`, `h248a`, `h249` (2023).
2. In R (version 4.5 used): `install.packages(c("survey", "haven", "dplyr", "ggplot2"))`
3. Run: `Rscript analysis_clinendo.R`

All tables (CSV) and figures (PNG) are written to `results/`. The full run takes about 20–25 minutes with 1,000 bootstrap replicates; set `NBOOT=50` in the environment for a quick test. `sessionInfo.txt` records package versions.

## Versions

- v1.2 (December 2026): specific price indices, extra checks and sensitivity analyses, employment status 1–2, corrected two-part model convergence (weights rescaled to mean 1), new E-value definitions.
- v1.1: revised analyses for submission.
- v1.0: initial release.

## Data

MEPS public-use files are released by the Agency for Healthcare Research and Quality and are freely available. They are not redistributed here.

## License

MIT
