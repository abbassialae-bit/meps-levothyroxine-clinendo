# Health status, health care use and expenditures among adults treated with levothyroxine in the United States (MEPS 2021–2023)

Analysis code for the manuscript *"Health status, health care use and expenditures among adults treated with levothyroxine in the United States: a cross-sectional analysis of the Medical Expenditure Panel Survey, 2021–2023"* (submitted to *Clinical Endocrinology*).

Author: Alae-Eddine Abbassi, MSc, independent researcher, Lyon, France ([ORCID 0000-0002-2692-5162](https://orcid.org/0000-0002-2692-5162))

## What the code does

- Pools the MEPS 2021, 2022 and 2023 public-use files (Full-Year Consolidated, Prescribed Medicines, Medical Conditions).
- Compares adults who purchased levothyroxine with adults taking no thyroid hormone (users of liothyronine, desiccated thyroid or liotrix excluded).
- Outcomes: VR-12 physical and mental component scores, low energy, self-rated health, PHQ-2, Kessler-6, annual health care expenditures and use, work days missed; dental expenditure as a negative control outcome.
- Design-based analysis with the R `survey` package: Taylor linearisation with the annual variance strata and PSUs (AHRQ HC-036 guidance for pooling 2019 and later years), weights divided by 3, subpopulation analysis.
- Expenditures in 2023 US dollars (PCE-Health index; CPI medical care for out-of-pocket), following AHRQ guidance.
- Three nested models, six sensitivity analyses, a two-part model with survey bootstrap, Holm correction and E-values.

## How to run

1. Download the following Stata (`.dta`) files from https://meps.ahrq.gov/mepsweb/data_stats/download_data_files.jsp and put them in a folder `data/`:
   `h233`, `h229a`, `h231` (2021); `h243`, `h239a`, `h241` (2022); `h251`, `h248a`, `h249` (2023).
2. In R (version 4.5 used): `install.packages(c("survey", "haven", "dplyr", "ggplot2"))`
3. Run: `Rscript analysis_clinendo.R`

All tables (CSV) and figures (PNG) are written to `results/`. The full run takes about 6 minutes (the two-part model bootstrap takes most of it).

## Data

MEPS public-use files are released by the Agency for Healthcare Research and Quality and are freely available. They are not redistributed here.

## License

MIT
