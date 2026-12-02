# Who Gets Studied? Demographic Representation in US Clinical Trials

Data and code for the Section 3.2 analysis in our data wrangling report.

## Data

`data/raw_dts_2018_2025.psv` contains the per-drug demographic tables, which we transcribed by hand from the FDA Drug Trials Snapshots (DTS) annual summary reports for 2018–2025. Each row is one approval program. The values are kept exactly as FDA printed them, including "NR", "<1" and non-standard age cut-offs, so that the cleaning step can be reproduced.

The Census benchmark is US Census Bureau QuickFacts, Vintage 2025: women 50.9%, White 72.3%, Black 13.5%, Asian 6.9%, Hispanic 20.5%, age 65+ 18.9%.

Source reports:

| Year | Report |
|---|---|
| 2018 | https://www.fda.gov/media/120253/download |
| 2019 | https://www.fda.gov/media/135337/download |
| 2020 | https://www.fda.gov/media/145718/download |
| 2021 | https://www.fda.gov/media/158482/download |
| 2022 | https://www.fda.gov/media/168662/download |
| 2023 | https://www.fda.gov/media/178602/download |
| 2024 | https://www.fda.gov/media/187276/download |
| 2025 | https://www.fda.gov/media/193285/download |

## How to run

```
pip install pandas numpy scipy matplotlib
python dts_pipeline.py data/raw_dts_2018_2025.psv out
```

## Pipeline steps

1. Load the 8 annual tables (404 rows).
2. Parse values to numbers. NR, NA, "-" and blank become missing. "<1" becomes 0.5. Age values with a cut-off other than 65 are set to missing (20 values).
3. Drop exact duplicate rows (1 row).
4. Drop programs with no race, ethnicity or age data (7 programs).
5. Map FDA's therapeutic-area headings to 6 consistent areas. For 2018–2020 the area was classified from each drug's indication.
6. Compute the participation-to-prevalence ratio (PPR) against the Census benchmark and flag each program as under (<0.75), adequate (0.75–1.25) or over (>1.25). Sex-specific drugs are excluded from the PPR for women.
7. Aggregate by group, approval year, therapeutic area and US-enrollment share, and draw the figures.

## Outputs (`out/`)

| File | Contents |
|---|---|
| `dts_clean_2018_2025.csv` | Cleaned dataset: 396 programs, with a PPR and a flag for each group |
| `audit_table.csv` | Rows remaining after each step (Section 2.3) |
| `summary_overall.csv` | Median share, median PPR and flag rates by group (Q1) |
| `summary_by_year.csv`, `trend_tests.csv` | Median PPR by year and Spearman trend tests (Q2) |
| `summary_by_area.csv`, `pct_under_by_area.csv` | Median PPR and % underrepresented by therapeutic area (Q3) |
| `summary_by_us_share.csv` | Median group shares in programs that are mostly US vs mostly ex-US |
| `fig1_ppr_by_group.png`, `fig2_ppr_by_year.png`, `fig3_ppr_by_area.png` | Report figures 1–3 |

## Limitations

- The trials are global, but the benchmark is the US population.
- Census shares are not the same as disease prevalence.
- Values were transcribed from PDFs and spot-checked against individual Snapshot pages.
