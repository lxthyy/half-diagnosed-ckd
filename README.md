# Quantifying untested albuminuria: mortality risk and testing gap in chronic kidney disease—a national cohort study and hospital laboratory audit

Reproduction code and aggregated results for:

> **Quantifying untested albuminuria: mortality risk and testing gap in chronic kidney disease—a national cohort study and hospital laboratory audit**

## What is here

| Folder | Content |
|---|---|
| `code/` | Analysis scripts (Python 3.13) |
| `results/` | Aggregated JSON outputs (no individual records) |
| `docs/` | Data dictionary, data availability, methods snippets, input hashes |

## Reproducing

```bash
pip install -r code/requirements.txt
export NHANES_RAW_DIR=/path/to/nhanes/xpt
export NHANES_MORT_DIR=/path/to/nhanes/mort
export LIS_DIR=/path/to/lis/export
python code/run_all.py
```

`run_all.py` recomputes every value in the frozen analysis and compares it with
`code/expected_values.json` (26 checks).

## Data

- **NHANES** cycles 2005–2018 and 2001–2004, plus the 2019 public-use linked
  mortality file, are publicly available from the National Center for Health
  Statistics.
- **Hospital laboratory data** (18 CSV exports, 14,761,983 rows) are controlled
  under institutional policy and are **not** included. Aggregated, non-identifiable
  outputs are in `results/`. Access requires a data use agreement; a reviewer token
  can be provided during peer review.

## Results reproduced

| Output | Key figures |
|---|---|
| `results/lis_coverage.json` + `results/lis_counts.json` | 9,136 patients with eGFR <60; 898 (9.8%) albumin quantified; 5,687 (62.2%) any urine examination |
| `nhanes_results.json` | 34,559 adults; CKD 28.1 million (13.6%); ten-year mortality 20.34% vs 6.09% |
| `replication_2001_2004.json` | 8,510 adults; phenotype composition 58.0/29.8/12.1 |

## Known difference

Stage-specific coverage in `results/lis_coverage.json` may differ by up to 0.1
percentage points from Table 2 of the article because of a within-day serum
creatinine selection rule. The primary estimate (9,136 patients; 898 with
albumin quantified, 9.8%) is identical.

## License

Code: MIT. Aggregated results: CC BY 4.0.

## Contact

Xin Li, MD — Department of Laboratory Medicine, Taihe Hospital, Hubei University
of Medicine — lixin@taihehospital.com

## New analyses (11 December 2026)

| Script | Output |
|---|---|
| `code/paf_10yr.py` | Population attributable fraction on the 10-year cohort (6.7%, 131 deaths) |
| `code/graded_a123.py` | Graded albuminuria hazard ratios (A2 1.94, A3 2.50, trend 1.77) |
| `code/panelB_weighted.py` | Treatment indication and use per 1,000 (RAS 607/342; SGLT2 283/4.2) |
| `code/results_new_analyses_v1.00.json` | Frozen values for the three analyses above |

## Reproducing the new analyses (PAF, graded HR, treatment gap)

These scripts need the frozen analytic dataset:

    analysis_dataset_v1.01.csv

Place it at `data/analysis_dataset_v1.01.csv`, or point to it explicitly:

    export CKD_DATASET=/path/to/analysis_dataset_v1.01.csv

Then, from `code/`:

    python paf_10yr.py
    python graded_a123.py
    python panelB_weighted.py

Expected outputs are listed in `code/results_new_analyses_v1.00.json`. The dataset itself is not redistributed here; see `docs/DATA_AVAILABILITY.md`.
