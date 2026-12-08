# The half-diagnosed CKD

Reproduction code and aggregated results for:

> **The half-diagnosed CKD: albuminuria is missing from most chronic kidney disease cases**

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
