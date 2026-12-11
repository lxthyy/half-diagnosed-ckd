# -*- coding: utf-8 -*-
"""A1/A2/A3 分级 HR（eGFR>=60 完全病例，lifelines 加权 robust）。

与 results_new_analyses_v1.00.json 的 graded_albuminuria 对应。
数据：../../Reproducibility_复现/AJKD源_v1.01/analysis_dataset_v1.01.csv
"""
import os
import sys
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

sys.stdout.reconfigure(encoding="utf-8")

HERE = os.path.dirname(os.path.abspath(__file__))

def _dataset_path():
    """定位冻结数据集：环境变量 CKD_DATASET > 仓库 data/ > 原始复现目录。"""
    cands = []
    env = os.environ.get("CKD_DATASET")
    if env:
        cands.append(env)
    cands += [
        os.path.join(HERE, "..", "data", "analysis_dataset_v1.01.csv"),
        os.path.join(HERE, "..", "..", "data", "analysis_dataset_v1.01.csv"),
        os.path.join(HERE, "..", "..", "Reproducibility_复现", "AJKD源_v1.01", "analysis_dataset_v1.01.csv"),
    ]
    for c in cands:
        if c and os.path.exists(c):
            return c
    raise SystemExit(
        "analysis_dataset_v1.01.csv not found. Set CKD_DATASET=/path/to/file, "
        "or place it at data/analysis_dataset_v1.01.csv. See docs/DATA_AVAILABILITY.md."
    )

DATA = _dataset_path()

COV = ["RIDAGEYR", "female", "black", "BMXBMI", "diabetes", "sbp", "smoke", "edu_college", "INDFMPIR"]

d = pd.read_csv(DATA, low_memory=False)
a = d.dropna(subset=COV + ["t10", "ev_all", "uacr"]).copy()
a = a[a.egfr >= 60].copy()
a["wn"] = a.w / a.w.mean()
a["isA2"] = ((a.uacr >= 30) & (a.uacr < 300)).astype(float)
a["isA3"] = (a.uacr >= 300).astype(float)
a["grade"] = np.where(a.uacr >= 300, 3, np.where(a.uacr >= 30, 2, 1)).astype(float)

print(f"n = {len(a)}  events = {int(a.ev_all.sum())}")
print(f"A1/A2/A3 = {int((a.grade==1).sum())}/{int((a.grade==2).sum())}/{int((a.grade==3).sum())}")


def fit(cols, label):
    m = CoxPHFitter(penalizer=0.01)
    m.fit(a[cols + ["t10", "ev_all", "wn"]], duration_col="t10",
          event_col="ev_all", weights_col="wn", robust=True)
    s = m.summary
    for idx in s.index:
        if idx in ("isA2", "isA3", "grade"):
            print(f"[{label}] {idx:6s} HR {s.loc[idx,'exp(coef)']:.2f} "
                  f"({s.loc[idx,'exp(coef) lower 95%']:.2f}-{s.loc[idx,'exp(coef) upper 95%']:.2f}) "
                  f"P={s.loc[idx,'p']:.3g}")


fit(["isA2", "isA3", "RIDAGEYR", "female"], "age+sex")
fit(["isA2", "isA3"] + COV, "full")
fit(["grade"] + COV, "trend")
