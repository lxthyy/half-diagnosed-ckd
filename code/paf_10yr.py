# -*- coding: utf-8 -*-
"""PAF（人群归因分数）与归因死亡：10 年死亡队列（2005-2010 三周期）。

口径：
  队列 = cycle in {2005-2006, 2007-2008, 2009-2010} 且 t10 非缺失（与 absolute_risk 同源）
  暴露 = pheno == "albuminuria_only"
  PAF  = p(HR-1) / (1 + p(HR-1))，p 为加权暴露率
  归因死亡 = PAF × 队列事件数
对应 results_new_analyses_v1.00.json 的 paf。
"""
import os
import sys

import numpy as np
import pandas as pd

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

TEN = ["2005-2006", "2007-2008", "2009-2010"]

d = pd.read_csv(DATA, low_memory=False)
d["w"] = pd.to_numeric(d["w"], errors="coerce")
ten = d[d.cycle.isin(TEN) & d.t10.notna() & d.ev_all.notna() & (d.w > 0)].copy()

n = len(ten)
events = int(ten.ev_all.sum())
p = ten.w[ten.pheno == "albuminuria_only"].sum() / ten.w.sum()

print(f"10 年队列 n = {n}  事件 = {events}")
print(f"加权暴露率 = {100*p:.2f}%")

for hr in (1.98, 2.95):
    paf = p * (hr - 1) / (1 + p * (hr - 1))
    print(f"HR {hr}: PAF = {100*paf:.1f}%  归因死亡 = {paf*events:.0f} 例")

print("\n对照（全库 7 周期，仅供说明，不作为 PAF 分母）：")
d2 = d[d.t10.notna() & d.ev_all.notna() & (d.w > 0)]
p2 = d2.w[d2.pheno == "albuminuria_only"].sum() / d2.w.sum()
for hr in (1.98, 2.95):
    paf2 = p2 * (hr - 1) / (1 + p2 * (hr - 1))
    print(f"  HR {hr}: PAF {100*paf2:.1f}%  归因死亡 {paf2*d2.ev_all.sum():.0f} 例（事件 {int(d2.ev_all.sum())}）")
