# -*- coding: utf-8 -*-
"""Panel B（加权版，唯一权威）：A2 人群的 RAS/SGLT2 指征与使用率，每 1,000 名 A2 成人。

与 results_new_analyses_v1.00.json 的 panel_b 对应。
数据：analysis_dataset_v1.01.csv（与 AJKD 源同目录）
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

d = pd.read_csv(DATA, low_memory=False)
d["w"] = pd.to_numeric(d["w"], errors="coerce")
d = d[d.w > 0].copy()


def report(sub, label):
    a2 = (sub.uacr >= 30) & (sub.uacr < 300)
    n = int(a2.sum())
    wsum = sub.w[a2].sum()

    def per1000(mask):
        return 1000 * sub.w[mask].sum() / wsum if wsum > 0 else np.nan

    ras_i = a2 & (sub.ind_ras == True)
    ras_u = a2 & (pd.to_numeric(sub.ras, errors="coerce") == 1)
    s_i = a2 & (sub.ind_sglt2 == True)
    s_u = a2 & (pd.to_numeric(sub.sglt2, errors="coerce") == 1)

    print(f"\n[{label}] A2 n = {n}")
    print(f"  RAS   指征 {per1000(ras_i):6.1f}/1000  已用 {per1000(ras_u):6.1f}/1000")
    print(f"  SGLT2 指征 {per1000(s_i):6.1f}/1000  已用 {per1000(s_u):6.1f}/1000"
          f"  (使用者 {int(s_u.sum())} 人)")


report(d, "全期 2005-2018")
report(d[d.cycle.isin(["2015-2016", "2017-2018"])], "窗口 2015-2018")
print("\n注：全部 SGLT2 使用者均落在 2015-2018 窗口；全期值仅作对照。")
