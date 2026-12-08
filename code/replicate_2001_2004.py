# -*- coding: utf-8 -*-
"""2001–2004 独立年代复现：同一表型、同一 eGFR 方程、同一 10 年死亡口径。
   与主分析（2005–2018）无重叠周期。"""
import os, json, warnings
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
warnings.filterwarnings("ignore")

RAW = os.environ.get("NHANES_2001_RAW_DIR", os.environ.get("NHANES_RAW_DIR", "data/nhanes"))
D = os.path.dirname(os.path.abspath(__file__))


def rd(n):
    p = os.path.join(RAW, n)
    return pd.read_sas(p, format="xport", encoding="latin1") if os.path.exists(p) else None


def mort(tag):
    rows = []
    for line in open(os.path.join(RAW, f"NHANES_{tag}_MORT_2019_PUBLIC.dat")):
        line = line.rstrip("\n").ljust(48)
        s = line[0:6].strip()
        if s:
            rows.append({"SEQN": float(s), "mortstat": line[15:16], "permth": line[42:45].strip()})
    m = pd.DataFrame(rows); m["permth"] = pd.to_numeric(m.permth, errors="coerce")
    return m


def egfr2021(scr, age, female):
    k = np.where(female == 1, 0.7, 0.9)
    a = np.where(female == 1, -0.241, -0.302)
    return 142 * np.minimum(scr / k, 1) ** a * np.maximum(scr / k, 1) ** -1.200 * 0.9938 ** age * np.where(female == 1, 1.012, 1)


def one(suf, lab, scr_col):
    demo = rd(f"DEMO_{suf}.xpt")
    d = demo[["SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "WTMEC2YR", "RIDEXPRG"]].copy()
    for f, cols, ren in [(f"L16_{suf}.xpt", ["URXUMA", "URXUCR"], {}),
                         (f"BMX_{suf}.xpt", ["BMXBMI"], {}),
                         (f"BPX_{suf}.xpt", ["BPXSY1"], {"BPXSY1": "sbp"}),
                         (f"DIQ_{suf}.xpt", ["DIQ010"], {"DIQ010": "diq"}),
                         (f"SMQ_{suf}.xpt", ["SMQ020"], {"SMQ020": "smoke"})]:
        t = rd(f)
        if t is None:
            continue
        cc = [c for c in cols if c in t.columns]
        if cc:
            d = d.merge(t[["SEQN"] + cc].rename(columns=ren), on="SEQN", how="left")
    lab_f = rd(f"2001_L40_{suf}.xpt") if suf == "B" else rd(f"2003_L40_{suf}.xpt")
    if lab_f is not None and scr_col in lab_f.columns:
        d = d.merge(lab_f[["SEQN", scr_col]].rename(columns={scr_col: "scr"}), on="SEQN", how="left")
    d = d.merge(mort(lab), on="SEQN", how="left")
    d["cycle"] = lab
    return d


d = pd.concat([one("B", "2001_2002", "LBDSCR"), one("C", "2003_2004", "LBXSCR")],
              ignore_index=True, sort=False)
d = d[d.RIDAGEYR >= 20].copy()
d = d[d.RIDEXPRG != 1]
d["female"] = (d.RIAGENDR == 2).astype(int)
d["black"] = (d.RIDRETH1 == 4).astype(int)
d["w"] = d.WTMEC2YR / 2
d["uacr"] = d.URXUMA / d.URXUCR * 100
d = d.dropna(subset=["scr", "uacr", "w"]).copy()
d = d[(d.scr >= 0.2) & (d.scr <= 20) & (d.uacr >= 0.1) & (d.uacr <= 20000)]
d["egfr"] = egfr2021(d.scr.values, d.RIDAGEYR.values, d.female.values)
d["diabetes"] = (d.diq == 1).astype(int)
d["smoke"] = (d.smoke == 1).astype(int)
d["pheno"] = np.select(
    [(d.uacr >= 30) & (d.egfr >= 60), (d.egfr < 60) & (d.uacr < 30), (d.egfr < 60) & (d.uacr >= 30)],
    ["albuminuria_only", "egfr_only", "both"], default="none")
d["dead"] = np.where(d.mortstat == "1", 1, np.where(d.mortstat == "0", 0, np.nan))
d["t10"] = d.permth.clip(upper=120)
d["ev"] = np.where(d.t10 >= 120, 0, d.dead)


def wp(m):
    return float((d.w * m).sum() / d.w.sum() * 100)


ckd = d.pheno != "none"
out = {"n": int(len(d)), "us_millions": round(float(d.w.sum() / 1e6), 1),
       "deaths10": int(d.ev.sum()),
       "ckd_pct": round(wp(ckd), 2),
       "share": {k: round(float(d.w[d.pheno == k].sum() / d.w[ckd].sum() * 100), 1)
                 for k in ("albuminuria_only", "egfr_only", "both")},
       "age": {k: round(float(np.average(d.loc[d.pheno == k, "RIDAGEYR"], weights=d.loc[d.pheno == k, "w"])), 1)
               for k in ("albuminuria_only", "egfr_only", "both", "none")}}

dd = d.dropna(subset=["t10", "ev", "RIDAGEYR", "female"]).copy()
dd["wn"] = dd.w / dd.w.mean()
for lab, covs in {"age_sex": ["RIDAGEYR", "female"],
                  "full": ["RIDAGEYR", "female", "black", "BMXBMI", "diabetes", "sbp", "smoke"]}.items():
    sub = dd.dropna(subset=covs).copy()
    X = pd.get_dummies(sub[["pheno"]], drop_first=False, dtype=float)
    X = pd.concat([sub[covs].reset_index(drop=True), X.reset_index(drop=True)], axis=1)
    X["t"] = sub.t10.values; X["e"] = sub.ev.values; X["w"] = sub.wn.values
    m = CoxPHFitter(penalizer=0.01); m.fit(X, "t", "e", weights_col="w", robust=True)
    out[f"cox_{lab}"] = {c.replace("pheno_", ""): {
        "hr": round(float(np.exp(m.params_[c])), 2),
        "lo": round(float(np.exp(m.confidence_intervals_.loc[c]).values[0]), 2),
        "hi": round(float(np.exp(m.confidence_intervals_.loc[c]).values[1]), 2)}
        for c in m.params_.index if c.startswith("pheno_")}

_od = os.environ.get("OUT_DIR", "outputs"); os.makedirs(_od, exist_ok=True)
json.dump(out, open(os.path.join(_od, "replication_2001_2004.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
