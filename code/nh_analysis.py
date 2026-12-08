# -*- coding: utf-8 -*-
"""NHANES 全部分析（N01–N28b），输出 JSON。独立实现，不 import 其他项目代码。"""
import json, os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.environ.get("NHANES_RAW_DIR", "data/nhanes")
MORT = os.environ.get("NHANES_MORT_DIR", RAW)
OUT = os.path.join(os.environ.get("OUT_DIR", "outputs"), "nhanes_results.json")
CYCLES = [("D", "2005_2006", "2005-2006"), ("E", "2007_2008", "2007-2008"),
          ("F", "2009_2010", "2009-2010"), ("G", "2011_2012", "2011-2012"),
          ("H", "2013_2014", "2013-2014"), ("I", "2015_2016", "2015-2016"),
          ("J", "2017_2018", "2017-2018")]


def rd(name):
    p = os.path.join(RAW, name)
    return pd.read_sas(p, format="xport") if os.path.exists(p) else None


def mort(tag):
    rows = []
    p = os.path.join(MORT, f"NHANES_{tag}_MORT_2019_PUBLIC.dat")
    for line in open(p):
        s = line[0:6].strip()
        if not s:
            continue
        try:
            rows.append({"SEQN": float(s), "mortstat": line[15:16], "permth": line[42:45].strip()})
        except ValueError:
            continue
    m = pd.DataFrame(rows)
    m["permth"] = pd.to_numeric(m.permth, errors="coerce")
    return m


def build():
    frames = []
    for suf, tag, label in CYCLES:
        demo = rd(f"DEMO_{suf}.XPT")
        if demo is None:
            continue
        d = demo[["SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "DMDEDUC2", "INDFMPIR",
                  "RIDEXPRG", "WTMEC2YR"]].copy()
        for f, cols in [(f"BIOPRO_{suf}.XPT", ["LBXSCR"]), (f"ALB_CR_{suf}.XPT", ["URXUMA", "URXUCR"]),
                        (f"BMX_{suf}.XPT", ["BMXBMI"]), (f"BPX_{suf}.XPT", ["BPXSY1", "BPXSY2", "BPXSY3", "BPXSY4"]),
                        (f"DIQ_{suf}.XPT", ["DIQ010"]), (f"SMQ_{suf}.XPT", ["SMQ020", "SMQ040"])]:
            t = rd(f)
            if t is None:
                continue
            keep = ["SEQN"] + [c for c in cols if c in t.columns]
            d = d.merge(t[keep], on="SEQN", how="left")
        d = d.merge(mort(tag), on="SEQN", how="left")
        d["cycle"] = label
        frames.append(d)
    df = pd.concat(frames, ignore_index=True)
    df = df[df.RIDAGEYR >= 20]
    df = df[~(df.RIDEXPRG == 1)].copy()
    df["uacr"] = df.URXUMA / df.URXUCR * 100.0
    df.loc[(df.LBXSCR < 0.2) | (df.LBXSCR > 20), "LBXSCR"] = np.nan
    df.loc[(df.uacr < 0.1) | (df.uacr > 20000), "uacr"] = np.nan
    df = df[~((df.BMXBMI < 10) | (df.BMXBMI > 80))].copy()
    df = df.dropna(subset=["LBXSCR", "uacr"]).copy()
    fem = df.RIAGENDR == 2
    k = np.where(fem, 0.7, 0.9)
    a = np.where(fem, -0.241, -0.302)
    df["egfr"] = (142 * np.minimum(df.LBXSCR / k, 1) ** a * np.maximum(df.LBXSCR / k, 1) ** (-1.2)
                  * 0.9938 ** df.RIDAGEYR.astype(float) * np.where(fem, 1.012, 1.0))
    alb, low = df.uacr >= 30, df.egfr < 60
    df["pheno"] = np.select([alb & ~low, low & ~alb, alb & low],
                            ["albuminuria_only", "egfr_only", "both"], default="none")
    df["w"] = df.WTMEC2YR / 7.0
    df["female"] = fem.astype(float)
    df["black"] = (df.RIDRETH1 == 4).astype(float)
    df["diabetes"] = np.where(df.DIQ010 == 1, 1.0, np.where(df.DIQ010 == 2, 0.0, np.nan))
    df["smoke"] = np.where(df.SMQ020.isna(), np.nan,
                           ((df.SMQ020 == 1) & (df.SMQ040.isin([1, 2]))).astype(float))
    df["edu_college"] = np.where(df.DMDEDUC2.isin([4, 5]), 1.0,
                                 np.where(df.DMDEDUC2.isin([1, 2, 3]), 0.0, np.nan))
    sbp_cols = [c for c in ["BPXSY1", "BPXSY2", "BPXSY3", "BPXSY4"] if c in df.columns]
    df["sbp"] = df[sbp_cols].mean(axis=1)
    # SAS 缺失哨兵：XPT 读入后缺失数值会变成 ~5.4e-79 的极小值，必须屏蔽
    for c in ["INDFMPIR", "BMXBMI", "BPXSY1", "BPXSY2", "BPXSY3", "BPXSY4", "LBXSCR", "URXUMA", "URXUCR", "WTMEC2YR"]:
        if c in df.columns:
            df.loc[df[c].abs() < 1e-60, c] = np.nan
    # 与冻结件一致：INDFMPIR ≤ 0.05 视为缺失（原始 XPT 中共 155 例，0.01–0.05）
    df.loc[df.INDFMPIR <= 0.05, "INDFMPIR"] = np.nan
    df["dead"] = np.where(df.mortstat == "1", 1, np.where(df.mortstat == "0", 0, np.nan))
    df["t10"] = df.permth.clip(upper=120)
    df["ev_all"] = np.where(df.t10 >= 120, 0, df.dead)
    return df


def main():
    df = build()
    pop = df.w.sum() / 1e6
    ckd = df[df.pheno != "none"]
    R = {"N01_n": int(len(df)), "N02_pop_millions": round(float(pop), 1)}
    R["N03_ckd_millions"] = round(float(ckd.w.sum() / 1e6), 1)
    R["N04_ckd_pct"] = round(100 * ckd.w.sum() / df.w.sum(), 1)
    for k in ["albuminuria_only", "egfr_only", "both"]:
        R[f"N05_{k}_pct"] = round(100 * df.loc[df.pheno == k, "w"].sum() / ckd.w.sum(), 1)
    alb = df[df.pheno == "albuminuria_only"]
    low = df[df.pheno == "egfr_only"]
    R["N08_age_alb"] = round(float(np.average(alb.RIDAGEYR, weights=alb.w)), 1)
    R["N08_age_low"] = round(float(np.average(low.RIDAGEYR, weights=low.w)), 1)
    R["N09_egfr_alb"] = round(float(np.average(alb.egfr, weights=alb.w)), 1)
    R["N09_egfr_low"] = round(float(np.average(low.egfr, weights=low.w)), 1)
    R["N09_uacr_median_alb"] = float(alb.uacr.median())
    R["N09_uacr_median_low"] = float(low.uacr.median())
    R["N10_deaths10"] = int(df.ev_all.fillna(0).sum())

    early = df[df.cycle.isin(["2005-2006", "2007-2008", "2009-2010"])].copy()
    early["w3"] = early.w * 7 / 3
    R["N13_absolute_risk"] = {
        k: round(100 * (s.ev_all * s.w3).sum() / s.w3.sum(), 2)
        for k, s in [(k, early[early.pheno == k].dropna(subset=["ev_all"])) for k in ["none", "albuminuria_only", "egfr_only", "both"]]}
    for k in ["albuminuria_only", "egfr_only", "both"]:
        s = early[early.pheno == k].dropna(subset=["ev_all"])
        R[f"N15_risk_{k}"] = round(100 * (s.ev_all * s.w3).sum() / s.w3.sum(), 2)

    a2 = alb[alb.uacr <= 300]
    R["N14_A2_millions"] = round(float(a2.w.sum() / 1e6), 1)
    R["N14_A2_share"] = round(100 * a2.w.sum() / alb.w.sum(), 1)

    for eq, lab in [("egfr", "2021"), ("eg_2009", "2009")]:
        if eq not in df.columns:
            continue
        low_m = df[eq] < 60
        alb_m = df.uacr >= 30
        ph = np.select([alb_m & ~low_m, low_m & ~alb_m, alb_m & low_m], ["alb", "egfr", "both"], default="none")
        d2 = df.assign(ph=ph)
        dead = d2[(d2.ph != "none") & (d2.ev_all == 1)]
        R[f"N28a_alb_share_{lab}"] = round(100 * dead.w[dead.ph == "alb"].sum() / dead.w.sum(), 1)
        R[f"N28b_egfr_share_{lab}"] = round(100 * dead.w[dead.ph == "egfr"].sum() / dead.w.sum(), 1)

    bands = [(20, 34), (35, 49), (50, 64), (65, 79), (80, 200)]
    y = []
    for lo, hi in bands:
        s = df[(df.RIDAGEYR >= lo) & (df.RIDAGEYR <= hi)]
        e = 1000 * s.w[s.egfr < 60].sum() / s.w.sum()
        u = 1000 * s.w[s.uacr >= 30].sum() / s.w.sum()
        y.append({"band": f"{lo}-{hi if hi < 200 else '+'}", "egfr": round(float(e), 1),
                  "uacr": round(float(u), 1), "ratio": round(float(u / e), 1) if e else None})
    R["N24_N26_yield"] = y

    from lifelines import CoxPHFitter
    import warnings
    warnings.filterwarnings("ignore")
    cov2 = ["black", "BMXBMI", "diabetes", "sbp", "smoke", "edu_college", "INDFMPIR"]
    an = df.dropna(subset=cov2 + ["t10", "ev_all"]).copy()
    an["wn"] = an.w / an.w.mean()
    cats = ["none", "albuminuria_only", "egfr_only", "both"]
    an["pheno"] = pd.Categorical(an.pheno, categories=cats)
    for label, covs in [("age_sex", ["RIDAGEYR", "female"]), ("full", ["RIDAGEYR", "female"] + cov2)]:
        dd = an.dropna(subset=covs).copy()
        X = pd.get_dummies(dd[["pheno"]], drop_first=True, dtype=float)
        X = pd.concat([dd[covs].reset_index(drop=True), X.reset_index(drop=True)], axis=1)
        X["t"] = dd.t10.values
        X["ev"] = dd.ev_all.values
        X["w"] = dd.wn.values
        m = CoxPHFitter(penalizer=0.01)
        m.fit(X, "t", "ev", weights_col="w", robust=True)
        _key = "N11_age_sex" if label == "age_sex" else "N12_full"
        _d = {c.replace("pheno_", ""): round(float(np.exp(m.params_[c])), 2)
              for c in m.params_.index if c.startswith("pheno_")}
        R[_key] = _d
        for _k2, _v2 in _d.items():
            R[f"{_key}_{_k2}"] = _v2
        R[f"{_key}_unused"] = {
            c.replace("pheno_", ""): round(float(np.exp(m.params_[c])), 2)
            for c in m.params_.index if c.startswith("pheno_")}
        R[f"{label}_n"] = int(len(dd))

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(R, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("written", OUT)
    for k, v in R.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
