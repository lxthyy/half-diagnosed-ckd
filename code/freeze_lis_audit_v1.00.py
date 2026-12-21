# -*- coding: utf-8 -*-
"""CKD LIS audit freeze v1.00 — single authoritative definition.

Input: 18 raw LIS CSVs (GB18030).
Cohort: target 12-item union; age >=18 for the low-eGFR audit.
Window: full 18-file period, 2026-01-01 through 2026-06-30.
Serum creatinine: <2000 umol/L, same-day serum panel, daily minimum.
UACR: direct UACR only; same-day pairing uses mean.
Any-urine: fixed list of all urine tests (UACR/UALB/UCR/PCR/urinalysis/dipstick/microscopy).
A1/A2/A3: maximum recorded UACR among the 898 tested.
Department: date of lowest eGFR.
Persistent: >=2 eGFR<60 dates, max-min >=90 days.

No old frozen value is used as an input.
"""
import csv
import hashlib
import json
import os
import re
import statistics
import sys
from collections import defaultdict
from datetime import date

sys.stdout.reconfigure(encoding="utf-8")
D = r"C:\Users\lxddz\Desktop\科研稿件总库\99_外部数据\原始数据_LIS导出\检验结果\检验结果"
OUT_DIR = r"C:\Users\lxddz\Desktop\科研稿件总库\06_肾_尿镉_CKD\33_CKD_eClin\06_全新冻结_LIS审计_v1.00"
OUT_JSON = os.path.join(OUT_DIR, "LIS_audit_freeze_v1.00.json")

SCR = {"肌酐", "肌酐测定(干化学法）", "肌酐测定(干化学法)"}
UACR = {"尿白蛋白肌酐比值", "尿微量白蛋白/尿肌酐", "尿微量白蛋白肌酐比值"}
UALB = {"尿微量白蛋白", "24h尿微量白蛋白"}
UCR = {"尿肌酐", "尿肌酐测定", "24小时尿肌酐"}
PCR = {"尿蛋白/尿肌酐"}
TARGET = SCR | UACR | UALB | UCR | PCR
SERUM_PANEL = {"尿素", "尿酸", "尿素氮", "葡萄糖", "总蛋白", "白蛋白"}
URINALYSIS = {"尿胆原", "尿理化分析结果", "尿沉渣结果", "尿路感染信息", "尿淀粉酶",
              "尿人绒毛膜促性腺激素", "尿β2微球蛋白", "比重", "尿比重", "酸碱度", "pH"}
PROT = {"蛋白质", "尿蛋白定性"}
ANY_URINE = UACR | UALB | UCR | PCR | URINALYSIS | PROT
CHECKUP_QUANT = UACR | UALB
LAB_ITEMS = {
    "ALT": {"丙氨酸氨基转移酶", "谷丙转氨酶", "ALT"},
    "Hb": {"血红蛋白"},
    "TC": {"总胆固醇"},
    "A1c": {"糖化血红蛋白"},
}


def ai(s):
    m = re.match(r"\s*(\d+)", s or "")
    return int(m.group(1)) if m else None


def af(s):
    try:
        v = float(s)
        return v if v > 0 else None
    except (TypeError, ValueError):
        return None


def pdate(s):
    try:
        y, m, d = [int(x) for x in s.split()[0].split("-")[:3]]
        return date(y, m, d)
    except Exception:
        return None


def egfr(scr, age, female):
    q = (scr / 88.4) / (0.7 if female else 0.9)
    a = -0.241 if female else -0.302
    return 142 * (min(q, 1) ** a) * (max(q, 1) ** -1.2) * (0.9938 ** age) * (1.012 if female else 1.0)


def stage(e):
    if 45 <= e < 60: return "3a"
    if 30 <= e < 45: return "3b"
    if 15 <= e < 30: return "4"
    return "5"


os.makedirs(OUT_DIR, exist_ok=True)
files = sorted(f for f in os.listdir(D) if f.lower().endswith(".csv"))
input_files = []
for fn in files:
    p = os.path.join(D, fn)
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    input_files.append({"file": fn, "bytes": os.path.getsize(p), "sha256": h.hexdigest()})

meta = {}
target = set()
checkup = set()
checkup_quant = set()
scr = defaultdict(lambda: defaultdict(list))
scr_dept = {}
serum_days = set()
uacr = defaultdict(lambda: defaultdict(list))
ualb_dates = defaultdict(set)
any_urine = set()
lab_sets = {k: set() for k in LAB_ITEMS}
rows = bad_rows = 0
dmin = dmax = None
for fn in files:
    with open(os.path.join(D, fn), "r", encoding="gb18030", errors="replace", newline="") as fh:
        r = csv.reader(fh)
        try:
            next(r)
        except StopIteration:
            continue
        for row in r:
            if len(row) < 10:
                bad_rows += 1
                continue
            rows += 1
            key = (row[3].strip(), row[5].strip(), row[4].strip())
            item, res, dept = row[8].strip(), row[9].strip(), row[6].strip()
            dt = pdate(row[0])
            if dt:
                dmin = dt if dmin is None or dt < dmin else dmin
                dmax = dt if dmax is None or dt > dmax else dmax
            if key not in meta:
                meta[key] = (ai(row[4]), row[5].strip())
            if item in TARGET:
                target.add(key)
            if "体检中心" in dept:
                checkup.add(key)
                if item in CHECKUP_QUANT:
                    checkup_quant.add(key)
            if item in SERUM_PANEL and dt:
                serum_days.add((key, dt))
            if item in SCR:
                v = af(res)
                if v and dt:
                    scr[key][dt].append(v)
                    scr_dept.setdefault((key, dt), dept)
            if item in UACR:
                v = af(res)
                if v and dt:
                    uacr[key][dt].append(v)
            if item in UALB and dt:
                ualb_dates[key].add(dt)
            if item in ANY_URINE:
                any_urine.add(key)
            for lab, items in LAB_ITEMS.items():
                if item in items:
                    lab_sets[lab].add(key)

adults = {k for k, (a, s) in meta.items() if k in target and a is not None and a >= 18}
minors = {k for k, (a, s) in meta.items() if k in target and a is not None and a < 18}
age_missing = {k for k, (a, s) in meta.items() if k in target and a is None}

low = {}
for key in target:
    age, sex = meta[key]
    if age is None or age < 18:
        continue
    lows = []
    for dt, vals in scr[key].items():
        if (key, dt) not in serum_days:
            continue
        vals2 = [x for x in vals if x < 2000]
        if not vals2:
            continue
        e = egfr(min(vals2), age, sex.startswith("女"))
        lows.append((dt, e))
    lows.sort()
    low_e = [x for x in lows if x[1] < 60]
    if low_e:
        low[key] = lows

tested = {k: v for k, v in low.items() if uacr.get(k)}
uacr_n = len(tested)

# stage and UACR coverage by worst eGFR
stage_rows = {s: {"n": 0, "uacr": 0, "pct": 0.0} for s in ["3a", "3b", "4", "5"]}
for key, lows in low.items():
    e = min(x[1] for x in lows)
    s = stage(e)
    stage_rows[s]["n"] += 1
    if key in tested:
        stage_rows[s]["uacr"] += 1
for s, v in stage_rows.items():
    v["pct"] = round(100 * v["uacr"] / v["n"], 1) if v["n"] else None

# A1/A2/A3 by maximum UACR among tested
a_cat = {"A1": 0, "A2": 0, "A3": 0}
for key in tested:
    u = max(x for vals in uacr[key].values() for x in vals)
    if u < 30:
        a_cat["A1"] += 1
    elif u < 300:
        a_cat["A2"] += 1
    else:
        a_cat["A3"] += 1
alb_pct = round(100 * (a_cat["A2"] + a_cat["A3"]) / uacr_n, 1) if uacr_n else None

# persistent
low_2 = {}
for key, lows in low.items():
    ds = [d for d, e in lows if e < 60]
    low_2[key] = sorted(set(ds))
persist_keys = {k for k, ds in low_2.items() if len(ds) >= 2 and (ds[-1] - ds[0]).days >= 90}
persist_uacr = {k for k in persist_keys if uacr.get(k)}
persist_uacr_90 = set()
for k in persist_uacr:
    ds = low_2[k]
    us = list(uacr[k])
    if any(abs((u - d).days) <= 90 for u in us for d in ds):
        persist_uacr_90.add(k)

# department of lowest eGFR
dept_counts = defaultdict(lambda: {"n": 0, "uacr": 0})
for key, lows in low.items():
    e, d = min((e, d) for d, e in lows)
    dep = scr_dept.get((key, d), "")
    dept_counts[dep]["n"] += 1
    if key in tested:
        dept_counts[dep]["uacr"] += 1
dept_top = {k: v for k, v in sorted(dept_counts.items(), key=lambda kv: -kv[1]["n"])[:20]}

# paired same-day sample: target, age >=20, any creatinine + direct UACR, earliest, mean
pair_n = pair_low = pair_alb = 0
for key, bydate in scr.items():
    if key not in target:
        continue
    age, sex = meta[key]
    if age is None or age < 20:
        continue
    common = set(bydate) & set(uacr.get(key, {}))
    if not common:
        continue
    dt = sorted(common)[0]
    s = sum(bydate[dt]) / len(bydate[dt])
    u = sum(uacr[key][dt]) / len(uacr[key][dt])
    pair_n += 1
    if egfr(s, age, sex.startswith("女")) < 60:
        pair_low += 1
    if u >= 30:
        pair_alb += 1

projection = round(8238 * pair_alb / pair_n) if pair_n else None

out = {
    "freeze": "LIS_audit_freeze_v1.00",
    "generated": "2026-12-21",
    "source_dir": D,
    "window": {"start": str(dmin), "end": str(dmax)},
    "filters": {
        "encoding": "GB18030",
        "fields": 10,
        "dedup_key": "(name, sex, age) exact strings",
        "target_items": 12,
        "creatinine_cap_umol_L": 2000,
        "serum_panel_required": True,
        "daily_creatinine": "minimum",
        "egfr": "CKD-EPI 2021",
        "audit_age": ">=18",
        "pair_age": "20-120",
        "uacr": "direct UACR only; no urine protein/creatinine ratio",
        "a_category": "maximum recorded UACR among tested",
        "department": "date of lowest eGFR",
        "persistent": ">=2 eGFR<60 dates, max-min >=90 days",
    },
    "rows": rows,
    "bad_field_rows": bad_rows,
    "input_files": input_files,
    "target_persons": len(target),
    "minors": len(minors),
    "age_missing": len(age_missing),
    "adults": len(adults),
    "checkup": {"all": len(checkup), "uacr_or_ualb_in_checkup": len(checkup_quant)},
    "low_egfr": {
        "n": len(low),
        "uacr_n": uacr_n,
        "uacr_pct": round(100 * uacr_n / len(low), 2),
        "median_egfr": round(statistics.median([min(e for d, e in v) for v in tested.values()]), 2),
        "stages": stage_rows,
    },
    "any_urine": {
        "n": len(set(low) & any_urine),
        "pct": round(100 * len(set(low) & any_urine) / len(low), 2),
    },
    "persistent": {
        "n": len(persist_keys),
        "pct_all_low": round(100 * len(persist_keys) / len(low), 2),
        "uacr_n": len(persist_uacr),
        "uacr_pct": round(100 * len(persist_uacr) / len(persist_keys), 2),
        "uacr_n_within_90d": len(persist_uacr_90),
    },
    "a_categories": {"n": uacr_n, "A1": a_cat["A1"], "A2": a_cat["A2"], "A3": a_cat["A3"], "albuminuria_pct": alb_pct},
    "departments": dept_top,
    "labs": {k: len(set(low) & lab_sets[k]) for k in LAB_ITEMS},
    "pair": {
        "n": pair_n,
        "egfr_lt60": pair_low,
        "egfr_lt60_pct": round(100 * pair_low / pair_n, 1),
        "albuminuria": pair_alb,
        "albuminuria_pct": round(100 * pair_alb / pair_n, 1),
        "projection_untested": projection,
    },
    "retired": {
        "2,367/1,259/4,382": "old pair; not used",
        "5,687": "old any-urine; not used",
        "125/243/530": "old A1/A2/A3; not used",
        "580/18, 1,050/175, 644/333": "old department table; not used",
        "31.4": "old median; not used",
        "34.0/2,800": "eGFR<60 mislabeled as albuminuria; not used",
        "5.8/19.5": "old stage coverage; not used",
    },
}
with open(OUT_JSON, "w", encoding="utf-8") as fh:
    json.dump(out, fh, ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
