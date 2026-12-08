import os
# -*- coding: utf-8 -*-
"""L16 (same-source A1c vs UACR) and L17-90d (UACR within ±90 days of eGFR<60)."""
import csv, os, re, sys
from collections import defaultdict
from datetime import date, timedelta

sys.stdout.reconfigure(encoding="utf-8")
D = os.environ.get("LIS_DIR", "data/lis")
UACR = {"尿白蛋白肌酐比值", "尿微量白蛋白/尿肌酐", "尿微量白蛋白肌酐比值"}
SCR = {"肌酐", "肌酐测定(干化学法）", "肌酐测定(干化学法)"}
A1C = {"糖化血红蛋白"}
SERUM = {"尿素", "尿酸", "尿素氮", "葡萄糖", "总蛋白", "白蛋白"}
URINE = {"尿胆原", "比重", "酸碱度", "尿理化分析结果", "尿沉渣结果"}
DM = re.compile(r"糖尿病|DM|T2DM")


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


day = defaultdict(lambda: {"scr": [], "serum": False, "urine": False})
uacr_d, a1c_d = defaultdict(set), defaultdict(set)
meta = {}

for fn in sorted(os.listdir(D)):
    if not fn.lower().endswith(".csv"):
        continue
    with open(os.path.join(D, fn), "r", encoding="gbk", errors="replace", newline="") as fh:
        r = csv.reader(fh)
        try:
            next(r)
        except StopIteration:
            continue
        for row in r:
            if len(row) < 10:
                continue
            key = (row[3].strip(), row[5].strip(), row[4].strip())
            it, res, dept = row[8].strip(), row[9].strip(), row[6].strip()
            dt = pdate(row[0])
            m = meta.get(key)
            if m is None:
                m = {"sex": row[5].strip(), "age": ai(row[4]), "dm": False, "depts": set()}
                meta[key] = m
            if DM.search(row[7]):
                m["dm"] = True
            m["depts"].add(dept)
            if dt is None:
                continue
            if it in UACR:
                uacr_d[key].add(dt)
            if it in A1C:
                a1c_d[key].add(dt)
            if it in SCR:
                v = af(res)
                if v:
                    day[(key, dt)]["scr"].append(v)
            if it in SERUM:
                day[(key, dt)]["serum"] = True
            if it in URINE:
                day[(key, dt)]["urine"] = True

# serum creatinine per person-date
scr_by_person = defaultdict(dict)
for (key, dt), v in day.items():
    if not v["serum"] or not v["scr"]:
        continue
    cands = [x for x in v["scr"] if x < 2000]
    if cands:
        scr_by_person[key][dt] = min(cands)


def egfr(scr, age, female):
    q = (scr / 88.4) / (0.7 if female else 0.9)
    a = -0.241 if female else -0.302
    e = 142 * (min(q, 1) ** a) * (max(q, 1) ** -1.2) * (0.9938 ** age)
    return e * (1.012 if female else 1.0)


# ---------- L17-90d ----------
low90 = lowany = 0
for key, dates in scr_by_person.items():
    m = meta[key]
    if not m["age"] or m["age"] < 18:
        continue
    fem = m["sex"].startswith("女")
    hits = [dt for dt, s in dates.items() if egfr(s, m["age"], fem) < 60]
    if not hits:
        continue
    lowany += 1
    u = uacr_d.get(key, set())
    if any(any(abs(dt - x).days <= 90 for x in u) for dt in hits[:20]):
        low90 += 1

print(f"=== L17：曾 eGFR<60 的成人 {lowany:,} 人 ===")
print(f"  UACR 在 eGFR<60 当天 ±90 天内：{low90:,} 人（{100*low90/lowany:.1f}%）")
print("  （任一时点口径为 9.8%，±90 天更严）")

# ---------- L16 ----------
print("\n=== L16：糖尿病 + eGFR≥60 的同一批人，同一天 A1c vs UACR ===")
groups = {"心内": ("心血管内科",), "神内": ("神经内科",), "内分泌": ("内分泌",), "肾内": ("肾病内科",)}
stat = {g: {"n": 0, "a1c": 0, "uacr": 0} for g in groups}
for key, dates in scr_by_person.items():
    m = meta[key]
    if not m["dm"] or not m["age"] or m["age"] < 18:
        continue
    fem = m["sex"].startswith("女")
    # 只保留 eGFR>=60 的就诊日
    ok_days = {dt for dt, s in dates.items() if egfr(s, m["age"], fem) >= 60}
    if not ok_days:
        continue
    g = None
    for name, keys in groups.items():
        if any(any(k in d for k in keys) and "门诊" in d for d in m["depts"]):
            g = name
            break
    if g is None:
        continue
    stat[g]["n"] += 1
    if ok_days & a1c_d.get(key, set()):
        stat[g]["a1c"] += 1
    if ok_days & uacr_d.get(key, set()):
        stat[g]["uacr"] += 1

print(f"{'科室':6s} {'n':>6s} {'同日A1c':>8s} {'A1c%':>7s} {'同日UACR':>9s} {'UACR%':>7s}")
for g, s in stat.items():
    n = s["n"]
    if n == 0:
        continue
    print(f"{g:6s} {n:6d} {s['a1c']:8d} {100*s['a1c']/n:6.1f}% {s['uacr']:9d} {100*s['uacr']/n:6.2f}%")


# ---- JSON 输出 ----
import json as _json
_out = {"L16_same_source": {g: {"n": v["n"],
                                "a1c_pct": round(100 * v["a1c"] / v["n"], 1) if v["n"] else None,
                                "uacr_pct": round(100 * v["uacr"] / v["n"], 2) if v["n"] else None}
                            for g, v in stat.items()},
        "L17b_low90_n": low90, "L17b_coverage_pct": round(100 * low90 / lowany, 1) if lowany else None}
os.makedirs(os.environ.get("OUT_DIR", "outputs"), exist_ok=True)
_json.dump(_out, open(os.path.join(os.environ.get("OUT_DIR", "outputs"), "lis_a1c.json"), "w",
                      encoding="utf-8"), ensure_ascii=False, indent=1)
