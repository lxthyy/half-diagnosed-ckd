import os
# -*- coding: utf-8 -*-
"""Among LIS patients with eGFR<60, what fraction ever received a UACR?"""
import csv, math, os, re, sys
from collections import defaultdict

sys.stdout.reconfigure(encoding="utf-8")
D = os.environ.get("LIS_DIR", "data/lis")
UACR = {"尿白蛋白肌酐比值", "尿微量白蛋白/尿肌酐", "尿微量白蛋白肌酐比值"}
SCR = {"肌酐", "肌酐测定(干化学法）", "肌酐测定(干化学法)"}
SERUM_PANEL = {"尿素", "尿酸", "尿素氮", "葡萄糖", "总蛋白", "白蛋白"}
URINE_PANEL = {"尿胆原", "比重", "酸碱度", "尿理化分析结果", "尿沉渣结果"}


def ai(s):
    m = re.match(r"\s*(\d+)", s or "")
    return int(m.group(1)) if m else None


def af(s):
    try:
        v = float(s)
        return v if v > 0 else None
    except (TypeError, ValueError):
        return None


# per (person,date): creatinine values + panel context
day = defaultdict(lambda: {"scr": [], "serum_panel": False, "urine_panel": False})
uacr_dates = defaultdict(set)
person_sex = {}
person_age = {}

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
            it, res = row[8].strip(), row[9].strip()
            d = row[0].split()[0]
            if key not in person_sex:
                person_sex[key] = row[5].strip()
                person_age[key] = ai(row[4])
            if it in UACR:
                uacr_dates[key].add(d)
            if it in SCR:
                v = af(res)
                if v:
                    day[(key, d)]["scr"].append(v)
            if it in SERUM_PANEL:
                day[(key, d)]["serum_panel"] = True
            if it in URINE_PANEL:
                day[(key, d)]["urine_panel"] = True

# per person: minimum serum creatinine (worst) and its date
worst = {}
for (key, d), v in day.items():
    vals = v["scr"]
    if not vals:
        continue
    # 严格规则：只有当天存在血清生化面板（尿素/尿酸/葡萄糖/总蛋白/白蛋白）时，
    # 才把 肌酐 视为血清；且在有尿面板时取较小值。
    if not v["serum_panel"]:
        continue
    cands = [x for x in vals if x < 2000]
    if not cands:
        continue
    serum = min(cands) if v["urine_panel"] else min(cands)
    if serum is None:
        continue
    if key not in worst or serum > worst[key][0]:
        worst[key] = (serum, d)

def egfr(scr_umol, age, female):
    r = (scr_umol / 88.4) / (0.7 if female else 0.9)
    a = -0.241 if female else -0.302
    e = 142 * (min(r, 1) ** a) * (max(r, 1) ** -1.2) * (0.9938 ** age)
    return e * (1.012 if female else 1.0)

rows = []
for key, (scr, d) in worst.items():
    age = person_age.get(key)
    if age is None or age < 18:
        continue
    female = person_sex[key].startswith("女")
    e = egfr(scr, age, female)
    if e >= 60:
        continue
    rows.append((key, e, bool(uacr_dates[key])))

n = len(rows)
u = sum(1 for _, _, has in rows if has)
print(f"=== 曾出现 eGFR<60 的成人：{n:,} 人 ===")
print(f"  任一时点做过 UACR：{u:,} 人（{100*u/n:.1f}%）\n")

stages = [(45, 60, "3a (45-59)"), (30, 45, "3b (30-44)"), (15, 30, "4 (15-29)"), (0, 15, "5 (<15)")]
for lo, hi, label in stages:
    s = [x for x in rows if lo <= x[1] < hi]
    if not s:
        continue
    k = sum(1 for _, _, has in s if has)
    print(f"  eGFR {label:14s} n={len(s):6,d}  做过 UACR {k:5,d}  {100*k/len(s):5.1f}%")


# ---- JSON 输出（供 run_all 比对）----
import json as _json
_stage = {}
for _lo, _hi, _lab in stages:
    _s2 = [x for x in rows if _lo <= x[1] < _hi]
    if _s2:
        _k2 = sum(1 for _, _, has in _s2 if has)
        _stage[_lab.split()[0]] = [len(_s2), _k2, round(100 * _k2 / len(_s2), 1)]
_out = {"lowegfr_n": n, "coverage_pct": round(100 * u / n, 1), "by_stage": _stage}
os.makedirs(os.environ.get("OUT_DIR", "outputs"), exist_ok=True)
_json.dump(_out, open(os.path.join(os.environ.get("OUT_DIR", "outputs"), "lis_coverage.json"), "w",
                      encoding="utf-8"), ensure_ascii=False, indent=1)
