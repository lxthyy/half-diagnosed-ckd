import os
# -*- coding: utf-8 -*-
"""Recompute dipstick-vs-UACR using the dominant item 蛋白质 (plus 尿蛋白定性), and checkup distribution."""
import csv, math, os, sys
from collections import Counter, defaultdict

sys.stdout.reconfigure(encoding="utf-8")
D = os.environ.get("LIS_DIR", "data/lis")
UACR = {"尿白蛋白肌酐比值", "尿微量白蛋白/尿肌酐", "尿微量白蛋白肌酐比值"}
PROT = {"蛋白质", "尿蛋白定性", "尿蛋白"}
NEG = {"阴性", "阴性（-）", "-"}
WEAK = {"弱阳性", "弱阳", "±", "+-"}


def is_pos(v):
    v = v.strip()
    if v in NEG:
        return False
    if v in WEAK:
        return None          # trace-ish, handled separately
    if v in {"1", "2", "3", "4", "1+", "2+", "3+", "4+"}:
        return True
    try:
        float(v)
        return True          # numeric -> assume positive/quantitative
    except ValueError:
        return False


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    m = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - m) / d * 100, (c + m) / d * 100)


day = defaultdict(lambda: {"prot": None, "uacr": []})
tj_prot = Counter()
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
            it, res = row[8].strip(), row[9].strip()
            if it in PROT or it in UACR:
                key = (row[3].strip(), row[5].strip(), row[4].strip(), row[0].split()[0])
                if it in PROT:
                    day[key]["prot"] = res
                    if "体检中心" in row[6]:
                        tj_prot[res] += 1
                else:
                    try:
                        v = float(res)
                        if v > 0:
                            day[key]["uacr"].append(v)
                    except (TypeError, ValueError):
                        pass

print("=== 体检中心「蛋白质」结果分布 ===")
tot = sum(tj_prot.values())
for k, v in tj_prot.most_common(10):
    print(f"  {v:>7,}  {100*v/tot:5.2f}%  \"{k}\"")
print(f"  合计 {tot:,} 行")

pairs = [(v["prot"], max(v["uacr"])) for v in day.values() if v["prot"] and v["uacr"]]
print(f"\n=== 同日 蛋白质 + UACR 配对：{len(pairs):,} 人日 ===")

for strict in (True, False):
    def pos(d, strict=strict):
        p = is_pos(d)
        if p is None:
            return not strict      # 不严格时把弱阳性算阳性
        return p
    for label, lo, hi in [("A2（30–300）", 30, 300), ("A3（>300）", 300, None), (">=30 合计", 30, None)]:
        tp = fn_ = fp = tn = 0
        for d, u in pairs:
            gold = u >= lo and (hi is None or u <= hi)
            t = pos(d)
            if gold and t: tp += 1
            elif gold and not t: fn_ += 1
            elif not gold and t: fp += 1
            else: tn += 1
        se = 100 * tp / (tp + fn_) if tp + fn_ else float("nan")
        sp = 100 * tn / (tn + fp) if tn + fp else float("nan")
        npv = 100 * tn / (tn + fn_) if tn + fn_ else float("nan")
        lo_ci, hi_ci = wilson(tn, tn + fn_)
        tag = "弱阳算阳性" if not strict else "弱阳算阴性"
        print(f"  {label:14s} {tag}  TP{tp:4d} FN{fn_:4d} FP{fp:4d} TN{tn:4d}  "
              f"敏感性 {se:5.1f}%  特异性 {sp:5.1f}%  NPV {npv:5.1f}% (95%CI {lo_ci:.1f}-{hi_ci:.1f})")


# ---- JSON 输出 ----
import json as _json
_rec = {}
for _strict2 in (True, False):
    def _pos2(d, _s=_strict2):
        _p = is_pos(d)
        return (not _s) if _p is None else _p
    for _lab2, _lo2, _hi2 in [("A2", 30, 300), ("A3", 300, None)]:
        _tp = _fn = _fp = _tn = 0
        for _d2, _u2 in pairs:
            _gold2 = _u2 >= _lo2 and (_hi2 is None or _u2 <= _hi2)
            _t2 = _pos2(_d2)
            if _gold2 and _t2: _tp += 1
            elif _gold2: _fn += 1
            elif _t2: _fp += 1
            else: _tn += 1
        _rec[f"{_lab2}_{'strict' if _strict2 else 'trace'}"] = {
            "sens": round(100 * _tp / (_tp + _fn), 1) if _tp + _fn else None,
            "npv": round(100 * _tn / (_tn + _fn), 1) if _tn + _fn else None,
            "n": _tp + _fn + _fp + _tn}
_out = {"pairs": len(pairs), **{f"{k}_{kk}": vv for k, v in _rec.items() for kk, vv in [("sens", v["sens"]), ("npv", v["npv"])]}}
os.makedirs(os.environ.get("OUT_DIR", "outputs"), exist_ok=True)
_json.dump(_out, open(os.path.join(os.environ.get("OUT_DIR", "outputs"), "lis_dipstick.json"), "w",
                      encoding="utf-8"), ensure_ascii=False, indent=1)
