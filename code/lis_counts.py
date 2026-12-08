# -*- coding: utf-8 -*-
"""LIS 计数（L01–L14）：行数、队列、项目次数、同日配对、体检中心、科室比。"""
import csv, json, os, re, sys
from collections import defaultdict
from datetime import date

D = os.environ.get("LIS_DIR", "data/lis")
OUT = os.path.join(os.environ.get("OUT_DIR", "outputs"), "lis_counts.json")

SCR = {"肌酐", "肌酐测定(干化学法）", "肌酐测定(干化学法)"}
UACR = {"尿白蛋白肌酐比值", "尿微量白蛋白/尿肌酐", "尿微量白蛋白肌酐比值"}
UALB = {"尿微量白蛋白", "24h尿微量白蛋白"}
UCR = {"尿肌酐", "尿肌酐测定", "24小时尿肌酐"}
PCR = {"尿蛋白/尿肌酐"}
TARGET = SCR | UACR | UALB | UCR | PCR
SERUM = {"尿素", "尿酸", "尿素氮", "葡萄糖", "总蛋白", "白蛋白"}
URINE = {"尿胆原", "尿理化分析结果", "尿沉渣结果", "尿路感染信息", "尿微量白蛋白",
         "尿肌酐", "尿白蛋白肌酐比值", "尿淀粉酶", "尿人绒毛膜促性腺激素", "尿β2微球蛋白"}
PROT = {"蛋白质", "尿蛋白定性"}


def ai(s):
    m = re.match(r"\s*(\d+)", s or "")
    return int(m.group(1)) if m else None


def af(s):
    try:
        v = float(s)
        return v if v > 0 else None
    except (TypeError, ValueError):
        return None


def pd8(s):
    try:
        y, m, d = [int(x) for x in s.split()[0].split("-")[:3]]
        return date(y, m, d)
    except Exception:
        return None


def egfr(scr, age, female):
    q = (scr / 88.4) / (0.7 if female else 0.9)
    a = -0.241 if female else -0.302
    return 142 * (min(q, 1) ** a) * (max(q, 1) ** -1.2) * (0.9938 ** age) * (1.012 if female else 1.0)


def main():
    rows = 0
    n = defaultdict(int)
    day = defaultdict(lambda: {"scr": [], "uacr": [], "serum": False, "urine": False})
    target, check, check_items = set(), set(), defaultdict(set)
    check_uacr = defaultdict(set)
    dept = defaultdict(lambda: {"scr": 0, "uacr": 0})
    meta = {}

    for fn in sorted(f for f in os.listdir(D) if f.lower().endswith(".csv")):
        with open(os.path.join(D, fn), "r", encoding="gbk", errors="replace", newline="") as fh:
            r = csv.reader(fh)
            try:
                next(r)
            except StopIteration:
                continue
            for row in r:
                if len(row) < 10:
                    continue
                rows += 1
                key = (row[3].strip(), row[5].strip(), row[4].strip())
                it, res, ds = row[8].strip(), row[9].strip(), row[6].strip()
                if key not in meta:
                    meta[key] = {"age": ai(row[4]), "sex": row[5].strip()}
                dt = pd8(row[0])
                if it in TARGET:
                    target.add(key)
                if it in SCR:
                    n["scr"] += 1
                    dept[ds]["scr"] += 1
                if it in UACR:
                    n["uacr"] += 1
                    dept[ds]["uacr"] += 1
                if it in UALB:
                    n["ualb"] += 1
                if "体检中心" in ds:
                    check.add(key)
                    if it in URINE or it in PROT:
                        check_items[key].add("urine")
                    if (it in UACR or it in UALB) and dt:
                        check_uacr[key].add(dt)
                if dt and (it in SCR or it in UACR or it in SERUM or it in URINE):
                    e = day[(key, dt)]
                    if it in SCR:
                        v = af(res)
                        if v:
                            e["scr"].append(v)
                    elif it in UACR:
                        v = af(res)
                        if v:
                            e["uacr"].append(v)
                    if it in SERUM:
                        e["serum"] = True
                    if it in URINE:
                        e["urine"] = True

    minors = [k for k in target if meta[k]["age"] is not None and meta[k]["age"] < 18]
    R = {"L01_rows": rows, "L02_target_persons": len(target), "L03_minors": len(minors),
         "L03_minors_pct": round(100 * len(minors) / len(target), 1) if target else None,
         "L04_creatinine_rows": n["scr"], "L05_uacr_rows": n["uacr"],
         "L06_urine_albumin_rows": n["ualb"],
         "L07_ratio": round(n["scr"] / n["uacr"], 1) if n["uacr"] else None,
         "L10_checkup_persons": len(check),
         "L11_checkup_urine": sum(1 for k in check if "urine" in check_items[k]),
         "L12_checkup_quant": len(check_uacr)}

    # 同日配对（最早一天，年龄 20-120，当天均值）
    by = defaultdict(dict)
    for (key, dt), v in day.items():
        if v["scr"] and v["uacr"]:
            by[key][dt] = v
    ph = defaultdict(int)
    for key, dts in by.items():
        a = meta[key]["age"]
        if a is None or not (20 <= a <= 120):
            continue
        d0 = sorted(dts)[0]
        s = sum(dts[d0]["scr"]) / len(dts[d0]["scr"])
        u = sum(dts[d0]["uacr"]) / len(dts[d0]["uacr"])
        e = egfr(s, a, meta[key]["sex"].startswith("女"))
        low, alb = e < 60, u >= 30
        ph["both" if low and alb else ("egfr_only" if low else ("alb_only" if alb else "normal"))] += 1
    R["L08_paired"] = sum(ph.values())
    R["L09_pheno"] = dict(ph)

    tops = sorted(dept.items(), key=lambda x: -(x[1]["scr"] + x[1]["uacr"]))[:10]
    R["L14_dept"] = {k: (round(v["scr"] / v["uacr"], 1) if v["uacr"] else None) for k, v in tops}

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(R, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("written", OUT)
    for k, v in R.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
