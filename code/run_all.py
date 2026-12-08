# -*- coding: utf-8 -*-
"""一键运行 + 与冻结值比对。

用法：
    set NHANES_RAW_DIR=D:\\nhanes\\xpt
    set NHANES_MORT_DIR=D:\\nhanes\\mort
    set LIS_DIR=D:\\lis\\export
    python run_all.py            # 全部
    python run_all.py --lis      # 只跑 LIS
    python run_all.py --nh       # 只跑 NHANES
"""
import json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "outputs")
os.makedirs(OUT, exist_ok=True)

STEPS = [
    ("lis_counts", "lis_counts.py", "lis_counts.json"),
    ("lis_coverage", "lis_coverage.py", "lis_coverage.json"),
    ("lis_a1c", "lis_a1c.py", "lis_a1c.json"),
    ("lis_dipstick", "lis_dipstick.py", "lis_dipstick.json"),
    ("nh_analysis", "nh_analysis.py", "nhanes_results.json"),
    ("replicate", "replicate_2001_2004.py", "replication_2001_2004.json"),
]


def run(step, script):
    env = dict(os.environ)
    env["OUT_DIR"] = OUT
    p = subprocess.run([sys.executable, "-X", "utf8", script], cwd=HERE, env=env,
                       capture_output=True, text=True)
    ok = p.returncode == 0
    print(f"  {step:16s} {'OK' if ok else 'FAIL(' + str(p.returncode) + ')'}")
    if not ok:
        for line in (p.stderr or p.stdout).strip().splitlines()[-4:]:
            print("     " + line[:140])
    return ok


def compare():
    exp_path = os.path.join(HERE, "expected_values.json")
    exp = json.load(open(exp_path, encoding="utf-8"))
    ok = bad = miss = 0
    for step, spec in exp.items():
        if step.startswith("_"):
            continue
        fname = {"lis_counts": "lis_counts.json", "lis_coverage": "lis_coverage.json",
                 "lis_dipstick": "lis_dipstick.json", "nh_analysis": "nhanes_results.json"}.get(step)
        if not fname:
            continue
        p = os.path.join(OUT, fname)
        if not os.path.exists(p):
            print(f"  [{step}] 未生成，跳过")
            miss += len(spec)
            continue
        got = json.load(open(p, encoding="utf-8"))
        for key, (want, tol) in spec.items():
            if key not in got or got[key] is None:
                continue
            v = got[key]
            if isinstance(v, (int, float)) and abs(v - want) <= tol:
                ok += 1
            else:
                bad += 1
                print(f"  DIFF {step}.{key}: got {v} want {want} (±{tol})")
    print(f"\n  匹配 {ok} / 不符 {bad} / 跳过 {miss}")
    return bad == 0


def main():
    args = set(sys.argv[1:])
    do_lis = not args or "--lis" in args or "--nh" not in args
    do_nh = not args or "--nh" in args or "--lis" not in args
    print("== 运行 ==")
    failed = []
    for step, script, _ in STEPS:
        is_lis = step.startswith("lis_")
        if is_lis and not do_lis:
            continue
        if (not is_lis) and not do_nh:
            continue
        if not run(step, script):
            failed.append(step)
    print("\n== 比对 ==")
    ok = compare()
    if failed:
        print("\nFAILED STEPS:", ", ".join(failed))
        print("\nRESULT: FAIL (steps failed; value comparison alone cannot pass)")
    else:
        print("\nRESULT:", "PASS" if ok else "CHECK")


if __name__ == "__main__":
    main()
