"""Check the main numbers of the paper against the stored results and against a fresh run of the 2-D model.
Usage: python verify.py          (about one minute; needs numpy, scipy, CoolProp and PyBaMM)"""
import csv, json, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
bad = 0


def check(name, value, paper, tol):
    global bad
    ok = abs(value - paper) <= tol
    bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {name}: {value:.2f} (paper {paper})")


def table(name):
    with open(os.path.join(ROOT, "data", name)) as f:
        return list(csv.DictReader(f))


# --- stored results
sweep = {(int(r["set"]), float(r["T_in_C"]), float(r["t_off_s"])): float(r["margin_mV"]) for r in table("shutoff_time_sweep.csv")}
gain = lambda k, T: sweep[k, T, 180.0] - sweep[k, T, 840.0]
for T, lo, hi in ((5.0, 14.4, 95.9), (10.0, 9.0, 37.3), (20.0, 3.5, 11.0), (29.0, 1.7, 5.3)):
    g = [gain(k, T) for k in range(1, 69)]
    check(f"smallest gain of 68 sets at {T:g} C [mV]", min(g), lo, 0.06)
    check(f"largest gain of 68 sets at {T:g} C [mV]", max(g), hi, 0.06)
eq = [r for r in table("equivalent_coolant_temperature.csv") if float(r["T_in_continuous_C"]) == 25.0]
check("equal-margin ageing ratio, Wang 2011 model", float(eq[0]["ageing_ratio_equal_margin_Wang2011"]), 0.90, 0.006)
check("equal-margin ageing ratio, second model", float(eq[0]["ageing_ratio_equal_margin_second_model"]), 0.96, 0.006)
hist = {}
for r in table("cht_3d_histories.csv"):
    hist.setdefault(r["run"], []).append(float(r["T_max_C"]))
for run, T in (("r_sau_Z_10_tat", 19.44), ("r_sau_Z_10_lt", 13.55), ("r_sau_Z_29_tat", 35.87), ("r_sau_Z_29_lt", 31.63)):
    check(f"3-D maximum temperature, {run} [C]", max(hist[run]), T, 0.006)

# --- fresh run of the 2-D model, reference parameter set
os.chdir(os.path.join(ROOT, "model"))
sys.path.insert(0, ".")
sys.argv = sys.argv[:1]
from bai_2d import ALL, brentq, lv, may, simv  # noqa: E402

M = may(ALL[0])
run = lambda T, t: simv(M, T + 273.15, lv(M, t))[0]
check("margin at 10 C, off after 180 s [mV]", run(10.0, 180.0), 62.9, 0.06)
check("margin at 10 C, continuous [mV]", run(10.0, 840.0), 48.2, 0.06)
m = run(25.0, 840.0)
check("margin at 25 C, continuous [mV]", m, 74.9, 0.06)
check("equivalent coolant temperature difference [K]", 25.0 - brentq(lambda T: run(T, 180.0) - m, 10.0, 25.0, xtol=0.01), 5.4, 0.1)
print("all checks passed" if not bad else f"{bad} checks failed")
sys.exit(bool(bad))
