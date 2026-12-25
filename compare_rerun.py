"""Compare the 3-D cases in openfoam/rerun with the stored results of the paper.
Usage: python compare_rerun.py   (after openfoam/rerun.sh; needs the packages in requirements.txt)"""
import glob, json, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.join(ROOT, "model"))
sys.path.insert(0, ".")
import bo_moi as BM  # noqa: E402
import hieu_chuan as H  # noqa: E402

r = BM.chinh()
model = H.model(dict(zip(BM.RG, r["z"])), r["ra"], r["rc"], nx=20, ny=30, dt=15.0)


def result(path, inlet):
    """Plating margin [mV] and maximum temperature [C] of one 3-D run."""
    R = json.load(open(path))
    t = np.r_[0, [x["t"] for x in R]]
    T = np.concatenate([np.full((1, 20, 15), inlet + 273.15), np.array([x["Tcell"] for x in R])])
    T = np.repeat(T, 2, 2).reshape(len(t), -1)
    soc, j, anode = np.full(model.n, 0.1), np.full(model.n, model.Iden), []
    for s in range(model.nst):
        u = s * model.dt
        i = min(np.searchsorted(t, u, "right") - 1, len(t) - 2)
        w = (u - t[i]) / (t[i + 1] - t[i])
        j, _, _, m = model.elec(soc, T[i] * (1 - w) + T[i + 1] * w, j)
        soc = soc + j * model.dt / 3600 / model.p["qA"]
        anode.append(m.min() * 1e3)
    return min(anode), max(x["Tmax"] for x in R) - 273.15


files = sorted(glob.glob(os.path.join(ROOT, "openfoam", "rerun", "r_*.json")))
if not files:
    sys.exit("openfoam/rerun is empty: run openfoam/rerun.sh first")
bad = 0
print(f"{'case':22s}{'margin [mV]':>13s}{'paper':>8s}{'T_max [C]':>12s}{'paper':>8s}")
for f in files:
    name = os.path.basename(f)
    inlet = float(name[:-5].split("_")[-2])
    a, b = result(f, inlet), result(os.path.join(ROOT, "results_3d", name), inlet)
    ok = abs(a[0] - b[0]) < 0.1 and abs(a[1] - b[1]) < 0.05
    bad += not ok
    print(f"{name[2:-5]:22s}{a[0]:13.2f}{b[0]:8.2f}{a[1]:12.3f}{b[1]:8.3f}  {'ok' if ok else 'DIFFERENT'}")
print("all cases agree" if not bad else f"{bad} cases differ")
sys.exit(bool(bad))
