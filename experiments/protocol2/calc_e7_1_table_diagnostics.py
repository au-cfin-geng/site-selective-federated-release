"""E7.1 deterministic table diagnostics (protocol PU01-R1-E7 v1.0); reads the frozen E1 tables, draws no random numbers.

(i) Ratio F+/F-hat of the Monte Carlo upper bound to the estimate at the tabulated level used for each Holm level 0.05/j.
(ii) Non-monotonicity of F-hat in rho at u = 0.005: grid nodes that are a strict local maximum between their rho neighbours.
Usage: python3 -I calc_e7_1_table_diagnostics.py
"""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e7common as C  # noqa: E402
from sitecal import calib  # noqa: E402

if __name__ == "__main__":
    out = {"levels": C.LEV, "designs": {}}
    for path in sorted(glob.glob(os.path.join(C.P.legacy("04_STATISTICAL_METHOD", "tables"), "ni_*_d050.npz"))):
        t = calib.NITable(path)
        key = os.path.basename(path)[3:-9]
        d = {"M": t.M, "ratio_Fup_over_Fhat": [], "raw_inflation_Fhat_over_u": []}
        for a in C.LEV:
            iu = int(t._uindex(np.array([a]))[0])
            fh, fu = t.Fhat[:, :, iu], t.Fup[:, :, iu]
            ok = fh > 0
            r = fu[ok] / fh[ok]
            d["ratio_Fup_over_Fhat"].append({"level": a, "u_used": float(t.u[iu]), "min": float(r.min()), "median": float(np.median(r)),
                                             "max": float(r.max()), "n_nodes": int(ok.sum())})
            d["raw_inflation_Fhat_over_u"].append({"level": a, "max": float((fh / t.u[iu]).max())})
        iu = int(t._uindex(np.array([0.005]))[0])
        F = t.Fhat[:, :, iu]
        peaks = []
        for ia in range(F.shape[0]):
            for ir in range(1, F.shape[1] - 1):
                if F[ia, ir] > F[ia, ir - 1] and F[ia, ir] > F[ia, ir + 1]:
                    peaks.append({"A0": float(t.grid_a[ia]), "rho": float(t.grid_r[ir]), "inflation": float(F[ia, ir] / t.u[iu]),
                                  "inflation_next_rho": float(F[ia, ir + 1] / t.u[iu])})
        d["nonmonotone_rho_nodes_u0.005"] = {"count": len(peaks), "of_interior_nodes": int(F.shape[0] * (F.shape[1] - 2)), "nodes": peaks}
        out["designs"][key] = d
    C.dump(os.path.join(C.out_dir("e7_1_box"), "e7_1_table_diagnostics.json"), out)
    for k, d in out["designs"].items():
        r = d["ratio_Fup_over_Fhat"]
        print(f"{k:8s} F+/F at 0.05: median {r[0]['median']:.3f}; at 0.005: min {r[-1]['min']:.3f} median {r[-1]['median']:.3f} "
              f"max {r[-1]['max']:.3f}; non-monotone rho nodes at u=0.005: {d['nonmonotone_rho_nodes_u0.005']['count']}")
