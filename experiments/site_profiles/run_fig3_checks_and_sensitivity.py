"""Figure 3 / Supplement S13: full-procedure checks and parameter sensitivity.

Protocol (written before the run): 17_FINAL_RESEARCH_POLISH/protocols/PROTOCOL_FIG3_CHECKS_AND_SENSITIVITY.md
 C1  full plug-in procedure (site estimates, calibration-range check, table upper bound F+) against the oracle planning
     approximation at 17/76 (accurate model, close update; archived table) and 50/168 (ZGT profile; only the table nodes
     that NITable.plugin reads are built, as in E7.8 / k6), for true differences -0.05, 0 and +0.05;
 C2  events needed for 80% release and uncalibrated tail error over the 3x3 grid (95% limits) of each PI-CAI centre's
     incumbent AUROC and correlation;
 C3  the 19 Nov grid extended to 160 and 240 events (19 Nov seed formula), plus a regression check of one 19 Nov cell.
Binormal calibration family only; no patient-level data. Usage: python3 -I run_fig3_checks_and_sensitivity.py <workers>
"""
import json, os, sys, time, warnings
from multiprocessing import Pool
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); METHOD = os.path.dirname(HERE); ROOT = os.path.dirname(METHOD)
sys.path.insert(0, HERE)
from sitecal import calib, core, dgp  # noqa: E402
from sitecal import paths as P  # noqa: E402
import run_site_evidence_profiles as sep  # noqa: E402  (19 Nov code: pvals, cell, needed, PROFILES, SEED)

SEED2, M_TAB, M_CHECK = 20261120, 50000, 20000
OUT = P.legacy("17_FINAL_RESEARCH_POLISH", "results")
NPOS_S = [15, 20, 30, 40, 60, 80, 120, 160, 240]
NPOS_EXT = [160, 240]
CENTRES = {  # name: (19 Nov profile index, n-/n+, (AUROC lower, point, upper), (correlation lower, point, upper))
    "RUMC": (0, 76 / 32, (0.58, 0.70, 0.80), (0.77, 0.84, 0.89)),
    "PCNN": (1, 32 / 15, (0.50, 0.55, 0.72), (0.82, 0.90, 0.94)),
    "ZGT": (2, 37 / 11, (0.63, 0.83, 0.94), (0.84, 0.91, 0.95))}
CHECKS = [  # name, 19 Nov profile index, n_pos, n_neg, table source
    ("F1 accurate model, close update 17/76", 3, 17, 76, "archived"),
    ("F2 ZGT 50/168", 2, 50, 168, "nodes")]
CHECK_DELTAS = {"null (-0.05)": -0.05, "equal (0)": 0.0, "better (+0.05)": 0.05}


def cell_sens(job):
    """As sep.cell, with the new seed root and only the equal-update alternative."""
    _, k, centre, a0, rho, ratio, n_pos = job
    n_neg = int(round(ratio * n_pos)); t0 = time.time()
    p0 = np.sort(sep.pvals(np.random.default_rng([SEED2, k, n_pos, 0]), n_pos, n_neg, a0, rho, -sep.MARGIN, sep.M_NULL))
    res = {"centre": centre, "k": k, "a0": a0, "rho": rho, "n_pos": n_pos, "n_neg": n_neg,
           "ratio_uncalibrated": {lab: float(np.mean(p0 <= u) / u) for lab, u in sep.LEVELS.items()},
           "crit": {lab: float(np.quantile(p0, a)) for lab, a in sep.ALPHAS.items()}}
    p1 = sep.pvals(np.random.default_rng([SEED2, k, n_pos, 1]), n_pos, n_neg, a0, rho, 0.0, sep.M_ALT)
    res["release"] = {"equal (0)": {lab: float(np.mean(p1 <= res["crit"][lab])) for lab in sep.ALPHAS}}
    res["seconds"] = time.time() - t0
    return res


def node(job):
    _, n_pos, n_neg, ia, ir = job
    t0 = time.time()
    rng = np.random.default_rng([SEED2, n_pos, n_neg, ia, ir, int(round(sep.MARGIN * 1000))])
    p = np.sort(calib.null_pvalues(rng, n_pos, n_neg, float(calib.GRID_A[ia]), float(calib.GRID_R[ir]), sep.MARGIN, M_TAB))
    return {"ia": ia, "ir": ir, "counts": np.searchsorted(p, calib.U_GRID, side="right"), "seconds": time.time() - t0}


def run(job):
    kind = job[0]
    if kind == "sep":
        return ("sep", job[1], sep.cell(job[1]))
    if kind == "sens":
        return ("sens", job, cell_sens(job))
    return ("node", job, node(job))


def simulate_check(ci, a0, rho, n_pos, n_neg):
    out = {}
    for j, (lab, d) in enumerate(CHECK_DELTAS.items()):
        rng = np.random.default_rng([SEED2, 90 + ci, n_pos, j]); spec = dgp.make_spec("binormal_gauss", a0, d, rho)
        P, A, R, done = [], [], [], 0
        while done < M_CHECK:
            b = min(2000, M_CHECK - done)
            pc, nc, p0, n0 = dgp.simulate_site(rng, b, n_pos, n_neg, spec)
            r = core.delong_paired(pc, nc, p0, n0)
            P.append(core.ni_pvalue(r["delta"], r["se_delta"], sep.MARGIN)[0]); A.append(r["auc_0"])
            R.append(core.within_class_rho(pc, nc, p0, n0)[0]); done += b
        out[lab] = (np.concatenate(P), np.concatenate(A), np.concatenate(R))
    return out


def bracket(a, r):
    ga, gr = calib.GRID_A, calib.GRID_R
    a = np.clip(a, ga[0], ga[-1]); r = np.clip(r, gr[0], gr[-1])
    i = np.clip(np.searchsorted(ga, a, side="right") - 1, 0, len(ga) - 2)
    j = np.clip(np.searchsorted(gr, r, side="right") - 1, 0, len(gr) - 2)
    return i, j


def needed_nodes(sims):
    s = set()
    for P, A, R in sims.values():
        ins = calib.inside_envelope(A, R)
        i, j = bracket(A[ins], R[ins])
        for di in (0, 1):
            for dj in (0, 1):
                s |= set(zip((i + di).tolist(), (j + dj).tolist()))
    return sorted(s)


def full_procedure(tab, sims, built=None):
    res = {}
    for lab, (P, A, R) in sims.items():
        ins = calib.inside_envelope(A, R)
        if built is not None:
            i, j = bracket(A[ins], R[ins])
            for di in (0, 1):
                for dj in (0, 1):
                    assert all((a, b) in built for a, b in zip((i + di).tolist(), (j + dj).tolist())), "unbuilt node read"
        pcal = np.ones_like(P)
        pcal[ins] = tab.plugin(P[ins], A[ins], R[ins], upper=True)
        idx = np.flatnonzero(ins)[:300]  # vectorised call equals the element-wise call used on 19 Nov
        loop = np.array([tab.plugin(np.array([P[t]]), A[t], R[t], upper=True)[0] for t in idx])
        assert np.array_equal(loop, pcal[idx]), "vectorised plug-in differs"
        assert np.all(np.isfinite(pcal)), "non-finite calibrated p-value"
        res[lab] = {alab: float(np.mean(ins & (pcal <= a))) for alab, a in sep.ALPHAS.items()}
        res[lab]["inside_fraction"] = float(ins.mean())
        res[lab]["n"] = int(len(P))
    return res


if __name__ == "__main__":
    t0 = time.time(); os.makedirs(os.path.join(OUT, "tables"), exist_ok=True)
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    # C1 simulated sites (main process), then the nodes they need
    sims = {c[0]: simulate_check(ci, sep.PROFILES[c[1]][1], sep.PROFILES[c[1]][2], c[2], c[3]) for ci, c in enumerate(CHECKS)}
    f2 = CHECKS[1]
    nodes = needed_nodes(sims[f2[0]])
    print(f"C1 simulated ({time.time() - t0:.0f}s); F2 needs {len(nodes)} nodes", flush=True)
    jobs = [("node", f2[2], f2[3], ia, ir) for ia, ir in nodes]
    # oracle comparators at the check designs + regression cell + C3 extension (19 Nov seed formula)
    jobs += [("sep", (c[1], sep.PROFILES[c[1]], c[2])) for c in CHECKS]
    jobs += [("sep", (0, sep.PROFILES[0], 15))]
    jobs += [("sep", (k, prof, n)) for k, prof in enumerate(sep.PROFILES) for n in NPOS_EXT]
    # C2 sensitivity: 8 new profiles per centre (the point estimate is the 19 Nov profile)
    for c_i, (cname, (pk, ratio, A, Rr)) in enumerate(CENTRES.items()):
        v = 0
        for ia in range(3):
            for ir in range(3):
                if ia == 1 and ir == 1:
                    continue
                k = 100 + 10 * c_i + v; v += 1
                jobs += [("sens", k, cname, A[ia], Rr[ir], ratio, n) for n in NPOS_S]
    cost = lambda j: (j[1] + j[2]) * 1.0 if j[0] == "node" else (
        j[1][2] * (1 + j[1][1][3]) * 1.0 if j[0] == "sep" else j[6] * (1 + j[5]) * 0.8)
    jobs.sort(key=lambda j: -cost(j))
    print(f"{len(jobs)} jobs on {workers} workers", flush=True)
    results = []
    with Pool(workers) as pool:
        for i, r in enumerate(pool.imap_unordered(run, jobs, chunksize=1), 1):
            results.append(r)
            if i % 20 == 0:
                print(f"  {i}/{len(jobs)} done ({time.time() - t0:.0f}s)", flush=True)
    # F2 table from built nodes
    counts = -np.ones((len(calib.GRID_A), len(calib.GRID_R), len(calib.U_GRID)), np.int64); built = set()
    for kind, job, r in results:
        if kind == "node":
            counts[r["ia"], r["ir"]] = r["counts"]; built.add((r["ia"], r["ir"]))
    tpath = os.path.join(OUT, "tables", f"ni_{f2[2]}x{f2[3]}_d050_nodes.npz")
    np.savez_compressed(tpath, counts=counts, M=M_TAB, grid_a=calib.GRID_A, grid_r=calib.GRID_R, u_grid=calib.U_GRID,
                        n_pos=f2[2], n_neg=f2[3], margin=sep.MARGIN, seed=SEED2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tab_f2 = calib.NITable(tpath)
    tab_f1 = calib.TableStore(P.legacy("04_STATISTICAL_METHOD", "tables")).ni(CHECKS[0][2], CHECKS[0][3], sep.MARGIN)
    sepcells = {(r["profile"], r["n_pos"]): r for kind, job, r in results if kind == "sep"}
    C1 = {}
    for c, tab, b in ((CHECKS[0], tab_f1, None), (CHECKS[1], tab_f2, built)):
        name, pk, n_pos, n_neg, src = c
        orc = sepcells[(sep.PROFILES[pk][0], n_pos)]
        assert orc["n_neg"] == n_neg, (orc["n_neg"], n_neg)
        C1[name] = {"profile": sep.PROFILES[pk], "n_pos": n_pos, "n_neg": n_neg, "table": src,
                    "full_procedure": full_procedure(tab, sims[name], b),
                    "oracle": orc["release"], "oracle_ratio_uncalibrated": orc["ratio_uncalibrated"]}
    old = json.load(open(P.legacy("16_CLINICAL_AI_SPRINT", "research", "site_evidence_profiles", "site_evidence_profiles.json")))
    C1["RUMC 32/76 (19 Nov)"] = old["plugin_check_RUMC_32x76"]
    ref = next(c for c in old["cells"]["RUMC"] if c["n_pos"] == 15); new = sepcells[("RUMC", 15)]
    regression = all(ref[k] == new[k] for k in ("n_neg", "ratio_uncalibrated", "crit", "release"))
    # C3 extended base-profile cells
    C3 = {p[0]: [sepcells[(p[0], n)] for n in NPOS_EXT] for p in sep.PROFILES}
    curves = {p: sorted(old["cells"][p] + C3[p], key=lambda c: c["n_pos"]) for p in old["cells"]}
    needed_base = {p: {f"{dl} | alpha {al}": sep.needed([c for c in rows if c["n_pos"] >= 15], dl, al)
                       for dl in sep.DELTAS for al in sep.ALPHAS} for p, rows in curves.items()}
    # C2 summaries (point-estimate profile = 19 Nov cells + C3, from 15 events)
    sens = {}
    for kind, job, r in results:
        if kind == "sens":
            sens.setdefault(r["centre"], {}).setdefault((r["a0"], r["rho"]), []).append(r)
    C2 = {}
    for cname, (pk, ratio, A, Rr) in CENTRES.items():
        profs = {f"{a:.2f}/{r:.2f}": sorted(rows, key=lambda c: c["n_pos"]) for (a, r), rows in sens[cname].items()}
        profs[f"{A[1]:.2f}/{Rr[1]:.2f} (point)"] = [c for c in curves[cname] if c["n_pos"] >= 15]
        need = {k: {al: sep.needed(rows, "equal (0)", al) for al in sep.ALPHAS} for k, rows in profs.items()}
        r15 = {k: next(c for c in rows if c["n_pos"] == 15)["ratio_uncalibrated"]["0.005"] for k, rows in profs.items()}
        vals = lambda al: [need[k][al] for k in need]
        rng_ = lambda xs: {"min": min((x for x in xs if x is not None), default=None), "max": None if any(x is None for x in xs) else max(xs),
                           "n_not_reached_240": sum(x is None for x in xs)}
        C2[cname] = {"ratio": ratio, "auroc_values": A, "rho_values": Rr, "events_needed": need,
                     "events_needed_range": {al: rng_(vals(al)) for al in sep.ALPHAS},
                     "ratio_uncalibrated_0.005_at_15": r15,
                     "ratio_at_15_range": [min(r15.values()), max(r15.values())],
                     "cells": profs}
    res = {"protocol": "17_FINAL_RESEARCH_POLISH/protocols/PROTOCOL_FIG3_CHECKS_AND_SENSITIVITY.md", "seed_new": SEED2,
           "seed_19nov": sep.SEED, "M_null": sep.M_NULL, "M_alt": sep.M_ALT, "M_check": M_CHECK, "M_table": M_TAB,
           "regression_19nov_cell_RUMC_15_identical": regression, "C1_full_procedure_checks": C1,
           "C1_F2_nodes_built": sorted(built), "C2_parameter_sensitivity": C2, "C3_extended_cells": C3,
           "events_needed_80pct_base_profiles_15_to_240": needed_base, "seconds": time.time() - t0}
    json.dump(res, open(os.path.join(OUT, "fig3_checks_and_sensitivity.json"), "w"), indent=1)
    print("regression identical:", regression)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk in ("full_procedure", "oracle", "plugin_procedure")} for k, v in C1.items()}, indent=1))
    print(json.dumps(needed_base, indent=1))
    print(json.dumps({c: {"events_needed_range": v["events_needed_range"], "ratio_at_15_range": v["ratio_at_15_range"]} for c, v in C2.items()}, indent=1))
    print(f"{time.time() - t0:.0f}s")
