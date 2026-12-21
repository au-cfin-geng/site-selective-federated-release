"""Report which inputs that are not part of this repository are present, and check the simulation results that the
analysis needs.

  UCI Heart Disease files (data/heart_disease/raw_uci/): present, and SHA-256 equal to the files used for the article?
  PI-CAI site-level statistics (data/picai_aggregates/): present? (not redistributed; docs/PICAI_INPUTS.md)
  Simulation results (results/): present for every step of the analysis?

Usage: python3 -I scripts/check_inputs.py [--require heart] [--require results]
  --require heart    exit with instructions if the UCI files are missing
  --require results  exit with the make targets to run if simulation results that the analysis reads are missing
"""
import argparse
import glob
import hashlib
import os
import sys

from sitecal import paths as P

# simulation results read by the analysis: (results path or glob, make target that produces it)
RESULTS_NEEDED = [
    ("calibration_tables/ni_*_d050.npz", "protocol1"),
    ("protocol1/validity/e2_cells/*.json", "protocol1"),
    ("protocol1/validity/e3_cells/*.json", "protocol1"),
    ("protocol1/policy_benchmark/e4_scenarios/*.json", "protocol1"),
    ("heart_disease/e5_heart_main.json", "protocol1"),
    ("heart_disease/e5_heart_resplits.json", "protocol1"),
    ("protocol2/e7_1_box/e7_1_table_diagnostics.json", "protocol2"),
    ("protocol2/e7_5_scenarios/*.json", "protocol2"),
    ("protocol2/e7_8_margins/e7_8_critical_margins.json", "protocol2"),
    ("protocol2/e7_9_heart_chol/e7_9_heart_chol.json", "protocol2"),
    ("site_profiles/site_evidence_profiles.json", "profiles"),
    ("site_profile_checks/fig3_checks_and_sensitivity.json", "profiles"),
    ("tail_mechanism/tail_mechanism.json", "exploratory"),
    ("slope_series/slope_cells/*.json", "exploratory"),
]


def heart():
    sums = {}
    for line in open(os.path.join(P.REPO, "data", "heart_disease", "SHA256SUMS.txt")):
        h, name = line.split()
        sums[name] = h
    rows = []
    for f in P.HEART_FILES:
        p = os.path.join(P.HEART_DIR, f)
        if not os.path.exists(p):
            rows.append((f, "missing"))
        else:
            ok = hashlib.sha256(open(p, "rb").read()).hexdigest() == sums[f]
            rows.append((f, "present, checksum as for the article" if ok else "present, CHECKSUM DIFFERS from the files used for the article"))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--require", action="append", default=[], choices=["heart", "results"])
    a = ap.parse_args()
    print(f"Inputs folder: {P.DATA}\nResults folder: {P.RESULTS}\n")
    print("UCI Heart Disease files (needed by make protocol1 and protocol2; see data/heart_disease/README.md):")
    hr = heart()
    for f, st in hr:
        print(f"  {f:<32} {st}")
    print("\nPI-CAI site-level statistics (not redistributed; without them the PI-CAI steps are skipped; docs/PICAI_INPUTS.md):")
    for f in P.PICAI_FILES:
        print(f"  {f:<55} {'present' if os.path.exists(os.path.join(P.PICAI_DIR, f)) else 'missing'}")
    missing_results = [(pat, tgt) for pat, tgt in RESULTS_NEEDED if not glob.glob(os.path.join(P.RESULTS, pat))]
    print("\nSimulation results read by the analysis:", "all present" if not missing_results else "")
    for pat, tgt in missing_results:
        print(f"  {pat:<55} missing (make {tgt})")
    if "heart" in a.require:
        P.require_heart_data()
    if "results" in a.require and missing_results:
        targets = " ".join(dict.fromkeys(t for _, t in missing_results))
        raise SystemExit(f"\nThe analysis needs simulation results that are not in {P.RESULTS}. Run first: make {targets} "
                         "(or `make reproduce` for everything).")


if __name__ == "__main__":
    main()
