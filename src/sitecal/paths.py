"""Locations of inputs and outputs.

Generated results are written under results/ (or under the folder named by the environment variable SITECAL_RESULTS).
Inputs that this repository does not contain are read from data/ (or from the folder named by SITECAL_DATA):
  data/heart_disease/raw_uci/   the public UCI Heart Disease files (how to obtain them: data/heart_disease/README.md)
  data/picai_aggregates/        site-level statistics of the PI-CAI case study, which are not redistributed
                                (docs/PICAI_INPUTS.md)
Steps that need a missing input stop with a message that names it; the PI-CAI parts of the analysis are skipped.

The analysis scripts were written in a research workspace with a different folder layout. `legacy()` maps each location
of that layout to its place here, so that the scripts' own path logic is otherwise unchanged.
"""
import os

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RESULTS = os.path.abspath(os.environ.get("SITECAL_RESULTS", os.path.join(REPO, "results")))
DATA = os.path.abspath(os.environ.get("SITECAL_DATA", os.path.join(REPO, "data")))

# research-workspace location -> (R: under RESULTS, D: under data/), longest prefix wins
LAYOUT = [
    ("04_STATISTICAL_METHOD/tables", "R", "calibration_tables"),
    ("04_STATISTICAL_METHOD/results_s11_s12.json", "R", "translation/results_s11_s12.json"),
    ("05_POLICY_BENCHMARK", "R", "protocol1/policy_benchmark"),
    ("06_ROBUSTNESS_VALIDATION", "R", "protocol1/validity"),
    ("07_CLINICAL_VALIDATION/fed_heart_disease/raw_uci", "D", "heart_disease/raw_uci"),
    ("07_CLINICAL_VALIDATION/fed_heart_disease/results", "R", "heart_disease"),
    ("07_CLINICAL_VALIDATION/picai_aggregate", "D", "picai_aggregates/original_cohort"),
    ("07_CLINICAL_VALIDATION/picai_dev_aggregates.json", "D", "picai_aggregates/development/picai_dev_aggregates.json"),
    ("07_CLINICAL_VALIDATION/picai_full_reserve/aggregate", "D", "picai_aggregates/complete_reserve"),
    ("09_REPRODUCIBILITY", "R", "tables"),
    ("12_E7_POST_REVIEW/e7_10_picai_oppoints", "D", "picai_aggregates/operating_points"),
    ("12_E7_POST_REVIEW", "R", "protocol2"),
    ("16_CLINICAL_AI_SPRINT/k6_critical_margins", "R", "critical_margins"),
    ("16_CLINICAL_AI_SPRINT/research/site_evidence_profiles", "R", "site_profiles"),
    ("17_FINAL_RESEARCH_POLISH/results", "R", "site_profile_checks"),
    ("17_FINAL_RESEARCH_POLISH/figures", "R", "figures"),
    ("18_FINAL_WRITING_POLISH/results", "R", "tail_mechanism"),
    ("19_FINAL_INDEPENDENT_REVIEW/results", "R", "slope_series"),
    ("19_FINAL_INDEPENDENT_REVIEW/independent_checks", "R", "independent_check"),
    ("01_REVISED_MANUSCRIPT/sections", "R", "manuscript_tables"),
    ("01_REVISED_MANUSCRIPT/figures", "R", "figures"),
    ("02_SUPPLEMENTARY_MATERIAL/sections", "R", "supplement_tables"),
]
_LAYOUT = sorted(LAYOUT, key=lambda x: -len(x[0]))


def relocate(rel, results=None):
    """Repository path of a research-workspace relative path (results under `results`, default RESULTS)."""
    rel = rel.strip("/")
    for old, kind, new in _LAYOUT:
        if rel == old or rel.startswith(old + "/"):
            base = (results or RESULTS) if kind == "R" else DATA
            return os.path.join(base, new + rel[len(old):])
    raise KeyError(f"no repository location for {rel!r}")


def legacy(*parts):
    """Path of a research-workspace location; for result paths, the parent folder is created."""
    p = relocate("/".join(str(x).strip("/") for x in parts))
    if p.startswith(RESULTS):
        os.makedirs(os.path.dirname(p), exist_ok=True)
    return p


def outdir(*parts):
    """Output folder of a research-workspace location, created if needed."""
    p = legacy(*parts)
    os.makedirs(p, exist_ok=True)
    return p


# ------------------------------------------------------------------ inputs that are not part of this repository
HEART_DIR = os.path.join(DATA, "heart_disease", "raw_uci")
HEART_FILES = [f"processed.{c}.data" for c in ("cleveland", "hungarian", "switzerland", "va")]
PICAI_DIR = os.path.join(DATA, "picai_aggregates")
PICAI_FILES = [                                     # read by the PI-CAI parts of the experiments and the analysis
    "original_cohort/e6_picai_aggregate.json",
    "development/picai_dev_aggregates.json",
    "operating_points/e7_10_picai_operating_points.json",
    "complete_reserve/full_reserve_aggregate.json",
    "complete_reserve/reproduction_checks.json",
    "complete_reserve/FULL_RESERVE_EXECUTION_LOG.json",
    "complete_reserve/delineation_groups_aggregate.json",
]


def require_heart_data():
    """Stop with instructions if the UCI Heart Disease files are not in data/heart_disease/raw_uci/."""
    missing = [f for f in HEART_FILES if not os.path.exists(os.path.join(HEART_DIR, f))]
    if missing:
        raise SystemExit(f"This step needs the public UCI Heart Disease files, which are not redistributed with this code.\n"
                         f"Missing in {HEART_DIR}: {', '.join(missing)}.\n"
                         "See data/heart_disease/README.md for where to obtain them; `make check-inputs` verifies them.")


def require_plasmode():
    """Stop with instructions if the plasmode population (built from the UCI Heart Disease data) has not been made."""
    p = relocate("07_CLINICAL_VALIDATION/fed_heart_disease/results/plasmode_population.npz")
    if not os.path.exists(p):
        raise SystemExit(f"This step uses the plasmode population built from the UCI Heart Disease data, and {p} is missing.\n"
                         "Run `python3 -I experiments/heart_disease/run_e5_heart.py plasmode` first (the target `make protocol1` "
                         "does); it needs the UCI files (data/heart_disease/README.md).")


def missing_picai(*files):
    """PI-CAI input files (relative to data/picai_aggregates/) that are not present; default: all of PICAI_FILES."""
    return [f for f in (files or PICAI_FILES) if not os.path.exists(os.path.join(PICAI_DIR, f))]


def have_picai(*files):
    return not missing_picai(*files)


def skip_picai(what, *files):
    """Report that a PI-CAI step is skipped because its site-level statistics are not available."""
    print(f"SKIPPED {what}: needs the PI-CAI site-level statistics, which are not redistributed "
          f"(missing in {PICAI_DIR}: {', '.join(missing_picai(*files))}; see docs/PICAI_INPUTS.md).", flush=True)
