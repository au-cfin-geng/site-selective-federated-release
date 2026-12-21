"""Shared helpers for the E7 post-review experiments (protocol PU01-R1-E7 v1.0).

Environment overrides exist for development smoke tests only (never for definitive runs):
E7_SEED_ROOT (seed root, e.g. 99), E7_M (cap on replicates per cell), E7_OUT (output folder), E7_CHUNK (chunk size of the
scenario and replay loops) and E7_REPLAY_REF (reference folder for the replay checks).
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
METHOD = os.path.join(os.path.dirname(HERE), "protocol1")   # Protocol 1 drivers (replayed by E7.6 and E7.7)
sys.path.insert(0, METHOD)
from sitecal import calib, core, policies  # noqa: E402
from sitecal import paths as P  # noqa: E402

SEED = int(os.environ.get("E7_SEED_ROOT", 20261201))
OUT = os.environ.get("E7_OUT", P.legacy("12_E7_POST_REVIEW"))
SMOKE = any(k in os.environ for k in ("E7_SEED_ROOT", "E7_M", "E7_OUT", "E7_CHUNK", "E7_REPLAY_REF"))
MARGIN, ALPHA, TAU = 0.05, 0.05, 0.70
LEV = [0.05 / j for j in range(1, 11)]
LEV025 = [0.025 / j for j in range(1, 11)]
FOLDER = {"e7_1": "e7_1_box", "e7_2a": "e7_2a_abs", "e7_2b": "e7_2b_joint", "e7_3a": "e7_3a_corner", "e7_3b": "e7_3b_family",
          "e7_4a": "e7_4a_classdep", "e7_4b": "e7_4b_family"}          # output folders named in the protocol
_STORE = None


def store():
    global _STORE
    if _STORE is None:
        _STORE = calib.TableStore(P.legacy("04_STATISTICAL_METHOD", "tables"))
    return _STORE


def n_rep(M):
    """Replicates per cell; capped only in smoke tests."""
    cap = os.environ.get("E7_M")
    return min(M, int(cap)) if cap else M


def out_dir(name):
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    return d


def dump(path, obj):
    """Atomic JSON write (a partial file can never be mistaken for a finished cell)."""
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, default=float)
    os.replace(tmp, path)


def wilson(k, n):
    lo, hi = core.wilson(k, n)
    return [float(lo), float(hi)]


def p5m(stats_list, elig, alpha=ALPHA):
    """P5m: Holm over all screen-eligible sites; p_cal inside the envelope, p = 1 at abstaining sites."""
    B = len(stats_list[0]["p_raw"])
    E = np.array([e == "ELIGIBLE" for e in elig])[None, :].repeat(B, axis=0)
    p_cal = np.column_stack([s["p_cal"] for s in stats_list])
    inside = np.column_stack([s["inside"] for s in stats_list]).astype(bool)
    return policies.holm(np.where(E & inside, p_cal, 1.0), alpha, E)


def joint_null(delta, auc_c, margin=MARGIN, tau=TAU):
    """Sites where the joint (NI and adequacy) claim is false: Delta <= -margin or theta_c <= tau."""
    return (np.asarray(delta, float) <= -margin + 1e-12) | (np.asarray(auc_c, float) <= tau + 1e-12)
