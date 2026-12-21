"""Compare a results folder with a reference results folder, file by file (for example, two runs of `make reproduce`
on different machines, or a run against results obtained from the authors). No reference results are distributed
with this repository.

Usage: python3 -I scripts/compare_results.py --reference DIR [--results DIR] [--subset PREFIX ...] [--csv OUT.csv]
       (results folder: --results, else $SITECAL_RESULTS, else results/)

Each reference file is classified as
  identical          byte-for-byte equal
  equal_runtime      JSON equal after removing only the recorded run time ("seconds") and the development flag "smoke"
  equal_content      figures: identical page content / pixels, differing only in embedded creation metadata
  equal_without_text_check  number-check table: every column equal except the search of the manuscript text,
                     which runs only where the manuscript's LaTeX sections are available
  equal_rows_reordered  table with the same rows in another order (the order in which a file system lists the
                     per-cell result files is not fixed across systems; row order carries no information)
  numeric_diff       same structure, numbers differ; the largest absolute and relative differences are reported
  different          content differs in a non-numeric way
  missing            not regenerated (not in the results folder)
  not_compared       a figure PDF that differs in bytes, while the tools needed to compare its content (pdftotext and
                     pdftoppm from Poppler) are not installed
No tolerance is applied silently: any numeric difference is reported with its size.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import zipfile

import numpy as np

from sitecal import paths as P

VOLATILE = {"seconds", "smoke"}


def strip_volatile(x):
    if isinstance(x, dict):
        return {k: strip_volatile(v) for k, v in x.items() if k not in VOLATILE}
    if isinstance(x, list):
        return [strip_volatile(v) for v in x]
    return x


def numeric_diff(a, b, path="$"):
    """Largest abs/rel difference between two JSON-like structures; raises ValueError on structural difference."""
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            raise ValueError(f"{path}: keys differ {sorted(set(a) ^ set(b))[:5]}")
        out = (0.0, 0.0)
        for k in a:
            d = numeric_diff(a[k], b[k], f"{path}.{k}")
            out = (max(out[0], d[0]), max(out[1], d[1]))
        return out
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            raise ValueError(f"{path}: lengths differ")
        out = (0.0, 0.0)
        for i, (x, y) in enumerate(zip(a, b)):
            d = numeric_diff(x, y, f"{path}[{i}]")
            out = (max(out[0], d[0]), max(out[1], d[1]))
        return out
    if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None or isinstance(a, str) or isinstance(b, str):
        if a != b:
            raise ValueError(f"{path}: {a!r} != {b!r}")
        return (0.0, 0.0)
    fa, fb = float(a), float(b)
    if math.isnan(fa) and math.isnan(fb):
        return (0.0, 0.0)
    ad = abs(fa - fb)
    return (ad, ad / max(abs(fa), abs(fb), 1e-300) if ad else 0.0)


def cmp_json(ref, new):
    a, b = json.load(open(ref)), json.load(open(new))
    if a == b:
        return "identical_content", ""
    a2, b2 = strip_volatile(a), strip_volatile(b)
    if a2 == b2:
        return "equal_runtime", ""
    try:
        ad, rd = numeric_diff(a2, b2)
        return "numeric_diff", f"max abs {ad:.3g}, max rel {rd:.3g}"
    except ValueError as e:
        return "different", str(e)[:200]


def cmp_csv(ref, new):
    import pandas as pd
    a, b = pd.read_csv(ref), pd.read_csv(new)
    text_skipped = "in_text" in a.columns and "in_text" in b.columns and b["in_text"].isna().all()
    if text_skipped:
        a, b = a.drop(columns="in_text"), b.drop(columns="in_text")
    if list(a.columns) != list(b.columns) or a.shape != b.shape:
        return "different", f"shape/columns {a.shape} vs {b.shape}"
    drop = [c for c in a.columns if c in VOLATILE]
    a, b = a.drop(columns=drop), b.drop(columns=drop)
    if not a.equals(b):
        try:                                       # same rows in another order?
            key = list(a.columns)
            a_s = a.sort_values(key, kind="mergesort", na_position="last").reset_index(drop=True)
            b_s = b.sort_values(key, kind="mergesort", na_position="last").reset_index(drop=True)
            if a_s.equals(b_s):
                return "equal_rows_reordered", "same rows, different order"
            a, b = a_s, b_s
        except TypeError:
            pass
    if a.equals(b):
        if text_skipped:
            return "equal_without_text_check", "manuscript-text search not run; all other columns equal"
        return "equal_runtime" if drop else "identical_content", ""
    ad = rd = 0.0
    for c in a.columns:
        x, y = a[c], b[c]
        if x.equals(y):
            continue
        if not (pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y)):
            return "different", f"column {c}"
        xv, yv = x.to_numpy(float), y.to_numpy(float)
        both_nan = np.isnan(xv) & np.isnan(yv)
        d = np.where(both_nan, 0.0, np.abs(xv - yv))
        ad = max(ad, float(np.nanmax(d)))
        rd = max(rd, float(np.nanmax(d / np.maximum(np.maximum(np.abs(xv), np.abs(yv)), 1e-300))))
    return "numeric_diff", f"max abs {ad:.3g}, max rel {rd:.3g}"


def cmp_npz(ref, new):
    a, b = np.load(ref, allow_pickle=False), np.load(new, allow_pickle=False)
    if set(a.files) != set(b.files):
        return "different", "array names differ"
    ad = 0.0
    for k in a.files:
        x, y = a[k], b[k]
        if x.shape != y.shape:
            return "different", f"{k} shape"
        if np.array_equal(x, y, equal_nan=x.dtype.kind == "f"):
            continue
        if x.dtype.kind in "fiu":
            ad = max(ad, float(np.max(np.abs(x.astype(float) - y.astype(float)))))
        else:
            return "different", f"{k}"
    return ("identical_content", "") if ad == 0 else ("numeric_diff", f"max abs {ad:.3g}")


def cmp_png(ref, new):
    from PIL import Image
    a, b = np.asarray(Image.open(ref).convert("RGBA")), np.asarray(Image.open(new).convert("RGBA"))
    if a.shape != b.shape:
        return "different", f"size {a.shape} vs {b.shape}"
    n = int((a != b).any(axis=-1).sum())
    return ("equal_content", "pixels identical") if n == 0 else ("different", f"{n} pixels differ")


def cmp_pdf(ref, new):
    if not (shutil.which("pdftotext") and shutil.which("pdftoppm")):
        return "not_compared", "figure PDFs differ in bytes; their content needs pdftotext and pdftoppm (Poppler) on the PATH"
    def page_text_and_images(p):
        t = subprocess.run(["pdftotext", "-layout", p, "-"], capture_output=True, text=True).stdout
        r = subprocess.run(["pdftoppm", "-r", "72", "-png", p], capture_output=True).stdout
        return t, hashlib.sha256(r).hexdigest()
    ta, ia = page_text_and_images(ref)
    tb, ib = page_text_and_images(new)
    if ta == tb and ia == ib:
        return "equal_content", "text and 72-dpi rendering identical"
    return "different", "text differs" if ta != tb else "rendering differs"


def compare(ref, new):
    if open(ref, "rb").read() == open(new, "rb").read():
        return "identical", ""
    ext = os.path.splitext(ref)[1].lower()
    try:
        if ext == ".json":
            s = cmp_json(ref, new)
        elif ext == ".csv":
            s = cmp_csv(ref, new)
        elif ext == ".npz":
            s = cmp_npz(ref, new)
        elif ext == ".png":
            s = cmp_png(ref, new)
        elif ext == ".pdf":
            s = cmp_pdf(ref, new)
        else:
            return "different", "bytes differ"
    except Exception as e:  # noqa
        return "different", f"comparison error: {e}"
    return ("identical", s[1]) if s[0] == "identical_content" else s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reference", required=True, help="reference results folder")
    ap.add_argument("--results", default=P.RESULTS, help="results folder to check (default: $SITECAL_RESULTS or results/)")
    ap.add_argument("--subset", nargs="*", default=[], help="only reference paths starting with these prefixes (relative to the reference folder)")
    ap.add_argument("--csv", default=None, help="output table (default: <results>/comparison_with_reference.csv)")
    a = ap.parse_args()
    REF, RES = os.path.abspath(a.reference), os.path.abspath(a.results)
    if not os.path.isdir(REF):
        raise SystemExit(f"reference folder not found: {REF}")
    a.csv = a.csv or os.path.join(RES, "comparison_with_reference.csv")
    rows, counts = [], {}
    for d, _, fs in os.walk(REF):
        for f in sorted(fs):
            ref = os.path.join(d, f)
            rel = os.path.relpath(ref, REF)
            if f == "README.md" or ("run_log" in f and f.endswith(".txt")):
                continue                  # documentation and console logs of the original runs, not results
            if a.subset and not any(rel.startswith(s) for s in a.subset):
                continue
            new = os.path.join(RES, rel)
            st, note = compare(ref, new) if os.path.exists(new) else ("missing", "")
            counts[st] = counts.get(st, 0) + 1
            rows.append({"file": rel, "status": st, "note": note})
    rows.sort(key=lambda r: r["file"])
    os.makedirs(os.path.dirname(a.csv), exist_ok=True)
    with open(a.csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["file", "status", "note"]); w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} reference files: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))
    for r in rows:
        if r["status"] in ("numeric_diff", "different"):
            print(f"  {r['status']:<13} {r['file']}  {r['note']}")
    for r in rows:
        if r["status"] == "not_compared":
            print(f"  not compared  {r['file']}  {r['note']}")
    sys.exit(0 if all(r["status"] in ("identical", "equal_runtime", "equal_content", "equal_without_text_check", "equal_rows_reordered", "missing", "not_compared") for r in rows) else 1)


if __name__ == "__main__":
    main()
