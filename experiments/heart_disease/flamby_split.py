"""Exact replication of the FLamby Fed-Heart-Disease preprocessing and per-centre train/test split
(flamby/datasets/fed_heart_disease/dataset.py; columns 10-12 dropped, complete cases, label num>0,
per-centre train_test_split(test_size=0.34, train_size=0.66, random_state=43, shuffle=True, stratify=binary label),
dummies for cp and restecg with drop_first)."""
import numpy as np, pandas as pd
from sklearn.model_selection import train_test_split
CENTRES = ["cleveland", "hungarian", "switzerland", "va"]
NAMES = {"cleveland": "Cleveland", "hungarian": "Hungary", "switzerland": "Switzerland", "va": "Long Beach VA"}
COLS = ["age", "sex", "cp", "trestbps", "chol", "fbs", "restecg", "thalach", "exang", "oldpeak"]

def load(raw_dir):
    frames = []
    for c in CENTRES:
        df = pd.read_csv(f"{raw_dir}/processed.{c}.data", header=None)
        df = df.replace("?", np.nan).drop([10, 11, 12], axis=1).dropna(axis=0).apply(pd.to_numeric)
        X = df.iloc[:, :-1].copy(); X.columns = COLS
        y = (df.iloc[:, -1] > 0).astype(int).to_numpy()
        nb = X.shape[0]
        lev = np.unique(y)
        strat = y if (len(lev) > 1 and all((y == l).sum() > 2 for l in lev)) else None
        itr, ite = train_test_split(np.arange(nb), test_size=1.0 - 0.66, train_size=0.66, random_state=43, shuffle=True, stratify=strat)
        s = np.array(["train"] * nb, dtype=object); s[ite] = "test"
        X["centre"] = c; X["set"] = s; X["y"] = y
        frames.append(X.reset_index(drop=True))
    d = pd.concat(frames, ignore_index=True)
    d = pd.get_dummies(d, columns=["cp", "restecg"], drop_first=True, dtype=float)
    return d

if __name__ == "__main__":
    import sys
    d = load(sys.argv[1])
    feats = [c for c in d.columns if c not in ("centre", "set", "y")]
    print("n features:", len(feats), feats)
    for c in CENTRES:
        for s in ("train", "test"):
            sub = d[(d.centre == c) & (d.set == s)]
            print(f"{NAMES[c]:14s} {s:5s} n={len(sub):3d} positives={int(sub.y.sum()):3d} negatives={int((1-sub.y).sum()):3d}")
