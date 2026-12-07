"""stats -- small helpers shared by the analyses: fits, ranks, bootstrap, files."""
import csv
import os
import numpy as np
from scipy import stats as sps


def pearson(u, v):
    u = np.asarray(u, float); v = np.asarray(v, float)
    u = u - u.mean(); v = v - v.mean()
    den = np.sqrt((u * u).sum() * (v * v).sum())
    return float((u * v).sum() / den) if den > 0 else np.nan


def spearman(u, v):
    if len(u) < 3:
        return np.nan
    return float(sps.spearmanr(u, v).correlation)


def linfit(x, y):
    """least-squares line y = slope*x + intercept: (slope, intercept, R^2, n)"""
    x = np.asarray(x, float); y = np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if x.size < 3 or np.ptp(x) == 0:
        return np.nan, np.nan, np.nan, int(x.size)
    s, c = np.polyfit(x, y, 1)
    r = pearson(x, y)
    return float(s), float(c), float(r * r), int(x.size)


def multifit(X, y):
    """least squares y = c0 + X @ beta: (c0, beta, R^2)"""
    X = np.atleast_2d(np.asarray(X, float))
    if X.shape[0] != np.size(y):
        X = X.T
    y = np.asarray(y, float)
    ok = np.isfinite(y) & np.all(np.isfinite(X), 1)
    X, y = X[ok], y[ok]
    if y.size < X.shape[1] + 2:
        return np.nan, np.full(X.shape[1], np.nan), np.nan
    A = np.column_stack([np.ones(y.size), X])
    coef = np.linalg.lstsq(A, y, rcond=None)[0]
    res = y - A @ coef
    r2 = 1 - (res @ res) / ((y - y.mean()) @ (y - y.mean()))
    return float(coef[0]), coef[1:], float(r2)


def decay_rate(t, y):
    """-slope of ln y against t, over the points with y > 0"""
    t = np.asarray(t, float); y = np.asarray(y, float)
    ok = np.isfinite(y) & (y > 0)
    if ok.sum() < 3:
        return np.nan
    return float(-np.polyfit(t[ok], np.log(y[ok]), 1)[0])


def growth_rate(t, y):
    d = decay_rate(t, y)
    return -d if np.isfinite(d) else np.nan


def slope(t, y):
    t = np.asarray(t, float); y = np.asarray(y, float)
    ok = np.isfinite(y) & np.isfinite(t)
    return float(np.polyfit(t[ok], y[ok], 1)[0]) if ok.sum() >= 3 else np.nan


def mean_sd(v):
    """mean and spread (sd, ddof 1) over seeds, ignoring NaN"""
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return np.nan, np.nan
    return float(v.mean()), float(v.std(ddof=1)) if v.size > 1 else np.nan


def quartile_index(v):
    """0..3: which quarter of the ranks of v each value falls in (ties broken by order)"""
    v = np.asarray(v, float)
    n = v.size
    q = np.zeros(n, int)
    if n == 0:
        return q
    order = np.argsort(v, kind='stable')
    q[order] = np.minimum((np.arange(n) * 4) // n, 3)
    return q


def save_npz(path, d):
    """save a (nested) dict of arrays, flattened with '/' in the keys"""
    flat = {}

    def walk(prefix, obj):
        if isinstance(obj, dict):
            for k, v in obj.items():
                walk('%s/%s' % (prefix, k) if prefix else str(k), v)
        else:
            flat[prefix] = np.asarray(obj)
    walk('', d)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez_compressed(path, **flat)


def load_npz(path):
    out = {}
    with np.load(path, allow_pickle=False) as z:
        for k in z.files:
            parts = k.split('/')
            d = out
            for p in parts[:-1]:
                d = d.setdefault(p, {})
            v = z[k]
            d[parts[-1]] = v.item() if v.ndim == 0 else v
    return out


def write_csv(path, rows):
    """rows: list of dicts (union of keys becomes the header)"""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: _fmt(r.get(k, '')) for k in keys})


def _fmt(v):
    if isinstance(v, (float, np.floating)):
        return '%.6g' % v
    if isinstance(v, (np.integer,)):
        return int(v)
    return v
