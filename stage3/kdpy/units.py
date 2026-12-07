"""
units -- what the analyses share: the caustic records (the unit of Analyses 1-3) and the
brightness sources (single line, thick band, thin bands).
"""
import numpy as np
from . import bands as B


def caustics(sim, C):
    """caustic records of every band's exact centre line with t <= C (exact_line.track 'rec'):
    dict of arrays t, x, lnS, r, band"""
    out = {k: [] for k in ('t', 'x', 'lnS', 'r', 'band')}
    for k, e in enumerate(sim['exact']):
        rec = e['rec']
        m = rec[:, 0] <= C + 1e-9
        for j, nm in enumerate(('t', 'x', 'lnS', 'r')):
            out[nm].append(rec[m, j])
        out['band'].append(np.full(int(m.sum()), k, np.int16))
    return {k: (np.concatenate(v) if v else np.zeros(0)) for k, v in out.items()}


def sources(sim, cfg, T):
    """brightness sources, as [(name, {w: map[band, T, strips]})], cut at T moments:
      'line'     single launched line (Fix 2: the main source)
      'band'     the thick band (DY), second series
      'rows<n>'  n rows 1 px apart centred on the centre line, n in BAND_ROWS other than 1"""
    ws = [int(w) for w in cfg.strip_widths]
    out = [('line', {w: sim['thick'][1][w][:, :T] for w in ws})]
    if 'bands' in sim:
        out.append(('band', {w: sim['bands']['H'][w][:, :T] for w in ws}))
    for n in B.rows_series(cfg):
        if n != 1:
            out.append(('rows%d' % n, {w: sim['thick'][n][w][:, :T] for w in ws}))
    return out


def amounts(Hw, cs, w, nsub):
    """amount next to every caustic record (bands.amount_at), Hw = map[band, T, strips]"""
    A = np.zeros(cs['t'].size, np.float64)
    for k in range(Hw.shape[0]):
        m = cs['band'] == k
        if m.any():
            A[m] = B.amount_at(Hw[k], cs['t'][m], cs['x'][m], w, nsub)
    return A


def main_width(cfg):
    ws = [int(w) for w in cfg.strip_widths]
    return 4 if 4 in ws else ws[len(ws) // 2]


def cycle_index(t):
    """n with n < t <= n + 1 (the cycle a moment belongs to, 0-based)"""
    return np.ceil(np.asarray(t, float) - 1e-9).astype(int) - 1
