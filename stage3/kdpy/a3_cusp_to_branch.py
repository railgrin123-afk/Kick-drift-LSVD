"""
Analysis 3: which folds become branches?  (Fix 1: the unit is now the CAUSTIC)

Unit = every caustic of the three exact centre lines (exact_line.py), recorded every 0.25
cycle, cycles 0..FOLD_CYCLES (24). A caustic is "inside a branch" if its moment and strip, or a
neighbouring strip, is inside a branch label map (bands.in_branch, from drafts/common.py).
Every map is cut at FOLD_CYCLES before the branches are found (a branch must last MINLIFE).

Branch definitions (key = <source>_<thr>_w<b>):
  band_*       connected region of the thick band's amount map (DY), amount >= thr, >= 1 cycle
  line_*       the same on the single launched line's map (SINGLE_DENS points per px)
  rows<n>_*    the same on an n-row band (BAND_ROWS), thr 2, b 4
  peak<src>_*  "peak" definition: the amount next to the caustic (bands.amount_at) is >= thr at
               that moment; no connected region, no minimum life
for thr in THRESHOLDS and b in STRIP_WIDTHS (rows<n>: thr 2, b 4 only).

Per (seed, band):
  P5  new branches per cycle (birth = first moment of the region) and the share of caustics
      inside a branch in each cycle n < t <= n + 1;
  P6  within each P6_WIDTH-cycle window, caustics ranked into quarters by ln S (and by r; draft
      method: np.quantile edges, np.digitize); share inside a branch per quarter, for band and
      line at thr 2, b 4. Windows with fewer than 40 caustics are skipped;
  P7  counts and hits per ln S bin (0 to 10, width 0.5) and window (P7_WINDOWS), every definition.
Summary: P7 curves pooled over seeds x bands (bins with >= 100 caustics), "halfway S" = S where
the chance has fallen halfway from its value at S < e to its floor (mean over S between e^6 and
e^9), linear interpolation in ln S (drafts/p6_p7.py). No logistic fit.
"""
import warnings
import numpy as np
from . import bands as B
from . import stats as st
from . import units as U

NAME = '3'
P7_EDGES = np.arange(0, 10.01, 0.5)
P7_CEN = 0.5 * (P7_EDGES[1:] + P7_EDGES[:-1])
P7_MIN_N = 100
P6_MIN = 40
P6_KEYS = ('band_thr20_w4', 'line_thr20_w4')
REF_SEEDS = (0, 1, 2)                     # the drafts' seeds: the checks of P5-P7 use these


def requirements(cfg):
    C = int(cfg.fold_cycles)
    return dict(modes=cfg.modes, seeds=cfg.seeds, cycles=C, bands=C, thick=C, exact=C)


def definitions(cfg):
    """(key, source, kind, thr, b) of every branch definition"""
    thrs = [float(t) for t in cfg.thresholds]
    ws = [int(w) for w in cfg.strip_widths]
    out = []
    for src in ('band', 'line'):
        for w in ws:
            for thr in thrs:
                out.append(('%s_%s_w%d' % (src, B.tkey(thr), w), src, 'region', thr, w))
                out.append(('peak%s_%s_w%d' % (src, B.tkey(thr), w), src, 'peak', thr, w))
    if 4 in ws:
        for n in B.rows_series(cfg):
            if n != 1:
                out.append(('rows%d_thr20_w4' % n, 'rows%d' % n, 'region', 2.0, 4))
                out.append(('peakrows%d_thr20_w4' % n, 'rows%d' % n, 'peak', 2.0, 4))
    return out


def p6_windows(cfg, C):
    w = int(cfg.p6_width)
    return [(a, a + w) for a in range(0, C - w + 1, w)]


def per_seed(sim, cfg):
    C = int(cfg.fold_cycles)
    NS = int(cfg.nsub)
    T = C * NS + 1
    bp = sim['bands']
    nb = len(bp['names'])
    cs = U.caustics(sim, C)
    t, x, band = cs['t'], cs['x'], cs['band']
    maps = dict(U.sources(sim, cfg, T))
    defs = definitions(cfg)
    wins6 = p6_windows(cfg, C)
    wins7 = [tuple(int(v) for v in w) for w in cfg.p7_windows]
    nbin = P7_CEN.size
    out = dict(cycles=C, n_bands=nb, keys=np.array([d[0] for d in defs]), windows6=np.array(wins6),
               windows7=np.array(wins7), n_caustics=np.bincount(band.astype(int), minlength=nb),
               share={}, births={}, inside={}, p7n={}, p7h={}, q_lnS={}, q_r={})
    ci = U.cycle_index(t)
    okc = (ci >= 0) & (ci < C)
    idx_c = band.astype(int)[okc] * C + ci[okc]
    n_c = np.bincount(idx_c, minlength=nb * C).reshape(nb, C)
    i7 = np.digitize(cs['lnS'], P7_EDGES) - 1
    ok7 = (i7 >= 0) & (i7 < nbin)
    sel7 = {(k, j): np.nonzero(ok7 & (band == k) & (t > a0) & (t <= a1))[0]
            for k in range(nb) for j, (a0, a1) in enumerate(wins7)}
    for key, src, kind, thr, w in defs:
        hit = np.zeros(t.size, bool)
        bir = np.zeros((nb, C))
        for k in range(nb):
            m = band == k
            Hk = maps[src][w][k]
            if kind == 'region':
                if src == 'band':
                    tab, lab = B.labels(Hk, thr, w, bp['LS'][w][k, :T], bp['LR'][w][k, :T], cfg.minlife, NS)
                else:
                    tab, lab = B.labels(Hk, thr, w, minlife=cfg.minlife, nsub=NS)
                hit[m] = B.in_branch(lab, t[m], x[m], w, NS)
                if tab.shape[0]:
                    bir[k] = np.histogram(tab[:, B.BR['t0']], np.arange(C + 1))[0]
            else:
                hit[m] = B.amount_at(Hk, t[m], x[m], w, NS) >= thr
        if kind == 'region':
            out['births'][key] = bir
        h_c = np.bincount(idx_c, weights=hit[okc].astype(float), minlength=nb * C).reshape(nb, C)
        with np.errstate(invalid='ignore', divide='ignore'):
            out['share'][key] = np.where(n_c > 0, h_c / np.maximum(n_c, 1), np.nan)
        out['inside'][key] = np.bincount(band.astype(int), weights=hit.astype(float), minlength=nb)
        Nn = np.zeros((nb, len(wins7), nbin))
        Hh = np.zeros((nb, len(wins7), nbin))
        for (k, j), ii in sel7.items():
            Nn[k, j] = np.bincount(i7[ii], minlength=nbin)
            Hh[k, j] = np.bincount(i7[ii], weights=hit[ii].astype(float), minlength=nbin)
        out['p7n'][key] = Nn
        out['p7h'][key] = Hh
        if key in P6_KEYS:
            for pred in ('lnS', 'r'):
                Q = np.full((nb, len(wins6), 4), np.nan)
                for k in range(nb):
                    for j, (a0, a1) in enumerate(wins6):
                        m = (band == k) & (t > a0) & (t <= a1)
                        if m.sum() < P6_MIN:
                            continue
                        v = cs[pred][m]
                        qi = np.digitize(v, np.quantile(v, [0.25, 0.5, 0.75]))
                        hh = hit[m]
                        for q in range(4):
                            if (qi == q).any():
                                Q[k, j, q] = hh[qi == q].mean()
                out['q_' + pred][key] = Q
    return out


# ------------------------------------------------------------------ summary helpers
def halfway(p):
    """drafts/p6_p7.halfway: S where p has fallen halfway from its value at S < e (P0) to its
    floor (Pf, S between e^6 and e^9); linear interpolation in ln S. Returns (S, P0, Pf)."""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        P0 = np.nanmean(p[P7_CEN < 1])
        Pf = np.nanmean(p[(P7_CEN > 6) & (P7_CEN < 9)])
    half = 0.5 * (P0 + Pf)
    for j in range(1, len(p)):
        if np.isfinite(p[j]) and p[j] <= half and np.isfinite(p[j - 1]):
            x0, x1, y0, y1 = P7_CEN[j - 1], P7_CEN[j], p[j - 1], p[j]
            return float(np.exp(x0 + (half - y0) * (x1 - x0) / (y1 - y0) if y1 != y0 else x1)), P0, Pf
    return np.nan, P0, Pf


def curve(R_, key, j):
    """P7 chance per ln S bin, pooled over the given seeds and all their bands (n >= 100)"""
    n = sum(r['p7n'][key][:, j].sum(0) for r in R_)
    h = sum(r['p7h'][key][:, j].sum(0) for r in R_)
    return np.where(n >= P7_MIN_N, h / np.maximum(n, 1), np.nan), n


def _units(R_, part, key):
    """stack a per-(seed, band) array of every seed: [seed * band, ...]"""
    return np.concatenate([np.asarray(r[part][key], float) for r in R_], 0)


def numbers(R_, cfg):
    """everything the figures and checks need, from the raws R_ (one mode, any seeds)"""
    keys = [str(k) for k in R_[0]['keys']]
    wins6 = [tuple(w) for w in R_[0]['windows6']]
    wins7 = [tuple(w) for w in R_[0]['windows7']]
    C = int(R_[0]['cycles'])
    out = dict(keys=keys, windows6=wins6, windows7=wins7, cycles=C, seeds=[int(r['seed']) for r in R_],
               births={}, births_units={}, share={}, share_sd={}, share_units={}, p6={}, p7={}, halfway={},
               halfway_seed={})
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        for key in keys:
            if key in R_[0]['births']:
                bu = _units(R_, 'births', key)
                out['births'][key] = bu.mean(0)
                out['births_units'][key] = bu
            S = _units(R_, 'share', key)
            out['share'][key] = np.nanmean(S, 0)
            out['share_sd'][key] = np.nanstd(S, 0, ddof=1) if S.shape[0] > 1 else np.zeros(S.shape[1])
            out['share_units'][key] = S
            for j, w in enumerate(wins7):
                p, n = curve(R_, key, j)
                out['p7'][(key, w)] = p
                out['halfway'][(key, w)] = halfway(p)
                out['halfway_seed'][(key, w)] = np.array([halfway(curve([r], key, j)[0])[0] for r in R_])
        for key in P6_KEYS:
            for pred in ('lnS', 'r'):
                if key not in R_[0]['q_' + pred]:
                    continue
                Q = _units(R_, 'q_' + pred, key)                  # unit, window, quarter
                diff = 100 * (Q[:, :, 0] - Q[:, :, 3])
                ratio = Q[:, :, 0] / np.where(Q[:, :, 3] > 0, Q[:, :, 3], np.nan)
                out['p6'][(key, pred)] = dict(Q=Q, mean=np.nanmean(Q, 0), diff=diff, diff_mean=np.nanmean(diff, 0),
                                              ratio=ratio, ratio_mean=np.nanmean(ratio, 0))
    return out


def _cells(nm, src, thrs, widths, wmain):
    """halfway S of every (thr, b) cell of one source over the main window; free fit
    ln S_half = c - alpha ln thr - beta ln b (Kaplan: alpha 1, beta 0.5)"""
    X, y = [], []
    for w in widths:
        for thr in thrs:
            v = nm['halfway'].get(('%s_%s_w%d' % (src, B.tkey(thr), w), wmain), (np.nan,))[0]
            if np.isfinite(v) and v > 0:
                X.append([np.log(thr), np.log(w)])
                y.append(np.log(v))
    if len(y) < 4:
        return np.nan, np.nan
    _, beta, _ = st.multifit(np.array(X), np.array(y))
    return -beta[0], -beta[1]


def summarize(raws, cfg):
    rows, summ = [], dict(modes={})
    modes = [m for m in ('annealed', 'quenched', 'cosine') if any(r['mode'] == m for r in raws)]
    thrs = [float(t) for t in cfg.thresholds]
    widths = [int(w) for w in cfg.strip_widths]
    for mode in modes:
        R_ = sorted([r for r in raws if r['mode'] == mode], key=lambda r: r['seed'])
        nm = numbers(R_, cfg)
        sm = dict(nm)
        seeds = set(nm['seeds'])
        if set(REF_SEEDS) <= seeds:
            sm['ref'] = numbers([r for r in R_ if int(r['seed']) in REF_SEEDS], cfg)
        C = nm['cycles']
        wmain = nm['windows7'][0]
        # P5
        for key in nm['births']:
            for n in range(C):
                rows.append(dict(mode=mode, part='P5 new branches per cycle per band', definition=key,
                                 cycle='%d-%d' % (n, n + 1), value=nm['births'][key][n]))
        for key in nm['keys']:
            for n in range(C):
                rows.append(dict(mode=mode, part='P5 share of caustics inside a branch', definition=key,
                                 cycle='%d-%d' % (n, n + 1), value=nm['share'][key][n],
                                 spread_over_band_x_seed=nm['share_sd'][key][n]))
        # P6
        for (key, pred), d in nm['p6'].items():
            for j, w in enumerate(nm['windows6']):
                row = dict(mode=mode, part='P6 share inside a branch by stretch quarter', definition=key,
                           ranked_by='ln S' if pred == 'lnS' else 'r', window='%d-%d' % w)
                for q in range(4):
                    row['quarter%d' % (q + 1)] = d['mean'][j, q]
                row['least_minus_most_points'] = d['diff_mean'][j]
                row['least_minus_most_spread_over_band_x_seed'] = st.mean_sd(d['diff'][:, j])[1]
                row['least_over_most'] = d['ratio_mean'][j]
                row['least_over_most_spread_over_band_x_seed'] = st.mean_sd(d['ratio'][:, j])[1]
                rows.append(row)
        # P7
        for key in nm['keys']:
            for w in nm['windows7']:
                hs, P0, Pf = nm['halfway'][(key, w)]
                m, s = st.mean_sd(nm['halfway_seed'][(key, w)])
                rows.append(dict(mode=mode, part='P7 halfway S (pooled seeds x bands)', definition=key,
                                 window='%d-%d' % w, value=hs, chance_at_S_below_e=P0, floor=Pf,
                                 per_seed_mean=m, spread_over_seeds=s))
        sm['cells'] = {}
        for src in ('band', 'line', 'peakband', 'peakline'):
            al, be = _cells(nm, src, thrs, widths, wmain)
            sm['cells'][src] = (al, be)
            rows.append(dict(mode=mode, part='P7 free fit halfway S ~ thr^-alpha b^-beta (%d-%d)' % wmain,
                             definition=src, alpha=al, beta=be, kaplan_alpha=1.0, kaplan_beta=0.5))
        summ['modes'][mode] = sm
    return rows, summ
