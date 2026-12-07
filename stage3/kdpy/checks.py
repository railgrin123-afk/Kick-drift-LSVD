"""
checks -- the reference numbers, with tolerances, and PASS / FAIL / SKIP.

Tolerance rule: twice the quoted spread when a spread is quoted; otherwise 10% of
the value, but never less than half a unit of the last quoted digit (a quoted
"2%" cannot be held to 0.2 points). A quoted "x +- d" for a single position or
time (the red-band cusp) is used as the tolerance itself. A quoted range is used
as the range. A check is SKIPPED when the run does not have the settings the
reference number was made with (listed in 'need').
"""
import numpy as np
from . import stats as st

SRC_A3 = 'bands_branches_cusps.py (README_reference: "56% vs 13%")'
SRC_A4 = 'prompt, Analysis 4'
SRC_A5 = 'branch_decay_check.py / prompt, Analysis 5'
SRC_6A = 'dependence_collect.py + dependence_plot.py / prompt, Analysis 6A'
SRC_6B = 'reentry_by_lean_*.py, reentry_history_ratios.py / prompt, Analysis 6B'


def _tol(v, spread=None, digits=None):
    if spread is not None:
        return 2 * spread
    t = 0.1 * abs(v)
    if digits is not None:
        t = max(t, 0.5 * 10.0 ** (-digits))
    return t


def _get(summ, *keys):
    d = summ
    for k in keys:
        if isinstance(d, dict) and k in d:
            d = d[k]
        else:
            return None
    return d


def _row(summ, an, mode, quantity):
    """mean of a summary-CSV row"""
    for r in summ.get(an, {}).get('rows', []):
        if r.get('mode') == mode and r.get('quantity') == quantity:
            return r.get('mean')
    return None


def _mean(v):
    return None if v is None else st.mean_sd(v)[0]


def C(id_, an, what, expected, get, tol=None, rng=None, need=None, src=''):
    return dict(id=id_, analysis=an, what=what, expected=expected, get=get, tol=tol, range=rng,
                need=need or {}, source=src)


def _a3(thr, q):
    return lambda S: _mean(None if _get(S, '3', 'modes', 'annealed', 'quart', (thr, 'lnS', (10, 20))) is None
                           else S['3']['modes']['annealed']['quart'][(thr, 'lnS', (10, 20))][:, q])


def _a5(what, level, a, b):
    def f(S):
        v = _get(S, '5', 'modes', 'annealed', 'check')
        return None if v is None or (what, level, a, b) not in v else v[(what, level, a, b)][0]
    return f


def _6a(mode, key, idx=None, fn=None):
    def f(S):
        v = _get(S, '6a', 'modes', mode, key)
        if v is None:
            return None
        v = np.asarray(v, float)
        if idx is not None:
            if v.ndim < 2 or v.shape[1] <= idx:
                return None
            v = v[:, idx]
        return fn(v) if fn else _mean(v)
    return f


def _6b(mode, fn):
    def f(S):
        d = _get(S, '6b', 'modes', mode)
        return None if d is None else fn(d)
    return f


S10 = list(range(10))
S5 = list(range(5))

CHECKS = [
    # ---- Analysis 3
    C('A3-q1', '3', 'thr 2, b 4, annealed, cusps of cycles 10-20: least-stretched quarter (ln S) became a branch',
      0.56, _a3(2.0, 0), tol=_tol(0.56, digits=2), need=dict(mode='annealed', dy=2.0, min_cycles=20, min_seeds=2),
      src=SRC_A3),
    C('A3-q4', '3', 'same, most-stretched quarter', 0.13, _a3(2.0, 3), tol=_tol(0.13, digits=2),
      need=dict(mode='annealed', dy=2.0, min_cycles=20, min_seeds=2), src=SRC_A3),
    # ---- Analysis 4
    C('A4-red-x', '4', 'seed 0 annealed, red band, first cusp x (px)', 765.0,
      lambda S: None if _get(S, '4', 'modes', 'annealed', 'red_first') is None else S['4']['modes']['annealed']['red_first'][0],
      tol=10.0, need=dict(mode='annealed', has_seed=0, line_dens=4), src=SRC_A4),
    C('A4-red-t', '4', 'seed 0 annealed, red band, first cusp t (cycles)', 2.435,
      lambda S: None if _get(S, '4', 'modes', 'annealed', 'red_first') is None else S['4']['modes']['annealed']['red_first'][1],
      tol=0.02, need=dict(mode='annealed', has_seed=0, line_dens=4), src=SRC_A4),
    C('A4-kappa', '4', 'kappa = Tau rms(f), annealed', 0.37, lambda S: _mean(_get(S, '4', 'modes', 'annealed', 'kappa')),
      tol=_tol(0.37, digits=2), need=dict(mode='annealed'), src=SRC_A4),
    C('A4-growth-ann', '4', 'annealed: exact caustic count growth, cycles 10-30', 0.242,
      lambda S: _mean(_get(S, '4', 'modes', 'annealed', 'growth', 'g')), tol=_tol(0.242, 0.009),
      need=dict(mode='annealed', seeds=S10, min_cycles=30), src=SRC_A4),
    C('A4-lamD-ann', '4', 'annealed: lambda + D/2, cycles 10-30', 0.234,
      lambda S: _mean(_get(S, '4', 'modes', 'annealed', 'growth', 'pred')), tol=_tol(0.234, 0.006),
      need=dict(mode='annealed', seeds=S10, min_cycles=30), src=SRC_A4),
    C('A4-growth-que', '4', 'quenched: exact caustic count growth, cycles 10-30', 0.198,
      lambda S: _mean(_get(S, '4', 'modes', 'quenched', 'growth', 'g')), tol=_tol(0.198, digits=3),
      need=dict(mode='quenched', seeds=S10, min_cycles=30), src=SRC_A4),
    C('A4-lamD-que', '4', 'quenched: lambda + D/2, cycles 10-30', 0.185,
      lambda S: _mean(_get(S, '4', 'modes', 'quenched', 'growth', 'pred')), tol=_tol(0.185, digits=3),
      need=dict(mode='quenched', seeds=S10, min_cycles=30), src=SRC_A4),
    # ---- Analysis 5 (40 cycles, seeds 0-9, DY 2)
    C('A5-10-35', '5', 'visible branches (thr 2) decay, 10-35 [CI 0.089, 0.142]', 0.109, _a5('branches', 2.0, 10, 35),
      tol=_tol(0.109, digits=3), need=dict(seeds=S10, a5_cycles=40, dy=2.0), src=SRC_A5),
    C('A5-10-30', '5', 'visible branches (thr 2) decay, 10-30 [CI 0.084, 0.117]', 0.100, _a5('branches', 2.0, 10, 30),
      tol=_tol(0.100, digits=3), need=dict(seeds=S10, a5_cycles=40, dy=2.0), src=SRC_A5),
    C('A5-15-35', '5', 'visible branches (thr 2) decay, 15-35 [CI 0.093, 0.166]', 0.122, _a5('branches', 2.0, 15, 35),
      tol=_tol(0.122, digits=3), need=dict(seeds=S10, a5_cycles=40, dy=2.0), src=SRC_A5),
    C('A5-low-10-35', '5', 'weakly stretched (S <= 2) band share decay, 10-35 [CI 0.119, 0.138]', 0.128,
      _a5('low share', 2.0, 10, 35), tol=_tol(0.128, digits=3), need=dict(seeds=S10, a5_cycles=40, dy=2.0), src=SRC_A5),
    C('A5-lattice', '5', 'whole lattice: share with S <= 2, decay over cycles 20-60', 0.1085,
      lambda S: _mean(_get(S, '5', 'modes', 'annealed', 'lattice')), tol=_tol(0.1085, 0.0018),
      need=dict(a5_cycles=60, a5_fit_from=20), src=SRC_A5),
    C('A5-lognormal', '5', 'log-normal lambda^2/(2D), cycles 20-60', 0.0717,
      lambda S: _mean(_get(S, '5', 'modes', 'annealed', 'lognormal')), tol=_tol(0.0717, digits=4),
      need=dict(a5_cycles=60, a5_fit_from=20), src=SRC_A5),
    # ---- Analysis 6A
    C('6A-lag1', '6a', 'annealed: Pearson ln S(1) with ln S(2), real', 0.58, _6a('annealed', 'lag_real', 0),
      tol=_tol(0.58, digits=2), need=dict(mode='annealed', min_cycles=2), src=SRC_6A),
    C('6A-lag10', '6a', 'annealed: Pearson ln S(10) with ln S(11), real', 0.955, _6a('annealed', 'lag_real', 9),
      tol=_tol(0.955, digits=3), need=dict(mode='annealed', min_cycles=11), src=SRC_6A),
    C('6A-lag10c', '6a', 'annealed: same, independent-steps copy', 0.949, _6a('annealed', 'lag_copy', 9),
      tol=_tol(0.949, digits=3), need=dict(mode='annealed', min_cycles=11), src=SRC_6A),
    C('6A-lag20', '6a', 'annealed: Pearson ln S(20) with ln S(21), real', 0.980, _6a('annealed', 'lag_real', 19),
      tol=_tol(0.980, digits=3), need=dict(mode='annealed', min_cycles=21), src=SRC_6A),
    C('6A-lag20c', '6a', 'annealed: same, independent-steps copy', 0.975, _6a('annealed', 'lag_copy', 19),
      tol=_tol(0.975, digits=3), need=dict(mode='annealed', min_cycles=21), src=SRC_6A),
    C('6A-med30', '6a', 'annealed: median S at cycle 30, real', 166.0, _6a('annealed', 'med_real', 30),
      tol=_tol(166.0, digits=0), need=dict(mode='annealed', seeds=S5, min_cycles=30), src=SRC_6A),
    C('6A-med30s', '6a', 'annealed: median S at cycle 30, shuffled past', 165.0, _6a('annealed', 'med_shuf', 30),
      tol=_tol(165.0, digits=0), need=dict(mode='annealed', seeds=S5, min_cycles=30), src=SRC_6A),
    C('6A-reset', '6a', 'annealed: median S of the kick alone stays in 1.3-1.5 (smallest, largest over cycles)',
      (1.3, 1.5), _6a('annealed', 'med_reset', fn=lambda v: (float(np.nanmin(v[:, 1:].mean(0))),
                                                          float(np.nanmax(v[:, 1:].mean(0))))),
      rng=(1.3, 1.5), need=dict(mode='annealed', min_cycles=2), src=SRC_6A),
    C('6A-next-ann', '6a', 'annealed: Pearson next ln S change with this one (cycles 10-39)', 0.164,
      _6a('annealed', 'r_real', fn=lambda v: _mean(v)), tol=_tol(0.164, 0.004),
      need=dict(mode='annealed', seeds=S5, cycles=40), src=SRC_6A),
    C('6A-next-que', '6a', 'quenched: same', 0.164, _6a('quenched', 'r_real', fn=lambda v: _mean(v)),
      tol=_tol(0.164, 0.051), need=dict(mode='quenched', seeds=S5, cycles=40), src=SRC_6A),
    C('6A-next-copy', '6a', 'annealed: same, independent-steps copy (|Pearson|)', 0.000,
      _6a('annealed', 'r_copy', fn=lambda v: abs(_mean(v))), tol=0.01,
      need=dict(mode='annealed', cycles=40), src=SRC_6A),
    C('6A-dec-ann', '6a', 'annealed: S <= 2 share decay 20-40, real', 0.118, _6a('annealed', 'rate_real'),
      tol=_tol(0.118, 0.004), need=dict(mode='annealed', seeds=S5, min_cycles=40), src=SRC_6A),
    C('6A-dec-annc', '6a', 'annealed: same, independent-steps copy', 0.132, _6a('annealed', 'rate_copy'),
      tol=_tol(0.132, 0.004), need=dict(mode='annealed', seeds=S5, min_cycles=40), src=SRC_6A),
    C('6A-dec-que', '6a', 'quenched: S <= 2 share decay 20-40, real', 0.048, _6a('quenched', 'rate_real'),
      tol=_tol(0.048, 0.011), need=dict(mode='quenched', seeds=S5, min_cycles=40), src=SRC_6A),
    C('6A-dec-quec', '6a', 'quenched: same, independent-steps copy', 0.115, _6a('quenched', 'rate_copy'),
      tol=_tol(0.115, 0.018), need=dict(mode='quenched', seeds=S5, min_cycles=40), src=SRC_6A),
    # ---- Analysis 6B (annealed unless stated; seeds 0-4, cycles 3-30)
    C('6B-rec', '6b', 'annealed: chance of S <= 2 next cycle at S 2-2.1, just left', 0.26,
      _6b('annealed', lambda d: _mean(d['P'][:, 0, 0])), tol=_tol(0.26, digits=2), need=dict(mode='annealed', seeds=S5),
      src=SRC_6B),
    C('6B-lng', '6b', 'annealed: same, out >= 3 cycles', 0.41, _6b('annealed', lambda d: _mean(d['P'][:, 1, 0])),
      tol=_tol(0.41, digits=2), need=dict(mode='annealed', seeds=S5), src=SRC_6B),
    C('6B-ratio-range', '6b', 'annealed: per-seed ratio just left / out >= 3 at S 2-2.1 within 0.62-0.67 (+-10%)',
      (0.62, 0.67), _6b('annealed', lambda d: (float(np.nanmin(d['P'][:, 0, 0] / d['P'][:, 1, 0])),
                                              float(np.nanmax(d['P'][:, 0, 0] / d['P'][:, 1, 0])))),
      rng=(0.62 * 0.9, 0.67 * 1.1), need=dict(mode='annealed', seeds=S5), src=SRC_6B),
    C('6B-near-rec', '6b', 'annealed: share of just-left parcels at S <= 2.5', 0.51,
      _6b('annealed', lambda d: _mean(d['near_rec'])), tol=_tol(0.51, digits=2), need=dict(mode='annealed', seeds=S5),
      src=SRC_6B),
    C('6B-near-lng', '6b', 'annealed: same, out >= 3 cycles', 0.02, _6b('annealed', lambda d: _mean(d['near_lng'])),
      tol=_tol(0.02, digits=2), need=dict(mode='annealed', seeds=S5), src=SRC_6B),
    C('6B-lean', '6b', 'annealed: just-left parcels (S 2-2.5) leaning +15 to +60 deg', 0.78,
      _6b('annealed', lambda d: d['lean_share']), tol=_tol(0.78, digits=2), need=dict(mode='annealed', seeds=S5),
      src=SRC_6B),
]
for gi, (name, vals) in enumerate((('(i)', ((5.3, None, 1), (0.71, None, 2), (1.01, 0.07, 2))),
                                   ('(ii)', ((3.3, None, 1), (0.87, None, 2), (1.03, 0.03, 2))),
                                   ('(iii)', ((3.6, None, 1), (0.78, None, 2), (0.99, 0.04, 2))))):
    for si, (v, sp, dg) in enumerate(vals):
        CHECKS.append(C('6B-%s-%d' % (name, si), '6b', 'annealed: comeback ratio %s, control: %s' % (
            name, ('none', 'same S', 'same S + lean')[si]), v,
            _6b('annealed', lambda d, gi=gi, si=si: _mean(d['ratio'][:, gi, si])),
            tol=_tol(v, sp, dg), need=dict(mode='annealed', seeds=S5), src=SRC_6B))
for si, (v, dg) in enumerate(((5.4, 1), (0.66, 2), (1.00, 2))):
    CHECKS.append(C('6B-que-(i)-%d' % si, '6b', 'quenched: comeback ratio (i), control: %s' % (
        ('none', 'same S', 'same S + lean')[si]), v,
        _6b('quenched', lambda d, si=si: _mean(d['ratio'][:, 0, si])), tol=_tol(v, digits=dg),
        need=dict(mode='quenched', seeds=S5), src=SRC_6B))


def _unmet(need, info, cfg):
    """why a check cannot be evaluated on this run (None if it can)"""
    if info is None:
        return 'analysis not run'
    mode = need.get('mode')
    seeds = info['seeds'].get(mode, []) if mode else sorted(set(sum(info['seeds'].values(), [])))
    if mode and not seeds:
        return 'mode %s not run' % mode
    if 'seeds' in need and sorted(seeds) != sorted(need['seeds']):
        return 'needs seeds %d-%d (run has %s)' % (need['seeds'][0], need['seeds'][-1], seeds)
    if 'min_seeds' in need and len(seeds) < need['min_seeds']:
        return 'needs at least %d seeds' % need['min_seeds']
    if 'has_seed' in need and need['has_seed'] not in seeds:
        return 'needs seed %d' % need['has_seed']
    if 'min_cycles' in need and info['cycles'] < need['min_cycles']:
        return 'needs at least %d cycles (run has %d)' % (need['min_cycles'], info['cycles'])
    if 'cycles' in need and info['cycles'] != need['cycles']:
        return 'needs exactly %d cycles (run has %d)' % (need['cycles'], info['cycles'])
    if 'a5_cycles' in need and info['cycles'] != need['a5_cycles']:
        return 'needs a5_cycles = %d (run has %d)' % (need['a5_cycles'], info['cycles'])
    if 'a5_fit_from' in need and cfg.a5_fit_from != need['a5_fit_from']:
        return 'needs a5_fit_from = %d' % need['a5_fit_from']
    if 'dy' in need and abs(info['dy'] - need['dy']) > 1e-9:
        return 'needs DY = %g (run has %g)' % (need['dy'], info['dy'])
    if 'line_dens' in need and info['line_dens'] != need['line_dens']:
        return 'needs line_dens = %d' % need['line_dens']
    return None


def run_checks(summaries, cfg):
    """summaries: {analysis: summ with 'info'}. Returns rows for results/checks.csv."""
    rows = []
    for ck in CHECKS:
        an = ck['analysis']
        summ = summaries.get(an)
        why = _unmet(ck['need'], summ.get('info') if summ else None, cfg)
        got, status, tol = None, 'SKIP', ck['tol']
        if why is None:
            try:
                got = ck['get'](summaries)
            except (KeyError, IndexError, TypeError, ValueError) as e:
                got, why = None, 'not computed (%s)' % e
            if got is None or (np.isscalar(got) and not np.isfinite(got)):
                status, why = 'SKIP', why or 'not computed'
            elif ck['range'] is not None:
                lo, hi = ck['range']
                g = got if isinstance(got, tuple) else (got, got)
                status = 'PASS' if (g[0] >= lo and g[1] <= hi) else 'FAIL'
            else:
                status = 'PASS' if abs(got - ck['expected']) <= tol else 'FAIL'
        rows.append(dict(id=ck['id'], analysis=an, check=ck['what'],
                         expected=ck['expected'] if not isinstance(ck['expected'], tuple) else '%g-%g' % ck['expected'],
                         tolerance=('+-%.4g' % tol) if tol is not None else
                         ('range %g-%g' % ck['range'] if ck['range'] else ''),
                         got=('%.4g-%.4g' % got) if isinstance(got, tuple) else ('' if got is None else '%.4g' % got),
                         status=status, why_skipped=why if status == 'SKIP' else '', source=ck['source']))
    return rows


def print_table(rows):
    w = max(len(r['check']) for r in rows)
    w = min(w, 90)
    print('\n%-14s %-6s %-*s %-12s %-10s %-12s %s' % ('id', 'status', w, 'check', 'expected', 'tolerance', 'got', ''))
    for r in rows:
        print('%-14s %-6s %-*s %-12s %-10s %-12s %s' % (r['id'], r['status'], w, r['check'][:w], r['expected'],
                                                       r['tolerance'], r['got'], r['why_skipped']))
    n = {s: sum(r['status'] == s for r in rows) for s in ('PASS', 'FAIL', 'SKIP')}
    print('\nPASS %(PASS)d   FAIL %(FAIL)d   SKIP %(SKIP)d' % n)
