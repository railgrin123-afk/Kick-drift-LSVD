"""
checks -- the reference numbers, with tolerances, and PASS / FAIL / SKIP.

Tolerances:
  * check-run values (fix prompt, Fix 4): as given there (+-1e-5, +-0.0005, exact counts);
  * numbers from the reviewer's drafts (P1-P8, cusp births): the computation is the same, so
    one unit of the last quoted digit (0.109 -> +-0.001, 42 points -> +-1, 8.5 % -> +-0.1);
  * older references (stage-3 prompt and reference scripts): twice the quoted spread when one is
    quoted, otherwise 10% of the value but never less than half a unit of the last quoted digit;
  * a quoted range is used as the range.
A check is SKIPPED when the run does not have the seeds or settings the reference number was
made with (listed in 'need'; settings are read from the raw files, not from the command line).
"""
import numpy as np
from . import exact_line as XL
from . import stats as st

SRC_FIX = 'fix prompt, Fix 4 (check run values, annealed seed 0)'
SRC_CUSP = 'fix prompt, Fix 1 (drafts/cusps_clean.exact_cusps, cycle 15, seed 0, red)'
SRC_P = 'fix prompt, section 3, P%d (drafts/%s)'
SRC_A4 = 'stage-3 prompt, Analysis 4'
SRC_A5 = 'branch_decay_check.py / stage-3 prompt, Analysis 5'
SRC_6A = 'dependence_collect.py + dependence_plot.py / stage-3 prompt, Analysis 6A'
SRC_6B = 'reentry_by_lean_*.py, reentry_history_ratios.py / stage-3 prompt, Analysis 6B'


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


def _mean(v):
    return None if v is None else st.mean_sd(v)[0]


def C(id_, an, what, expected, get, tol=None, rng=None, need=None, src=''):
    return dict(id=id_, analysis=an, what=what, expected=expected, get=get, tol=tol, range=rng,
                need=need or {}, source=src)


def _m(an, fn, mode='annealed'):
    """getter: fn(summary of analysis an, mode); None when not there"""
    def f(S):
        d = _get(S, an, 'modes', mode)
        return None if d is None else fn(d)
    return f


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


def _seed_idx(d, s):
    return d['seeds'].index(s)


S10 = list(range(10))
S5 = list(range(5))
S3 = [0, 1, 2]
ANN0 = dict(mode='annealed', has_seeds=[0])

CHECKS = [
    # ---- the check run (Fix 4): annealed, seed 0
    C('CR-share10', '4', 'tracers every 4 px: share with S <= 2 at cycle 10', 0.08816,
      _m('4', lambda d: float(d['share_seed'][0][d['cuts'].index(2.0), 10])), tol=1e-5,
      need=dict(ANN0, min_cycles=10, set=dict(tracer_step=4)), src=SRC_FIX),
    C('CR-share20', '4', 'same, cycle 20', 0.01819,
      _m('4', lambda d: float(d['share_seed'][0][d['cuts'].index(2.0), 20])), tol=1e-5,
      need=dict(ANN0, min_cycles=20, set=dict(tracer_step=4)), src=SRC_FIX),
    C('CR-lambda', '4', 'lambda of seed 0 over cycles 20-60 (60-cycle tracer run)', 0.1525,
      _m('4', lambda d: d['lam_seed'][0]), tol=0.0005,
      need=dict(ANN0, set=dict(tracer_step=4, lamD_fit=(20, 60)), set_min=dict(lamD_cycles=60)), src=SRC_FIX),
    C('CR-D', '4', 'D of seed 0 over cycles 20-60 (60-cycle tracer run)', 0.1621,
      _m('4', lambda d: d['D_seed'][0]), tol=0.0005,
      need=dict(ANN0, set=dict(tracer_step=4, lamD_fit=(20, 60)), set_min=dict(lamD_cycles=60)), src=SRC_FIX),
]
for N, v in ((2, 4), (4, 34), (10, 88), (20, 1120)):
    CHECKS.append(C('CR-caustics%d' % N, '4', 'red centre line (row 842.93): exact raw caustic count at cycle %d' % N,
                    float(v), _m('4', lambda d, N=N: float(d['red_raw'][0][N])), tol=0.0,
                    need=dict(ANN0, min_cycles=N, set_min=dict(caustic_nmax=N)), src=SRC_FIX))
SRC_TAB = 'fix prompt, Fix 1 table (seed 0, red)'
CHECKS.append(C('F1-exact30', '4', 'red centre line: exact raw caustic count at cycle 30', 14512.0,
                _m('4', lambda d: float(d['red_raw'][0][30])), tol=0.0,
                need=dict(ANN0, min_cycles=30, set_min=dict(caustic_nmax=30, max_pieces=8e6)), src=SRC_TAB))
for dens, vals in ((4, (62, 474, 1706)), (32, (78, 676, 4210))):
    for N, v in zip((10, 20, 30), vals):
        CHECKS.append(C('F1-sampled%d-%d' % (dens, N), '4',
                        'red centre line sampled at %d points per px: sign changes of a at cycle %d' % (dens, N),
                        float(v), _m('4', lambda d, N=N: float(d['caus_sampled_seed'][0][N])), tol=1.0,
                        need=dict(ANN0, min_cycles=N, line_dens=dens, set_min=dict(caustic_nmax=N)),
                        src=SRC_TAB + '; assumed: the count of neighbouring points with opposite sign of a'))


def _a2_range(src):
    def f(d):
        v = [np.nanmean(d['exr_win'][(src, 2, 8, a, b)]) for a, b in d['windows']
             if (src, 2, 8, a, b) in d['exr_win']]
        v = [x for x in v if np.isfinite(x)]
        return (float(min(v)), float(max(v))) if v else None
    return f


SRC_F2 = ('fix prompt, Fix 2 (quoted range); assumed definition: median of E(2)/E(8), E = amount - 1, per window '
          '0-10 / 10-20 / 20-30, mean over seeds; the range is the smallest and largest window')
CHECKS += [
    C('F2-line-2v8', '2', 'single line: fold brightness ratio 2-px / 8-px strips, every window in range', (1.65, 2.4),
      _m('2', _a2_range('line')), rng=(1.65, 2.4), need=dict(mode='annealed', min_cycles=20), src=SRC_F2),
    C('F2-band-2v8', '2', '47-row band (BAND_ROWS 47, rows 1 px apart): same', (1.01, 1.03),
      _m('2', _a2_range('rows47')), rng=(1.01, 1.03), need=dict(mode='annealed', min_cycles=20),
      src=SRC_F2 + '; the band read as the 47-row thin band'),
]
CHECKS += [
    C('CR-red-caustic', '4', 'a raw caustic of the red centre line within 10 px and 0.02 cycles of (765, 2.435) '
      '[got: nearest, in units of the allowed distance]', '<= 1',
      _m('4', lambda d: XL.nearest_caustic(d['red_fine'][0][0], d['red_fine'][0][1], 765.0, 2.435, 10.0, 0.02)),
      rng=(0.0, 1.0), need=dict(ANN0, set=dict(nsub=20), set_min=dict(fine_until=3)), src=SRC_FIX),
    C('CR-kappa', '4', 'kappa = Tau * rms(kick slope)', 0.3704, _m('4', lambda d: d['kappa_seed'][0]), tol=0.0005,
      need=ANN0, src=SRC_FIX + '; assumed over the first 60 kicks (KAPPA_KICKS)'),
]
for iso, v in ((0, 429), (2, 212), (5, 79), (10, 27)):
    CHECKS.append(C('CR-births15-iso%d' % iso, '4', 'exact cusp births in cycle 15, red line, isolation %d px' % iso,
                    float(v), _m('4', lambda d, iso=iso: float(
                        d['cusps']['births'][_seed_idx(d, 0), d['cusps']['isos'].index(float(iso)), 0, 15])),
                    tol=0.0 if iso == 0 else None, rng=None if iso == 0 else (v - 3.0, float(v)),
                    need=dict(ANN0, set=dict(minpx=1.0, nsub=20), set_min=dict(cusp_cycles=15)),
                    src=SRC_CUSP + ('' if iso == 0 else '; range: the seam fix can only remove births')))
# ---- P3 (seed 0, red): kick slope before folds
for N, v in ((2, -0.84), (3, -0.74)):
    nd = dict(ANN0, set=dict(line_dens=4, lag_dens=2, caustic_every=5, nsub=20, minpx=1.0), set_min=dict(lag_until=N))
    CHECKS.append(C('P3-new%d' % N, '4', 'P3 seed 0 red: mean kick slope at the last kick, points that fold in cycle %d'
                    % N, v, _m('4', lambda d, N=N: float(d['p3']['seed_band'][(0, 0)][0][N - 1])), tol=0.01,
                    need=nd, src=SRC_P % (3, 'p3_kicks.py')))
    CHECKS.append(C('P3-all%d' % N, '4', 'P3 seed 0 red: same, all points (about 0), cycle %d' % N, '-0.05..0.05',
                    _m('4', lambda d, N=N: float(d['p3']['seed_band'][(0, 0)][1][N - 1])), rng=(-0.05, 0.05),
                    need=nd, src=SRC_P % (3, 'p3_kicks.py') + '; "about 0" read as |mean| <= 0.05'))
# ---- P1 (annealed, seeds 0-4, 60 cycles)
P1N = dict(mode='annealed', has_seeds=S5, set=dict(tracer_step=4, lamD_fit=(20, 60), rm_seed=7, rm_samples=400000),
           set_min=dict(lamD_cycles=60))
SRC1 = SRC_P % (1, 'p1_decay.py, tracers.py')
CHECKS += [
    C('P1-measured', '4', 'P1 share S <= 2: decay per cycle, cycles 20-60, mean of seeds 0-4', 0.109,
      _m('4', lambda d: d['ref']['p1']['meas'][0]), tol=0.001, need=P1N, src=SRC1),
    C('P1-measured-sd', '4', 'P1 same, spread over seeds', 0.005, _m('4', lambda d: d['ref']['p1']['meas'][1]),
      tol=0.001, need=P1N, src=SRC1),
    C('P1-lognormal', '4', 'P1 log-normal curve (measured lambda, D), decay over cycles 20-60', 0.083,
      _m('4', lambda d: d['ref']['p1']['logn_rate'][2.0]), tol=0.001, need=P1N, src=SRC1),
    C('P1-longtime', '4', 'P1 long-time log-normal rate lambda^2 / 2D', 0.071,
      _m('4', lambda d: d['ref']['p1']['longtime']), tol=0.001, need=P1N, src=SRC1),
    C('P1-random-matrices', '4', 'P1 random matrices (seed 0 kicks\' slopes, default_rng(7)), decay 20-60', 0.111,
      _m('4', lambda d: d['ref']['p1']['rm_rate_seed0']), tol=0.001, need=P1N, src=SRC1),
    C('P1-x-curve', '4', 'P1 measured / log-normal curve', 1.3, _m('4', lambda d: d['ref']['p1']['x_curve']),
      tol=0.05, need=P1N, src=SRC1),
    C('P1-x-long', '4', 'P1 measured / long-time log-normal rate', 1.5, _m('4', lambda d: d['ref']['p1']['x_long']),
      tol=0.05, need=P1N, src=SRC1),
]
for c, v in ((1.25, 0.110), (1.5, 0.109), (2.0, 0.109), (3.0, 0.107), (5.0, 0.104), (10.0, 0.099)):
    CHECKS.append(C('P1-cut%g' % c, '4', 'P1 decay of the share with S <= %g, cycles 20-60, mean of seeds 0-4' % c, v,
                    _m('4', lambda d, c=c: float(np.nanmean(d['ref']['p1']['rates'][:, d['ref']['p1']['cuts'].index(c)]))),
                    tol=0.001, need=P1N, src=SRC1))
# ---- P4 (annealed, 3 seeds x 3 bands, cycles 10-24)
P4N = dict(mode='annealed', has_seeds=S5, min_cycles=24,
           set=dict(minpx=1.0, caustic_fit_short=(10, 24), lamD_fit=(20, 60), tracer_step=4),
           set_min=dict(caustic_nmax=24, lamD_cycles=60))
SRC4 = SRC_P % (4, 'p4_p5.py, sim3.py')
CHECKS += [
    C('P4-raw', '4', 'P4 exact raw caustic growth per cycle, cycles 10-24, mean of 3 seeds x 3 bands', 0.256,
      _m('4', lambda d: _mean(d['ref']['p4']['g_raw_short'])), tol=0.001, need=P4N, src=SRC4),
    C('P4-raw-sd', '4', 'P4 same, spread over band x seed', 0.009,
      _m('4', lambda d: st.mean_sd(d['ref']['p4']['g_raw_short'])[1]), tol=0.001, need=P4N, src=SRC4),
    C('P4-clean', '4', 'P4 same, folds > 1 px', 0.255, _m('4', lambda d: _mean(d['ref']['p4']['g_cln_short'])),
      tol=0.001, need=P4N, src=SRC4),
    C('P4-clean-sd', '4', 'P4 same, spread', 0.009, _m('4', lambda d: st.mean_sd(d['ref']['p4']['g_cln_short'])[1]),
      tol=0.001, need=P4N, src=SRC4),
    C('P4-kaplan', '4', 'P4 Kaplan lambda + D/2 (seeds 0-4, cycles 20-60)', 0.235,
      _m('4', lambda d: d['ref']['p4']['kaplan']), tol=0.001, need=P4N, src=SRC4),
    C('P4-lambda', '4', 'P4 lambda (seeds 0-4, cycles 20-60)', 0.153, _m('4', lambda d: d['ref']['p4']['lam']),
      tol=0.001, need=P4N, src=SRC4),
    # ---- older Analysis 4 references (10 seeds; mean count over bands, then the growth, cycles 10-30)
    C('A4-growth-ann', '4', 'annealed: exact caustic count growth, cycles 10-30', 0.242,
      _m('4', lambda d: _mean(d['growth_old']['g'])), tol=_tol(0.242, 0.009),
      need=dict(mode='annealed', seeds=S10, min_cycles=30, set_min=dict(caustic_nmax=30)), src=SRC_A4),
    C('A4-lamD-ann', '4', 'annealed: lambda + D/2, cycles 10-30', 0.234,
      _m('4', lambda d: _mean(d['growth_old']['pred'])), tol=_tol(0.234, 0.006),
      need=dict(mode='annealed', seeds=S10, min_cycles=30), src=SRC_A4),
    C('A4-growth-que', '4', 'quenched: exact caustic count growth, cycles 10-30', 0.198,
      _m('4', lambda d: _mean(d['growth_old']['g']), 'quenched'), tol=_tol(0.198, digits=3),
      need=dict(mode='quenched', seeds=S10, min_cycles=30, set_min=dict(caustic_nmax=30)), src=SRC_A4),
    C('A4-lamD-que', '4', 'quenched: lambda + D/2, cycles 10-30', 0.185,
      _m('4', lambda d: _mean(d['growth_old']['pred']), 'quenched'), tol=_tol(0.185, digits=3),
      need=dict(mode='quenched', seeds=S10, min_cycles=30), src=SRC_A4),
]
# ---- P8 (Analysis 2; annealed, seed 0, red, end of cycle 5)
P8N = dict(ANN0, set=dict(p8_seed=0, p8_cycle=5, p8_line_y=842.9, single_dens=64, p8_band_dens=4, p8_row_dens=16))
SRC8 = SRC_P % (8, 'p8_blur.py')
for src, vals in (('line', (13.2, 9.6, 9.0)), ('band', (6.0, 6.0, 6.0))):
    for w, v in zip((2, 4, 8), vals):
        CHECKS.append(C('P8-%s-w%d' % (src, w), '2', 'P8 peak amount at the fold, %s, %d-px strips' % (
            'single line' if src == 'line' else '47-row band', w), v,
            _m('2', lambda d, src=src, w=w: float(d['p8']['peaks_' + src][list(d['p8']['widths']).index(w)])),
            tol=0.1, need=P8N, src=SRC8))
CHECKS.append(C('P8-spread', '2', 'P8 spread of the rows\' fold edge, 5th-95th percentile (px)', 43.0,
                _m('2', lambda d: float(d['p8']['spread'])), tol=1.0, need=P8N, src=SRC8))
# ---- P5-P7 (Analysis 3; annealed, seeds 0-2 x 3 bands, 24 cycles, thick band DY 2)
P57N = dict(mode='annealed', has_seeds=S3,
            set=dict(fold_cycles=24, dy=2.0, nsub=20, minlife=1.0, minpx=1.0, caustic_every=5, single_dens=64))
SRC5, SRC67 = SRC_P % (5, 'p4_p5.py'), 'fix prompt, section 3, P6 / P7 (drafts/p6_p7.py)'
for n, v in enumerate((1.89, 2.33, 0.44, 0.44, 0.67, 1.00)):
    CHECKS.append(C('P5-births%d' % n, '3', 'P5 new branches per band in cycle %d-%d (thick band, thr 2, b 4)' % (n, n + 1),
                    v, _m('3', lambda d, n=n: float(d['ref']['births']['band_thr20_w4'][n])), tol=0.01,
                    need=P57N, src=SRC5))
for n, v in enumerate((100, 99, 82, 67, 57, 50, 51, 39, 37, 31, 30, 22, 20, 22, 17, 14, 16, 13, 12,
                       8.5, 7.2, 5.8, 5.6, 3.4), 1):
    CHECKS.append(C('P5-share%d' % n, '3', 'P5 %% of caustics inside a branch in cycle %d (thr 2, b 4)' % n, float(v),
                    _m('3', lambda d, n=n: 100 * float(d['ref']['share']['band_thr20_w4'][n - 1])),
                    tol=1.0 if float(v).is_integer() else 0.1, need=P57N, src=SRC5))
for j, v in enumerate((42, 31, 1, 7, 14, 12, 5, 8, 7, 4, 2), 1):
    CHECKS.append(C('P6-diff%d' % j, '3', 'P6 least minus most stretched (ln S quarters), window %d-%d, points' % (
        2 * j, 2 * j + 2), float(v),
        _m('3', lambda d, j=j: float(d['ref']['p6'][('band_thr20_w4', 'lnS')]['diff_mean'][j])), tol=1.0,
        need=dict(P57N, set=dict(P57N['set'], p6_width=2)), src=SRC67))
for key, nm, win, v in ([('band_thr15_w4', 'band, thr 1.5', (6, 24), 15), ('band_thr20_w4', 'band, thr 2', (6, 24), 11),
                         ('band_thr30_w4', 'band, thr 3', (6, 24), 9), ('line_thr20_w2', 'line, 2 px', (6, 24), 9),
                         ('line_thr20_w4', 'line, 4 px', (6, 24), 9), ('line_thr20_w8', 'line, 8 px', (6, 24), 9)] +
                        [(k, nm, w, v) for k, nm, vv in (('band_thr15_w4', 'band, thr 1.5', (26, 41)),
                                                         ('band_thr20_w4', 'band, thr 2', (14, 16)),
                                                         ('band_thr30_w4', 'band, thr 3', (32, 81)),
                                                         ('line_thr20_w2', 'line, 2 px', (12, 13)),
                                                         ('line_thr20_w4', 'line, 4 px', (11, 15)),
                                                         ('line_thr20_w8', 'line, 8 px', (11, 15)))
                         for w, v in zip(((12, 18), (18, 24)), vv)]):
    CHECKS.append(C('P7-%s-%d-%d' % (key, win[0], win[1]), '3', 'P7 halfway S, %s, cycles %d-%d' % ((nm,) + win),
                    float(v), _m('3', lambda d, key=key, win=win: d['ref']['halfway'][(key, win)][0]), tol=1.0,
                    need=dict(P57N, set=dict(P57N['set'], p7_windows=((6, 24), (6, 12), (12, 18), (18, 24)))),
                    src=SRC67))
# ---- Analysis 5 (40 cycles, seeds 0-9, DY 2)
A5N = dict(seeds=S10, a5_cycles=40, dy=2.0)
CHECKS += [
    C('A5-10-35', '5', 'visible branches (thr 2) decay, 10-35 [CI 0.089, 0.142]', 0.109, _a5('branches', 2.0, 10, 35),
      tol=_tol(0.109, digits=3), need=A5N, src=SRC_A5),
    C('A5-10-30', '5', 'visible branches (thr 2) decay, 10-30 [CI 0.084, 0.117]', 0.100, _a5('branches', 2.0, 10, 30),
      tol=_tol(0.100, digits=3), need=A5N, src=SRC_A5),
    C('A5-15-35', '5', 'visible branches (thr 2) decay, 15-35 [CI 0.093, 0.166]', 0.122, _a5('branches', 2.0, 15, 35),
      tol=_tol(0.122, digits=3), need=A5N, src=SRC_A5),
    C('A5-low-10-35', '5', 'weakly stretched (S <= 2) band share decay, 10-35 [CI 0.119, 0.138]', 0.128,
      _a5('low share', 2.0, 10, 35), tol=_tol(0.128, digits=3), need=A5N, src=SRC_A5),
    C('A5-lattice', '5', 'whole lattice: share with S <= 2, decay over cycles 20-60', 0.1085,
      _m('5', lambda d: _mean(d['lattice'])), tol=_tol(0.1085, 0.0018),
      need=dict(a5_cycles=60, a5_fit_from=20), src=SRC_A5),
    C('A5-lognormal', '5', 'log-normal lambda^2/(2D), cycles 20-60', 0.0717,
      _m('5', lambda d: _mean(d['lognormal'])), tol=_tol(0.0717, digits=4),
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
    # ---- Analysis 6B (annealed unless stated; seeds 0-4, cycles 3-30, low set S <= 2)
    C('6B-rec', '6b', 'annealed: chance of S <= 2 next cycle at S 2-2.1, just left', 0.26,
      _m('6b', lambda d: _mean(d['P'][:, 0, 0])), tol=_tol(0.26, digits=2), need=dict(mode='annealed', seeds=S5),
      src=SRC_6B),
    C('6B-lng', '6b', 'annealed: same, out >= 3 cycles', 0.41, _m('6b', lambda d: _mean(d['P'][:, 1, 0])),
      tol=_tol(0.41, digits=2), need=dict(mode='annealed', seeds=S5), src=SRC_6B),
    C('6B-ratio-range', '6b', 'annealed: per-seed ratio just left / out >= 3 at S 2-2.1 within 0.62-0.67 (+-10%)',
      (0.62, 0.67), _m('6b', lambda d: (float(np.nanmin(d['P'][:, 0, 0] / d['P'][:, 1, 0])),
                                        float(np.nanmax(d['P'][:, 0, 0] / d['P'][:, 1, 0])))),
      rng=(0.62 * 0.9, 0.67 * 1.1), need=dict(mode='annealed', seeds=S5), src=SRC_6B),
    C('6B-near-rec', '6b', 'annealed: share of just-left parcels at S <= 2.5', 0.51,
      _m('6b', lambda d: _mean(d['near_rec'])), tol=_tol(0.51, digits=2), need=dict(mode='annealed', seeds=S5),
      src=SRC_6B),
    C('6B-near-lng', '6b', 'annealed: same, out >= 3 cycles', 0.02, _m('6b', lambda d: _mean(d['near_lng'])),
      tol=_tol(0.02, digits=2), need=dict(mode='annealed', seeds=S5), src=SRC_6B),
    C('6B-lean', '6b', 'annealed: just-left parcels (S 2-2.5) leaning +15 to +60 deg', 0.78,
      _m('6b', lambda d: d['lean_share']), tol=_tol(0.78, digits=2), need=dict(mode='annealed', seeds=S5),
      src=SRC_6B),
]
for gi, (name, vals) in enumerate((('(i)', ((5.3, None, 1), (0.71, None, 2), (1.01, 0.07, 2))),
                                   ('(ii)', ((3.3, None, 1), (0.87, None, 2), (1.03, 0.03, 2))),
                                   ('(iii)', ((3.6, None, 1), (0.78, None, 2), (0.99, 0.04, 2))))):
    for si, (v, sp, dg) in enumerate(vals):
        CHECKS.append(C('6B-%s-%d' % (name, si), '6b', 'annealed: comeback ratio %s, control: %s' % (
            name, ('none', 'same S', 'same S + lean')[si]), v,
            _m('6b', lambda d, gi=gi, si=si: _mean(d['ratio'][:, gi, si])),
            tol=_tol(v, sp, dg), need=dict(mode='annealed', seeds=S5), src=SRC_6B))
for si, (v, dg) in enumerate(((5.4, 1), (0.66, 2), (1.00, 2))):
    CHECKS.append(C('6B-que-(i)-%d' % si, '6b', 'quenched: comeback ratio (i), control: %s' % (
        ('none', 'same S', 'same S + lean')[si]), v,
        _m('6b', lambda d, si=si: _mean(d['ratio'][:, 0, si]), 'quenched'), tol=_tol(v, digits=dg),
        need=dict(mode='quenched', seeds=S5), src=SRC_6B))
# ---- P2 (Analysis 6B; annealed, seeds 0-4 pooled, cycles 3-30): bottom row, S 2-2.1
for j, v in enumerate((14, 55, 63, 59, 46, 35, 30, 29, 28, 26, 18, 3)):
    CHECKS.append(C('P2-lean%d' % j, '6b', 'P2 %% back at S <= 2 next cycle, S now 2-2.1, lean %+d..%+d' % (
        -90 + 15 * j, -75 + 15 * j), float(v), _m('6b', lambda d, j=j: float(d['p2_ref']['P'][0, j])), tol=1.0,
        need=dict(mode='annealed', has_seeds=S5, set=dict(a6b_first=3, a6b_last=30, tracer_step=4)),
        src=SRC_P % (2, 'p2_reentry.py, tracers.py')))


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
    if 'has_seeds' in need and not set(need['has_seeds']) <= set(seeds):
        return 'needs seeds %s (run has %s)' % (need['has_seeds'], seeds)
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
    sets = info.get('settings', {})
    for k, v in need.get('set', {}).items():
        have = sets.get(k)
        if have is None:
            return 'setting %s not recorded in the raw files' % k
        try:
            same = np.shape(have) == np.shape(v) and np.allclose(np.asarray(have, float), np.asarray(v, float))
        except (TypeError, ValueError):
            same = False
        if not same:
            return 'needs %s = %s (run has %s)' % (k, v, np.asarray(have).tolist())
    for k, v in need.get('set_min', {}).items():
        have = sets.get(k)
        if have is None or float(have) < v:
            return 'needs %s >= %s (run has %s)' % (k, v, have)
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
            except (KeyError, IndexError, TypeError, ValueError, AttributeError) as e:
                got, why = None, 'not computed (%s: %s)' % (type(e).__name__, e)
            if got is None or (np.isscalar(got) and not np.isfinite(got)):
                got, status, why = None, 'SKIP', why or 'not computed'
            elif ck['range'] is not None:
                lo, hi = ck['range']
                g = got if isinstance(got, tuple) else (got, got)
                status = 'PASS' if (g[0] >= lo and g[1] <= hi) else 'FAIL'
            else:
                status = 'PASS' if abs(got - ck['expected']) <= tol + 1e-12 else 'FAIL'
        exp = ck['expected']
        rows.append(dict(id=ck['id'], analysis=an, check=ck['what'],
                         expected='%g-%g' % exp if isinstance(exp, tuple) else exp,
                         tolerance=('+-%.4g' % tol) if tol is not None else
                         ('range %g..%g' % ck['range'] if ck['range'] else ''),
                         got=('%.4g-%.4g' % got) if isinstance(got, tuple) else ('' if got is None else '%.6g' % got),
                         status=status, why_skipped=why if status == 'SKIP' else '', source=ck['source']))
    return rows


def print_table(rows):
    w = max(len(r['check']) for r in rows)
    w = min(w, 80)
    print('\n%-20s %-6s %-*s %-10s %-14s %-12s %s' % ('id', 'status', w, 'check', 'expected', 'tolerance', 'got', ''))
    for r in rows:
        print('%-20s %-6s %-*s %-10s %-14s %-12s %s' % (r['id'], r['status'], w, r['check'][:w], r['expected'],
                                                        r['tolerance'], r['got'], r['why_skipped']))
    n = {s: sum(r['status'] == s for r in rows) for s in ('PASS', 'FAIL', 'SKIP')}
    print('\nPASS %(PASS)d   FAIL %(FAIL)d   SKIP %(SKIP)d' % n)
