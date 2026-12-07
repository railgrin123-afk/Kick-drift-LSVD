"""
Analysis 1: does a fold's brightness follow 1/s? (Kaplan 2002, Eq. 7: I_b ~ b^(-1/2) / s)

Unit = every caustic (fold edge) of the three exact centre lines (exact_line.py), recorded
every CAUSTIC_EVERY moments (0.25 cycle) from cycle 0 to min(CYCLES, CAUSTIC_NMAX). The
brightness of a caustic's fold is the amount next to it (bands.amount_at: the largest amount
in its strip or a neighbouring strip at its moment), b = 4 px.

Brightness sources (Fix 2):
  'line'     the band's centre row launched as ONE line, SINGLE_DENS points per px (main);
  'band'     the thick band (all its rows every DY px), second series;
  'rows<n>'  n rows 1 px apart centred on the centre row (BAND_ROWS), to show the smearing.

Main quantity: ln(amount), every caustic; nothing is dropped for being dim (an amount of
exactly 0 next to a caustic can only come from sampling; such caustics are counted and left
out of the log). Secondary: ln(amount - 1), caustics with amount <= 1 dropped and counted.
Fitted per seed against ln S and against r at the caustic: slope (Kaplan: -1), Spearman, R^2;
slope within the windows 0-10, 10-20, 20-30 (t in (a, b]); with time as a second variable.
Binned means of ln(amount) in fixed one-unit bins of the predictor, per seed.
Secondary, labelled selection-biased: branches of the thick band (thr 2, b 4), excess of the
mean amount in their first half cycle against ln S and r at birth.
"""
import numpy as np
from . import bands as B
from . import stats as st
from . import units as U

NAME = '1'
WINDOWS = ((0, 10), (10, 20), (20, 30))
BINS = np.arange(-4, 14.01, 1.0)
MIN_BIN = 20
NPTS = 3000
PREDS = ('lnS', 'r')
KINDS = ('main', 'excess')
FIT_KEYS = ('slope', 'icpt', 'r2', 'n', 'spearman', 'slope_given_time', 'time_coef', 'r2_with_time') + \
    tuple('slope_%d_%d' % w for w in WINDOWS)


def requirements(cfg):
    C = cfg.exact_cycles()
    return dict(modes=cfg.modes, seeds=cfg.seeds, cycles=C, bands=C, thick=C, exact=C)


def _fit(x, y, t):
    ok = np.isfinite(x) & np.isfinite(y)
    x, y, t = x[ok], y[ok], t[ok]
    s, c, r2, n = st.linfit(x, y)
    res = dict(slope=s, icpt=c, r2=r2, n=n, spearman=st.spearman(x, y) if n > 2 else np.nan)
    for a, b in WINDOWS:
        m = (t > a) & (t <= b)
        res['slope_%d_%d' % (a, b)] = st.linfit(x[m], y[m])[0]
    _, beta, r2b = st.multifit(np.column_stack([x, t]), y)
    res['slope_given_time'] = beta[0]
    res['time_coef'] = beta[1]
    res['r2_with_time'] = r2b
    return res


def per_seed(sim, cfg):
    C = cfg.exact_cycles()
    NS = int(cfg.nsub)
    T = C * NS + 1
    w = U.main_width(cfg)
    cs = U.caustics(sim, C)
    srcs = U.sources(sim, cfg, T)
    out = dict(cycles=C, width=w, n_caustics=int(cs['t'].size), sources=np.array([s[0] for s in srcs]),
               bins=BINS, fit={}, binned={}, counts={})
    for name, maps in srcs:
        A = U.amounts(maps[w], cs, w, NS)
        pos, exc = A > 0, A > 1
        out['fit'][name] = {}
        out['binned'][name] = {}
        out['counts'][name] = dict(total=int(A.size), zero_amount=int((~pos).sum()),
                                   excess_dropped=int((~exc).sum()))
        for pred in PREDS:
            xv = cs[pred]
            out['fit'][name][pred] = dict(main=_fit(xv[pos], np.log(A[pos]), cs['t'][pos]),
                                          excess=_fit(xv[exc], np.log(A[exc] - 1), cs['t'][exc]))
            kb = np.digitize(xv[pos], BINS) - 1
            ok = (kb >= 0) & (kb < BINS.size - 1)
            cnt = np.bincount(kb[ok], minlength=BINS.size - 1)
            sm = np.bincount(kb[ok], np.log(A[pos][ok]), minlength=BINS.size - 1)
            out['binned'][name][pred] = np.where(cnt >= MIN_BIN, sm / np.maximum(cnt, 1), np.nan)
        if name == 'line':
            stride = max(1, int(pos.sum()) // NPTS)
            out['pts_lnS'] = cs['lnS'][pos][::stride]
            out['pts_r'] = cs['r'][pos][::stride]
            out['pts_lnA'] = np.log(A[pos][::stride])
    # secondary: branches of the thick band, thr 2, b 4 (selection-biased)
    bp = sim['bands']
    tabs = []
    for k in range(len(bp['names'])):
        tab, _ = B.labels(bp['H'][w][k, :T], 2.0, w, bp['LS'][w][k, :T], bp['LR'][w][k, :T], cfg.minlife, NS)
        tabs.append(tab)
    br = np.vstack(tabs) if tabs else np.zeros((0, len(B.BR)))
    for k in ('t0', 'h_birth', 'lnS_birth', 'r_birth'):
        out['br_' + k] = br[:, B.BR[k]]
    return out


def summarize(raws, cfg):
    rows, summ = [], dict(modes={})
    modes = [m for m in ('annealed', 'quenched', 'cosine') if any(r['mode'] == m for r in raws)]
    for mode in modes:
        R_ = sorted([r for r in raws if r['mode'] == mode], key=lambda r: r['seed'])
        names = [str(s) for s in R_[0]['sources']]
        sm = dict(sources=names, width=int(R_[0]['width']), bins=R_[0]['bins'], fits={}, binned={}, points={},
                  branch={}, counts={}, seeds=[int(r['seed']) for r in R_])
        for name in names:
            sm['counts'][name] = {k: sum(int(r['counts'][name][k]) for r in R_)
                                  for k in ('total', 'zero_amount', 'excess_dropped')}
            for pred in PREDS:
                for kind in KINDS:
                    per = [r['fit'][name][pred][kind] for r in R_]
                    sm['fits'][(name, pred, kind)] = per
                    row = dict(mode=mode, source=name, unit='every caustic',
                               quantity='ln(amount)' if kind == 'main' else 'ln(amount - 1) [secondary]',
                               predictor='ln S at the caustic' if pred == 'lnS' else 'r at the caustic',
                               b=sm['width'], seeds=len(per), caustics_used=sum(int(p['n']) for p in per))
                    cn = [r['counts'][name] for r in R_]
                    row['caustics_dropped'] = sum(int(c['zero_amount'] if kind == 'main' else c['excess_dropped'])
                                                  for c in cn)
                    for key in FIT_KEYS:
                        if key == 'n':
                            continue
                        m, s = st.mean_sd([p[key] for p in per])
                        row[key + '_mean'] = m
                        row[key + '_spread_over_seeds'] = s
                    row['kaplan_slope'] = -1.0
                    rows.append(row)
                sm['binned'][(name, pred)] = np.array([r['binned'][name][pred] for r in R_])
        for pred in PREDS:
            sm['points'][pred] = (np.concatenate([r['pts_' + pred] for r in R_]),
                                  np.concatenate([r['pts_lnA'] for r in R_]))
        # secondary: branches, selection-biased
        for pred in ('lnS_birth', 'r_birth'):
            per = []
            for r in R_:
                E_ = r['br_h_birth'] - 1
                ok = np.isfinite(E_) & (E_ > 0)
                s, c, r2, n = st.linfit(r['br_' + pred][ok], np.log(E_[ok]))
                per.append(dict(slope=s, r2=r2, n=n, spearman=st.spearman(r['br_' + pred][ok], np.log(E_[ok]))))
            row = dict(mode=mode, source='band', unit='branches (selection-biased)',
                       quantity='ln(mean amount in the first half cycle - 1)',
                       predictor='ln S at birth' if pred == 'lnS_birth' else 'r at birth', b=sm['width'],
                       seeds=len(per), caustics_used=sum(p['n'] for p in per))
            for key in ('slope', 'spearman', 'r2'):
                m, s = st.mean_sd([p[key] for p in per])
                row[key + '_mean'] = m
                row[key + '_spread_over_seeds'] = s
            row['kaplan_slope'] = -1.0
            rows.append(row)
            sm['branch'][pred] = per
        summ['modes'][mode] = sm
    return rows, summ
