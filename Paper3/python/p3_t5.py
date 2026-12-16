"""
p3_t5 -- T5: branch lifetime against stretch at birth (PAPER3 prompt, section 4).

Branches as in Stage 3 (kd3_thick_band + kd3_find_branches): thick band of each of the
three bands, a point every 0.5 px in x and 2 px in y, NSUB = 20 moments per cycle, 4-px
strips, amount >= 2, 8-connected over (moment, strip), x periodic, lasting >= 1 cycle;
annealed and quenched, 10 seeds, 40 cycles.

Stretch at birth, two ways:
  (i)  lnS_i  the amount-weighted mean ln S of the band material in the branch's strips at
              its first moment (= the mean ln S of every band point in those strips then)
  (ii) lnS_a7 Stage 3's A7: the median ln S of the exact centre line's caustic records with
              t0 <= t <= t0 + 0.25 whose moment and strip carry the branch's label (own strip,
              then left, then right); NaN without such a record or once the line's piece
              budget (8e6) has run out.
Censored = still alive at cycle 40; correlations, regression and medians use the branches
that ended inside the run (stated in the summary), counts include all.
"""
import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_core as pc
import p3_tests as T

CHECK = False
WIN = [(0, 3), (3, 5), (5, 8), (8, 12), (12, 20), (20, 40)]
SBINS = [1, 1.5, 2, 3, 5, 10, np.inf]
COHORTS = [(0, 2), (2, 6), (6, 12), (12, 24), (24, 40)]   # S3.A7_COHORTS


def branch_table(H, SL, n, nb, lab, t0, t1, C, nsub, rec, break_at, w=4):
    nbr = t0.size
    if nbr == 0:
        return {}
    T_, NB = lab.shape
    cnt_per_amount = n / nb
    first = np.round(t0 * nsub).astype(int)
    lnS_i = np.full(nbr, np.nan); peak = np.zeros(nbr); xmean = np.full(nbr, np.nan)
    k = lab > 0
    ids = lab[k] - 1
    np.maximum.at(peak, ids, H[k])
    # mean x of the branch: amount-weighted circular mean over its cells
    cols = np.broadcast_to(np.arange(NB)[None, :], lab.shape)[k]
    z = np.zeros(nbr, complex)
    np.add.at(z, ids, H[k] * np.exp(2j * np.pi * (cols + 0.5) / NB))
    xmean = np.mod(np.angle(z) / (2 * np.pi) * pc.COLS, pc.COLS)
    for b in range(nbr):
        r = first[b]
        cells = lab[r] == b + 1
        num = SL[r, cells].sum(); den = (H[r, cells] * cnt_per_amount).sum()
        lnS_i[b] = num / den if den > 0 else np.nan
    # (ii) A7 definition from the exact centre line
    lnS_a7 = np.full(nbr, np.nan); ncaus = np.zeros(nbr, int)
    if rec.shape[0]:
        ti = np.minimum(np.maximum(np.round(rec[:, 0] * nsub).astype(int), 0), T_ - 1)
        xb = np.mod(np.floor(rec[:, 1] / w).astype(int), NB)
        idr = np.zeros(ti.size, int)
        for dx in (0, -1, 1):
            f = idr == 0
            idr[f] = lab[ti[f], np.mod(xb[f] + dx, NB)]
        last = C if not np.isfinite(break_at) else min(C, break_at - 1)
        kk = np.nonzero(idr > 0)[0]
        j = idr[kk] - 1
        tt = rec[kk, 0]
        ok = (tt >= t0[j] - 1e-9) & (tt <= t0[j] + 0.25 + 1e-9) & (t0[j] <= last + 1e-9)
        for b in np.unique(j[ok]):
            v = rec[kk[ok][j[ok] == b], 2]
            lnS_a7[b] = np.median(v); ncaus[b] = v.size
    life = t1 - t0
    return dict(t0=t0, t1=t1, life=life, censored=t1 >= C - 1e-9, peak=peak, xmean=xmean,
                lnS_i=lnS_i, lnS_a7=lnS_a7, ncaus=ncaus)


def t5_job(j):
    mode, seed, k, C = j['mode'], j['seed'], j['band'], j['C']
    kk = pc.kicks(mode, seed, C)
    tb = pc.thick_band(kk, k, w=4, nsub=20)
    lab, t0, t1 = pc.find_branches(tb['H'], 2.0, 1.0, 20)
    yc = pc.band_rows()[k]['yc']
    t = time.time()
    ex = pc.exact_line(kk, yc, C)
    tab = branch_table(tb['H'], tb['SL'], tb['n'], tb['nb'], lab, t0, t1, C, 20, ex['rec'], ex['break_at'])
    tab.update(mode=mode, seed=seed, band=k, break_at=ex['break_at'], n_rec=ex['rec'].shape[0], t_line=time.time() - t)
    return tab


def pool(rows, key):
    return np.concatenate([np.asarray(r[key], float) for r in rows if r.get('t0') is not None and len(r['t0'])])


def regression(life, t0, ls):
    """ln(life) ~ z(t0) + z(ln S birth): coefficients per SD of each predictor."""
    k = np.isfinite(life) & np.isfinite(t0) & np.isfinite(ls) & (life > 0)
    y = np.log(life[k]); a = t0[k]; b = ls[k]
    if k.sum() < 5 or a.std() == 0 or b.std() == 0:
        return np.nan, np.nan
    X = np.column_stack([np.ones(k.sum()), (a - a.mean()) / a.std(), (b - b.mean()) / b.std()])
    c = np.linalg.lstsq(X, y, rcond=None)[0]
    return float(c[1]), float(c[2])


def within(life, t0, ls):
    rows = []; num = 0.0; den = 0
    for a, b in WIN:
        m = (t0 >= a) & (t0 < b) & np.isfinite(ls)
        r = pc.spearman(ls[m], life[m])
        rows.append(dict(window=[a, b], n=int(m.sum()), rho=r))
        if m.sum() >= 3 and np.isfinite(r):
            num += m.sum() * r; den += m.sum()
    return rows, (num / den if den else np.nan)


def km_median(life, cens):
    if life.size == 0: return np.nan
    u, g = np.unique(life, return_inverse=True)
    d = np.bincount(g, weights=(~cens).astype(float), minlength=u.size)
    c = np.bincount(g, minlength=u.size)
    nr = np.cumsum(c[::-1])[::-1]
    f = np.cumprod(1 - d / nr)
    j = np.nonzero(f <= 0.5)[0]
    return float(u[j[0]]) if j.size else np.nan


def analyse(rows, ranges_by_seed, nseed, boot=2000):
    out = {}
    life = pool(rows, 'life'); t0 = pool(rows, 't0'); cen = pool(rows, 'censored').astype(bool)
    li = pool(rows, 'lnS_i'); la = pool(rows, 'lnS_a7'); seed = np.concatenate([np.full(len(r['t0']), r['seed']) for r in rows if len(r.get('t0', []))])
    out['n'] = int(life.size); out['n_censored'] = int(cen.sum())
    e = ~cen
    out['rho'] = dict(life_t0=pc.spearman(life[e], t0[e]), life_lnS=pc.spearman(life[e], li[e]),
                      t0_lnS=pc.spearman(t0[e], li[e]),
                      life_lnS_a7=pc.spearman(life[e], la[e]), t0_lnS_a7=pc.spearman(t0[e], la[e]),
                      n_a7=int(np.isfinite(la[e]).sum()),
                      life_t0_all=pc.spearman(life, t0), life_lnS_all=pc.spearman(life, li), t0_lnS_all=pc.spearman(t0, li))
    w, pooled = within(life[e], t0[e], li[e])
    wa, pooled_a = within(life[e], t0[e], la[e])
    out['within'] = w; out['within_pooled'] = pooled; out['within_a7'] = wa; out['within_pooled_a7'] = pooled_a
    b1, b2 = regression(life[e], t0[e], li[e])
    rs = np.random.RandomState(3)
    sids = np.unique(seed)
    bb = []
    for _ in range(boot):
        J = rs.choice(sids, sids.size, replace=True)
        idx = np.concatenate([np.nonzero((seed == s) & e)[0] for s in J])
        bb.append(regression(life[idx], t0[idx], li[idx]))
    bb = np.array(bb)
    out['regression'] = dict(t0=b1, lnS=b2, t0_ci=np.nanpercentile(bb[:, 0], [2.5, 97.5]).tolist(),
                             lnS_ci=np.nanpercentile(bb[:, 1], [2.5, 97.5]).tolist())
    a1, a2 = regression(life[e], t0[e], la[e])
    out['regression_a7'] = dict(t0=a1, lnS=a2)
    # (d) median life by stretch at birth, born before / after cycle 5
    Sb = np.exp(li)
    med = {}
    for name, m0 in (('before5', t0 < 5), ('after5', t0 >= 5)):
        med[name] = []
        for lo, hi in zip(SBINS[:-1], SBINS[1:]):
            m = m0 & (Sb >= lo) & (Sb < hi)
            med[name].append(dict(S=[lo, hi], n=int(m.sum()), median=float(np.median(life[m])) if m.any() else np.nan,
                                  km=km_median(life[m], cen[m]), n_censored=int((m & cen).sum())))
    out['median_by_S'] = med
    out['after5_low'] = [int(((t0 >= 5) & (Sb <= 2)).sum()), int((t0 >= 5).sum())]
    # Stage 3 A7 cohorts (Python port): Kaplan-Meier median life per birth cohort
    born = np.floor(t0)
    out['a7_cohorts'] = [dict(cohort=list(c), n=int(((born >= c[0]) & (born < c[1])).sum()),
                              km_median=km_median(life[(born >= c[0]) & (born < c[1])], cen[(born >= c[0]) & (born < c[1])]))
                         for c in COHORTS]
    # (e) long-lived branches at the islands' x-ranges (quenched; ranges from T1)
    if ranges_by_seed is not None:
        xm = pool(rows, 'xmean')
        long_ = life >= 10
        ins = np.zeros(life.size, bool); cov = []
        for s in np.unique(seed):
            rg = [r for r in ranges_by_seed.get(int(s), []) if np.isfinite(r[0])]
            m = seed == s
            ins[m] = T.in_ranges(xm[m], rg)
            cov.append(T.range_cover(rg))
        out['long_at_islands'] = dict(n_long=int(long_.sum()), share_in=float(ins[long_].mean()) if long_.any() else np.nan,
                                      share_all_in=float(ins.mean()), frame_cover=float(np.mean(cov)))
    return out


def t5():
    nseed = 2 if CHECK else 10
    C = 20 if CHECK else 40
    jobs = [dict(mode=m, seed=s, band=k, C=C) for m in ('annealed', 'quenched') for s in range(nseed) for k in range(3)]
    R = T.pool_map(t5_job, jobs, 'T5')
    ranges = None
    f = os.path.join(T.DATA, 'T1%s_summary.json' % ('_check' if CHECK else ''))
    if os.path.exists(f):
        s1 = json.load(open(f))
        ranges = {int(s): np.array(r, float).tolist() for s, r in zip(s1['seeds'], s1['ranges'])}
    summ = dict(seeds=nseed, cycles=C)
    arr = {}
    for mode in ('annealed', 'quenched'):
        rows = [r for r in R if r['mode'] == mode]
        s = analyse(rows, ranges if mode == 'quenched' else None, nseed)
        r0 = [r for r in rows if r['seed'] == 0 and r['band'] == 0][0]
        s['census_seed0_red'] = dict(n=int(len(r0['t0'])), median_life=float(np.median(r0['life'])) if len(r0['t0']) else np.nan)
        s['total'] = int(sum(len(r['t0']) for r in rows))
        s['break_at'] = [[r['seed'], r['band'], r['break_at']] for r in rows]
        s['line_seconds'] = float(sum(r['t_line'] for r in rows))
        summ[mode] = s
        for key in ('t0', 'life', 'censored', 'lnS_i', 'lnS_a7', 'peak', 'xmean'):
            arr['%s_%s' % (mode, key)] = pool(rows, key)
        arr[mode + '_seed'] = np.concatenate([np.full(len(r['t0']), r['seed']) for r in rows])
        arr[mode + '_band'] = np.concatenate([np.full(len(r['t0']), r['band']) for r in rows])
        print('T5 %s: %d branches (seed0 red %d, median %.2f); rho life-t0 %.3f life-lnS %.3f t0-lnS %.3f; within pooled %.3f; '
              'regression t0 %.3f %s lnS %.3f %s; after5 low %s' % (
                  mode, s['total'], s['census_seed0_red']['n'], s['census_seed0_red']['median_life'], s['rho']['life_t0'],
                  s['rho']['life_lnS'], s['rho']['t0_lnS'], s['within_pooled'], s['regression']['t0'],
                  np.round(s['regression']['t0_ci'], 3), s['regression']['lnS'], np.round(s['regression']['lnS_ci'], 3),
                  s['after5_low']))
    T.CHECK = CHECK
    T.save('T5', summ, **arr)
    return summ


if __name__ == '__main__':
    CHECK = '--check' in sys.argv
    T.CHECK = CHECK
    t5()
