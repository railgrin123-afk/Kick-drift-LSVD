"""
p3_wave -- T6: do waves follow the predicted channels? Split-step Fourier, paraxial, on the
same kicks as the rays.

  grid   Nx = 1920 x 32 = 61,440 points, dx = 1/32 px, periodic in x
  kick   psi <- psi exp(i Phi(x)/hbar), Phi = running integral of the interpolated dp
         (dp has zero mean, so Phi is periodic; any linear part is removed and reported):
         the local momentum hbar k rises by dp(x), as the ray kick y <- y + dp(x)
  drift  psi_hat(k) <- psi_hat(k) exp(-i Tau hbar k^2 / 2), k = 2 pi m / 1920 px,
         so x <- x + Tau p with p = hbar k = y - row0 of the ray picture
  absorber  smooth (cos^2) in momentum for |p| > 0.9 p_max; the probability it removes is kept

  python3 p3_wave.py [--check]
"""
import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_core as pc
import p3_tests as T

CHECK = False
SUB = 32
NX = pc.COLS * SUB
DX = 1.0 / SUB
XG = np.arange(NX) * DX
KG = 2 * np.pi * np.fft.fftfreq(NX, d=DX) / 1.0      # rad / px
HBARS = (10, 20, 40, 80)


def phase(dp):
    """Phi(x) on the fine grid: exact integral of the piecewise-linear dp from x = 0."""
    n = dp.size
    d1 = np.roll(dp, -1)
    node = np.concatenate([[0.0], np.cumsum(0.5 * (dp + d1))])     # Phi at integer x = 0..n
    lin = node[-1]                                                  # Phi(n): zero if dp has zero mean
    i = np.floor(XG).astype(int); s = XG - i
    Phi = node[i] + dp[i] * s + 0.5 * (d1[i] - dp[i]) * s ** 2
    Phi -= XG * lin / n
    return Phi, lin


class Wave:
    def __init__(self, hbar, absorb=True):
        self.h = hbar
        self.drift = np.exp(-1j * pc.TAU * hbar * KG ** 2 / 2)
        p = np.abs(hbar * KG); pmax = p.max()
        A = np.ones(NX)
        z = p > 0.9 * pmax
        A[z] = np.cos(0.5 * np.pi * (p[z] - 0.9 * pmax) / (0.1 * pmax)) ** 2
        self.A = A if absorb else np.ones(NX)
        self.pmax = pmax
        self._last = None

    def kickfac(self, dp):
        # recomputed unless dp is the very same array content as last time (an id() cache is
        # unsafe: temporary row views reuse ids)
        if self._last is None or not np.array_equal(self._last[0], dp):
            Phi, lin = phase(dp)
            self._last = (dp.copy(), np.exp(1j * Phi / self.h))
        return self._last[1]

    def step(self, psi, dp):
        psi = psi * self.kickfac(dp)
        f = np.fft.fft(psi) * self.drift * self.A
        return np.fft.ifft(f)


def norm(psi):
    return float(np.sum(np.abs(psi) ** 2) * DX)


def coarse(rho, w=4):
    return rho.reshape(-1, SUB * w).sum(axis=1) * DX          # probability per w-px bin


def share_in(rho, ranges):
    m = T.in_ranges(XG, ranges)
    return float(np.sum(rho[m]) / np.sum(rho)) if np.sum(rho) > 0 else np.nan


def circ_mean(x, w=None):
    z = np.exp(2j * np.pi * x / pc.COLS)
    zm = np.average(z, weights=w) if w is not None else z.mean()
    return np.mod(np.angle(zm) / (2 * np.pi) * pc.COLS, pc.COLS)


def kick_list(mode, seed, C, M=None):
    if mode == 'repeat':
        return pc.kicks('repeat', seed, C, M=M)
    return pc.kicks(mode, seed, C)


def run_plane(mode, seed, hbar, C, ranges, M=None, keep=False):
    kk = kick_list(mode, seed, C, M)
    W = Wave(hbar)
    psi = np.ones(NX, complex) / np.sqrt(pc.COLS)
    sh = []; img = []
    for N in range(1, C + 1):
        psi = W.step(psi, kk[N - 1])
        rho = np.abs(psi) ** 2
        sh.append(share_in(rho, ranges))
        if keep: img.append(coarse(rho))
    out = dict(share=np.array(sh), removed=1 - norm(psi))
    if keep: out['img'] = np.array(img, np.float32)
    return out


def rays_plane(mode, seed, C, ranges, M=None, n=7680):
    kk = kick_list(mode, seed, C, M)
    st = pc.State(np.arange(n) * pc.COLS / n, np.full(n, pc.ROW0))
    sh = []
    for N in range(1, C + 1):
        st.step(kk[N - 1])
        sh.append(float(T.in_ranges(st.x, ranges).mean()))
    return np.array(sh)


def run_packet(kk, hbar, x0, rng_, C, sx=20.0, nray=20000, rs=None, ehr=False):
    """Gaussian packet (sigma_x = sx, p = 0) at x0; share of |psi|^2 and of rays (same
    Gaussian in x and p, sigma_p = hbar / (2 sx)) inside the x-range rng_, every cycle."""
    W = Wave(hbar)
    dxx = np.mod(XG - x0 + pc.COLS / 2, pc.COLS) - pc.COLS / 2
    psi = np.exp(-dxx ** 2 / (4 * sx ** 2)).astype(complex)
    psi /= np.sqrt(norm(psi))
    rs = rs or np.random.RandomState(5)
    st = pc.State(x0 + sx * rs.standard_normal(nray), pc.ROW0 + hbar / (2 * sx) * rs.standard_normal(nray))
    sw = []; sr = []; gap = []
    for N in range(1, C + 1):
        psi = W.step(psi, kk[N - 1]); st.step(kk[N - 1])
        rho = np.abs(psi) ** 2
        if rng_ is not None:
            sw.append(share_in(rho, [rng_])); sr.append(float(T.in_ranges(st.x, [rng_]).mean()))
        if ehr:
            xw = circ_mean(XG, rho); xr = circ_mean(st.x)
            gap.append(abs(np.mod(xw - xr + pc.COLS / 2, pc.COLS) - pc.COLS / 2))
    return dict(wave=np.array(sw), rays=np.array(sr), gap=np.array(gap), removed=1 - norm(psi))


def island_areas(mask, step, xs, ranges):
    """Area (px^2) of the labelled island region at each stable point (T1 seed-0 map)."""
    lab, n = pc.label_periodic_x(mask)
    area = np.bincount(lab.ravel(), minlength=n + 1) * step * step
    r0 = int(round(pc.ROW0 / step))
    out = np.full(len(xs), np.nan)
    for i, (lo, hi) in enumerate(ranges):
        if not np.isfinite(lo): continue
        cols = np.nonzero(T.in_ranges(np.arange(mask.shape[1]) * step, [(lo, hi)]))[0]
        ids = np.unique(lab[r0, cols][lab[r0, cols] > 0])
        out[i] = area[ids].sum()
    return out


def t6():
    C = 60 if CHECK else 200
    seeds = [0] if CHECK else [0, 1, 2, 3, 4]
    hb = (20, 80) if CHECK else HBARS
    t1 = json.load(open(os.path.join(T.DATA, 'T1%s_summary.json' % ('_check' if CHECK else ''))))
    d1 = np.load(os.path.join(T.DATA, 'T1%s.npz' % ('_check' if CHECK else '')))
    R = {int(s): [r for r in np.array(rg, float) if np.isfinite(r[0])] for s, rg in zip(t1['seeds'], t1['ranges'])}
    summ = dict(cycles=C, hbars=list(hb), seeds=seeds, nx=NX, dx=DX)
    arr = {}
    # checks: Phi periodic, norm without absorber, Ehrenfest
    kq = pc.kicks('quenched', 0, C)
    Phi, lin = phase(kq[0])
    summ['phi_linear_part'] = float(lin)
    summ['dp_mean'] = float(kq[0].mean())
    W = Wave(20, absorb=False)
    psi = np.ones(NX, complex) / np.sqrt(pc.COLS)
    for N in range(C): psi = W.step(psi, kq[N])
    summ['norm_error_no_absorber'] = abs(norm(psi) - 1)
    mask0 = d1['mask0']; xs0 = d1['xs0']; xu0 = d1['xu0']; rg0 = d1['ranges0']
    # a chaotic start: the row0 point farthest from any island pixel on the row
    r0 = int(round(pc.ROW0 / 2))
    row = mask0[r0]
    xx = np.arange(row.size) * 2.0
    isl_x = xx[row]
    dmin = np.array([np.min(np.abs(np.mod(x - isl_x + 960, 1920) - 960)) for x in xx]) if isl_x.size else np.full(xx.size, 1e9)
    xc = float(xx[np.argmax(dmin)])
    summ['ehrenfest_x0'] = xc
    ka = pc.kicks('annealed', 0, C)
    summ['ehrenfest'] = {}
    for h in hb:
        r = run_packet(kq, h, xc, None, 10, ehr=True)
        ra = run_packet(ka, h, xc, None, 10, ehr=True)
        summ['ehrenfest'][h] = dict(quenched=r['gap'].tolist(), annealed=ra['gap'].tolist())
    # (a) plane wave, quenched vs annealed; shares inside the island x-ranges, cycles 50-200
    a_rows = []
    for s in seeds:
        for h in hb:
            q = run_plane('quenched', s, h, C, R[s], keep=(s == 0))
            an = run_plane('annealed', s, h, C, R[s], keep=(s == 0))
            k = slice(min(50, C // 2) - 1, C)
            a_rows.append(dict(seed=s, hbar=h, quenched=float(np.mean(q['share'][k])), annealed=float(np.mean(an['share'][k])),
                               cover=T.range_cover(R[s]), removed_q=q['removed'], removed_a=an['removed']))
            if s == 0:
                arr['img_q_h%d' % h] = q['img']; arr['img_a_h%d' % h] = an['img']
                arr['share_q_h%d' % h] = q['share']; arr['share_a_h%d' % h] = an['share']
        rq = rays_plane('quenched', s, C, R[s]); ra = rays_plane('annealed', s, C, R[s])
        k = slice(min(50, C // 2) - 1, C)
        a_rows.append(dict(seed=s, hbar=0, quenched=float(np.mean(rq[k])), annealed=float(np.mean(ra[k])), cover=T.range_cover(R[s])))
        if s == 0: arr['share_q_rays'] = rq; arr['share_a_rays'] = ra
    summ['plane'] = a_rows
    # (b) packets on each stable point (seeds as in (a); island areas from T1) and on one
    # unstable point of seed 0
    areas = island_areas(mask0, 2, xs0, rg0)
    summ['island_area_seed0'] = areas.tolist()
    b_rows = []
    pts = [(0, 'stable', float(x), rg0[i], areas[i]) for i, x in enumerate(xs0)]
    if len(xu0):
        xu = float(xu0[0])
        pts.append((0, 'unstable', xu, (xu - 30.0, xu + 30.0), np.nan))
    if 'area_stable' in t1:
        for s in seeds:
            if s == 0: continue
            for i, x in enumerate(t1['xs'][s]):
                rg = np.array(t1['ranges'][s][i], float)
                pts.append((s, 'stable', float(x), rg, float(t1['area_stable'][s][i]) if t1['area_stable'][s][i] is not None else np.nan))
    kq_s = {}
    for s, kind, x0, rg, ar in pts:
        if not np.isfinite(rg[0]): continue
        if s not in kq_s: kq_s[s] = pc.kicks('quenched', s, C)
        for h in hb:
            r = run_packet(kq_s[s], h, x0, tuple(rg), C)
            b_rows.append(dict(seed=s, kind=kind, x0=x0, range=list(rg), hbar=h, area=ar,
                               area_over_planck=ar / (2 * np.pi * h) if np.isfinite(ar) else np.nan,
                               wave_end=float(np.mean(r['wave'][-20:])), rays_end=float(np.mean(r['rays'][-20:])),
                               wave_min=float(np.min(r['wave'])), removed=r['removed']))
            if s == 0:
                arr['pk_%s_%d_h%d_wave' % (kind, int(round(x0)), h)] = r['wave']
                arr['pk_%s_%d_h%d_rays' % (kind, int(round(x0)), h)] = r['rays']
    summ['packets'] = b_rows
    # (c) plane wave for M = 2, 4, 8 (and 1, fresh) against the M = 1 island x-ranges
    c_rows = []
    for M in (1, 2, 4, 8, 0):
        for h in hb:
            for s in seeds:
                if M == 0:
                    o = run_plane('annealed', s, h, C, R[s])
                else:
                    o = run_plane('repeat', s, h, C, R[s], M=M)
                k = slice(min(50, C // 2) - 1, C)
                c_rows.append(dict(M=M, hbar=h, seed=s, share=float(np.mean(o['share'][k])), cover=T.range_cover(R[s])))
    summ['by_M'] = c_rows
    summ['x_tick'] = dict(xs0=xs0.tolist(), xu0=xu0.tolist(), ranges0=rg0.tolist())
    T.CHECK = CHECK
    T.save('T6', summ, **arr)
    for h in hb:
        rq = [r for r in a_rows if r['hbar'] == h]
        print('T6 hbar %d: plane share quenched %.3f annealed %.3f cover %.3f (seeds mean); removed q %.2e a %.2e' % (
            h, np.mean([r['quenched'] for r in rq]), np.mean([r['annealed'] for r in rq]), np.mean([r['cover'] for r in rq]),
            np.mean([r['removed_q'] for r in rq]), np.mean([r['removed_a'] for r in rq])))
    print('T6 packets:', [(r['kind'], round(r['x0']), r['hbar'], round(r['area_over_planck'], 1) if np.isfinite(r['area_over_planck']) else None,
                          round(r['wave_end'], 3), round(r['rays_end'], 3)) for r in b_rows])
    return summ


if __name__ == '__main__':
    CHECK = '--check' in sys.argv
    t = time.time()
    t6()
    fn = os.path.join(T.DATA, 'runtimes%s.json' % ('_check' if CHECK else ''))
    old = json.load(open(fn)) if os.path.exists(fn) else {}
    old['t6'] = time.time() - t
    json.dump(old, open(fn, 'w'), indent=1)
