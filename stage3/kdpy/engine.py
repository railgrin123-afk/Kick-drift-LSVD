"""
engine -- the kick-drift map, MATLAB-identical kicks and the exact monodromy.

Params, matlab_stream, randpot1d_four, make_kicks, sigma_max, step, new_state
and caustics_exact are copied UNCHANGED from python_reference/kd_engine.py
(verified against the MATLAB run to ~1e-14). The helpers at the end are new.

  one step     y' = y + f(x);  x' = x + Tau*(y' - row0)   (f = piecewise-linear dp)
  M            [a b; c d], rows (x, y); J = [1+Tau*f, Tau; f, 1]
  S            sigma_max(M) = (sqrt(t+2) + sqrt(max(t-2, 0)))/2, t = a^2+b^2+c^2+d^2
"""
import numpy as np


class Params:
    def __init__(self, cycles=60, mode='annealed', seed=0, K_STD=0.50,
                 S_THR=2.0, lag_step=2, line_rows=None, line_dens=8,
                 line_bin=4, band_bin=4, caustic_dens=(64, 512), exact_max_pieces=1.2e7):
        self.rows = self.cols = 1920
        self.lc, self.K0, self.Tau0, self.Lx, self.Lp = 0.05, 0.025, 0.5, 1.0, 1.0
        self.K = self.K0 / self.Lp * self.rows
        self.Tau = (self.Tau0 * self.Lp * self.cols) / (self.Lx * self.rows)
        self.row0 = self.rows / 2.0
        self.P = self.cols / self.Tau                  # exact momentum period in y
        self.cycles, self.mode, self.seed = cycles, mode, seed
        self.K_STD, self.S_THR = K_STD, S_THR
        self.lag_step = lag_step
        self.line_rows = (line_rows if line_rows is not None else
                          [self.row0 - self.rows / 8, self.row0, self.row0 + self.rows / 8])
        self.line_dens, self.line_bin, self.band_bin = line_dens, line_bin, band_bin
        self.caustic_dens = caustic_dens
        self.exact_max_pieces = exact_max_pieces
        self.np_dots = len(range(6, self.rows, 12)) * len(range(6, self.cols, 12))
        xg = np.linspace(-0.5, 0.5, self.cols)
        c_x = np.exp(-(xg ** 2) / self.lc ** 2)
        self.cf_x = np.sqrt(np.abs(np.fft.fft(np.fft.ifftshift(c_x))))


S_LIST = np.array([1.25, 1.5, 2, 3, 5, 10, 20, 50, 100, 1e3, 1e4, 1e6])
LOG10_EDGES = np.arange(0, 13.0 + 1e-9, 0.05)          # 260 bins + overflow
QUANTS = np.array([0.01, 0.10, 0.25, 0.50, 0.75, 0.90, 0.99])
BAND_EDGES = np.array([2, 5, 10, 100, 1e4])             # S<=2, 2-5, 5-10, 10-100, 100-1e4, >1e4
METRIC_F = np.array([0.5, 2.0, 4.0])
DEPTH_EDGES = np.array([2.0, 2.5, 3.0, 5.0, 10.0, 20.0, 100.0, np.inf])
DEPTH_LABELS = ['(2,2.5]', '(2.5,3]', '(3,5]', '(5,10]', '(10,20]', '(20,100]', '>100']
DEPTH_USER = [[0], [1], [2], [3, 4, 5, 6]]              # the four requested bins: ..., >5
DEPTH_USER_LABELS = ['(2,2.5]', '(2.5,3]', '(3,5]', '>5']
AGE_BINS = [(1, 1), (2, 2), (3, 5), (6, 10), (11, 20), (21, 40), (41, 10 ** 6)]


def matlab_stream(seed):
    """rng(seed,'twister') in MATLAB."""
    return np.random.RandomState(5489 if seed == 0 else seed)


def randpot1d_four(cf, rs):
    """MATLAB randpot1d_four, drawing from stream rs."""
    n = cf.size
    p = (2 * rs.random_sample(n // 2 - 1) - 1) * np.pi
    phase = np.zeros(n)
    phase[1:n // 2] = p
    phase[n // 2 + 1:] = -p[::-1]
    cff = cf * np.exp(1j * phase)
    cff[0] = 0
    u = np.real(np.sqrt(n) * np.fft.ifft(cff))
    return u / max(u.std(ddof=1), 1e-12)


def make_kicks(prm):
    """The kicks a MATLAB run with randomSeed = prm.seed applies, per cycle."""
    rs = matlab_stream(prm.seed)
    if prm.mode == 'cosine':
        x = np.arange(prm.cols)
        dc = (prm.K_STD * prm.cols / (2 * np.pi * prm.Tau)) * np.sin(2 * np.pi * x / prm.cols)
        return [dc] * prm.cycles
    frozen = prm.K * randpot1d_four(prm.cf_x, rs) if prm.mode == 'quenched' else None
    out = []
    for _ in range(prm.cycles):
        out.append(prm.K * randpot1d_four(prm.cf_x, rs) if prm.mode == 'annealed' else frozen)
        rs.random_sample(2 * prm.np_dots)                # Smap_dots_snapshot jitter
    return out


def sigma_max(a, b, c, d):
    t = a * a + b * b + c * c + d * d
    return (np.sqrt(t + 2) + np.sqrt(np.maximum(t - 2, 0))) / 2


def step(st, dp, Tau, row0):
    """In-place step of a state dict with x, y, a, b, c, d (monodromy first)."""
    x = st['x']
    n = dp.size
    xf = np.floor(x)
    i0 = np.mod(xf.astype(np.int64), n)
    d0 = dp[i0]
    fp = dp[np.mod(i0 + 1, n)] - d0
    g = 1 + Tau * fp
    a, b, c, d = st['a'], st['b'], st['c'], st['d']
    a2 = g * a + Tau * c
    b2 = g * b + Tau * d
    st['c'] = fp * a + c
    st['d'] = fp * b + d
    st['a'] = a2
    st['b'] = b2
    st['y'] = st['y'] + d0 + fp * (x - xf)
    st['x'] = x + Tau * (st['y'] - row0)


def new_state(x, y):
    x = np.asarray(x, float).ravel().copy()
    y = np.asarray(y, float).ravel().copy()
    return dict(x=x, y=y, a=np.ones_like(x), b=np.zeros_like(x),
                c=np.zeros_like(x), d=np.ones_like(x))


def caustics_exact(prm, kicks, y_row, Nmax, max_pieces=3e7):
    """Exact caustic count on a launched line, N = 0..Nmax.

    The kick f is the piecewise-linear interpolant of dp, so one step is affine
    inside every unit cell [i, i+1) of x and the N-step map is piecewise affine
    along the line. The tangent component a = dx_N/dx0 is therefore constant on
    each affine piece, and the line is tracked exactly as a list of pieces
    (left end in launch and phase space, a, c). Every step a piece is cut where
    its image crosses an integer x; caustics are the sign changes of a between
    consecutive pieces (each is a turning point of x_N(x0); in this model the
    fold is a corner, so rho jumps there instead of diverging as d^-1/2).
    Returns counts (NaN once the piece budget is exceeded) and piece numbers.
    """
    cols, Tau, row0 = prm.cols, prm.Tau, prm.row0
    n = cols
    # N = 0: one piece per cell, a = 1, c = 0
    u = np.arange(n, dtype=float); L = np.ones(n)            # launch left end, launch length
    x = u.copy(); y = np.full(n, float(y_row)); a = np.ones(n); c = np.zeros(n)
    counts = np.full(Nmax + 1, np.nan); npc = np.zeros(Nmax + 1)
    counts[0] = 0; npc[0] = n
    for N in range(1, Nmax + 1):
        dp = kicks[N - 1]
        # cut every piece where its image crosses an integer x
        xR = x + a * L
        lo = np.minimum(x, xR); hi = np.maximum(x, xR)
        k0 = np.floor(lo).astype(np.int64) + 1                # first integer strictly inside
        k1 = np.ceil(hi).astype(np.int64) - 1                 # last integer strictly inside
        ncut = np.maximum(k1 - k0 + 1, 0)
        tot = int(ncut.sum()) + x.size
        if tot > max_pieces:
            return counts, npc
        reps = ncut + 1
        pid = np.repeat(np.arange(x.size), reps)
        j = np.arange(tot) - np.repeat(np.cumsum(reps) - reps, reps)   # sub-index in piece
        # breakpoints in image x, ordered along the launch direction
        asc = a[pid] >= 0
        kint = np.where(asc, k0[pid] + j - 1, k1[pid] - j + 1)        # integer at the sub-piece's left end
        xl = np.where(j == 0, x[pid], kint.astype(float))
        s_l = np.where(j == 0, 0.0, (xl - x[pid]) / np.where(a[pid] != 0, a[pid], 1))
        # right end of each sub-piece in launch distance
        last = j == reps[pid] - 1
        s_r = np.empty(tot); s_r[:-1] = s_l[1:]; s_r[last] = L[pid[last]]
        u_n = u[pid] + s_l; L_n = s_r - s_l
        y_n = y[pid] + c[pid] * s_l
        a_n = a[pid]; c_n = c[pid]
        # cell of each sub-piece from its midpoint
        xm = xl + 0.5 * a_n * L_n
        i0 = np.mod(np.floor(xm).astype(np.int64), n)
        fp = dp[np.mod(i0 + 1, n)] - dp[i0]
        cell = np.floor(xm)
        fx = dp[i0] + fp * (xl - cell)
        y_n = y_n + fx
        x_n = xl + Tau * (y_n - row0)
        a2 = (1 + Tau * fp) * a_n + Tau * c_n
        c2 = fp * a_n + c_n
        # drop zero-length slivers from exact-integer endpoints
        keep = L_n > 0
        u, L, x, y, a, c = u_n[keep], L_n[keep], x_n[keep], y_n[keep], a2[keep], c2[keep]
        counts[N] = np.count_nonzero(a * np.roll(a, -1) < 0)
        npc[N] = x.size
    return counts, npc


# ------------------------------------------------------------------ new helpers
def slope_at(x, dp):
    """exact slope f = dp[i+1] - dp[i] of the piecewise-linear kick at x"""
    n = dp.size
    i0 = np.mod(np.floor(x).astype(np.int64), n)
    return dp[np.mod(i0 + 1, n)] - dp[i0]


def kick_slopes(dp):
    """the slope of every cell of one kick"""
    return np.roll(dp, -1) - dp


def lean_deg(a, b, c, d):
    """lean theta of the long axis of M (left singular vector u1), degrees from the
    x axis, in (-90, 90]: 0.5*atan2(2(ac+bd), (a^2+b^2)-(c^2+d^2))"""
    return np.degrees(0.5 * np.arctan2(2 * (a * c + b * d), (a * a + b * b) - (c * c + d * d)))


def rarefaction(a, c):
    """r = ln |M e_x| = ln sqrt(a^2 + c^2): stretching along a line launched along x"""
    return 0.5 * np.log(a * a + c * c)


def kick(st, dp):
    """the kick alone, in place: y += f(x), c += f*a, d += f*b (a, b unchanged).
    Returns the slope f at each point. Followed by drift(), this is step()."""
    x = st['x']
    n = dp.size
    xf = np.floor(x)
    i0 = np.mod(xf.astype(np.int64), n)
    d0 = dp[i0]
    fp = dp[(i0 + 1) % n] - d0
    st['y'] = st['y'] + d0 + fp * (x - xf)
    st['c'] = st['c'] + fp * st['a']
    st['d'] = st['d'] + fp * st['b']
    return fp


def drift(st, Tau, row0, u=1.0):
    """the drift (fraction u of it), in place: x += u*Tau*(y-row0), a += u*Tau*c, b += u*Tau*d"""
    st['x'] = st['x'] + u * Tau * (st['y'] - row0)
    st['a'] = st['a'] + u * Tau * st['c']
    st['b'] = st['b'] + u * Tau * st['d']
