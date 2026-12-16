%% paper3.m -- Paper 3: check every claim about the kick-drift map (MATLAB version)
%
% The MATLAB twin of Paper3/python (p3_core, p3_tests, p3_t5, p3_wave, p3_figs). Written from
% kick_drift_stage3.m and PAPER3_CLAUDE_CODE_PROMPT.md.
% Copied from it unchanged (end of this file): randpot1d_getFFT, randpot1d_four, s2_kicks,
% kd3_sigma, kd3_band_rows (without its picture print), kd3_find_branches, kd3_runs_of,
% kd3_clean, kd3_exact_line, kd3_searchsorted, the A7 functions (kd3_a7_fields,
% kd3_a7_table, kd3_a7_origins, kd3_a7_birth, kd3_main_width, kd3_km_core, kd3_km_median),
% kd3_pearson, kd3_spearman, kd3_rank, kd3_write_csv, kd3_csv_cell, kd3_palette, kd3_hex,
% kd3_tint, kd3_ramp, kd3_blues, kd3_steps, kd3_style, kd3_fig, kd3_fig_number, kd3_save.
% Everything new is a local function named p3_*.
%
% HOW TO RUN (from Paper3/matlab, or anywhere: the paths below follow this file)
%   1. P3.CHECK_RUN = true  (2 seeds, short runs, about 15-30 min): run paper3. It prints
%      PASS/FAIL for the section-2 checks, for every claim it can judge on a check run, and a
%      cross-check against the Python check run (Paper3/data/*_check_summary.json).
%   2. P3.CHECK_RUN = false (the full runs; several hours, see README.md): run paper3 again.
%   Results: Paper3/data/matlab/<test>[_check].mat, PASS/FAIL list p3_passfail[_check].txt,
%   run times p3_runtimes[_check].txt; figures: Paper3/figures/matlab (PNG, PDF, .fig) with
%   the CSV behind each figure in Paper3/data/matlab/csv.
%
% COORDINATES: x and y are 0-based pixels as in the Python version (x = 0 is the first
% column). MATLAB column = x + 1, MATLAB row = y + 1 (the kick dp(i0 + 1) at x = i0).
%
% No toolbox is needed (labelling, hole filling, percentiles and ranks are written out);
% parfor is used when P3.WORKERS > 0 and the Parallel Computing Toolbox is there.

clear;  clc;

%% ======================================================================== settings (P3.*)
P3.CHECK_RUN   = true;          % true: the check run (2 seeds, short runs); false: the full runs
P3.TESTS       = {'checks', 't1', 't2', 't3', 't4', 't7', 't5', 't6'};   % run these, in this order
P3.FIGURES     = true;          % draw and save the figures of every test that ran
P3.WORKERS     = 0;             % > 0: parfor over jobs (Parallel Computing Toolbox); 0: plain for
P3.FROM_SAVED  = false;         % true: skip the runs, load data/matlab/<test>.mat and only redraw

% folders (relative to this file)
P3.HERE    = fileparts(mfilename('fullpath'));
if isempty(P3.HERE), P3.HERE = pwd; end
P3.DATA    = fullfile(P3.HERE, '..', 'data', 'matlab');
P3.FIGS    = fullfile(P3.HERE, '..', 'figures', 'matlab');
P3.PY_DATA = fullfile(P3.HERE, '..', 'data');               % the Python results (cross-check)
P3.PY_REF  = fullfile(P3.HERE, 'p3_python_reference.mat');  % Python kicks for check 1

% the map (as kick_drift_stage3.m)
P3.COLS  = 1920;  P3.ROWS = 1920;  P3.TAU = 0.5;  P3.LC = 0.05;  P3.K0 = 0.025;  P3.K_STD = 0.50;
P3.LOW_CUTS     = [1.5 2 3];    % S3.LOW_CUTS: re-entry cutoffs
P3.ISLAND_RATIO = 20;           % island material: S(2N)/S(N) < 20

% T1  where the channels form
P3.T1.SEEDS = 0:19;  P3.T1.CYCLES = 400;  P3.T1.STEP = 2;  P3.T1.NLOW = 60;  P3.T1.CBAND = 60;
P3.T1.FOUND_PX = 30;  P3.T1.LOW_PX = 60;  P3.T1.SHARE_E_PX = 300;
% T2  how many channels
P3.T2.NSEED = 200;  P3.T2.G = [0.25 0.5 1 2 3 4 5 6 8 10 12];  P3.T2.LCS = [0.025 0.05 0.1];
P3.T2.GB = [0.5 1 2 3 4 6 8];  P3.T2.B_SEEDS = 0:9;  P3.T2.B_CYCLES = 400;
P3.T2.DIAG_NSEED = 2000;        % script kick against a Gaussian kick with the same spectrum
% T3  what S <= 2 misses
P3.T3.NSEED = 10;  P3.T3.CQ = 1000;  P3.T3.CA = 100;
P3.T3.REC = [20 60 100 200 250 400 500 1000];  P3.T3.SNAP = [5 10 20 30 40];  P3.T3.AHEAD = [1 3 5 10];
% T4  how often the medium must repeat (M = 0 means the fresh kick, M = infinity)
P3.T4.M = [1 2 3 4 5 6 8 10 12 16 0];  P3.T4.SEEDS_G1 = 0:19;  P3.T4.SEEDS_G2 = 0:9;  P3.T4.CYCLES = 400;
P3.T4.BOOT = 2000;  P3.T4.PRODUCTS = 2e6;
% T7  the rate against the stretching rate
P3.T7.M = [1 2 3 4 5 6 8 10 0];  P3.T7.SEEDS = 0:9;  P3.T7.G = [0.5 0.75 1 1.5 2 3];  P3.T7.LCS = [0.025 0.1];
% T5  branch lifetime against stretch at birth
P3.T5.NSEED = 10;  P3.T5.CYCLES = 40;  P3.T5.BOOT = 2000;
P3.T5.WIN = [0 3; 3 5; 5 8; 8 12; 12 20; 20 40];  P3.T5.SBINS = [1 1.5 2 3 5 10 Inf];
% T6  waves
P3.T6.CYCLES = 200;  P3.T6.SEEDS = 0:4;  P3.T6.HBARS = [10 20 40 80];  P3.T6.SUB = 32;  P3.T6.SX = 20;
P3.T6.NRAY = 20000;

% Stage 3 settings the copied functions read (S3.* of kick_drift_stage3.m)
S3.NSUB = 20;  S3.WIDTHS = 4;  S3.THRESHOLDS = 2;  S3.MINLIFE = 1;  S3.DX = 0.5;  S3.DY = 2;
S3.LOW_CUTS = P3.LOW_CUTS;  S3.MAX_PIECES = 8e6;  S3.MINPX = 1;  S3.CAUSTIC_EVERY = 5;
S3.LAG_DENS = 2;  S3.A7_BIRTH_WINDOW = 0.25;  S3.A7_COHORTS = [0 2; 2 6; 6 12; 12 24; 24 40];
% figures (kd3_style, kd3_fig, kd3_save)
S3.FIG_W = 760;  S3.FIG_H = 520;  S3.DPI = 200;  S3.DOCK = false;  S3.SAVE = true;  S3.SAVE_FIG = true;
S3.KEEP_OPEN = false;  S3.FOLDER = P3.FIGS;
STYLE.BRIGHT_MAP = 'blues';

%% ======================================================================== the check run
if P3.CHECK_RUN
    P3.T1.SEEDS = 0:1;  P3.T1.CYCLES = 100;
    P3.T2.NSEED = 20;  P3.T2.B_SEEDS = 0:1;  P3.T2.B_CYCLES = 100;  P3.T2.DIAG_NSEED = 200;
    P3.T3.NSEED = 2;  P3.T3.CQ = 400;  P3.T3.CA = 60;
    P3.T4.M = [1 2 4 0];  P3.T4.SEEDS_G1 = 0:1;  P3.T4.SEEDS_G2 = 0:1;  P3.T4.CYCLES = 100;
    P3.T4.BOOT = 200;  P3.T4.PRODUCTS = 2e5;
    P3.T7.M = [1 2 4 0];  P3.T7.SEEDS = 0:1;
    P3.T5.NSEED = 2;  P3.T5.CYCLES = 20;  P3.T5.BOOT = 200;
    P3.T6.CYCLES = 60;  P3.T6.SEEDS = 0;  P3.T6.HBARS = [20 80];
end
P3.TAG = '';  if P3.CHECK_RUN, P3.TAG = '_check'; end

%% ======================================================================== run
if ~isfolder(P3.DATA), mkdir(P3.DATA); end
if ~isfolder(fullfile(P3.DATA, 'csv')), mkdir(fullfile(P3.DATA, 'csv')); end
if ~isfolder(P3.FIGS), mkdir(P3.FIGS); end
kd3_style(STYLE);
ph = p3_physics(P3, S3);
p3_log('reset', P3);
fprintf('Paper 3 (MATLAB), %s; tests: %s\n', p3_if(P3.CHECK_RUN, 'CHECK RUN', 'full runs'), strjoin(P3.TESTS, ' '));
RT = struct();
R = struct();
for i = 1:numel(P3.TESTS)
    w = P3.TESTS{i};
    fn = fullfile(P3.DATA, [upper(w) P3.TAG '.mat']);
    t = tic;
    if P3.FROM_SAVED && isfile(fn)
        L = load(fn);  R.(w) = L.out;
    else
        R.(w) = feval(['p3_' w], P3, S3, ph);
        out = R.(w); %#ok<NASGU>
        save(fn, 'out', '-v7');
        RT.(w) = toc(t);
        fprintf('%s: %.1f min\n', w, RT.(w) / 60);
    end
    if P3.FIGURES && ~strcmp(w, 'checks')
        try
            feval(['p3_figs_' w], R.(w), P3, S3, ph);
        catch err
            fprintf('figures of %s failed: %s\n', w, err.message);
        end
    end
end
p3_log('write', P3);
fid = fopen(fullfile(P3.DATA, ['p3_runtimes' P3.TAG '.txt']), 'a');
f = fieldnames(RT);
for i = 1:numel(f), fprintf(fid, '%s %s: %.1f s\n', datestr(now, 31), f{i}, RT.(f{i})); end %#ok<TNOW1,DATST>
fclose(fid);
fprintf('Done. PASS/FAIL list: %s\n', fullfile(P3.DATA, ['p3_passfail' P3.TAG '.txt']));

function v = p3_if(c, a, b)
if c, v = a; else, v = b; end
end

%% ======================================================================== p3 core
% The map, its kicks, the stretch S, the stable points, labelling and small statistics.
% Mirrors Paper3/python/p3_core.py line by line where it can.

function ph = p3_physics(P3, S3)
% the constants of kick_drift_stage3.m and the spectral filter of the default kick
ph.cols = P3.COLS;  ph.rows = P3.ROWS;  ph.row0 = P3.ROWS / 2;  ph.Tau = P3.TAU;
ph.lc = P3.LC;  ph.K = P3.K0 * P3.ROWS;  ph.K_STD = P3.K_STD;
ph.nJit = numel(6:12:P3.ROWS - 1) * numel(6:12:P3.COLS - 1);      % 25,600 dots
ph.PY = P3.COLS / P3.TAU;                                          % 3840 px: the period in y
ph.cf_x = p3_cf(ph, P3.LC);
ph.bands = kd3_band_rows(40, P3.ROWS, []);
ph.NSUB = S3.NSUB;
ph.LN20 = log(P3.ISLAND_RATIO);
ph.cuts = P3.LOW_CUTS;
end

function cf = p3_cf(ph, lc)
% randpot1d_getFFT(c_x), c = exp(-x^2/lc^2) on linspace(-0.5, 0.5, cols), as the script
xg = linspace(-0.5, 0.5, ph.cols);
cf = randpot1d_getFFT(exp(-(xg.^2) / lc^2));
end

function kk = p3_kicks(ph, mode, seed, C, g, lc, K, M)
% Kicks of cycles 1..C as a cell of column vectors (s2_kicks order). g scales every kick;
% lc, K the correlation length and amplitude; mode 'repeat': the first M annealed kicks
% repeated (M = 1 is the quenched run).
if nargin < 5 || isempty(g), g = 1; end
if nargin < 6 || isempty(lc), lc = ph.lc; end
if nargin < 7 || isempty(K), K = ph.K; end
if lc == ph.lc, cf = ph.cf_x; else, cf = p3_cf(ph, lc); end
switch mode
    case 'repeat'
        base = s2_kicks('annealed', seed, M, K, cf, ph.K_STD, ph.Tau, ph.cols, ph.nJit);
        kk = base(mod(0:C - 1, M) + 1);
    otherwise
        kk = s2_kicks(mode, seed, C, K, cf, ph.K_STD, ph.Tau, ph.cols, ph.nJit);
end
if g ~= 1
    for i = 1:numel(kk), kk{i} = g * kk{i}; end
end
end

function r = p3_a_rms(dp, Tau)
% rms of Tau * f' (first differences, periodic)
dp = dp(:);
r = sqrt(mean((Tau * (circshift(dp, -1) - dp)).^2));
end

function [x, y, sh] = p3_grid(ph, step, off)
% tracers every step px over the frame, x fastest; sh = [ny nx]
if nargin < 3, off = 0; end
xs = (0:step:ph.cols - 1) + off;  ys = (0:step:ph.rows - 1) + off;
[X, Y] = meshgrid(xs, ys);
x = reshape(X.', [], 1);  y = reshape(Y.', [], 1);
sh = [numel(ys) numel(xs)];
end

function m = p3_mask(v, sh)
% parcels (x fastest) -> ny x nx picture
m = reshape(v, sh(2), sh(1)).';
end

function st = p3_state(x, y)
n = numel(x);
st = struct('x', double(x(:)), 'y', double(y(:)), 'a', ones(n, 1), 'b', zeros(n, 1), ...
            'c', zeros(n, 1), 'd', ones(n, 1), 'L', zeros(n, 1));
end

function st = p3_step(st, dp, ph)
% one cycle: the kick, then the drift (bandfig_map_step); M updated with the step Jacobian
n = numel(dp);
xf = floor(st.x);
i0 = mod(xf, n);
d0 = dp(i0 + 1);
fp = dp(mod(i0 + 1, n) + 1) - d0;
st.y = st.y + d0 + fp .* (st.x - xf);
st.c = st.c + fp .* st.a;
st.d = st.d + fp .* st.b;
st.a = st.a + ph.Tau * st.c;
st.b = st.b + ph.Tau * st.d;
st.x = st.x + ph.Tau * (st.y - ph.row0);
end

function st = p3_renorm(st)
% scale M down where an entry exceeds 1e150; L keeps the log of the scale
m = max(max(abs(st.a), abs(st.b)), max(abs(st.c), abs(st.d)));
k = m > 1e150;
if any(k)
    s = m(k);
    st.a(k) = st.a(k) ./ s;  st.b(k) = st.b(k) ./ s;  st.c(k) = st.c(k) ./ s;  st.d(k) = st.d(k) ./ s;
    st.L(k) = st.L(k) + log(s);
end
end

function l = p3_lnS(st)
% ln S; rows with L > 0 were scaled by exp(-L), where sigma_max = sqrt(t) to double precision
t = st.a.^2 + st.b.^2 + st.c.^2 + st.d.^2;
l = log((sqrt(t + 2) + sqrt(max(t - 2, 0))) / 2);
k = st.L > 0;
if any(k), l(k) = st.L(k) + 0.5 * log(t(k)); end
end

function o = p3_run_tracers(kk, x, y, ph, rec, hist_upto, pos)
% Step parcels (x, y) through the kicks kk. o.lnS{N + 1}: ln S at each cycle N in rec;
% o.hist (single, parcels x cycles 0..hist_upto); o.pos{N + 1} = [x y] at each N in pos;
% o.ple(i, N + 1): share with S <= cuts(i) at every cycle.
if nargin < 5, rec = []; end
if nargin < 6 || isempty(hist_upto), hist_upto = -1; end
if nargin < 7, pos = []; end
C = numel(kk);
st = p3_state(x, y);
n = numel(st.x);
lc = log(ph.cuts(:));
o = struct('lnS', {cell(1, C + 1)}, 'pos', {cell(1, C + 1)}, 'ple', zeros(numel(lc), C + 1), 'hist', []);
o.ple(:, 1) = 1;
if hist_upto >= 0, o.hist = zeros(n, hist_upto + 1, 'single'); end
if any(rec == 0), o.lnS{1} = zeros(n, 1); end
if any(pos == 0), o.pos{1} = [st.x st.y]; end
for N = 1:C
    st = p3_step(st, kk{N}, ph);
    if mod(N, 20) == 0, st = p3_renorm(st); end
    l = p3_lnS(st);
    for i = 1:numel(lc), o.ple(i, N + 1) = mean(l <= lc(i)); end
    if N <= hist_upto, o.hist(:, N + 1) = l; end
    if any(rec == N), o.lnS{N + 1} = l; end
    if any(pos == N), o.pos{N + 1} = [st.x st.y]; end
end
end

% ------------------------------------------------------------------------- stable points
function [xs, fp, down] = p3_zero_crossings(dp)
% every cell i -> i + 1 (with the wrap 1919 -> 0) where the piecewise-linear dp changes sign:
% x* (0-based px), slope f' = dp(i + 1) - dp(i), down = f' < 0
dp = dp(:);  n = numel(dp);
d1 = circshift(dp, -1);
cross = (dp > 0) ~= (d1 > 0);
i = find(cross);
fp = d1(i) - dp(i);
xs = mod((i - 1) + dp(i) ./ (dp(i) - d1(i)), n);
down = fp < 0;
end

function [xs, a_st, xu, a_un, ndown] = p3_stable_points(dp, Tau)
% stable points of the repeated kick on y = row0: downhill crossings with -4 < Tau f' < 0
[x0, fp, down] = p3_zero_crossings(dp);
a = Tau * fp;
st = down & a > -4 & a < 0;
xs = x0(st);  a_st = a(st);  xu = x0(~st);  a_un = a(~st);  ndown = nnz(down);
end

function r = p3_rotation(a)
r = acos((2 + a) / 2) / (2 * pi);
end

function d = p3_pdist(x, y, xs, ph, ys)
% distance to (xs, ys), x periodic over cols and y over 3840 px
if nargin < 5, ys = ph.row0; end
dx = mod(x - xs + ph.cols / 2, ph.cols) - ph.cols / 2;
dy = mod(y - ys + ph.PY / 2, ph.PY) - ph.PY / 2;
d = hypot(dx, dy);
end

% ------------------------------------------------------------------------- labelling
function [lab, n] = p3_label(mask, conn, periodic)
% Connected regions of a logical ny x nx picture, run-length labelling and union-find, no
% toolbox. conn: 8 or 4; periodic: join the right and left columns (x periodic). Regions are
% numbered by their first pixel in row-major order (row, then column), 1..n.
if nargin < 2, conn = 8; end
if nargin < 3, periodic = true; end
[ny, nx] = size(mask);
lab = zeros(ny, nx);  n = 0;
D = diff([false(ny, 1), logical(mask), false(ny, 1)], 1, 2);
[sx, sr] = find(D.' == 1);                  % run starts (column, row), ordered by row then column
[ex, ~] = find(D.' == -1);
if isempty(sx), return; end
ex = ex - 1;
nr = numel(sx);
cnt = accumarray(sr, 1, [ny 1]);
first = cumsum([1; cnt(1:end - 1)]);
g = double(conn == 8);
E = cell(ny + 3, 1);
for t = 1:ny - 1
    if cnt(t) == 0 || cnt(t + 1) == 0, continue; end
    ia = first(t) + (0:cnt(t) - 1).';
    ib = first(t + 1) + (0:cnt(t + 1) - 1).';
    ov = (sx(ib).' <= ex(ia) + g) & (sx(ia) <= ex(ib).' + g);
    [i, j] = find(ov);
    E{t} = [ia(i(:)), ib(j(:))];              % (:): find on a 1-row ov returns rows
end
if periodic
    iE = find(ex == nx);  iS = find(sx == 1);
    if ~isempty(iE) && ~isempty(iS)
        sAt = zeros(ny, 1);  sAt(sr(iS)) = iS;
        dts = 0;  if conn == 8, dts = -1:1; end
        for dt = dts
            t2 = sr(iE) + dt;
            ok = t2 >= 1 & t2 <= ny;
            ok(ok) = sAt(t2(ok)) > 0;
            E{ny + 2 + dt} = [iE(ok), sAt(t2(ok))];
        end
    end
end
E = vertcat(E{:});
comp = p3_union(nr, E);
[~, ~, id] = unique(comp);                    % roots are the smallest run index: raster order
n = max(id);
Dl = accumarray([sr, sx; sr, ex + 1], [id; -id], [ny, nx + 1]);
lab = cumsum(Dl, 2);
lab = lab(:, 1:nx);
end

function comp = p3_union(nr, E)
% connected components of nr nodes joined by the edges E (two columns): every node gets the
% smallest node index of its component (hooking and pointer jumping)
comp = (1:nr).';
if isempty(E), return; end
E = double(E);
while true
    old = comp;
    r1 = comp(E(:, 1));  r2 = comp(E(:, 2));
    m = min(r1, r2);
    comp = min(comp, accumarray([E(:, 1); E(:, 2); r1; r2], [m; m; m; m], [nr 1], @min, Inf));
    while true
        c2 = comp(comp);
        if isequal(c2, comp), break; end
        comp = c2;
    end
    if isequal(comp, old), break; end
end
end

function f = p3_fill_holes(m)
% binary_fill_holes: background pixels not 4-connected to the picture's edge become region
bg = ~m;
[lb, nb] = p3_label(bg, 4, false);
if nb == 0, f = m; return; end
edge = unique([lb(1, :), lb(end, :), lb(:, 1).', lb(:, end).']);
edge = edge(edge > 0);
outside = false(nb + 1, 1);  outside(edge + 1) = true;
f = m | (lb > 0 & ~outside(lb + 1));
end

function e = p3_encloses(m, row, cols)
% region m (periodic in x), with its holes filled, covers a cell (row, c) for c in cols
% (1-based); tiled three times in x so a ring across the seam fills
e = false;
if isempty(cols), return; end
nx = size(m, 2);
f = p3_fill_holes([m, m, m]);
f = f(:, nx + 1:2 * nx);
e = any(f(row, cols)) || any(m(row, cols));
end

% ------------------------------------------------------------------------- statistics
function s = p3_se(v, dim)
% standard error over the finite values (n - 1); NaN with fewer than two
if nargin < 2
    v = v(isfinite(v));
    if numel(v) < 2, s = NaN; else, s = std(v) / sqrt(numel(v)); end
    return;
end
if dim == 2, v = v.'; end
s = NaN(1, size(v, 2));
for j = 1:size(v, 2), s(j) = p3_se(v(:, j)); end
if dim == 2, s = s.'; end
end

function [m, s] = p3_mean_se(v)
v = double(v(:));
f = v(isfinite(v));
if isempty(f), m = NaN; else, m = mean(f); end
s = p3_se(f);
end

function m = p3_nanmean(v, dim)
if nargin < 2, v = v(:); dim = 1; end
k = isfinite(v);  v(~k) = 0;
m = sum(v, dim) ./ sum(k, dim);
end

function q = p3_pctile(v, p)
% numpy.percentile (linear interpolation) of the finite values
v = sort(v(isfinite(v)));
q = NaN(size(p));
if isempty(v), return; end
n = numel(v);
for i = 1:numel(p)
    h = (n - 1) * p(i) / 100;
    lo = floor(h);  hi = min(lo + 1, n - 1);
    q(i) = v(lo + 1) + (h - lo) * (v(hi + 1) - v(lo + 1));
end
end

function r = p3_spearman(u, v)
k = isfinite(u(:)) & isfinite(v(:));
if nnz(k) < 3, r = NaN; return; end
u = u(:);  v = v(:);
r = kd3_spearman(u(k), v(k));
end

function c = p3_polyfit_w(x, y, w)
% straight line y = c(1) x + c(2) by least squares with weights w on the squared residuals
X = [x(:), ones(numel(x), 1)];
W = w(:);
c = ((X .* W).' * X) \ ((X .* W).' * y(:));
end

% ------------------------------------------------------------------------- logging
function p3_log(what, varargin)
% p3_log('reset', P3); p3_log('pass', name, ok, detail); p3_log('info', text);
% p3_log('write', P3): the PASS/FAIL list to data/matlab/p3_passfail[_check].txt
persistent L
switch what
    case 'reset'
        L = {};
    case 'pass'
        [name, ok, detail] = varargin{:};
        if isnan(ok), w = 'n/a '; elseif ok, w = 'PASS'; else, w = 'FAIL'; end
        s = sprintf('%s  %s: %s', w, name, detail);
        fprintf('%s\n', s);
        L{end + 1} = s;
    case 'info'
        s = sprintf('      %s', varargin{1});
        fprintf('%s\n', s);
        L{end + 1} = s;
    case 'write'
        P3 = varargin{1};
        fid = fopen(fullfile(P3.DATA, ['p3_passfail' P3.TAG '.txt']), 'w');
        fprintf(fid, '%s\n', L{:});
        fclose(fid);
end
end

function S = p3_py(P3, test)
% the Python summary of the same run (check or full), [] if it is not there
S = [];
f = fullfile(P3.PY_DATA, [upper(test) P3.TAG '_summary.json']);
if isfile(f)
    % Python writes NaN and Infinity as bare words, which jsondecode refuses: make them null
    % (jsondecode turns null in a number array into NaN)
    t = regexprep(fileread(f), '(?<![A-Za-z"])(-?Infinity|NaN)(?![A-Za-z"])', 'null');
    try, S = jsondecode(t); catch, S = []; end
end
end

function p3_cross(name, mval, pval, tol)
% MATLAB against Python: |difference| <= tol (absolute), logged as PASS/FAIL
if isempty(pval) || all(isnan(double(pval(:))))
    p3_log('pass', ['MATLAB = Python: ' name], NaN, 'no Python value of this run');
    return;
end
mval = double(mval(:));  pval = double(pval(:));
if numel(mval) ~= numel(pval)
    p3_log('pass', ['MATLAB = Python: ' name], false, sprintf('%d values against %d', numel(mval), numel(pval)));
    return;
end
d = max(abs(mval - pval));
p3_log('pass', ['MATLAB = Python: ' name], d <= tol, sprintf('MATLAB %s, Python %s, max |difference| %.3g (allowed %.3g)', ...
       mat2str(mval.', 5), mat2str(pval.', 5), d, tol));
end

function v = p3_jget(S, varargin)
% a field of a jsondecode struct by its JSON key (numbers as keys become x60, x1_5, ...)
v = [];
for i = 1:numel(varargin)
    k = varargin{i};
    if isnumeric(k), k = strrep(sprintf('x%g', k), '.', '_'); end
    if isstruct(S) && isfield(S, k)
        S = S.(k);
    elseif isstruct(S) && isfield(S, ['x' k])
        S = S.(['x' k]);
    else
        return;
    end
end
v = S;
end

function out = p3_map(fn, jobs, label, P3)
% run fn(job) for every job (cell), parfor with P3.WORKERS > 0
out = cell(size(jobs));
t = tic;
if P3.WORKERS > 0
    parfor i = 1:numel(jobs)
        out{i} = fn(jobs{i}); %#ok<PFBNS>
    end
else
    for i = 1:numel(jobs)
        out{i} = fn(jobs{i});
        if mod(i, max(1, floor(numel(jobs) / 10))) == 0 || i == numel(jobs)
            fprintf('  %s: %d/%d jobs, %.0f s\n', label, i, numel(jobs), toc(t));
        end
    end
end
end

%% ======================================================================== section 2 checks
function out = p3_checks(P3, S3, ph) %#ok<INUSL>
out = struct();
% 1a the stream
rng(0, 'twister');  r3 = rand(1, 3);
p3_log('pass', '1a stream rng(0,''twister'')', max(abs(r3 - [0.8147236863931789 0.9057919370756192 0.1269868162935061])) < 1e-15, ...
       sprintf('first three uniforms %.10f %.10f %.10f', r3));
% 1b, 1c kicks against the Python kicks (seeds 0-4, 3 modes, cycles 1, 2, 30, 60)
if isfile(P3.PY_REF)
    R = load(P3.PY_REF);
    modes = {'annealed', 'quenched', 'cosine'};
    cyc = double(R.cycles(:)).';
    mx = 0;  mx2 = 0;
    cfp = complex(double(R.cf_x_python(:)).', 0);
    for s = 0:4
        for m = 1:3
            kk = s2_kicks(modes{m}, s, 60, ph.K, ph.cf_x, ph.K_STD, ph.Tau, ph.cols, ph.nJit);
            k2 = s2_kicks(modes{m}, s, 60, ph.K, cfp, ph.K_STD, ph.Tau, ph.cols, ph.nJit);
            for c = 1:numel(cyc)
                ref = squeeze(double(R.kicks(s + 1, m, c, :)));
                mx = max(mx, max(abs(kk{cyc(c)} - ref)));
                mx2 = max(mx2, max(abs(k2{cyc(c)} - ref)));
            end
        end
    end
    dcf = max(abs(abs(ph.cf_x(:)) - double(R.cf_x_python(:))));
    p3_log('pass', '1b MATLAB kicks = Python kicks, seeds 0-4, 3 modes, cycles 1/2/30/60, < 1e-10 px', mx < 1e-10, ...
           sprintf('max |difference| %.2e px; the filter cf_x differs by %.1e between the FFT libraries', mx, dcf));
    p3_log('pass', '1c the same with the Python filter cf_x (transcription only), < 1e-10 px', mx2 < 1e-10, sprintf('max |difference| %.2e px', mx2));
    out.kick_diff = mx;  out.kick_diff_same_filter = mx2;  out.cf_diff = dcf;
else
    p3_log('pass', '1b MATLAB kicks = Python kicks', NaN, ['no ' P3.PY_REF]);
end
% 2, 3 S and det on 1000 random tracers at cycle 30
rng(12345, 'twister');
x = rand(1000, 1) * ph.cols;  y = rand(1000, 1) * ph.rows;
st = p3_state(x, y);
kk = p3_kicks(ph, 'annealed', 0, 30);
for N = 1:30, st = p3_step(st, kk{N}, ph); end
S = kd3_sigma(st.a, st.b, st.c, st.d);
Ssvd = zeros(1000, 1);
for i = 1:1000, Ssvd(i) = max(svd([st.a(i) st.b(i); st.c(i) st.d(i)])); end
rel = abs(S - Ssvd) ./ Ssvd;
p3_log('pass', '2 S closed form = svd, 1000 random tracers, cycle 30, rel. diff < 1e-9', max(rel) < 1e-9, ...
       sprintf('max rel. difference %.1e (S from %.2f to %.3g)', max(rel), min(S), max(S)));
dt = st.a .* st.d - st.b .* st.c;
bound = 30 * eps * (st.a.^2 + st.b.^2 + st.c.^2 + st.d.^2);
p3_log('pass', '3 det M = 1 to 1e-9 at cycle 30', max(abs(dt - 1)) < 1e-9, ...
       sprintf('max |det - 1| = %.1e; %d of 1000 above 1e-9; all within 30 eps |M|^2 (round-off): %d', ...
               max(abs(dt - 1)), nnz(abs(dt - 1) > 1e-9), all(abs(dt - 1) <= bound)));
k = S < 1000;
p3_log('pass', '3b det M = 1 to 1e-9 where S < 1000, and within 30 eps |M|^2 everywhere', ...
       max(abs(dt(k) - 1)) < 1e-9 && all(abs(dt - 1) <= bound), sprintf('max |det - 1| = %.1e over %d tracers', max(abs(dt(k) - 1)), nnz(k)));
% 4 P(S <= 2), seed 0 annealed, 4-px grid, cycles 5, 10, 13
[x4, y4] = p3_grid(ph, 4);
o = p3_run_tracers(p3_kicks(ph, 'annealed', 0, 13), x4, y4, ph, [5 10 13]);
ref = [0.25003 0.08816 0.05476];       % the script's own run (Octave, MATLAB stream), 5 digits
if isfile(P3.PY_REF), R = load(P3.PY_REF); if isfield(R, 'ple_seed0_4px'), ref = double(R.ple_seed0_4px(:)).'; end, end
pm = [mean(o.lnS{6} <= log(2)), mean(o.lnS{11} <= log(2)), mean(o.lnS{14} <= log(2))];
p3_log('pass', '4 seed-0 annealed P(S <= 2), 4-px grid, cycles 5/10/13 = the script''s run', all(abs(pm - ref) <= 5e-5), ...
       sprintf('MATLAB %.5f %.5f %.5f; script %.5f %.5f %.5f', pm, ref));
ar = p3_a_rms(kk{1}, ph.Tau);
p3_log('pass', '5 a_rms of the seed-0 kick = 0.3704 +- 0.0005', abs(ar - 0.3704) <= 0.0005, sprintf('a_rms = %.5f', ar));
p3_log('pass', '6 coordinates', true, 'x, y are 0-based px; MATLAB column = x + 1, MATLAB row = y + 1');
out.S_rel = max(rel);  out.det = max(abs(dt - 1));  out.P_le_2 = pm;  out.a_rms = ar;
end

%% ======================================================================== T1
function [out, R] = p3_island_ranges(row, step, xs, ph, radius)
% runs of island cells on the grid row y = row0 (x periodic); for each x* the run that holds
% it or lies within radius px: [lo hi] in px (edges at +- step / 2), else NaN
if nargin < 5, radius = 30; end
out = NaN(numel(xs), 2);  R = zeros(0, 2);
row = logical(row(:));
if ~any(row), return; end
[st, ln] = kd3_runs_of(row);
keep = row(st);
st = st(keep);  ln = ln(keep);
R = [(st - 1) * step - step / 2, (st - 1 + ln - 1) * step + step / 2];
for i = 1:numel(xs)
    c = 0.5 * (R(:, 1) + R(:, 2));  half = 0.5 * (R(:, 2) - R(:, 1));
    dd = abs(mod(xs(i) - c + ph.cols / 2, ph.cols) - ph.cols / 2) - half;
    [bd, j] = min(dd);
    if bd <= radius, out(i, :) = R(j, :); end
end
end

function m = p3_in_ranges(x, ranges, cols)
% x inside any [lo hi] range, periodic over cols
x = mod(x, cols);
m = false(size(x));
for i = 1:size(ranges, 1)
    if ~isfinite(ranges(i, 1)), continue; end
    m = m | mod(x - ranges(i, 1), cols) <= ranges(i, 2) - ranges(i, 1);
end
end

function c = p3_range_cover(ranges, cols)
xx = ((0:cols * 4 - 1) + 0.5) / 4;
c = mean(p3_in_ranges(xx, ranges, cols));
end

function o = p3_t1_job(j, ph)
seed = j.seed;  step = j.step;  C = j.C;  w = j.windows;  Nl = j.Nlow;
kk = p3_kicks(ph, 'quenched', seed, C);
dp = kk{1};
[xs, a_st, xu, a_un, ndown] = p3_stable_points(dp, ph.Tau);
[x, y, sh] = p3_grid(ph, step);
ot = p3_run_tracers(kk, x, y, ph, unique([Nl, w(1), w(2), floor(w(1) / 2)]), [], [Nl, w(2)]);
isl = (ot.lnS{w(2) + 1} - ot.lnS{w(1) + 1}) < ph.LN20;
isl100 = (ot.lnS{w(1) + 1} - ot.lnS{floor(w(1) / 2) + 1}) < ph.LN20;
low = ot.lnS{Nl + 1} <= log(2);
xN = ot.pos{w(2) + 1}(:, 1);  yN = ot.pos{w(2) + 1}(:, 2);
xl = ot.pos{Nl + 1}(:, 1);  yl = ot.pos{Nl + 1}(:, 2);
ns = numel(xs);
found_b = false(ns, 1);  found_c = false(ns, 1);  dmin_st = Inf(ns, 1);
for i = 1:ns
    if any(isl), d = p3_pdist(xN(isl), yN(isl), xs(i), ph); found_b(i) = any(d <= 30); dmin_st(i) = min(d); end
    if any(low), found_c(i) = any(p3_pdist(xl(low), yl(low), xs(i), ph) <= 60); end
end
near_un = false(numel(xu), 1);  dmin_un = Inf(numel(xu), 1);
for i = 1:numel(xu)
    if any(isl), d = p3_pdist(xN(isl), yN(isl), xu(i), ph); near_un(i) = any(d <= 30); dmin_un(i) = min(d); end
end
share_e = NaN;
if any(low) && ns
    dm = Inf(nnz(low), 1);
    for i = 1:ns, dm = min(dm, p3_pdist(xl(low), yl(low), xs(i), ph)); end
    share_e = mean(dm <= 300);
end
mask = p3_mask(isl, sh);
r0 = round(ph.row0 / step) + 1;                       % 1-based grid row of y = row0
ranges = p3_island_ranges(mask(r0, :), step, xs, ph);
[lab, nreg] = p3_label(mask, 8, true);
area = accumarray(lab(lab > 0), 1, [nreg 1]) * step^2;
cross = unique(lab(r0, lab(r0, :) > 0));
gx0 = (0:sh(2) - 1) * step;                           % x of the grid columns
pred = [];
for i = 1:ns
    if isfinite(ranges(i, 1))
        cols = find(p3_in_ranges(gx0, ranges(i, :), ph.cols));
        v = lab(r0, cols);  pred = union(pred, unique(v(v > 0)));
    end
end
xcell = mod(round(xs / step), sh(2)) + 1;
ring = [];
for r = cross(:).'
    if ~ismember(r, pred) && p3_encloses(lab == r, r0, xcell), ring(end + 1) = r; end %#ok<AGROW>
end
pred = union(pred, ring);
unpred = setdiff(cross, pred);
uinfo = struct('seed', {}, 'area', {}, 'x', {}, 'dist_unstable', {}, 'dist_stable', {}, 'y_range', {});
for r = unpred(:).'
    cols = find(lab(r0, :) == r) - 1;
    xc = mod(angle(mean(exp(2i * pi * cols * step / ph.cols))) / (2 * pi) * ph.cols, ph.cols);
    [rr, ~] = find(lab == r);
    uinfo(end + 1) = struct('seed', seed, 'area', area(r), 'x', xc, ...
        'dist_unstable', p3_min_or_nan(abs(mod(xu - xc + 960, 1920) - 960)), ...
        'dist_stable', p3_min_or_nan(abs(mod(xs - xc + 960, 1920) - 960)), ...
        'y_range', [(min(rr) - 1) * step, (max(rr) - 1) * step]); %#ok<AGROW>
end
area_st = NaN(ns, 1);
for i = 1:ns
    if isfinite(ranges(i, 1))
        cols = find(p3_in_ranges(gx0, ranges(i, :), ph.cols));
        v = unique(lab(r0, cols));  v = v(v > 0);
        area_st(i) = sum(area(v));
    end
end
% (d) the current x-y picture at cycle w(2): island parcels on the 2-px grid by where they are
ncx = ph.cols / 2;
cx = floor(mod(xN(isl), ph.cols) / 2);  cy = floor(yN(isl) / 2);
in = cy >= 0 & cy < ncx;
occ = false(ncx, ncx);  occ(sub2ind([ncx ncx], cy(in) + 1, cx(in) + 1)) = true;
[labc, nregc] = p3_label(occ, 8, true);
cnt = accumarray(labc(sub2ind([ncx ncx], cy(in) + 1, cx(in) + 1)), 1, [max(nregc, 1) 1]) * step^2;
rr0 = floor(ph.row0 / 2) + 1;                         % 1-based cell row starting at y = row0
crossc = unique([labc(rr0 - 1, :), labc(rr0, :)]);  crossc = crossc(crossc > 0);
gx = ((0:ncx - 1) + 0.5) * 2;
predc = [];
for i = 1:ns
    dxg = abs(mod(gx - xs(i) + 960, 1920) - 960);
    cols = find(dxg <= 5);
    for rr = rr0 - 3:rr0 + 2
        dyy = abs((rr - 1 + 0.5) * 2 - ph.row0);
        for c = cols
            if hypot(dxg(c), dyy) <= 4 + 1.42 && labc(rr, c) > 0, predc = union(predc, labc(rr, c)); end
        end
    end
end
xcellc = mod(floor(xs / 2), ncx) + 1;
ringc = [];
for r = crossc(:).'
    if ~ismember(r, predc) && (p3_encloses(labc == r, rr0, xcellc) || p3_encloses(labc == r, rr0 - 1, xcellc))
        ringc(end + 1) = r; %#ok<AGROW>
    end
end
predc = union(predc, ringc);
unpc = struct('seed', {}, 'area', {}, 'cells', {}, 'x', {}, 'dist_stable', {}, 'dist_unstable', {}, 'y_range', {});
for r = crossc(:).'
    if ismember(r, predc), continue; end
    [rr, ~] = find(labc == r);
    on = find(labc(rr0 - 1, :) == r | labc(rr0, :) == r);
    xc = mod(angle(mean(exp(2i * pi * gx(on) / ph.cols))) / (2 * pi) * ph.cols, ph.cols);
    unpc(end + 1) = struct('seed', seed, 'area', cnt(r), 'cells', numel(rr), 'x', xc, ...
        'dist_stable', p3_min_or_nan(abs(mod(xs - xc + 960, 1920) - 960)), ...
        'dist_unstable', p3_min_or_nan(abs(mod(xu - xc + 960, 1920) - 960)), ...
        'y_range', [(min(rr) - 1) * 2, (max(rr) - 1) * 2 + 2]); %#ok<AGROW>
end
o = struct('seed', seed, 'xs', xs, 'a_st', a_st, 'xu', xu, 'a_un', a_un, 'ndown', ndown, ...
           'found_b', found_b, 'found_c', found_c, 'near_unstable', near_un, 'dmin_st', dmin_st, 'dmin_un', dmin_un, ...
           'share', mean(isl), 'share_100', mean(isl100), 'share_e', share_e, 'ranges', ranges, 'area_st', area_st, ...
           'nreg', nreg, 'ncross', numel(cross), 'unpred', uinfo, 'area_pred', sum(area(pred)), 'rot', p3_rotation(a_st), ...
           'nreg_cur', nregc, 'ncross_cur', numel(crossc), 'unpred_cur', unpc, 'area_pred_cur', sum(cnt(predc)), ...
           'area_isl_cur', sum(cnt), 'n_ring', numel(ring), 'n_ring_cur', numel(ringc));
% (g) band link and (f) sway: three bands, every 0.5 px in x and 2 px in y, cycles 0..Cband
Cb = j.Cband;
bx = [];  by = [];
for k = 1:3
    rk = ceil(ph.bands(k).a):2:floor(ph.bands(k).b);
    [X, Y] = meshgrid(0:0.5:ph.cols - 0.5, rk);
    bx = [bx; reshape(X.', [], 1)]; by = [by; reshape(Y.', [], 1)]; %#ok<AGROW>
end
stb = p3_state(bx, by);
nbin = ph.cols / 4;
hist = zeros(Cb + 1, nbin);
hist(1, :) = accumarray(floor(mod(bx, ph.cols) / 4) + 1, 1, [nbin 1]).';
sway = NaN(ns, Cb + 1);
okr = ranges(isfinite(ranges(:, 1)), :);
tin = 0;  tall = 0;
for N = 1:Cb
    stb = p3_step(stb, kk{N}, ph);
    lo2 = p3_lnS(stb) <= log(2);
    xm = mod(stb.x(lo2), ph.cols);
    hist(N + 1, :) = accumarray(floor(xm / 4) + 1, 1, [nbin 1]).';
    for i = 1:ns
        if isfinite(ranges(i, 1))
            half = 0.5 * (ranges(i, 2) - ranges(i, 1));  c = 0.5 * (ranges(i, 1) + ranges(i, 2));
            dxx = mod(xm - c + 960, 1920) - 960;
            m = abs(dxx) <= half + 60;
            if nnz(m) >= 5, sway(i, N + 1) = c + mean(dxx(m)); end
        end
    end
    if N >= Cb - 20
        tin = tin + nnz(p3_in_ranges(xm, okr, ph.cols));  tall = tall + numel(xm);
    end
end
o.band_share_in = tin / max(tall, 1);  if tall == 0, o.band_share_in = NaN; end
o.band_cover = p3_range_cover(okr, ph.cols);
o.sway = sway;
per = NaN(ns, 1);
for i = 1:ns
    s = sway(i, 6:end);
    if nnz(isfinite(s)) > 30
        t = 5:Cb;  t = t(isfinite(s));  v = s(isfinite(s));
        v = v - polyval(polyfit(t, v, 1), t);
        ff = linspace(1 / 40, 1 / 4, 400).';
        pw = abs(exp(-2i * pi * ff * t) * v(:));
        [~, jm] = max(pw);
        per(i) = 1 / ff(jm);
    end
end
o.sway_period = per;
if j.keep
    o.mask = mask;  o.low_hist = single(hist);  o.dp = dp;  o.labc = int32(labc);
    o.low60_xy = single([mod(xl(low), ph.cols), yl(low)]);
end
end

function v = p3_min_or_nan(d)
if isempty(d), v = NaN; else, v = min(d); end
end

function out = p3_t1(P3, S3, ph) %#ok<INUSL>
seeds = P3.T1.SEEDS;  C = P3.T1.CYCLES;
jobs = cell(1, numel(seeds));
for i = 1:numel(seeds)
    jobs{i} = struct('seed', seeds(i), 'step', P3.T1.STEP, 'C', C, 'windows', [C / 2, C], 'Nlow', P3.T1.NLOW, ...
                     'Cband', P3.T1.CBAND, 'keep', seeds(i) == 0);
end
R = p3_map(@(j) p3_t1_job(j, ph), jobs, 'T1', P3);
nst = cellfun(@(r) numel(r.xs), R);
fb = cellfun(@(r) nnz(r.found_b), R);  fc = cellfun(@(r) nnz(r.found_c), R);
rot = cell2mat(cellfun(@(r) r.rot(:), R(:), 'UniformOutput', false));
se_ = cellfun(@(r) r.share_e, R);
U = [R{1}.unpred_cur];  for i = 2:numel(R), U = [U, R{i}.unpred_cur]; end %#ok<AGROW>
UL = [R{1}.unpred];  for i = 2:numel(R), UL = [UL, R{i}.unpred]; end %#ok<AGROW>
out = struct('seeds', seeds, 'cycles', C, 'stable_per_seed', nst, 'stable_total', sum(nst), ...
    'found_b', sum(fb), 'found_c', sum(fc), 'found_b_per_seed', fb, 'found_c_per_seed', fc, ...
    'seed0_xs', R{1}.xs, 'seed0_a', R{1}.a_st, 'seed0_share', R{1}.share, ...
    'share_strict', cellfun(@(r) r.share, R), 'share_100_200', cellfun(@(r) r.share_100, R), ...
    'share_e', se_, 'rotation_min', min(rot), 'rotation_max', max(rot), ...
    'sway_pred', 1 ./ rot, 'sway_meas', cell2mat(cellfun(@(r) r.sway_period(:), R(:), 'UniformOutput', false)), ...
    'unpredicted', U, 'n_unpredicted', numel(U), 'area_unpredicted', sum([U.area]), ...
    'area_predicted', sum(cellfun(@(r) r.area_pred_cur, R)), 'area_island_current', sum(cellfun(@(r) r.area_isl_cur, R)), ...
    'unpredicted_launch', UL, 'n_ring_regions', sum(cellfun(@(r) r.n_ring_cur, R)), ...
    'band_share_in', cellfun(@(r) r.band_share_in, R), 'band_cover', cellfun(@(r) r.band_cover, R));
out.ranges = cellfun(@(r) r.ranges, R, 'UniformOutput', false);
out.xs = cellfun(@(r) r.xs, R, 'UniformOutput', false);
out.xu = cellfun(@(r) r.xu, R, 'UniformOutput', false);
out.area_stable = cellfun(@(r) r.area_st, R, 'UniformOutput', false);
out.dmin_stable = cell2mat(cellfun(@(r) r.dmin_st(:), R(:), 'UniformOutput', false));
out.seed0 = rmfield(R{1}, {'unpred', 'unpred_cur'});
% PASS/FAIL against the expected table
ex = [4 4 4 5 5 5 5 5 2 3 5 7 5 4 6 5 4 4 4 4];
p3_log('pass', 'T1 stable points per seed', isequal(nst, ex(seeds + 1)), sprintf('%s (expected %s)', mat2str(nst), mat2str(ex(seeds + 1))));
p3_log('pass', 'T1 (b) found within 30 px of island material', sum(fb) == sum(nst), sprintf('%d of %d', sum(fb), sum(nst)));
p3_log('pass', 'T1 (c) found with S <= 2 within 60 px at cycle 60', sum(fc) == sum(nst), sprintf('%d of %d', sum(fc), sum(nst)));
p3_log('pass', 'T1 seed-0 x* = 405, 879, 1241, 1759 (+-1 px)', numel(R{1}.xs) == 4 && all(abs(sort(R{1}.xs(:)).' - [405 879 1241 1759]) <= 1), ...
       sprintf('x* = %s', mat2str(R{1}.xs(:).', 5)));
if C == 400
    p3_log('pass', 'T1 seed-0 island share 10.4% (200->400)', abs(100 * R{1}.share - 10.4) < 0.05, sprintf('%.2f%%', 100 * R{1}.share));
    p3_log('pass', 'T1 (e) share 43%-95%, median 80%', abs(100 * min(se_) - 43) < 1 && abs(100 * max(se_) - 95) < 1 && abs(100 * median(se_) - 80) < 1, ...
           sprintf('%.1f%%-%.1f%%, median %.1f%%', 100 * min(se_), 100 * max(se_), 100 * median(se_)));
end
p3_log('pass', 'T1 (f) rotation per cycle 0.06-0.10', min(rot) >= 0.06 && max(rot) <= 0.10, sprintf('%.3f-%.3f', min(rot), max(rot)));
p3_log('info', sprintf('T1 (d) regions crossing y = 960 with no predicted point: %d, %.0f px^2 = %.2f%% of the island area', ...
       numel(U), sum([U.area]), 100 * sum([U.area]) / out.area_island_current));
py = p3_py(P3, 'T1');
if ~isempty(py)
    p3_cross('T1 stable per seed', nst, py.stable_per_seed, 0);
    p3_cross('T1 seed-0 x*', R{1}.xs, py.seed0_xs, 1e-4);
    p3_cross('T1 island share per seed', out.share_strict, py.share_strict, 0.005);
end
end

%% ======================================================================== T2
function [rice, rice_d, lam2] = p3_spectrum_prediction(ph, lc)
% half the zero-crossing rate of the exact spectrum (DC removed), the sampled version, and
% the variance of first differences of the unit-variance kick
P = abs(p3_cf(ph, lc)).^2;  P(1) = 0;
n = ph.cols;
m = [0:n / 2 - 1, -n / 2:-1];
k = 2 * pi * m / n;
rice = n / (2 * pi) * sqrt(sum(k.^2 .* P) / sum(P));
rice_d = n / (2 * pi) * acos(sum(cos(k) .* P) / sum(P));
lam2 = sum(4 * sin(k / 2).^2 .* P) / sum(P);
end

function D = p3_kick_only(ph, lc, K, seeds)
% one kick per seed (rng(seed, 'twister'), randpot1d_four), seeds x cols
cf = p3_cf(ph, lc);
D = zeros(numel(seeds), ph.cols);
for i = 1:numel(seeds)
    rng(seeds(i), 'twister');
    D(i, :) = K * randpot1d_four(cf).';
end
end

function [nd, ns] = p3_t2_counts(D, gs, Tau)
nd = zeros(size(D, 1), 1);  ns = zeros(numel(gs), size(D, 1));
for i = 1:size(D, 1)
    [~, fp, down] = p3_zero_crossings(D(i, :));
    nd(i) = nnz(down);
    for gi = 1:numel(gs)
        a = gs(gi) * Tau * fp;
        ns(gi, i) = nnz(down & a > -4 & a < 0);
    end
end
end

function o = p3_mjob(j, ph)
% one M-sweep run (T2b, T4, T7): repeated kick of period M (0 = fresh kick), g, lc
if j.M == 0
    kk = p3_kicks(ph, 'annealed', j.seed, j.C, j.g, j.lc, j.K);
else
    kk = p3_kicks(ph, 'repeat', j.seed, j.C, j.g, j.lc, j.K, j.M);
end
[x, y, sh] = p3_grid(ph, j.step);
w = j.windows;
ot = p3_run_tracers(kk, x, y, ph, unique([60, w]));
d = ot.lnS{w(3) + 1} - ot.lnS{w(2) + 1};
isl = d < ph.LN20;
[lab, nreg] = p3_label(p3_mask(isl, sh), 8, true);
area = accumarray(lab(lab > 0), 1, [max(nreg, 1) 1]) * j.step^2;  area = area(1:nreg);
big = area >= 4 * j.step^2;
o = struct('seed', j.seed, 'M', j.M, 'g', j.g, 'lc', j.lc, 'share', mean(isl), ...
           'share_100', mean((ot.lnS{w(2) + 1} - ot.lnS{w(1) + 1}) < ph.LN20), ...
           'share_cut', [mean(d < log(5)), mean(d < log(20)), mean(d < log(100))], ...
           'p60', ot.ple(2, 61), 'pend', ot.ple(2, j.C + 1), 'lam', median(ot.lnS{j.C + 1}) / j.C, ...
           'nreg', nreg, 'mean_area', p3_if(nreg > 0, mean(area), 0), 'nreg4', nnz(big), ...
           'mean_area4', p3_if(any(big), mean(area(big)), 0), 'ple', single(ot.ple(2, :)));
if isfield(j, 'keep') && j.keep, o.mask = p3_mask(isl, sh); end
end

function out = p3_t2(P3, S3, ph) %#ok<INUSL>
ns_ = P3.T2.NSEED;  G = P3.T2.G;
D = p3_kick_only(ph, ph.lc, ph.K, 0:ns_ - 1);
sig_a = sqrt(mean(arrayfun(@(i) p3_a_rms(D(i, :), ph.Tau)^2, 1:ns_)));
[rice, rice_d] = p3_spectrum_prediction(ph, ph.lc);
[nd, ns] = p3_t2_counts(D, G, ph.Tau);
rows = struct('g', {}, 'measured', {}, 'se', {}, 'predicted', {}, 'z', {});
for gi = 1:numel(G)
    [m, s] = p3_mean_se(ns(gi, :));
    p = rice * (1 - exp(-8 / (G(gi) * sig_a)^2));
    rows(gi) = struct('g', G(gi), 'measured', m, 'se', s, 'predicted', p, 'z', (m - p) / s);
end
[md, sd] = p3_mean_se(nd);
lrows = struct('lc', {}, 'K', {}, 'stable', {}, 'stable_se', {}, 'predicted', {}, 'z', {}, 'downhill', {}, 'rice', {});
for li = 1:numel(P3.T2.LCS)
    lc = P3.T2.LCS(li);
    D1 = p3_kick_only(ph, lc, 1, 0:ns_ - 1);
    s1 = sqrt(mean(arrayfun(@(i) p3_a_rms(D1(i, :), ph.Tau)^2, 1:ns_)));
    K = sig_a / s1;
    r_lc = p3_spectrum_prediction(ph, lc);
    [ndl, nsl] = p3_t2_counts(D1 * K, 1, ph.Tau);
    [m1, s1e] = p3_mean_se(nsl);  m2 = mean(ndl);
    p1 = r_lc * (1 - exp(-8 / sig_a^2));
    lrows(li) = struct('lc', lc, 'K', K, 'stable', m1, 'stable_se', s1e, 'predicted', p1, 'z', (m1 - p1) / s1e, 'downhill', m2, 'rice', r_lc);
end
% (b) island area against g, repeated kick
C = P3.T2.B_CYCLES;  jobs = {};
for g = P3.T2.GB
    for s = P3.T2.B_SEEDS
        jobs{end + 1} = struct('seed', s, 'M', 1, 'g', g, 'lc', ph.lc, 'K', ph.K, 'step', 4, 'C', C, 'windows', [C / 4, C / 2, C]); %#ok<AGROW>
    end
end
RB = p3_map(@(j) p3_mjob(j, ph), jobs, 'T2b', P3);
RB = [RB{:}];
area = struct('g', {}, 'share_100', {}, 'se_100', {}, 'share_strict', {}, 'se_strict', {});
for gi = 1:numel(P3.T2.GB)
    a = RB([RB.g] == P3.T2.GB(gi));
    [m1, s1] = p3_mean_se([a.share_100]);  [m2, s2] = p3_mean_se([a.share]);
    area(gi) = struct('g', P3.T2.GB(gi), 'share_100', m1, 'se_100', s1, 'share_strict', m2, 'se_strict', s2);
end
out = struct('nseed', ns_, 'sig_a', sig_a, 'rice', rice, 'rice_sampled', rice_d, 'downhill', md, 'downhill_se', sd, ...
             'by_g', rows, 'by_lc', lrows, 'area', area, 'ns', ns, 'nd', nd, 'g', G);
% diagnostic: the script's random-phase kick against a Gaussian kick with the same spectrum
out.diag = p3_t2_diag(P3, ph);
% PASS/FAIL
p3_log('pass', 'T2 prediction from the exact spectrum = 4.72', abs(rice * (1 - exp(-8 / sig_a^2)) - 4.72) < 0.005, ...
       sprintf('%.3f (a_rms %.4f)', rice * (1 - exp(-8 / sig_a^2)), sig_a));
p3_log('pass', 'T2 downhill crossings 4.765 +- 0.066', abs(md - 4.765) <= 2 * sqrt(sd^2 + 0.066^2), sprintf('%.3f +- %.3f', md, sd));
zz = [rows.z];
p3_log('pass', 'T2 (a) stable points within 2.5 SE of the prediction at every g', all(abs(zz) <= 2.5), sprintf('largest |z| %.2f', max(abs(zz))));
zl = [lrows.z];
p3_log('pass', 'T2 (c) stable points within 2.5 SE at every lc', all(abs(zl) <= 2.5), sprintf('z = %s at lc = %s', mat2str(zl, 3), mat2str(P3.T2.LCS)));
if C == 400
    e = [19.7 7.8 0.6];  gg = [0.5 1 8];
    for i = 1:3
        a = area([area.g] == gg(i));
        p3_log('pass', sprintf('T2 (b) island area (100->200) at g = %g: %.1f%%', gg(i), e(i)), abs(100 * a.share_100 - e(i)) <= max(0.05, 3 * 100 * a.se_100), ...
               sprintf('%.2f%% +- %.2f', 100 * a.share_100, 100 * a.se_100));
    end
end
py = p3_py(P3, 'T2');
if ~isempty(py)
    p3_cross('T2 downhill crossings (same seeds)', md, py.downhill, 1e-9);
    p3_cross('T2 stable points by g (same seeds)', [rows.measured], arrayfun(@(r) r.measured, py.by_g), 1e-9);
end
end

function rows = p3_t2_diag(P3, ph)
sig_a = 0.3704;  ns_ = P3.T2.DIAG_NSEED;
rows = struct('lc', {}, 'predicted', {}, 'script', {}, 'script_se', {}, 'gaussian', {}, 'gaussian_se', {});
for lc = [0.025 0.05 0.1]
    cf = abs(p3_cf(ph, lc));
    rice = p3_spectrum_prediction(ph, lc);
    pred = rice * (1 - exp(-8 / sig_a^2));
    U = p3_kick_only(ph, lc, 1, 0:ns_ - 1);
    U = U * sig_a / sqrt(mean(arrayfun(@(i) p3_a_rms(U(i, :), ph.Tau)^2, 1:ns_)));
    rng(99, 'twister');
    Gk = zeros(ns_, ph.cols);
    for s = 1:ns_
        z = (randn(1, ph.cols) + 1i * randn(1, ph.cols)) .* cf;
        z(1) = 0;
        u = real(ifft(z));  Gk(s, :) = u / std(u);
    end
    Gk = Gk * sig_a / sqrt(mean(arrayfun(@(i) p3_a_rms(Gk(i, :), ph.Tau)^2, 1:ns_)));
    st = arrayfun(@(i) numel(p3_stable_points(U(i, :), ph.Tau)), 1:ns_);
    sg = arrayfun(@(i) numel(p3_stable_points(Gk(i, :), ph.Tau)), 1:ns_);
    [m1, s1] = p3_mean_se(st);  [m2, s2] = p3_mean_se(sg);
    rows(end + 1) = struct('lc', lc, 'predicted', pred, 'script', m1, 'script_se', s1, 'gaussian', m2, 'gaussian_se', s2); %#ok<AGROW>
    p3_log('info', sprintf('T2 diag lc %.3f: predicted %.3f; script kick %.3f +- %.3f (z %.1f); Gaussian kick %.3f +- %.3f (z %.1f)', ...
           lc, pred, m1, s1, (m1 - pred) / s1, m2, s2, (m2 - pred) / s2));
end
end

%% ======================================================================== T3
function o = p3_t3_job(j, P3, ph)
kk = p3_kicks(ph, j.mode, j.seed, j.C);
[x, y] = p3_grid(ph, j.step, j.off);
rec = P3.T3.REC(P3.T3.REC <= j.C);
H = 50;
ot = p3_run_tracers(kk, x, y, ph, rec, H);
L = ot.lnS;  h = ot.hist;
nc = numel(ph.cuts);
o = struct('mode', j.mode, 'seed', j.seed, 'ple', ot.ple, 'n', numel(x));
NS = [20 60 100 200 400 1000];  NS = NS(NS <= j.C);
if j.C >= 400
    W = [100 200; 250 500; 500 1000];
    o.island = NaN(1, 3);
    for i = 1:3
        if W(i, 2) <= j.C, o.island(i) = mean((L{W(i, 2) + 1} - L{W(i, 1) + 1}) < ph.LN20); end
    end
    d = L{401} - L{201};
    o.island_cut = [mean(d < log(5)), mean(d < log(20)), mean(d < log(100))];
    isl = d < ph.LN20;
    o.n_island = nnz(isl);
    o.sees = NaN(nc, numel(NS));  o.prec = NaN(nc, numel(NS));
    for ci = 1:nc
        for ni = 1:numel(NS)
            lo = L{NS(ni) + 1} <= log(ph.cuts(ci));
            if any(isl), o.sees(ci, ni) = mean(lo(isl)); end
            if any(lo), o.prec(ci, ni) = mean(isl(lo)); end
        end
    end
    o.island_strict = mean(isl);
end
o.NS = NS;
% snapshot miss and persistence, every cutoff
SN = P3.T3.SNAP;  AH = P3.T3.AHEAD;
o.miss = NaN(nc, numel(SN));  o.miss_n = zeros(nc, numel(SN));  o.pers = NaN(nc, numel(SN), numel(AH));
for ci = 1:nc
    low = h <= log(ph.cuts(ci));            % parcels x cycles 0..H (column N + 1 = cycle N)
    for ni = 1:numel(SN)
        N = SN(ni);
        anyw = any(low(:, N - 1:N + 3), 2);   % cycles N-2 .. N+2
        o.miss_n(ci, ni) = nnz(anyw);
        if any(anyw), o.miss(ci, ni) = mean(low(anyw, N + 1)); end
        base = low(:, N + 1);
        for ai = 1:numel(AH)
            a = AH(ai);
            if N + a <= H && any(base)
                o.pers(ci, ni, ai) = mean(all(low(base, N + 2:N + a + 1), 2));
            end
        end
    end
end
end

function r = p3_fit_exp(P, a, b)
% decay rate of P(N) (P(1) is cycle 0) over cycles a..b
N = (0:numel(P) - 1);
k = N >= a & N <= b & P(:).' > 0;
c = polyfit(N(k), log(P(k)), 1);
r = -c(1);
end

function e = p3_fit_pow(P, a, b)
% power-law exponent of P(N) over cycles a..b, 40 log-spaced cycles
Ns = unique(round(exp(linspace(log(a), log(b), 40))));
v = P(Ns + 1);
k = v > 0;
c = polyfit(log(Ns(k)), log(v(k)), 1);
e = c(1);
end

function out = p3_t3(P3, S3, ph) %#ok<INUSL>
nq = P3.T3.NSEED;  Cq = P3.T3.CQ;  Ca = P3.T3.CA;
jobs = {};
for s = 0:nq - 1, jobs{end + 1} = struct('mode', 'quenched', 'seed', s, 'step', 4, 'off', 0, 'C', Cq); end %#ok<AGROW>
for i = 0:nq - 1, jobs{end + 1} = struct('mode', 'cosine', 'seed', 0, 'step', 4, 'off', 0.4 * i, 'C', Cq); end %#ok<AGROW>
for s = 0:nq - 1, jobs{end + 1} = struct('mode', 'annealed', 'seed', s, 'step', 2, 'off', 0, 'C', Ca); end %#ok<AGROW>
R = p3_map(@(j) p3_t3_job(j, P3, ph), jobs, 'T3', P3);
out = struct('seeds', nq, 'Cq', Cq, 'Ca', Ca);
modes = {'quenched', 'cosine', 'annealed'};
for mi = 1:3
    rr = R(cellfun(@(r) strcmp(r.mode, modes{mi}), R));
    P = cell2mat(cellfun(@(r) r.ple(2, :), rr(:), 'UniformOutput', false));     % runs x cycles (S <= 2)
    s = struct('runs', numel(rr), 'n_parcels', rr{1}.n, 'P', P);
    s.ple_all = cellfun(@(r) r.ple, rr, 'UniformOutput', false);
    mP = mean(P, 1);
    if strcmp(modes{mi}, 'annealed')
        rates = arrayfun(@(i) p3_fit_exp(P(i, :), 20, min(60, Ca)), 1:size(P, 1));
        s.rate = p3_fit_exp(mP, 20, min(60, Ca));  s.rate_se = p3_se(rates);  s.rate_seeds = rates;
        s.P100 = mP(min(100, Ca) + 1);
    else
        ex = arrayfun(@(i) p3_fit_pow(P(i, :), 100, Cq), 1:size(P, 1));
        s.exponent = p3_fit_pow(mP, 100, Cq);  s.exponent_se = p3_se(ex);
        NN = [60 100 200 1000];  NN = NN(NN <= Cq);
        s.P_at = NN;  s.P_mean = mean(P(:, NN + 1), 1);  s.P_se = p3_se(P(:, NN + 1), 1);
        I = cell2mat(cellfun(@(r) r.island(:).', rr(:), 'UniformOutput', false));
        s.island = p3_nanmean(I, 1);  s.island_se = p3_se(I, 1);
        IC = cell2mat(cellfun(@(r) r.island_cut(:).', rr(:), 'UniformOutput', false));
        s.island_cut = mean(IC, 1);  s.island_cut_se = p3_se(IC, 1);
        s.NS = rr{1}.NS;
        SE = cellfun(@(r) r.sees, rr, 'UniformOutput', false);  SE = cat(3, SE{:});
        s.sees = p3_nanmean(SE, 3);  s.sees_se = p3_se3(SE);
        PR = cellfun(@(r) r.prec, rr, 'UniformOutput', false);  PR = cat(3, PR{:});
        s.prec = p3_nanmean(PR, 3);  s.prec_se = p3_se3(PR);
        s.island_strict = mean(cellfun(@(r) r.island_strict, rr));
    end
    MI = cellfun(@(r) r.miss, rr, 'UniformOutput', false);  MI = cat(3, MI{:});
    s.miss = p3_nanmean(MI, 3);  s.miss_se = p3_se3(MI);
    MN = cellfun(@(r) r.miss_n, rr, 'UniformOutput', false);  s.miss_n = sum(cat(3, MN{:}), 3);
    PE = cellfun(@(r) r.pers, rr, 'UniformOutput', false);  PE = cat(4, PE{:});
    s.pers = p3_nanmean(PE, 4);
    out.(modes{mi}) = s;
end
q = out.quenched;  a = out.annealed;
p3_log('pass', 'T3 annealed decay rate 0.109 +- 0.005 (cycles 20-60)', abs(a.rate - 0.109) <= 0.005, sprintf('%.4f +- %.4f', a.rate, a.rate_se));
if Ca >= 100, p3_log('pass', 'T3 annealed P(S <= 2) at cycle 100 ~ 5.5e-6', abs(a.P100 / 5.5e-6 - 1) <= 0.2, sprintf('%.2e', a.P100)); end
if Cq >= 1000
    e = [0.75 0.52 0.29 0.096];
    p3_log('pass', 'T3 quenched P(S <= 2) at 60/100/200/1000 = 0.75/0.52/0.29/0.096%', all(abs(100 * q.P_mean - e) <= max(3 * 100 * q.P_se, 0.2 * e)), ...
           sprintf('%s%%', mat2str(100 * q.P_mean, 3)));
    p3_log('pass', 'T3 quenched exponent -0.70 +- 0.08 (100-1000)', abs(q.exponent + 0.70) <= 0.08, sprintf('%.3f +- %.3f', q.exponent, q.exponent_se));
    e = [7.8 5.9 5.2];
    p3_log('pass', 'T3 quenched island share 7.8/5.9/5.2% +- 1.6%', all(abs(100 * q.island - e) <= 1.6), sprintf('%s%%', mat2str(100 * q.island, 3)));
end
p3_log('pass', 'T3 annealed island share (strict) 0 in every seed', NaN, 'measured in T4 (M = infinity), 4.6M parcels per sweep');
py = p3_py(P3, 'T3');
if ~isempty(py)
    p3_cross('T3 annealed rate (same kicks, tracer statistics)', a.rate, py.annealed.rate, 3 * max(a.rate_se, 1e-3));
end
end

function s = p3_se3(A)
% standard error over the last dimension, finite values only
sz = size(A);  nd = ndims(A);
B = reshape(A, [], sz(end));
s = zeros(size(B, 1), 1);
for i = 1:size(B, 1), s(i) = p3_se(B(i, :)); end
s = reshape(s, [sz(1:nd - 1), 1]);
end

%% ======================================================================== T4, T7
function [r, A, used] = p3_fit_rate(Ms, means, ses, weighted)
% share = A exp(-r M) over the M whose mean exceeds 3 SE; weighted: weights (mean/SE)^2 on
% the squared residuals of ln(mean) (the Python primary); else equal weights
if nargin < 4, weighted = true; end
Ms = Ms(:);  means = means(:);  ses = ses(:);
used = means > 3 * ses & means > 0 & Ms > 0;
r = NaN;  A = NaN;
if nnz(used) < 2, return; end
if weighted, w = (means(used) ./ max(ses(used), 1e-30)).^2; else, w = ones(nnz(used), 1); end
c = p3_polyfit_w(Ms(used), log(means(used)), w);
r = -c(1);  A = exp(c(2));
end

function o = p3_sweep_summary(R, Ms, seeds, boot, rs_seed)
% means, SEs, the fit and a resampling of seeds for one (g, lc) sweep
S = NaN(numel(Ms), numel(seeds));  lam = NaN(1, numel(seeds));
rows = struct('M', {}, 'share', {}, 'share_se', {}, 'p60', {}, 'pend', {}, 'nreg4', {}, 'nreg4_se', {}, 'mean_area4', {}, 'mean_area4_se', {});
for mi = 1:numel(Ms)
    for si = 1:numel(seeds)
        k = find([R.M] == Ms(mi) & [R.seed] == seeds(si), 1);
        if ~isempty(k)
            S(mi, si) = R(k).share;
            if Ms(mi) == 0, lam(si) = R(k).lam; end
        end
    end
    a = R([R.M] == Ms(mi));
    [m, s] = p3_mean_se([a.share]);  [n4, n4s] = p3_mean_se([a.nreg4]);  [a4, a4s] = p3_mean_se([a.mean_area4]);
    rows(mi) = struct('M', Ms(mi), 'share', m, 'share_se', s, 'p60', mean([a.p60]), 'pend', mean([a.pend]), ...
                      'nreg4', n4, 'nreg4_se', n4s, 'mean_area4', a4, 'mean_area4_se', a4s);
end
ip = find(Ms > 0);
mean_ = p3_nanmean(S, 2);  sev = p3_se(S, 2);
[r, A, used] = p3_fit_rate(Ms(ip), mean_(ip), sev(ip), true);
[ru, Au] = p3_fit_rate(Ms(ip), mean_(ip), sev(ip), false);
lam_m = p3_nanmean(lam(:));
gone = NaN;
for i = ip(:).'
    if mean_(i) < 3 * sev(i), gone = Ms(i); break; end
end
rng(rs_seed, 'twister');
rb = NaN(boot, 1);  rbu = rb;  lb = rb;
for b = 1:boot
    J = randi(numel(seeds), numel(seeds), 1);
    Sb = S(:, J);
    mb = p3_nanmean(Sb, 2);  sb = p3_se(Sb, 2);
    rb(b) = p3_fit_rate(Ms(ip), mb(ip), sb(ip), true);
    rbu(b) = p3_fit_rate(Ms(ip), mb(ip), sb(ip), false);
    lb(b) = p3_nanmean(lam(J).');
end
o = struct('rows', rows, 'r', r, 'A', A, 'r_unweighted', ru, 'A_unweighted', Au, 'used', Ms(ip(used)), ...
           'lam', lam_m, 'r_over_lam', r / lam_m, 'r_ci', p3_pctile(rb, [2.5 97.5]), ...
           'r_unweighted_ci', p3_pctile(rbu, [2.5 97.5]), 'lam_ci', p3_pctile(lb, [2.5 97.5]), ...
           'ratio_ci', p3_pctile(rb ./ lb, [2.5 97.5]), 'first_gone', gone, 'shares', S, 'lam_seeds', lam);
end

function out = p3_stable_product_chance(ph, g, Mmax, n)
% chance that a product of M random one-cycle matrices is stable (|trace| < 2); slopes
% drawn from 200 annealed kicks of seed 0
kk = p3_kicks(ph, 'annealed', 0, 200, g);
K = cell2mat(kk(:).');                       % cols x 200
sl = reshape(circshift(K, -1, 1) - K, [], 1);
rng(11, 'twister');
a = ones(n, 1);  b = zeros(n, 1);  c = zeros(n, 1);  d = ones(n, 1);
out = zeros(1, Mmax);
for M = 1:Mmax
    f = sl(randi(numel(sl), n, 1));
    g1 = 1 + ph.Tau * f;
    [a, b, c, d] = deal(g1 .* a + ph.Tau * c, g1 .* b + ph.Tau * d, f .* a + c, f .* b + d);
    out(M) = mean(abs(a + d) < 2);
end
end

function out = p3_t4(P3, S3, ph) %#ok<INUSL>
C = P3.T4.CYCLES;  W = [C / 4, C / 2, C];  Ms = P3.T4.M;
jobs = {};
for M = Ms, for s = P3.T4.SEEDS_G1, jobs{end + 1} = struct('seed', s, 'M', M, 'g', 1, 'lc', ph.lc, 'K', ph.K, 'step', 4, 'C', C, 'windows', W, 'keep', false); end, end %#ok<AGROW>
for M = Ms, for s = P3.T4.SEEDS_G2, jobs{end + 1} = struct('seed', s, 'M', M, 'g', 2, 'lc', ph.lc, 'K', ph.K, 'step', 4, 'C', C, 'windows', W, 'keep', false); end, end %#ok<AGROW>
for M = [1 2 4 8], jobs{end + 1} = struct('seed', 0, 'M', M, 'g', 1, 'lc', ph.lc, 'K', ph.K, 'step', 2, 'C', C, 'windows', W, 'keep', true); end %#ok<AGROW>
RR = p3_map(@(j) p3_mjob(j, ph), jobs, 'T4', P3);
keep = cellfun(@(r) isfield(r, 'mask'), RR);
maps = RR(keep);  R = [RR{~keep}];
out = struct('cycles', C, 'Ms', Ms);
out.g1 = p3_sweep_summary(R([R.g] == 1), Ms, P3.T4.SEEDS_G1, P3.T4.BOOT, 7);
out.g2 = p3_sweep_summary(R([R.g] == 2), Ms, P3.T4.SEEDS_G2, P3.T4.BOOT, 7);
out.product_g1 = p3_stable_product_chance(ph, 1, 16, P3.T4.PRODUCTS);
out.product_g2 = p3_stable_product_chance(ph, 2, 16, P3.T4.PRODUCTS);
out.maps = cellfun(@(r) r.mask, maps, 'UniformOutput', false);
out.map_M = cellfun(@(r) r.M, maps);
out.ple_g1_M1 = cell2mat(arrayfun(@(r) double(r.ple), R([R.g] == 1 & [R.M] == 1).', 'UniformOutput', false));
out.ple_g1_Minf = cell2mat(arrayfun(@(r) double(r.ple), R([R.g] == 1 & [R.M] == 0).', 'UniformOutput', false));
o = out.g1;
fprintf('T4 g1: r %.3f [%.3f %.3f] (equal weights %.3f), A %.4f, lam %.4f, r/lam %.2f, gone at M = %g\n', o.r, o.r_ci, o.r_unweighted, o.A, o.lam, o.r_over_lam, o.first_gone);
% PASS/FAIL (full runs only: the table is for 400 cycles and 20 seeds)
if C == 400 && numel(Ms) == 11
    e = [6.31 2.56 0.94 0.68 0.39 0.16 0.053 0.023 0.006 0.001 0];
    sh = 100 * [o.rows.share];  se = 100 * [o.rows.share_se];
    ok = abs(sh - e) <= max(3 * se, 0.2 * e) | (e == 0 & sh == 0);
    p3_log('pass', 'T4 g = 1 island % for every M within 3 SE or 20% of the table', all(ok), sprintf('%s (off at M = %s)', mat2str(sh, 3), mat2str(Ms(~ok))));
    p3_log('pass', 'T4 fit at g = 1: r = 0.60 within 10% (weighted fit)', abs(o.r / 0.60 - 1) <= 0.10, sprintf('r = %.3f, A = %.2f%%', o.r, 100 * o.A));
    p3_log('pass', 'T4 fit at g = 1: r = 0.60 within 10% (equal weights)', abs(o.r_unweighted / 0.60 - 1) <= 0.10, sprintf('r = %.3f, A = %.2f%%', o.r_unweighted, 100 * o.A_unweighted));
    p3_log('pass', 'T4 fit at g = 2: rate 1.15 within 10% (weighted fit)', abs(out.g2.r / 1.15 - 1) <= 0.10, sprintf('r = %.3f', out.g2.r));
    p3_log('pass', 'T4 fit at g = 2: rate 1.15 within 10% (equal weights)', abs(out.g2.r_unweighted / 1.15 - 1) <= 0.10, sprintf('r = %.3f', out.g2.r_unweighted));
    p3_log('pass', 'T4 lambda 0.155 / 0.256', abs(o.lam - 0.155) < 0.0015 && abs(out.g2.lam - 0.256) < 0.0015, sprintf('%.4f / %.4f', o.lam, out.g2.lam));
    p3_log('pass', 'T4 g = 2: nothing left by M = 8', out.g2.first_gone <= 8, sprintf('first M below 3 SE: %g', out.g2.first_gone));
    p3_log('pass', 'T4 annealed strict island share 0 in every seed', all(o.shares(end, :) == 0), sprintf('parcels: %s', mat2str(round(o.shares(end, :) * 480^2))));
    pc_ = out.product_g1;
    p3_log('pass', 'T4 (e) ~0.5 for M <= 5, ~0.12 at M = 16', all(abs(pc_(1:5) - 0.5) < 0.08) && abs(pc_(16) - 0.12) < 0.02, sprintf('%s', mat2str(pc_, 3)));
end
py = p3_py(P3, 'T4');
if ~isempty(py)
    try
        p3_cross('T4 g = 1 island share by M (same kicks)', [o.rows.share], arrayfun(@(r) r.share(1), py.g1.rows), 0.003);
    catch
    end
end
end

function out = p3_t7(P3, S3, ph) %#ok<INUSL>
C = P3.T4.CYCLES;  W = [C / 4, C / 2, C];  Ms = P3.T7.M;  seeds = P3.T7.SEEDS;
sets = [num2cell(P3.T7.G(:)), repmat({ph.lc}, numel(P3.T7.G), 1); repmat({1}, numel(P3.T7.LCS), 1), num2cell(P3.T7.LCS(:))];
D0 = p3_kick_only(ph, ph.lc, ph.K, 0:199);
s0 = sqrt(mean(arrayfun(@(i) p3_a_rms(D0(i, :), ph.Tau)^2, 1:200)));
Ks = zeros(size(sets, 1), 1);
for i = 1:size(sets, 1)
    D1 = p3_kick_only(ph, sets{i, 2}, 1, 0:199);
    Ks(i) = s0 / sqrt(mean(arrayfun(@(k) p3_a_rms(D1(k, :), ph.Tau)^2, 1:200)));
end
jobs = {};
for i = 1:size(sets, 1)
    for M = Ms
        for s = seeds
            jobs{end + 1} = struct('seed', s, 'M', M, 'g', sets{i, 1}, 'lc', sets{i, 2}, 'K', Ks(i), 'step', 4, 'C', C, 'windows', W, 'set', i); %#ok<AGROW>
        end
    end
end
RR = p3_map(@(j) p3_mjob(j, ph), jobs, 'T7', P3);
R = [RR{:}];
setid = cellfun(@(j) j.set, jobs);
out = struct('cycles', C, 'Ms', Ms, 'seeds', seeds, 'sets', []);
S = cell(1, size(sets, 1));
for i = 1:size(sets, 1)
    s = p3_sweep_summary(R(setid == i), Ms, seeds, P3.T4.BOOT, 7);
    s.g = sets{i, 1};  s.lc = sets{i, 2};  s.K = Ks(i);  s.a_rms = sets{i, 1} * 0.3704;
    S{i} = s;
    fprintf('T7 g = %g lc = %g: r %.3f [%.3f %.3f], lam %.4f, r/lam %.2f [%.2f %.2f]\n', s.g, s.lc, s.r, s.r_ci, s.lam, s.r_over_lam, s.ratio_ci);
end
out.sets = [S{:}];
q = [out.sets.r_over_lam];  ig = 1:numel(P3.T7.G);
p3_log('pass', 'T7 r/lambda constant within +-15% over kick strengths', all(abs(q(ig) / mean(q(ig)) - 1) <= 0.15), ...
       sprintf('r/lambda = %s, mean %.2f', mat2str(q, 3), mean(q(ig))));
py = p3_py(P3, 'T7');
if ~isempty(py)
    try
        p3_cross('T7 lambda per run (same kicks)', [out.sets.lam], arrayfun(@(r) r.lam, py.sets), 0.002);
    catch
    end
end
end

%% ======================================================================== T5
function tb = p3_thick_band(kk, k, ph, S3)
% kd3_thick_band for one band at the 4-px strips, plus SL: the sum of ln S of the band's
% points per strip and moment (for the amount-weighted mean ln S at a branch's birth)
C = numel(kk);  NS = S3.NSUB;  w = 4;  Rw = ph.cols;
rk = ceil(ph.bands(k).a):S3.DY:floor(ph.bands(k).b);
xs0 = (0:ceil(Rw / S3.DX) - 1) * S3.DX;  xs0 = xs0(xs0 < Rw);
[X, Y] = meshgrid(xs0, rk);
x = reshape(X.', [], 1);  y = reshape(Y.', [], 1);
n = numel(x);  nb = Rw / w;  Tn = C * NS + 1;
H = zeros(Tn, nb, 'single');  SL = zeros(Tn, nb, 'single');
a = ones(n, 1);  b = zeros(n, 1);  c = zeros(n, 1);  d = ones(n, 1);
kb = min(floor(mod(x, Rw) / w), nb - 1);
H(1, :) = accumarray(kb + 1, 1, [nb 1]).' / (n / nb);
i = 1;
for N = 1:C
    dp = kk{N};
    xf = floor(x);  i0 = mod(xf, Rw);
    d0 = dp(i0 + 1);  fp = dp(mod(i0 + 1, Rw) + 1) - d0;
    y = y + d0 + fp .* (x - xf);
    c = c + fp .* a;  d = d + fp .* b;
    ym = y - ph.row0;
    for j = 1:NS
        i = i + 1;
        u = j / NS;
        xm = mod(x + u * ph.Tau * ym, Rw);
        lS = log(kd3_sigma(a + u * ph.Tau * c, b + u * ph.Tau * d, c, d));
        kb = min(floor(xm / w), nb - 1);
        H(i, :) = accumarray(kb + 1, 1, [nb 1]).' / (n / nb);
        SL(i, :) = accumarray(kb + 1, lS, [nb 1]).';
    end
    x = x + ph.Tau * ym;  a = a + ph.Tau * c;  b = b + ph.Tau * d;
end
tb = struct('H', H, 'SL', SL, 'n', n, 'nb', nb, 'w', w);
end

function o = p3_t5_job(j, P3, S3, ph) %#ok<INUSL>
% one (mode, seed): the three bands' branches, the stretch at birth both ways, and Stage 3's
% own A7 table (kd3_a7_table) on the same maps and exact lines
C = j.C;  NS = S3.NSUB;
kk = p3_kicks(ph, j.mode, j.seed, C);
opt = struct('rec', true, 'cusps', 0, 'fine', 0, 'lag', 0);
sim = struct('nsub', NS, 'C', C, 'Cm', C, 'seed', j.seed);
sim.tb.H = {cell(1, 3)};  sim.br.full = cell(1, 3);
rows = cell(1, 3);
for k = 1:3
    tb = p3_thick_band(kk, k, ph, S3);
    [lab, t0, t1] = kd3_find_branches(double(tb.H), 2, S3.MINLIFE, NS);
    E = kd3_exact_line(kk, ph.bands(k).yc, C, S3, ph, opt);
    if k == 1, sim.ex = E; else, sim.ex(k) = E; end
    sim.tb.H{1}{k} = tb.H;  sim.br.full{1, k} = struct('lab', lab, 't0', t0, 't1', t1);
    rows{k} = p3_branch_table(tb, lab, t0, t1, C, NS, E.rec, E.break_at, ph);
    rows{k}.band = k * ones(numel(t0), 1);
    rows{k}.break_at = E.break_at;
end
o = struct('mode', j.mode, 'seed', j.seed);
f = {'t0', 't1', 'life', 'censored', 'peak', 'xmean', 'lnS_i', 'lnS_a7', 'band'};
for i = 1:numel(f)
    o.(f{i}) = [rows{1}.(f{i}); rows{2}.(f{i}); rows{3}.(f{i})];
end
o.n_red = numel(rows{1}.t0);  o.median_red = median(rows{1}.life);
o.break_at = [rows{1}.break_at rows{2}.break_at rows{3}.break_at];
o.a7 = kd3_a7_table(sim, S3, 'band');           % Stage 3's A7, copied unchanged
end

function T = p3_branch_table(tb, lab, t0, t1, C, NS, rec, break_at, ph)
nbr = numel(t0);
T = struct('t0', t0(:), 't1', t1(:), 'life', t1(:) - t0(:), 'censored', t1(:) >= C - 1e-9, ...
           'peak', zeros(nbr, 1), 'xmean', NaN(nbr, 1), 'lnS_i', NaN(nbr, 1), 'lnS_a7', NaN(nbr, 1));
if nbr == 0, return; end
[Tn, NB] = size(lab);
H = double(tb.H);  SL = double(tb.SL);
pos = lab > 0;
ids = double(lab(pos));
T.peak = accumarray(ids, H(pos), [nbr 1], @max, 0);
colsm = repmat(0:NB - 1, Tn, 1);
z = accumarray(ids, H(pos) .* exp(2i * pi * (colsm(pos) + 0.5) / NB), [nbr 1]);
T.xmean = mod(angle(z) / (2 * pi) * ph.cols, ph.cols);
first = round(t0 * NS) + 1;
per = tb.n / tb.nb;
for b = 1:nbr
    cells = lab(first(b), :) == b;
    den = sum(H(first(b), cells) * per);
    if den > 0, T.lnS_i(b) = sum(SL(first(b), cells)) / den; end
end
% (ii) Stage 3's A7 definition: median ln S of the exact centre line's caustic records with
% t0 <= t <= t0 + 0.25 in the branch's strip (own, then left, then right)
[~, md] = kd3_a7_birth(struct('rec', rec, 'break_at', break_at), lab, round(t0 * NS) / NS, tb.w, NS, C, 0.25);
T.lnS_a7 = md;
end

function [b1, b2] = p3_regression(life, t0, ls)
% ln(life) ~ z(t0) + z(ln S at birth): coefficients per SD of each predictor
k = isfinite(life) & isfinite(t0) & isfinite(ls) & life > 0;
b1 = NaN;  b2 = NaN;
if nnz(k) < 5, return; end
y = log(life(k));  a = t0(k);  b = ls(k);
if std(a, 1) == 0 || std(b, 1) == 0, return; end
X = [ones(nnz(k), 1), (a - mean(a)) / std(a, 1), (b - mean(b)) / std(b, 1)];
c = X \ y;
b1 = c(2);  b2 = c(3);
end

function [rows, pooled] = p3_within(life, t0, ls, WIN)
rows = struct('window', {}, 'n', {}, 'rho', {});
num = 0;  den = 0;
for i = 1:size(WIN, 1)
    m = t0 >= WIN(i, 1) & t0 < WIN(i, 2) & isfinite(ls);
    r = p3_spearman(ls(m), life(m));
    rows(i) = struct('window', WIN(i, :), 'n', nnz(m), 'rho', r);
    if nnz(m) >= 3 && isfinite(r), num = num + nnz(m) * r;  den = den + nnz(m); end
end
pooled = num / den;  if den == 0, pooled = NaN; end
end

function s = p3_t5_analyse(rr, P3, S3, ranges)
cat_ = @(f) cell2mat(cellfun(@(r) double(r.(f)(:)), rr(:), 'UniformOutput', false));
life = cat_('life');  t0 = cat_('t0');  cen = logical(cat_('censored'));  li = cat_('lnS_i');  la = cat_('lnS_a7');
seed = cell2mat(cellfun(@(r) r.seed * ones(numel(r.t0), 1), rr(:), 'UniformOutput', false));
e = ~cen;
s = struct('n', numel(life), 'n_censored', nnz(cen));
s.rho = struct('life_t0', p3_spearman(life(e), t0(e)), 'life_lnS', p3_spearman(life(e), li(e)), 't0_lnS', p3_spearman(t0(e), li(e)), ...
               'life_lnS_a7', p3_spearman(life(e), la(e)), 't0_lnS_a7', p3_spearman(t0(e), la(e)));
[s.within, s.within_pooled] = p3_within(life(e), t0(e), li(e), P3.T5.WIN);
[s.within_a7, s.within_pooled_a7] = p3_within(life(e), t0(e), la(e), P3.T5.WIN);
[s.reg_t0, s.reg_lnS] = p3_regression(life(e), t0(e), li(e));
rng(3, 'twister');
sids = unique(seed);  bb = NaN(P3.T5.BOOT, 2);
for b = 1:P3.T5.BOOT
    J = sids(randi(numel(sids), numel(sids), 1));
    idx = cell2mat(arrayfun(@(q) find(seed == q & e), J(:), 'UniformOutput', false));
    [bb(b, 1), bb(b, 2)] = p3_regression(life(idx), t0(idx), li(idx));
end
s.reg_t0_ci = p3_pctile(bb(:, 1), [2.5 97.5]);  s.reg_lnS_ci = p3_pctile(bb(:, 2), [2.5 97.5]);
[s.reg_a7_t0, s.reg_a7_lnS] = p3_regression(life(e), t0(e), la(e));
Sb = exp(li);  SB = P3.T5.SBINS;
for nm = {'before5', 'after5'}
    if strcmp(nm{1}, 'before5'), m0 = t0 < 5; else, m0 = t0 >= 5; end
    q = struct('S', {}, 'n', {}, 'median', {}, 'km', {});
    for i = 1:numel(SB) - 1
        m = m0 & Sb >= SB(i) & Sb < SB(i + 1);
        md = NaN;  if any(m), md = median(life(m)); end
        q(i) = struct('S', SB(i:i + 1), 'n', nnz(m), 'median', md, 'km', kd3_km_median(life(m), cen(m)));
    end
    s.median_by_S.(nm{1}) = q;
end
s.after5_low = [nnz(t0 >= 5 & Sb <= 2), nnz(t0 >= 5)];
born = floor(t0);  CO = S3.A7_COHORTS;
s.a7_cohorts = zeros(size(CO, 1), 3);
for i = 1:size(CO, 1)
    m = born >= CO(i, 1) & born < CO(i, 2);
    s.a7_cohorts(i, :) = [i, nnz(m), kd3_km_median(life(m), cen(m))];
end
if ~isempty(ranges)
    xm = cat_('xmean');  long_ = life >= 10;  ins = false(size(life));  cov = [];
    for q = unique(seed).'
        rg = ranges{q + 1};
        if isempty(rg), continue; end
        rg = rg(isfinite(rg(:, 1)), :);
        ins(seed == q) = p3_in_ranges(xm(seed == q), rg, 1920);
        cov(end + 1) = p3_range_cover(rg, 1920); %#ok<AGROW>
    end
    s.long_at_islands = struct('n_long', nnz(long_), 'share_in', mean(ins(long_)), 'share_all_in', mean(ins), 'frame_cover', mean(cov));
end
s.life = life;  s.t0 = t0;  s.censored = cen;  s.lnS_i = li;  s.lnS_a7 = la;  s.seed = seed;
end

function ranges = p3_t1_ranges(P3, ph, seeds)
% the island x-ranges at row0 of each seed (T1): from the MATLAB T1 file of this run, else
% the Python T1 summary, else computed here
ranges = {};
f = fullfile(P3.DATA, ['T1' P3.TAG '.mat']);
if isfile(f)
    L = load(f);
    if all(ismember(seeds, L.out.seeds)), ranges = L.out.ranges; return; end
end
py = p3_py(P3, 'T1');
if ~isempty(py) && all(ismember(seeds, py.seeds))
    ranges = cell(1, max(seeds) + 1);
    for i = 1:numel(py.seeds)
        r = py.ranges;
        if iscell(r), r = r{i}; else, r = squeeze(r(i, :, :)); end
        ranges{py.seeds(i) + 1} = reshape(double(r), [], 2);
    end
    return;
end
ranges = cell(1, max(seeds) + 1);
for s = seeds
    o = p3_t1_job(struct('seed', s, 'step', 2, 'C', P3.T1.CYCLES, 'windows', [P3.T1.CYCLES / 2, P3.T1.CYCLES], ...
                         'Nlow', 60, 'Cband', 60, 'keep', false), ph);
    ranges{s + 1} = o.ranges;
end
end

function out = p3_t5(P3, S3, ph)
ns = P3.T5.NSEED;  C = P3.T5.CYCLES;
jobs = {};
for m = {'annealed', 'quenched'}
    for s = 0:ns - 1, jobs{end + 1} = struct('mode', m{1}, 'seed', s, 'C', C); end %#ok<AGROW>
end
R = p3_map(@(j) p3_t5_job(j, P3, S3, ph), jobs, 'T5', P3);
ranges = p3_t1_ranges(P3, ph, 0:ns - 1);
out = struct('seeds', ns, 'cycles', C);
for m = {'annealed', 'quenched'}
    rr = R(cellfun(@(r) strcmp(r.mode, m{1}), R));
    rg = [];  if strcmp(m{1}, 'quenched'), rg = ranges; end
    s = p3_t5_analyse(rr, P3, S3, rg);
    r0 = rr{cellfun(@(r) r.seed == 0, rr)};
    s.census_seed0_red = [r0.n_red, r0.median_red];
    s.total = sum(cellfun(@(r) numel(r.t0), rr));
    s.break_at = cell2mat(cellfun(@(r) r.break_at, rr(:), 'UniformOutput', false));
    s.a7 = cellfun(@(r) r.a7, rr, 'UniformOutput', false);
    out.(m{1}) = s;
    fprintf('T5 %s: %d branches (seed-0 red %d, median %.2f); rho life-t0 %.3f, life-lnS %.3f, t0-lnS %.3f; within pooled %.3f; regression t0 %.3f [%.3f %.3f], lnS %.3f [%.3f %.3f]\n', ...
            m{1}, s.total, s.census_seed0_red, s.rho.life_t0, s.rho.life_lnS, s.rho.t0_lnS, s.within_pooled, s.reg_t0, s.reg_t0_ci, s.reg_lnS, s.reg_lnS_ci);
end
a = out.annealed;  q = out.quenched;
if C == 40 && ns == 10
    p3_log('pass', 'T5 census seed 0 red annealed: 29 branches, median 2.05', a.census_seed0_red(1) == 29 && abs(a.census_seed0_red(2) - 2.05) < 0.03, sprintf('%d, %.2f', a.census_seed0_red));
    p3_log('pass', 'T5 census seed 0 red quenched: 25 branches, median 4.15', q.census_seed0_red(1) == 25 && abs(q.census_seed0_red(2) - 4.15) < 0.03, sprintf('%d, %.2f', q.census_seed0_red));
    p3_log('pass', 'T5 totals ~773 annealed, ~772 quenched (within 3%)', abs(a.total / 773 - 1) <= 0.03 && abs(q.total / 772 - 1) <= 0.03, sprintf('%d, %d', a.total, q.total));
    p3_log('pass', 'T5 annealed t0 vs stretch at birth +0.94', abs(a.rho.t0_lnS - 0.94) < 0.02, sprintf('%.3f', a.rho.t0_lnS));
    p3_log('pass', 'T5 annealed born after cycle 5 in S <= 2: 1 of 567', a.after5_low(1) <= 1, sprintf('%d of %d', a.after5_low));
    p3_log('pass', 'T5 quenched regression t0 +0.05 [-0.01 +0.11], stretch -0.34 [-0.43 -0.29]', ...
           q.reg_t0_ci(1) <= 0.05 && q.reg_t0_ci(2) >= 0.05 && q.reg_lnS_ci(1) <= -0.34 && q.reg_lnS_ci(2) >= -0.34, ...
           sprintf('t0 %.3f [%.3f %.3f], stretch %.3f [%.3f %.3f]', q.reg_t0, q.reg_t0_ci, q.reg_lnS, q.reg_lnS_ci));
    p3_log('pass', 'T5 quenched within-window pooled -0.24', abs(q.within_pooled + 0.24) < 0.05, sprintf('%.3f', q.within_pooled));
end
py = p3_py(P3, 'T5');
if ~isempty(py)
    p3_cross('T5 branch totals annealed / quenched', [a.total q.total], [py.annealed.total py.quenched.total], 0);
end
end

%% ======================================================================== T6
function W = p3_wave_grid(ph, P3)
W.SUB = P3.T6.SUB;  W.NX = ph.cols * W.SUB;  W.DX = 1 / W.SUB;
W.XG = (0:W.NX - 1).' * W.DX;
m = [0:W.NX / 2 - 1, -W.NX / 2:-1].';
W.KG = 2 * pi * m / (W.NX * W.DX);
end

function [Phi, lin] = p3_phase(dp, W)
% Phi(x) on the fine grid: the exact integral of the piecewise-linear dp from x = 0
dp = dp(:);  n = numel(dp);
d1 = circshift(dp, -1);
node = [0; cumsum(0.5 * (dp + d1))];
lin = node(end);
i = floor(W.XG);  s = W.XG - i;
Phi = node(i + 1) + dp(i + 1) .* s + 0.5 * (d1(i + 1) - dp(i + 1)) .* s.^2;
Phi = Phi - W.XG * lin / n;
end

function P = p3_prop(W, hbar, absorb, ph)
% the drift factor and the momentum absorber (cos^2 for |p| > 0.9 p_max)
P.h = hbar;
P.drift = exp(-1i * ph.Tau * hbar * W.KG.^2 / 2);
p = abs(hbar * W.KG);  pmax = max(p);
A = ones(W.NX, 1);
z = p > 0.9 * pmax;
A(z) = cos(0.5 * pi * (p(z) - 0.9 * pmax) / (0.1 * pmax)).^2;
if absorb, P.A = A; else, P.A = ones(W.NX, 1); end
end

function psi = p3_wstep(psi, kick, P)
% kick (exp(i Phi / hbar), precomputed), then the drift in Fourier space and the absorber
psi = ifft(fft(psi .* kick) .* P.drift .* P.A);
end

function kf = p3_kickfacs(kk, W, hbar)
% exp(i Phi / hbar) for each distinct kick of the list (repeated kicks are computed once)
kf = cell(1, numel(kk));
for N = 1:numel(kk)
    j = 0;
    for q = 1:N - 1
        if isequal(kk{q}, kk{N}), j = q; break; end
    end
    if j > 0, kf{N} = kf{j}; else, kf{N} = exp(1i * p3_phase(kk{N}, W) / hbar); end
end
end

function v = p3_wnorm(psi, W)
v = sum(abs(psi).^2) * W.DX;
end

function sh = p3_share_in(rho, m)
sh = sum(rho(m)) / sum(rho);
end

function o = p3_run_plane(kk, hbar, m, W, ph, keep)
P = p3_prop(W, hbar, true, ph);
kf = p3_kickfacs(kk, W, hbar);
psi = ones(W.NX, 1) / sqrt(ph.cols);
C = numel(kk);  sh = zeros(1, C);  img = [];
if keep, img = zeros(C, ph.cols / 4, 'single'); end
for N = 1:C
    psi = p3_wstep(psi, kf{N}, P);
    rho = abs(psi).^2;
    sh(N) = p3_share_in(rho, m);
    if keep, img(N, :) = sum(reshape(rho, W.SUB * 4, []), 1) * W.DX; end
end
o = struct('share', sh, 'removed', 1 - p3_wnorm(psi, W), 'img', img);
end

function sh = p3_rays_plane(kk, ranges, ph, n)
st = p3_state((0:n - 1).' * ph.cols / n, ph.row0 * ones(n, 1));
sh = zeros(1, numel(kk));
for N = 1:numel(kk)
    st = p3_step(st, kk{N}, ph);
    sh(N) = mean(p3_in_ranges(st.x, ranges, ph.cols));
end
end

function o = p3_run_packet(kk, kf, hbar, x0, rng_, W, ph, P3, C, ehr)
% Gaussian packet (sigma_x = 20 px, p = 0) at x0, and rays from the same Gaussian in x and p
sx = P3.T6.SX;
P = p3_prop(W, hbar, true, ph);
dxx = mod(W.XG - x0 + ph.cols / 2, ph.cols) - ph.cols / 2;
psi = complex(exp(-dxx.^2 / (4 * sx^2)));
psi = psi / sqrt(p3_wnorm(psi, W));
rng(5, 'twister');
nr = P3.T6.NRAY;
st = p3_state(x0 + sx * randn(nr, 1), ph.row0 + hbar / (2 * sx) * randn(nr, 1));
m = [];  if ~isempty(rng_), m = p3_in_ranges(W.XG, rng_, ph.cols); end
sw = NaN(1, C);  sr = NaN(1, C);  gap = NaN(1, C);
for N = 1:C
    psi = p3_wstep(psi, kf{N}, P);  st = p3_step(st, kk{N}, ph);
    rho = abs(psi).^2;
    if ~isempty(m), sw(N) = p3_share_in(rho, m);  sr(N) = mean(p3_in_ranges(st.x, rng_, ph.cols)); end
    if ehr
        xw = mod(angle(sum(rho .* exp(2i * pi * W.XG / ph.cols))) / (2 * pi) * ph.cols, ph.cols);
        xr = mod(angle(mean(exp(2i * pi * st.x / ph.cols))) / (2 * pi) * ph.cols, ph.cols);
        gap(N) = abs(mod(xw - xr + ph.cols / 2, ph.cols) - ph.cols / 2);
    end
end
o = struct('wave', sw, 'rays', sr, 'gap', gap, 'removed', 1 - p3_wnorm(psi, W));
end

function out = p3_t6(P3, S3, ph) %#ok<INUSL>
C = P3.T6.CYCLES;  seeds = P3.T6.SEEDS;  hb = P3.T6.HBARS;
W = p3_wave_grid(ph, P3);
% the T1 island x-ranges and the seed-0 picture
f = fullfile(P3.DATA, ['T1' P3.TAG '.mat']);
if ~isfile(f), error('T6 needs the MATLAB T1 results of this run (run t1 first): %s', f); end
L = load(f);  T1 = L.out;
R = cell(1, max(seeds) + 1);
for s = seeds
    r = T1.ranges{T1.seeds == s};
    R{s + 1} = r(isfinite(r(:, 1)), :);
end
out = struct('cycles', C, 'hbars', hb, 'seeds', seeds, 'nx', W.NX, 'dx', W.DX);
% checks: Phi periodic, norm without the absorber, Ehrenfest
kq = p3_kicks(ph, 'quenched', 0, C);
[~, lin] = p3_phase(kq{1}, W);
out.phi_linear_part = lin;
P = p3_prop(W, 20, false, ph);
kf = exp(1i * p3_phase(kq{1}, W) / 20);
psi = ones(W.NX, 1) / sqrt(ph.cols);
for N = 1:C, psi = p3_wstep(psi, kf, P); end
out.norm_error_no_absorber = abs(p3_wnorm(psi, W) - 1);
p3_log('pass', 'T6 norm conserved to 1e-10 without the absorber', out.norm_error_no_absorber < 1e-10, sprintf('|norm - 1| = %.1e after %d cycles', out.norm_error_no_absorber, C));
mask0 = T1.seed0.mask;  xs0 = T1.seed0.xs;  rg0 = T1.seed0.ranges;
r0 = round(ph.row0 / 2) + 1;
row = mask0(r0, :);  xx = (0:numel(row) - 1) * 2;  isx = xx(row);
dmin = arrayfun(@(x) min(abs(mod(x - isx + 960, 1920) - 960)), xx);
[~, im] = max(dmin);  xc = xx(im);
out.ehrenfest_x0 = xc;
ka = p3_kicks(ph, 'annealed', 0, C);
out.ehrenfest = zeros(numel(hb), 2, 10);
for hi = 1:numel(hb)
    o1 = p3_run_packet(kq(1:10), p3_kickfacs(kq(1:10), W, hb(hi)), hb(hi), xc, [], W, ph, P3, 10, true);
    o2 = p3_run_packet(ka(1:10), p3_kickfacs(ka(1:10), W, hb(hi)), hb(hi), xc, [], W, ph, P3, 10, true);
    out.ehrenfest(hi, 1, :) = o1.gap;  out.ehrenfest(hi, 2, :) = o2.gap;
end
% (a) plane wave, quenched and fresh kick
k50 = min(50, floor(C / 2)):C;
A = [];  out.img = struct();
for s = seeds
    m = p3_in_ranges(W.XG, R{s + 1}, ph.cols);
    kqs = p3_kicks(ph, 'quenched', s, C);  kas = p3_kicks(ph, 'annealed', s, C);
    for h = hb
        q = p3_run_plane(kqs, h, m, W, ph, s == 0);
        an = p3_run_plane(kas, h, m, W, ph, s == 0);
        A(end + 1, :) = [s, h, mean(q.share(k50)), mean(an.share(k50)), p3_range_cover(R{s + 1}, ph.cols), q.removed, an.removed]; %#ok<AGROW>
        if s == 0
            out.img.(sprintf('q_h%d', h)) = q.img;  out.img.(sprintf('a_h%d', h)) = an.img;
            out.img.(sprintf('share_q_h%d', h)) = q.share;  out.img.(sprintf('share_a_h%d', h)) = an.share;
        end
    end
    rq = p3_rays_plane(kqs, R{s + 1}, ph, 7680);  ra = p3_rays_plane(kas, R{s + 1}, ph, 7680);
    A(end + 1, :) = [s, 0, mean(rq(k50)), mean(ra(k50)), p3_range_cover(R{s + 1}, ph.cols), 0, 0]; %#ok<AGROW>
    if s == 0, out.img.share_q_rays = rq;  out.img.share_a_rays = ra; end
end
out.plane = A;       % seed, hbar (0 = rays), share quenched, share fresh, frame cover, removed q, removed a
% (b) packets on the stable points (seeds as in (a)) and on one unstable point of seed 0
B = [];  out.pk = struct();
for s = seeds
    i1 = find(T1.seeds == s);
    xs = T1.xs{i1};  rg = T1.ranges{i1};  ar = T1.area_stable{i1};
    pts = [xs(:), rg, ar(:), ones(numel(xs), 1)];
    if s == 0 && ~isempty(T1.xu{i1})
        xu = T1.xu{i1}(1);  pts(end + 1, :) = [xu, xu - 30, xu + 30, NaN, 0]; %#ok<AGROW>
    end
    kqs = p3_kicks(ph, 'quenched', s, C);
    for h = hb
        kf = p3_kickfacs(kqs, W, h);
        for i = 1:size(pts, 1)
            if ~isfinite(pts(i, 2)), continue; end
            o = p3_run_packet(kqs, kf, h, pts(i, 1), pts(i, 2:3), W, ph, P3, C, false);
            B(end + 1, :) = [s, pts(i, 5), pts(i, 1), h, pts(i, 4), pts(i, 4) / (2 * pi * h), mean(o.wave(end - 19:end)), ...
                             mean(o.rays(end - 19:end)), min(o.wave), o.removed]; %#ok<AGROW>
            if s == 0
                out.pk.(sprintf('p%d_x%d_h%d_wave', pts(i, 5), round(pts(i, 1)), h)) = o.wave;
                out.pk.(sprintf('p%d_x%d_h%d_rays', pts(i, 5), round(pts(i, 1)), h)) = o.rays;
            end
        end
    end
end
out.packets = B;     % seed, stable (1) / unstable (0), x0, hbar, area, area/(2 pi hbar), wave end, rays end, wave min, removed
% (c) plane wave for M = 1, 2, 4, 8 and the fresh kick, against the M = 1 island x-ranges
Cm = [];
for M = [1 2 4 8 0]
    for h = hb
        for s = seeds
            if M == 0, kk = p3_kicks(ph, 'annealed', s, C); else, kk = p3_kicks(ph, 'repeat', s, C, 1, [], [], M); end
            o = p3_run_plane(kk, h, p3_in_ranges(W.XG, R{s + 1}, ph.cols), W, ph, false);
            Cm(end + 1, :) = [M, h, s, mean(o.share(k50)), p3_range_cover(R{s + 1}, ph.cols)]; %#ok<AGROW>
        end
    end
end
out.by_M = Cm;       % M (0 = fresh), hbar, seed, share, frame cover
out.xs0 = xs0;  out.xu0 = T1.seed0.xu;  out.ranges0 = rg0;
for h = hb
    k = A(:, 2) == h;
    fprintf('T6 hbar %d: plane share quenched %.3f, fresh %.3f, cover %.3f; removed %.1e / %.1e\n', h, mean(A(k, 3)), mean(A(k, 4)), mean(A(k, 5)), mean(A(k, 6)), mean(A(k, 7)));
end
end

%% ======================================================================== figures
% One panel per figure (the four T4 maps excepted), 760 x 520 at 200 dpi (kd3_fig, kd3_save),
% titles that state the finding with its number, error bars +-2 SE, a CSV behind each
% figure (data/matlab/csv). Plain words only (section 7 of the prompt).

function U = p3_u()
% non-ASCII characters by code, so this file stays plain ASCII
c = @p3_ch;
U.le = c(8804);  U.ge = c(8805);  U.pm = c(177);  U.x = c(215);  U.mi = c(8722);
U.lam = c(955);  U.sq = c(178);  U.to = c(8594);  U.ap = c(8776);  U.hb = c(8463);
U.psi = c(968);  U.pi = c(960);  U.en = c(8211);  U.sig = c(963);  U.inf = c(8734);
end

function s = p3_ch(k)
% one character by its Unicode code point: char(k) in MATLAB; Octave keeps text as UTF-8
% bytes, so there it is the UTF-8 encoding (lets the Octave smoke test draw the figures)
if exist('OCTAVE_VERSION', 'builtin') == 0, s = char(k); return; end
if k < 128, b = k;
elseif k < 2048, b = [192 + floor(k / 64), 128 + mod(k, 64)];
else, b = [224 + floor(k / 4096), 128 + mod(floor(k / 64), 64), 128 + mod(k, 64)];
end
s = char(b);
end

function s = p3_wrap(s, n)
% break a line at spaces into lines of at most n characters (newline-separated)
if isempty(s), return; end
w = strsplit(s, ' ');  L = {};  cur = '';
for i = 1:numel(w)
    if isempty(cur), t = w{i}; else, t = [cur ' ' w{i}]; end
    if numel(t) > n && ~isempty(cur), L{end + 1} = cur;  cur = w{i}; else, cur = t; end %#ok<AGROW>
end
L{end + 1} = cur;
s = strjoin(L, newline);
end

function s = p3_pct(v, d)
if nargin < 2, d = 1; end
s = sprintf(['%.' num2str(d) 'f%%'], 100 * v);
end

function s = p3_mns(v, fmt)
% a number with a true minus sign
if nargin < 2, fmt = '%.2f'; end
U = p3_u();
s = strrep(sprintf(fmt, v), '-', U.mi);
end

function [f, ax] = p3_fig(S3, name, ttl, sub, note)
C = kd3_palette();
set(groot, 'defaultTextInterpreter', 'none', 'defaultAxesTickLabelInterpreter', 'none');
try, set(groot, 'defaultLegendInterpreter', 'none'); catch, end
[f, ax] = kd3_fig(S3, name, p3_wrap(ttl, 82), p3_wrap(sub, 110));
set(f, 'Units', 'pixels', 'Position', [60 60 S3.FIG_W S3.FIG_H]);
set(ax, 'Position', [0.105 0.17 0.865 0.56], 'FontSize', 10);
if nargin > 4 && ~isempty(note)
    annotation(f, 'textbox', [0.01 0.005 0.98 0.075], 'String', p3_wrap(note, 140), 'EdgeColor', 'none', ...
               'FontSize', 8, 'Color', C.ink2, 'Interpreter', 'none', 'VerticalAlignment', 'bottom');
end
end

function p3_save(f, S3, P3, name, head, rows)
% PDF, then PNG + .fig (kd3_save), and the CSV behind the figure
if ~isfolder(S3.FOLDER), mkdir(S3.FOLDER); end
set(f, 'PaperUnits', 'inches', 'PaperSize', [S3.FIG_W S3.FIG_H] / 100, 'PaperPosition', [0 0 S3.FIG_W S3.FIG_H] / 100);
try, print(f, fullfile(S3.FOLDER, [name '.pdf']), '-dpdf'); catch, end
kd3_save(f, S3, name);
kd3_write_csv(fullfile(P3.DATA, 'csv', [name '.csv']), head, rows);
fprintf('  wrote %s\n', name);
end

function h = p3_eb(ax, x, m, se, col, logy, spec)
% mean +- 2 SE; on log axes points within 2 SE of zero are not drawn
if nargin < 7, spec = 'o-'; end
x = x(:);  m = m(:);  se = se(:);  se(~isfinite(se)) = 0;
ok = isfinite(m);
if logy, ok = ok & m > 2 * se & m > 0; end
h = p3_errbar(ax, x(ok), m(ok), 2 * se(ok), spec, 'Color', col, 'MarkerFaceColor', col, 'LineWidth', 1.6);
end

function h = p3_errbar(ax, x, y, lo, varargin)
% errorbar(ax, x, y, lo[, hi], spec, props...): data and line spec go to errorbar, the
% properties are set afterwards (Octave's errorbar takes no property pairs)
hi = lo;
if ~isempty(varargin) && isnumeric(varargin{1}), hi = varargin{1};  varargin(1) = []; end
spec = varargin{1};  props = varargin(2:end);
h = errorbar(ax, x, y, lo, hi, spec);
for i = 1:2:numel(props)
    try, set(h, props{i}, props{i + 1}); catch, end
end
end

function p3_vline(ax, x, yl, col, style)
for v = x(:).', plot(ax, [v v], yl, style, 'Color', col, 'LineWidth', 1.2); end
end

function p3_leg(ax, H, names, loc)
try
    legend(ax, H, names, 'Location', loc, 'Box', 'off', 'FontSize', 8.5);
catch
    legend(ax, H, names, 'Location', loc);
end
end

% ------------------------------------------------------------------------- T1
function p3_figs_t1(o, P3, S3, ph)
C = kd3_palette();  U = p3_u();  s0 = o.seed0;
% 1a
xs = s0.xs(:).';  xu = s0.xu(:).';  dp = s0.dp(:).';
[f, ax] = p3_fig(S3, 'P3_1a_kick_and_zeros', sprintf('Seed 0: the kick crosses zero going down at %d stable points, x* %s %s px', ...
    numel(xs), U.ap, strjoin(arrayfun(@(v) sprintf('%d', round(v)), xs, 'UniformOutput', false), ', ')), ...
    sprintf('repeated kick (quenched), seed 0, default strength; stable point: kick crosses zero going down with %s4 < Tau %s slope < 0', U.mi, U.x), ...
    'The same kick acts every cycle. Unstable point: kick crosses zero going up.');
plot(ax, [0 1920], [0 0], '--', 'Color', C.gray, 'LineWidth', 1);
h1 = plot(ax, 0:1919, dp, '-', 'Color', C.orange, 'LineWidth', 1.4);
h2 = plot(ax, xs, 0 * xs, 'o', 'MarkerFaceColor', C.purple, 'MarkerEdgeColor', C.purple, 'MarkerSize', 8);
h3 = plot(ax, xu, 0 * xu, 'o', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', C.ink2, 'MarkerSize', 7);
for v = xs, text(ax, v, 0.12 * max(abs(dp)), sprintf('%d', round(v)), 'Color', C.purple, 'HorizontalAlignment', 'center', 'FontWeight', 'bold'); end
yl = 1.35 * max(abs(dp));  xlim(ax, [0 1920]);  ylim(ax, [-yl 1.25 * yl]);
xlabel(ax, 'x (px)');  ylabel(ax, 'kick dp (px)');
p3_leg(ax, [h1 h2 h3], {'kick dp(x), repeated kick (quenched)', 'stable point (kick crosses zero going down)', 'unstable point (kick crosses zero going up)'}, 'northwest');
p3_save(f, S3, P3, 'P3_1a_kick_and_zeros', {'x (px)', 'kick dp (px)'}, [(0:1919).', dp(:)]);
% 1b
m = s0.mask;  st = P3.T1.STEP;
[f, ax] = p3_fig(S3, 'P3_1b_islands_vs_predicted', sprintf('Seed 0: island material (%s of the frame) surrounds all %d predicted stable points', ...
    p3_pct(s0.share), numel(xs)), sprintf('repeated kick, %d-px tracers at their start position; island material (stretch stopped growing): S grew less than 20%s from cycle %d to %d', ...
    st, U.x, o.cycles / 2, o.cycles), 'Dashed: predicted x* of the stable points; dots: (x*, 960).');
imagesc(ax, [0 1920 - st], [0 1920 - st], double(m));  colormap(ax, [1 1 1; C.orange]);  caxis(ax, [0 1]);
set(ax, 'YDir', 'normal');  p3_vline(ax, xs, [0 1920], C.ink, '--');
plot(ax, xs, 960 + 0 * xs, 'o', 'MarkerFaceColor', C.purple, 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
axis(ax, [0 1920 0 1920]);  xlabel(ax, 'x (px)');  ylabel(ax, 'y (px)');  grid(ax, 'off');
[yy, xx] = find(m);
p3_save(f, S3, P3, 'P3_1b_islands_vs_predicted', {'x (px), start position', 'y (px), start position'}, [(xx - 1) * st, (yy - 1) * st]);
% 1c
Hh = double(s0.low_hist);
[f, ax] = p3_fig(S3, 'P3_1c_low_stretch_branches_with_predicted_x', sprintf('Seed 0: %s of the low-stretch band material sits in island x-ranges covering %s of x (cycles %d%s%d)', ...
    p3_pct(s0.band_share_in, 0), p3_pct(s0.band_cover, 0), P3.T1.CBAND - 20, U.en, P3.T1.CBAND), ...
    'the three bands (every 0.5 px in x, 2 px in y), material with S <= 2 per 4-px bin of x, against cycle; repeated kick', ...
    'Dashed: predicted stable points; orange bars: island x-ranges on y = 960. Colour: log10 of the amount of S <= 2 material per bin.');
imagesc(ax, [2 1918], [0 size(Hh, 1) - 1], log10(max(Hh, 0.5)));  colormap(ax, kd3_blues(256));
set(ax, 'YDir', 'normal');  p3_vline(ax, xs, [0 size(Hh, 1)], C.orange, '--');
for i = 1:size(s0.ranges, 1)
    if isfinite(s0.ranges(i, 1)), plot(ax, s0.ranges(i, :), [1 1] * (size(Hh, 1) + 1), '-', 'Color', C.orange, 'LineWidth', 5); end
end
xlim(ax, [0 1920]);  ylim(ax, [0 size(Hh, 1) + 2]);  xlabel(ax, 'x (px)');  ylabel(ax, 'cycle');  grid(ax, 'off');
[cy, cx] = ndgrid(0:size(Hh, 1) - 1, (0:size(Hh, 2) - 1) * 4 + 2);
p3_save(f, S3, P3, 'P3_1c_low_stretch_branches_with_predicted_x', {'cycle', 'x bin centre (px)', 'S <= 2 band material'}, [cy(:), cx(:), Hh(:)]);
% 1d
n = o.stable_per_seed;  fb = o.found_b_per_seed;  fc = o.found_c_per_seed;  sd = o.seeds;
[f, ax] = p3_fig(S3, 'P3_1d_found_per_seed', sprintf('Island material within 30 px of every predicted stable point: %d of %d (%d seeds)', sum(fb), sum(n), numel(sd)), ...
    sprintf('repeated kick, seeds %d%s%d; island test at cycle %d (%d%s%d), 2-px tracers; low-stretch test at cycle 60', sd(1), U.en, sd(end), o.cycles, o.cycles / 2, U.to, o.cycles), ...
    sprintf('Grey: stable points predicted from the kick alone. %d of %d also have S <= 2 material within 60 px at cycle 60.', sum(fc), sum(n)));
h1 = bar(ax, sd, n, 0.8, 'FaceColor', [0.78 0.78 0.78], 'EdgeColor', 'none');
h2 = bar(ax, sd, fb, 0.55, 'FaceColor', C.orange, 'EdgeColor', 'none');
h3 = plot(ax, sd, fc, 'o', 'MarkerFaceColor', C.purple, 'MarkerEdgeColor', C.purple);
ylim(ax, [0 max(n) + 2]);  xlabel(ax, 'seed');  ylabel(ax, 'stable points in the frame');
p3_leg(ax, [h1 h2 h3], {'predicted stable points', 'with island material within 30 px', 'with S <= 2 material within 60 px (cycle 60)'}, 'northwest');
p3_save(f, S3, P3, 'P3_1d_found_per_seed', {'seed', 'predicted stable points', 'found (island, 30 px)', 'found (S <= 2, 60 px)'}, [sd(:), n(:), fb(:), fc(:)]);
% 1e
Uu = o.unpredicted;  a = [Uu.area];  d = [Uu.dist_stable];
va = cell2mat(cellfun(@(v) v(:), o.area_stable(:), 'UniformOutput', false));  ma = median(va(isfinite(va)));
[f, ax] = p3_fig(S3, 'P3_1e_unpredicted_islands', sprintf('%d island regions cross y = 960 away from any predicted point; they hold %s of the island area', ...
    numel(Uu), p3_pct(o.area_unpredicted / o.area_island_current)), ...
    'repeated kick; island material at the last cycle placed where it is now (2-px grid, 8-connected); regions touching y = 960 that neither hold nor surround a predicted stable point', ...
    sprintf('%d of them are 400 px%s or larger. Regions that hold a predicted point: %s of the island area. Area = island parcels %s 4 px%s.', ...
    nnz(a >= 400), U.sq, p3_pct(o.area_predicted / o.area_island_current), U.x, U.sq));
set(ax, 'YScale', 'log');
if ~isempty(a), scatter(ax, d, a, 22, C.orange, 'filled'); end
plot(ax, [0 450], [ma ma], '--', 'Color', C.ink, 'LineWidth', 1.2);
text(ax, 445, ma * 1.2, 'median island at a predicted point', 'HorizontalAlignment', 'right', 'FontSize', 8.5);
xlim(ax, [0 450]);  xlabel(ax, 'distance along x to the nearest predicted stable point (px)');  ylabel(ax, ['area of a region with no predicted point (px' U.sq ')']);
p3_save(f, S3, P3, 'P3_1e_unpredicted_islands', {'seed', 'region area (px2)', 'x where it crosses y = 960 (px)', 'distance to nearest stable point (px)'}, ...
        [[Uu.seed].', a(:), [Uu.x].', d(:)]);
end

% ------------------------------------------------------------------------- T2
function p3_figs_t2(o, P3, S3, ph) %#ok<INUSD>
C = kd3_palette();  U = p3_u();
G = [o.by_g.g];  m = [o.by_g.measured];  se = [o.by_g.se];  p = [o.by_g.predicted];
gg = exp(linspace(log(0.2), log(14), 200));  pp = o.rice * (1 - exp(-8 ./ (gg * o.sig_a).^2));
[f, ax] = p3_fig(S3, 'P3_2a_channels_vs_kick_strength', sprintf('Stable points per frame follow the prediction from the kick alone at all %d strengths (largest gap %.1f SE)', ...
    numel(G), max(abs([o.by_g.z]))), sprintf('kick only (no tracking), %d seeds per strength, lc = 0.05; stable point: kick crosses zero going down with %s4 < Tau %s slope < 0', o.nseed, U.mi, U.x), ...
    sprintf('Error bars %s2 SE. At default strength: %.3f %s %.3f measured, %.2f predicted.', U.pm, m(G == 1), U.pm, se(G == 1), p(G == 1)));
set(ax, 'XScale', 'log');
h1 = plot(ax, [0.2 14], [1 1] * o.downhill, ':', 'Color', C.gray, 'LineWidth', 1.6);
h2 = plot(ax, gg, pp, '--', 'Color', C.ink, 'LineWidth', 1.5);
h3 = p3_eb(ax, G, m, se, C.orange, false, 'o');
xlim(ax, [0.2 14]);  ylim(ax, [0 5.6]);  set(ax, 'XTick', [0.25 0.5 1 2 4 8 12]);
xlabel(ax, ['kick strength (' U.x ' default)']);  ylabel(ax, 'stable points per frame');
p3_leg(ax, [h1 h2 h3], {sprintf('all downhill crossings (measured, %.2f)', o.downhill), 'prediction from the kick alone', 'stable points (measured)'}, 'southwest');
p3_save(f, S3, P3, 'P3_2a_channels_vs_kick_strength', {'kick strength (x default)', 'stable points per frame', 'SE', 'prediction from the kick alone', 'difference in SE'}, ...
        [G(:), m(:), se(:), p(:), [o.by_g.z].']);
A = o.area;  g = [A.g];
i05 = find(g == 0.5);  i1 = find(g == 1);  i8 = find(g == 8);
[f, ax] = p3_fig(S3, 'P3_2b_island_area_vs_kick_strength', sprintf('Island area falls with kick strength: %s %s %s %s %s of the frame at strength 0.5, 1, 8 (100%s200 test)', ...
    p3_pct(A(i05).share_100), U.to, p3_pct(A(i1).share_100), U.to, p3_pct(A(i8).share_100, 2), U.to), ...
    sprintf('repeated kick, %d seeds, 4-px tracers, %d cycles', numel(P3.T2.B_SEEDS), P3.T2.B_CYCLES), ...
    sprintf('Error bars %s2 SE; points within 2 SE of zero are not drawn.', U.pm));
set(ax, 'YScale', 'log', 'XScale', 'log');
h1 = p3_eb(ax, g, 100 * [A.share_100], 100 * [A.se_100], C.orange, true, 'o-');
h2 = p3_eb(ax, g, 100 * [A.share_strict], 100 * [A.se_strict], C.purple, true, 's--');
xlabel(ax, ['kick strength (' U.x ' default)']);  ylabel(ax, 'island material (% of frame)');
p3_leg(ax, [h1 h2], {['island material, 100' U.to '200 test'], ['island material, 200' U.to '400 test']}, 'southwest');
p3_save(f, S3, P3, 'P3_2b_island_area_vs_kick_strength', {'kick strength', 'island % 100->200', 'SE', 'island % 200->400', 'SE'}, ...
        [g(:), 100 * [A.share_100].', 100 * [A.se_100].', 100 * [A.share_strict].', 100 * [A.se_strict].']);
L = o.by_lc;  lc = [L.lc];  i3 = numel(lc);
[f, ax] = p3_fig(S3, 'P3_2c_channels_vs_correlation_length', sprintf('Stable points against correlation length: %.2f vs %.2f predicted at lc = %g (%s SE)', ...
    L(i3).stable, L(i3).predicted, lc(i3), p3_mns(L(i3).z, '%.1f')), ...
    sprintf('kick only, a_rms held at %.2f by scaling K; %d seeds (filled); check with %d seeds (open)', o.sig_a, o.nseed, P3.T2.DIAG_NSEED), ...
    sprintf('Error bars %s2 SE. Open purple: a kick with the same spectrum but Gaussian (random amplitudes); the script''s kick has fixed amplitudes and random phases.', U.pm));
set(ax, 'XScale', 'log', 'YScale', 'log');
h1 = plot(ax, lc, [L.predicted], '--', 'Color', C.ink, 'LineWidth', 1.5);
h2 = p3_eb(ax, lc, [L.stable], [L.stable_se], C.orange, true, 'o');
D = o.diag;
h3 = p3_eb(ax, [D.lc] * 1.04, [D.script], [D.script_se], C.orange, true, 's');  set(h3, 'MarkerFaceColor', 'w');
h4 = p3_eb(ax, [D.lc] * 1.08, [D.gaussian], [D.gaussian_se], C.purple, true, 'd');  set(h4, 'MarkerFaceColor', 'w');
set(ax, 'XTick', lc);  xlim(ax, [0.02 0.125]);  xlabel(ax, ['kick correlation length lc (' U.x ' frame width)']);  ylabel(ax, 'stable points per frame');
p3_leg(ax, [h1 h2 h3 h4], {'prediction from the kick alone', 'measured, script kick', 'measured, script kick, more seeds', 'same spectrum, Gaussian kick'}, 'northeast');
p3_save(f, S3, P3, 'P3_2c_channels_vs_correlation_length', {'lc', 'stable points', 'SE', 'prediction', 'SE difference'}, [lc(:), [L.stable].', [L.stable_se].', [L.predicted].', [L.z].']);
end

% ------------------------------------------------------------------------- T3
function p3_figs_t3(o, P3, S3, ph)
C = kd3_palette();  U = p3_u();
modes = {'annealed', 'quenched', 'cosine'};
cols = {C.blue, C.orange, C.green};
nm = {'fresh kick (annealed)', 'repeated kick (quenched)', 'sine kick (cosine)'};
EB = [U.pm '2 SE'];
% 3a
q = o.quenched;  a = o.annealed;  c = o.cosine;
[f, ax] = p3_fig(S3, 'P3_3a_low_stretch_share_vs_cycle', sprintf('Low-stretch share: the fresh kick falls as e^(%s%.3f %s cycle); the repeated kick still has %s at cycle 200', ...
    U.mi, a.rate, U.x, p3_pct(mean(q.P(:, min(201, end))), 2)), ...
    sprintf('share of tracers with S <= 2; %d seeds (repeated, fresh), %d shifted grids (sine)', o.seeds, o.seeds), ...
    sprintf('Lines: mean over runs; zero shares are not drawn on the log axis. Fit over cycles 20%s60.', U.en));
set(ax, 'YScale', 'log');  H = [];
for i = 1:3
    P = mean(o.(modes{i}).P, 1);  P(P <= 0) = NaN;
    H(i) = plot(ax, 0:numel(P) - 1, P, '-', 'Color', cols{i}, 'LineWidth', 1.6); %#ok<AGROW>
end
NN = 20:60;  Pa = mean(a.P, 1);
A0 = exp(mean(log(Pa(NN + 1))) + a.rate * mean(NN));
H(4) = plot(ax, NN, A0 * exp(-a.rate * NN), '--', 'Color', C.ink, 'LineWidth', 1.4);
xlabel(ax, 'cycle');  ylabel(ax, 'share with S <= 2');  xlim(ax, [0 o.Cq]);
p3_leg(ax, H, [nm, {sprintf('fit: e^(%s%.3f %s cycle)', U.mi, a.rate, U.x)}], 'southeast');
p3_save(f, S3, P3, 'P3_3a_low_stretch_share_vs_cycle', {'cycle', 'repeated', 'sine'}, [(0:o.Cq).', mean(q.P, 1).', mean(c.P, 1).']);
% 3b
[f, ax] = p3_fig(S3, 'P3_3b_low_stretch_share_log_log', sprintf('Repeated kick: the low-stretch share falls as cycle^(%s) from cycle 100 to %d (%s at %d)', ...
    p3_mns(q.exponent, '%.2f'), o.Cq, p3_pct(q.P_mean(end), 3), q.P_at(end)), ...
    sprintf('share of tracers with S <= 2, %d seeds; sine kick: %d shifted grids', o.seeds, o.seeds), ...
    sprintf('Sine kick exponent %s. Fit over 40 log-spaced cycles from 100 to %d.', p3_mns(c.exponent), o.Cq));
set(ax, 'XScale', 'log', 'YScale', 'log');
h1 = plot(ax, 1:o.Cq, mean(q.P(:, 2:end), 1), '-', 'Color', C.orange);
h2 = plot(ax, 1:o.Cq, mean(c.P(:, 2:end), 1), '-', 'Color', C.green);
Nf = [100 o.Cq];  Pq = mean(q.P, 1);  A0 = Pq(101) / 100^q.exponent;
h3 = plot(ax, Nf, A0 * Nf.^q.exponent, '--', 'Color', C.ink, 'LineWidth', 1.5);
xlabel(ax, 'cycle');  ylabel(ax, 'share with S <= 2');
p3_leg(ax, [h1 h2 h3], {nm{2}, nm{3}, sprintf('fit: cycle^(%s)', p3_mns(q.exponent))}, 'southwest');
p3_save(f, S3, P3, 'P3_3b_low_stretch_share_log_log', {'cycle', 'repeated', 'sine'}, [(1:o.Cq).', mean(q.P(:, 2:end), 1).', mean(c.P(:, 2:end), 1).']);
% 3c
if isfield(q, 'island')
    lab = {['100' U.to '200'], ['250' U.to '500'], ['500' U.to '1000'], ['200' U.to '400 cut 5' U.x], ...
           ['200' U.to '400 cut 20' U.x], ['200' U.to '400 cut 100' U.x]};
    vq = 100 * [q.island(:).', q.island_cut(:).'];  eq = 100 * [q.island_se(:).', q.island_cut_se(:).'];
    vc = 100 * [c.island(:).', c.island_cut(:).'];  ec = 100 * [c.island_se(:).', c.island_cut_se(:).'];
    [f, ax] = p3_fig(S3, 'P3_3c_island_share_by_window', sprintf('Island material stays as the window moves later: %s, %s, %s of the frame (repeated kick)', ...
        p3_pct(q.island(1)), p3_pct(q.island(2)), p3_pct(q.island(3))), ...
        sprintf('island material = S grew less than 20%s over the window; ratio 5 and 100: the 200%s400 window with that cut; %d seeds / %d grids', U.x, U.to, o.seeds, o.seeds), ...
        sprintf('Error bars %s. Fresh kick: no island material (T4, M = %s).', EB, U.inf));
    x = 1:6;
    h1 = bar(ax, x - 0.18, vq, 0.34, 'FaceColor', C.orange, 'EdgeColor', 'none');
    h2 = bar(ax, x + 0.18, vc, 0.34, 'FaceColor', C.green, 'EdgeColor', 'none');
    p3_errbar(ax, x - 0.18, vq, 2 * eq, 'k.', 'LineStyle', 'none');  p3_errbar(ax, x + 0.18, vc, 2 * ec, 'k.', 'LineStyle', 'none');
    set(ax, 'XTick', x, 'XTickLabel', lab);  ylim(ax, [0 max([vq vc]) * 1.25]);
    xlabel(ax, 'window and cut');  ylabel(ax, 'island material (% of frame)');
    p3_leg(ax, [h1 h2], nm(2:3), 'northeast');
    p3_save(f, S3, P3, 'P3_3c_island_share_by_window', {'window or cut', 'repeated %', 'SE', 'sine %', 'SE'}, [lab(:), num2cell([vq(:), eq(:), vc(:), ec(:)])]);
    % 3d
    NS = q.NS;  i2 = 2;
    [f, ax] = p3_fig(S3, 'P3_3d_what_S_le_2_sees', sprintf('One S %s 2 snapshot sees a shrinking part of the islands: %s of island material at cycle %d, %s at %d (repeated kick)', ...
        U.le, p3_pct(q.sees(i2, 1), 0), NS(1), p3_pct(q.sees(i2, NS == 400), 1), 400), ...
        sprintf('island material from the strict test (200%s400); %d seeds, 4-px tracers; dashed: of the S <= 2 tracers, the share that is island material', U.to, o.seeds), ...
        sprintf('Error bars %s; values within 2 SE of zero are not drawn. Fresh kick: no island material, so nothing to see.', EB));
    set(ax, 'XScale', 'log', 'YScale', 'log');
    h1 = p3_eb(ax, NS, 100 * q.sees(i2, :), 100 * q.sees_se(i2, :), C.orange, true, 'o-');
    h2 = p3_eb(ax, NS, 100 * q.prec(i2, :), 100 * q.prec_se(i2, :), C.orange, true, 'o--');  set(h2, 'MarkerFaceColor', 'w');
    h3 = p3_eb(ax, NS, 100 * c.sees(i2, :), 100 * c.sees_se(i2, :), C.green, true, 'o-');
    h4 = p3_eb(ax, NS, 100 * c.prec(i2, :), 100 * c.prec_se(i2, :), C.green, true, 'o--');  set(h4, 'MarkerFaceColor', 'w');
    set(ax, 'XTick', NS);  xlabel(ax, 'cycle of the snapshot');  ylabel(ax, 'share (%)');
    p3_leg(ax, [h1 h2 h3 h4], {[nm{2} ': island material with S <= 2'], [nm{2} ': S <= 2 tracers that are island material'], ...
        [nm{3} ': island material with S <= 2'], [nm{3} ': S <= 2 tracers that are island material']}, 'southwest');
    p3_save(f, S3, P3, 'P3_3d_what_S_le_2_sees', {'cycle', 'repeated: island with S<=2 (%)', 'repeated: S<=2 that is island (%)', 'sine: island with S<=2 (%)', 'sine: S<=2 that is island (%)'}, ...
            [NS(:), 100 * q.sees(i2, :).', 100 * q.prec(i2, :).', 100 * c.sees(i2, :).', 100 * c.prec(i2, :).']);
    % 3g
    k4 = find(NS == 400);
    [f, ax] = p3_fig(S3, 'P3_3g_by_cutoff', sprintf('The cutoff moves the levels, not the picture: S %s 1.5 / 2 / 3 see %s / %s / %s of island material at cycle 400', ...
        U.le, p3_pct(q.sees(1, k4)), p3_pct(q.sees(2, k4)), p3_pct(q.sees(3, k4))), ...
        sprintf('repeated kick and sine kick, island material from the strict test; %d seeds / grids', o.seeds), sprintf('Error bars %s.', EB));
    x = 1:3;
    h1 = bar(ax, x - 0.18, 100 * q.sees(:, k4), 0.34, 'FaceColor', C.orange, 'EdgeColor', 'none');
    h2 = bar(ax, x + 0.18, 100 * c.sees(:, k4), 0.34, 'FaceColor', C.green, 'EdgeColor', 'none');
    p3_errbar(ax, x - 0.18, 100 * q.sees(:, k4), 200 * q.sees_se(:, k4), 'k.', 'LineStyle', 'none');
    set(ax, 'XTick', x, 'XTickLabel', {'S <= 1.5', 'S <= 2', 'S <= 3'});  ylim(ax, [0 max(100 * [q.sees(:, k4); c.sees(:, k4)]) * 1.3]);
    xlabel(ax, 'cutoff');  ylabel(ax, 'island material below the cutoff at cycle 400 (%)');
    p3_leg(ax, [h1 h2], nm(2:3), 'northwest');
    p3_save(f, S3, P3, 'P3_3g_by_cutoff', {'cutoff', 'repeated (%)', 'SE', 'sine (%)', 'SE'}, [ph.cuts(:), 100 * q.sees(:, k4), 100 * q.sees_se(:, k4), 100 * c.sees(:, k4), 100 * c.sees_se(:, k4)]);
end
% 3e
SN = P3.T3.SNAP;  i2 = 2;
mis = cellfun(@(md) 100 * (1 - o.(md).miss(i2, :)), modes, 'UniformOutput', false);
all_ = [mis{:}];
[f, ax] = p3_fig(S3, 'P3_3e_snapshot_miss', sprintf('A one-cycle snapshot misses %s%s%s of the tracers that are S %s 2 within two cycles of it', ...
    p3_pct(min(all_) / 100, 0), U.en, p3_pct(max(all_) / 100, 0), U.le), ...
    sprintf('tracers with S <= 2 at any of cycles N%s2 .. N+2; the share not flagged at cycle N itself; %d seeds / grids', U.mi, o.seeds), sprintf('Error bars %s.', EB));
H = [];
for i = 1:3, H(i) = p3_eb(ax, SN, mis{i}, 100 * o.(modes{i}).miss_se(i2, :), cols{i}, false, 'o-'); end %#ok<AGROW>
ylim(ax, [0 100]);  xlabel(ax, 'cycle N of the snapshot');  ylabel(ax, 'missed by the snapshot (%)');
p3_leg(ax, H, nm, 'northeast');
p3_save(f, S3, P3, 'P3_3e_snapshot_miss', {'cycle N', 'fresh (%)', 'repeated (%)', 'sine (%)'}, [SN(:), mis{1}(:), mis{2}(:), mis{3}(:)]);
% 3f
AH = P3.T3.AHEAD;  n20 = find(SN == 20);
pe = cellfun(@(md) 100 * squeeze(o.(md).pers(i2, n20, :)).', modes, 'UniformOutput', false);
[f, ax] = p3_fig(S3, 'P3_3f_persistence', sprintf('S %s 2 rarely lasts: of the tracers with S %s 2 at cycle 20, %s (repeated) and %s (fresh) stay %s 2 for 10 cycles', ...
    U.le, U.le, p3_pct(pe{2}(end) / 100), p3_pct(pe{1}(end) / 100, 2), U.le), ...
    sprintf('share of the tracers with S <= 2 at cycle 20 that stay S <= 2 at every one of the next cycles; %d seeds / grids', o.seeds), ...
    'Zero shares are not drawn on the log axis.');
set(ax, 'YScale', 'log');  H = [];
for i = 1:3, v = pe{i};  v(v <= 0) = NaN;  H(i) = plot(ax, AH, v, 'o-', 'Color', cols{i}, 'MarkerFaceColor', cols{i}); end %#ok<AGROW>
set(ax, 'XTick', AH);  xlabel(ax, 'cycles ahead');  ylabel(ax, 'still S <= 2 at every cycle (%)');
p3_leg(ax, H, nm, 'southwest');
p3_save(f, S3, P3, 'P3_3f_persistence', {'cycles ahead', 'fresh (%)', 'repeated (%)', 'sine (%)'}, [AH(:), pe{1}(:), pe{2}(:), pe{3}(:)]);
end

% ------------------------------------------------------------------------- T4
function p3_figs_t4(o, P3, S3, ph) %#ok<INUSD>
C = kd3_palette();  U = p3_u();
R1 = o.g1.rows;  R2 = o.g2.rows;
M1 = [R1.M];  k1 = M1 > 0;  M2 = [R2.M];  k2 = M2 > 0;
sh = @(R) 100 * [R.share];  se = @(R) 100 * [R.share_se];
s1 = sh(R1);  e1 = se(R1);  s2 = sh(R2);  e2 = se(R2);
i12 = find(M1 == 12, 1);  if isempty(i12), i12 = find(k1, 1, 'last'); end
[f, ax] = p3_fig(S3, 'P3_4a_island_area_vs_M', sprintf('Island area falls about e^(%s%.2f M): %s of the frame at M = 1, %s at M = %d (kick strength 1)', ...
    U.mi, o.g1.r, p3_pct(s1(1) / 100, 2), p3_pct(s1(i12) / 100, 3), M1(i12)), ...
    sprintf('strict test (200%s400), 4-px tracers; strength 1: %d seeds, strength 2: %d seeds; fit over the M whose mean exceeds 3 SE, weights 1/SE%s', ...
    U.to, size(o.g1.shares, 2), size(o.g2.shares, 2), U.sq), ...
    sprintf('Error bars %s2 SE; points within 2 SE of zero are not drawn. Equal-weight fits: r = %.3f (strength 1), %.3f (strength 2). Fresh kick: %d island parcels in all seeds.', ...
    U.pm, o.g1.r_unweighted, o.g2.r_unweighted, round(sum(o.g1.shares(end, :)) * 480^2)));
set(ax, 'YScale', 'log');
h1 = p3_eb(ax, M1(k1), s1(k1), e1(k1), C.ink, true, 'o');
h2 = p3_eb(ax, M2(k2), s2(k2), e2(k2), C.purple, true, 's');
mm = linspace(1, 16, 50);
h3 = plot(ax, mm, 100 * o.g1.A * exp(-o.g1.r * mm), '--', 'Color', C.ink, 'LineWidth', 1.2);
h4 = plot(ax, mm, 100 * o.g2.A * exp(-o.g2.r * mm), '--', 'Color', C.purple, 'LineWidth', 1.2);
xlim(ax, [0 17]);  xlabel(ax, 'kick repeats every M cycles');  ylabel(ax, 'island material (% of frame)');
p3_leg(ax, [h1 h2 h3 h4], {'kick strength 1', 'kick strength 2', sprintf('fit: %.1f%% %s e^(%s%.2f M)', 100 * o.g1.A, U.x, U.mi, o.g1.r), ...
    sprintf('fit: %.1f%% %s e^(%s%.2f M)', 100 * o.g2.A, U.x, U.mi, o.g2.r)}, 'northeast');
p3_save(f, S3, P3, 'P3_4a_island_area_vs_M', {'M (0 = fresh kick)', 'strength 1 (%)', 'SE', 'strength 2 (%)', 'SE'}, [M1(:), s1(:), e1(:), s2(:), e2(:)]);
% 4b: four tiles
if isfield(o, 'maps') && ~isempty(o.maps)
    sh4 = cellfun(@(m) mean(m(:)), o.maps);
    [f, ax0] = p3_fig(S3, 'P3_4b_island_maps_M1_2_4_8', sprintf('Island maps thin out as the kick repeats less often: %s of the frame at M = %s (seed 0)', ...
        strjoin(arrayfun(@(v) p3_pct(v, 2), sh4, 'UniformOutput', false), ', '), strjoin(arrayfun(@num2str, o.map_M, 'UniformOutput', false), ', ')), ...
        sprintf('kick strength 1, 2-px tracers drawn at their start position; orange: island material (stretch grew less than 20%s from cycle 200 to 400)', U.x), ...
        'One frame each; the kick repeats every M cycles. Counts and sizes over seeds in P3_4c.');
    set(ax0, 'Visible', 'off');
    W = 0.2;  G = 0.03;  L = 0.085;  Hh = W * S3.FIG_W / S3.FIG_H;
    rows = zeros(0, 3);
    for i = 1:numel(o.maps)
        ax = axes('Parent', f, 'Position', [L + (i - 1) * (W + G), 0.24, W, Hh]);
        m = o.maps{i};
        imagesc(ax, [0 1918], [0 1918], double(m));  colormap(ax, [1 1 1; C.orange]);  caxis(ax, [0 1]);
        set(ax, 'YDir', 'normal', 'XTick', [0 960 1920], 'YTick', [0 960 1920], 'FontSize', 8);  axis(ax, [0 1920 0 1920]);
        title(ax, sprintf('M = %d: %s', o.map_M(i), p3_pct(sh4(i), 2)), 'FontSize', 9);
        xlabel(ax, 'x (px)');  if i == 1, ylabel(ax, 'y (px)'); else, set(ax, 'YTickLabel', []); end
        [yy, xx] = find(m);
        rows = [rows; o.map_M(i) * ones(numel(xx), 1), (xx - 1) * 2, (yy - 1) * 2]; %#ok<AGROW>
    end
    p3_save(f, S3, P3, 'P3_4b_island_maps_M1_2_4_8', {'M', 'x (px), start position', 'y (px), start position'}, rows);
end
% 4c
n4 = [R1.nreg4];  n4s = [R1.nreg4_se];  a4 = [R1.mean_area4];  a4s = [R1.mean_area4_se];
i8 = find(M1 == 8, 1);  if isempty(i8), i8 = find(k1, 1, 'last'); end
[f, ax] = p3_fig(S3, 'P3_4c_island_count_and_size_vs_M', sprintf('Fewer islands, and smaller: from M = 1 to %d the count falls %.0f%s and the mean size %.0f%s (strength 1)', ...
    M1(i8), n4(1) / n4(i8), U.x, a4(1) / a4(i8), U.x), ...
    sprintf('island regions of at least 4 cells (64 px%s) on the 4-px start grid, 8-connected; each relative to M = 1; %d seeds', U.sq, size(o.g1.shares, 2)), ...
    sprintf('Error bars %s2 SE; points within 2 SE of zero are not drawn. At M = 1: %.0f regions per frame, mean %.0f px%s.', U.pm, n4(1), a4(1), U.sq));
set(ax, 'YScale', 'log');
h1 = p3_eb(ax, M1(k1), n4(k1) / n4(1), n4s(k1) / n4(1), C.purple, true, 'o-');
h2 = p3_eb(ax, M1(k1), a4(k1) / a4(1), a4s(k1) / a4(1), C.ink, true, 's-');
h3 = p3_eb(ax, M1(k1), s1(k1) / s1(1), e1(k1) / s1(1), C.gray, true, '^--');  set(h3, 'MarkerFaceColor', 'w');
xlim(ax, [0 17]);  xlabel(ax, 'kick repeats every M cycles');  ylabel(ax, 'relative to M = 1');
p3_leg(ax, [h1 h2 h3], {'number of island regions per frame', 'mean area of a region', 'total island material'}, 'southwest');
p3_save(f, S3, P3, 'P3_4c_island_count_and_size_vs_M', {'M', 'regions per frame (>= 4 cells)', 'SE', 'mean area (px2)', 'SE', 'island %'}, [M1(:), n4(:), n4s(:), a4(:), a4s(:), s1(:)]);
% 4d
p1 = o.product_g1;  p2 = o.product_g2;  M = 1:numel(p1);
[f, ax] = p3_fig(S3, 'P3_4d_stable_product_chance_vs_M', sprintf('A product of M random steps is stable %s of the time at M = 5 and %s at M = 16 (strength 1)', ...
    p3_pct(p1(5), 0), p3_pct(p1(16), 0)), sprintf('stable: |trace| < 2 for the product of M step matrices (kick, then drift); slopes drawn from 200 fresh kicks; %g products per M', P3.T4.PRODUCTS), ...
    'The binomial error of each point is below 0.1% (not drawn).');
h1 = plot(ax, M, p1, 'o-', 'Color', C.ink, 'MarkerFaceColor', C.ink);
h2 = plot(ax, M, p2, 's-', 'Color', C.purple, 'MarkerFaceColor', C.purple);
ylim(ax, [0 1]);  xlim(ax, [0 17]);  xlabel(ax, 'M (steps in the product)');  ylabel(ax, 'chance the product is stable');
p3_leg(ax, [h1 h2], {'kick strength 1 (default)', 'kick strength 2'}, 'northeast');
p3_save(f, S3, P3, 'P3_4d_stable_product_chance_vs_M', {'M', 'chance stable, strength 1', 'chance stable, strength 2'}, [M(:), p1(:), p2(:)]);
end

% ------------------------------------------------------------------------- T5
function p3_figs_t5(o, P3, S3, ph) %#ok<INUSD>
C = kd3_palette();  U = p3_u();
modes = {'annealed', 'quenched'};  cols = {C.blue, C.orange};
nm = {'fresh kick (annealed)', 'repeated kick (quenched)'};
q = o.quenched;  a = o.annealed;
% 5a
lab = arrayfun(@(w) sprintf('%d%s%d', w.window(1), U.en, w.window(2)), q.within, 'UniformOutput', false);
[f, ax] = p3_fig(S3, 'P3_5a_life_vs_birth_stretch_by_window', sprintf('Within each birth window, more-stretched branches die sooner in the repeated kick: pooled correlation %s', ...
    p3_mns(q.within_pooled)), sprintf('Spearman correlation of lifetime with stretch at birth (amount-weighted mean ln S), by birth cycle; %d seeds %s 3 bands, %d cycles', o.seeds, U.x, o.cycles), ...
    sprintf('Error bars: %s2 SE from the Fisher transform (SE = 1.03/sqrt(n%s3)); windows with fewer than 5 branches not drawn. Branches still alive at the end left out.', U.pm, U.mi));
H = [];  rows = {};
for j = 1:2
    W = o.(modes{j}).within;  r = [W.rho];  n = [W.n];
    z = atanh(max(min(r, 0.999), -0.999));  sez = 1.03 ./ sqrt(max(n - 3, 1));
    lo = r - tanh(z - 2 * sez);  hi = tanh(z + 2 * sez) - r;  ok = n >= 5;
    x = (1:numel(r)) + (j - 1.5) * 0.12;
    H(j) = p3_errbar(ax, x(ok), r(ok), lo(ok), hi(ok), 'o-', 'Color', cols{j}, 'MarkerFaceColor', cols{j}); %#ok<AGROW>
    H(j + 2) = plot(ax, [0.5 numel(r) + 0.5], [1 1] * o.(modes{j}).within_pooled, '--', 'Color', cols{j}, 'LineWidth', 1); %#ok<AGROW>
    for i = 1:numel(r), rows(end + 1, :) = {nm{j}, lab{i}, n(i), r(i)}; end %#ok<AGROW>
end
plot(ax, [0.5 numel(lab) + 0.5], [0 0], '-', 'Color', C.gray, 'LineWidth', 1);
set(ax, 'XTick', 1:numel(lab), 'XTickLabel', lab);  ylim(ax, [-1 1]);  xlim(ax, [0.5 numel(lab) + 0.5]);
xlabel(ax, 'birth window (cycle)');  ylabel(ax, 'correlation of lifetime with stretch at birth');
p3_leg(ax, H, [nm, {['fresh kick, pooled ' p3_mns(a.within_pooled)], ['repeated kick, pooled ' p3_mns(q.within_pooled)]}], 'northwest');
p3_save(f, S3, P3, 'P3_5a_life_vs_birth_stretch_by_window', {'kick', 'birth window (cycle)', 'branches', 'Spearman correlation'}, rows);
% 5b
[f, ax] = p3_fig(S3, 'P3_5b_regression', sprintf('Repeated kick: stretch at birth, not birth time, sets lifetime (%s vs %s per standard deviation)', ...
    p3_mns(q.reg_lnS), p3_mns(q.reg_t0)), sprintf('ln(lifetime) ~ birth cycle + ln S at birth, both standardised; %d seeds %s 3 bands, %d cycles', o.seeds, U.x, o.cycles), ...
    sprintf('Error bars: 95%% range from %d resamples of the seeds. Fresh kick: birth cycle and stretch at birth correlate %s, so its two numbers cannot be separated.', P3.T5.BOOT, p3_mns(a.rho.t0_lnS, '%+.2f')));
H = [];  rows = {};
for j = 1:2
    s = o.(modes{j});  v = [s.reg_t0, s.reg_lnS];  ci = [s.reg_t0_ci(:).'; s.reg_lnS_ci(:).'];
    x = [1 2] + (j - 1.5) * 0.22;
    H(j) = p3_errbar(ax, x, v, v - ci(:, 1).', ci(:, 2).' - v, 'o', 'Color', cols{j}, 'MarkerFaceColor', cols{j}, 'LineWidth', 1.6); %#ok<AGROW>
    for i = 1:2, text(ax, x(i) + 0.05, v(i), p3_mns(v(i), '%+.2f'), 'Color', cols{j}, 'FontSize', 9); end
    rows = [rows; {nm{j}, 'birth cycle', v(1), ci(1, 1), ci(1, 2)}; {nm{j}, 'ln S at birth', v(2), ci(2, 1), ci(2, 2)}]; %#ok<AGROW>
end
plot(ax, [0.4 2.6], [0 0], '-', 'Color', C.gray, 'LineWidth', 1);
set(ax, 'XTick', [1 2], 'XTickLabel', {'birth cycle', 'stretch at birth (ln S)'});  xlim(ax, [0.4 2.6]);
ylabel(ax, 'change in ln(lifetime) per standard deviation');
p3_leg(ax, H, nm, 'southwest');
p3_save(f, S3, P3, 'P3_5b_regression', {'kick', 'predictor', 'coefficient', '2.5% resample', '97.5% resample'}, rows);
% 5c
lab = {['1' U.en '1.5'], ['1.5' U.en '2'], ['2' U.en '3'], ['3' U.en '5'], ['5' U.en '10'], '10+'};
[f, ax] = p3_fig(S3, 'P3_5c_median_life_by_birth_stretch', 'No step at S = 2: median branch lifetime falls smoothly with stretch at birth (repeated kick, born after cycle 5)', ...
    sprintf('median lifetime of branches that ended inside the run, by S at birth (amount-weighted); %d seeds %s 3 bands, %d cycles', o.seeds, U.x, o.cycles), ...
    'Bins with fewer than 5 branches not drawn. Branch counts per bin in the CSV.');
H = [];  names = {};  rows = {};
for j = [2 1]
    for when = {'after5', 'before5'}
        B = o.(modes{j}).median_by_S.(when{1});  md = [B.median];  n = [B.n];  ok = n >= 5;  x = 1:numel(md);
        if strcmp(when{1}, 'after5'), st = '-';  mf = cols{j}; else, st = '--';  mf = 'w'; end
        H(end + 1) = plot(ax, x(ok), md(ok), ['o' st], 'Color', cols{j}, 'MarkerFaceColor', mf); %#ok<AGROW>
        names{end + 1} = sprintf('%s, born %s cycle 5', nm{j}, p3_if(strcmp(when{1}, 'after5'), 'after', 'before')); %#ok<AGROW>
        for i = 1:numel(md), rows(end + 1, :) = {nm{j}, when{1}, lab{i}, n(i), md(i), B(i).km}; end %#ok<AGROW>
    end
end
plot(ax, [2.5 2.5], [0 5.5], ':', 'Color', C.gray, 'LineWidth', 1.4);  text(ax, 2.55, 0.2, 'S = 2', 'Color', C.ink2, 'FontSize', 9);
set(ax, 'XTick', 1:6, 'XTickLabel', lab);  xlim(ax, [0.5 6.5]);  ylim(ax, [0 6.6]);
xlabel(ax, 'stretch at birth S');  ylabel(ax, 'median lifetime (cycles)');
p3_leg(ax, H, names, 'north');
p3_save(f, S3, P3, 'P3_5c_median_life_by_birth_stretch', {'kick', 'born', 'S at birth', 'branches', 'median lifetime (cycles)', 'Kaplan-Meier median (cycles)'}, rows);
% 5d
if isfield(q, 'long_at_islands')
    L = q.long_at_islands;  v = 100 * [L.share_in, L.share_all_in, L.frame_cover];
    [f, ax] = p3_fig(S3, 'P3_5d_long_branches_at_channels', sprintf('%s of long-lived branches (%s 10 cycles) sit in island x-ranges that cover %s of x (repeated kick)', ...
        p3_pct(L.share_in, 0), U.ge, p3_pct(L.frame_cover, 0)), sprintf('mean x of each branch against the island x-ranges on y = 960 from T1; %d seeds %s 3 bands, %d cycles', o.seeds, U.x, o.cycles), ...
        sprintf('%d long-lived branches. The ranges are where the island crosses the straight-ahead row y = 960.', L.n_long));
    b = bar(ax, 1:3, v, 0.6, 'EdgeColor', 'none');
    try, b.FaceColor = 'flat';  b.CData = [C.orange; kd3_tint(C.orange, 0.45); C.gray]; catch, set(b, 'FaceColor', C.orange); end
    for i = 1:3, text(ax, i, v(i) + 3, sprintf('%.0f%%', v(i)), 'HorizontalAlignment', 'center'); end
    set(ax, 'XTick', 1:3, 'XTickLabel', {'long-lived branches', 'all branches', 'share of x covered'});  ylim(ax, [0 100]);
    ylabel(ax, 'inside island x-ranges (%)');
    p3_save(f, S3, P3, 'P3_5d_long_branches_at_channels', {'group', 'share inside island x-ranges (%)'}, {'long-lived branches', v(1); 'all branches', v(2); 'share of x covered', v(3)});
end
end

% ------------------------------------------------------------------------- T6
function p3_figs_t6(o, P3, S3, ph) %#ok<INUSD>
C = kd3_palette();  U = p3_u();
hb = o.hbars;  h0 = 20;  if ~any(hb == h0), h0 = hb(1); end
A = o.plane;
for mode = {'quenched', 'annealed'}
    isq = strcmp(mode{1}, 'quenched');
    I = double(o.img.(sprintf('%s_h%d', p3_if(isq, 'q', 'a'), h0))) * 480;
    r0 = A(A(:, 1) == 0 & A(:, 2) == h0, :);  ra = A(A(:, 2) == h0, :);
    sh = r0(p3_if(isq, 3, 4));  cov = r0(5);
    name = sprintf('P3_6%s_wave_branched_flow_%s', p3_if(isq, 'a', 'b'), mode{1});
    [f, ax] = p3_fig(S3, name, sprintf('Wave in the %s: %s of |%s|%s inside island x-ranges that cover %s of x (seed 0, %s = %d)', ...
        p3_if(isq, 'repeated kick', 'fresh kick'), p3_pct(sh, 0), U.psi, U.sq, p3_pct(cov, 0), U.hb, h0), ...
        sprintf('plane wave started straight ahead (p = 0); |%s|%s against x and cycle, 4-px bins; shares over cycles 50%s%d; %s', U.psi, U.sq, U.en, o.cycles, ...
        p3_if(isq, 'repeated kick (quenched)', 'fresh kick (annealed)')), ...
        sprintf('Seeds %s at %s = %d: %s (repeated) and %s (fresh) inside, against %s cover. Same colour scale in P3_6a and P3_6b. Colour: log10 of |%s|%s (1 = uniform). Dashed: predicted stable points.', ...
        mat2str(o.seeds), U.hb, h0, p3_pct(mean(ra(:, 3)), 0), p3_pct(mean(ra(:, 4)), 0), p3_pct(mean(ra(:, 5)), 0), U.psi, U.sq));
    imagesc(ax, [2 1918], [1 size(I, 1)], log10(max(I, 1e-3)));  colormap(ax, kd3_blues(256));  caxis(ax, [-1 log10(30)]);
    set(ax, 'YDir', 'normal');  colorbar(ax);  p3_vline(ax, o.xs0, [0 size(I, 1)], C.orange, '--');
    xlim(ax, [0 1920]);  xlabel(ax, 'x (px)');  ylabel(ax, 'cycle');  grid(ax, 'off');
    [cy, cx] = ndgrid(1:size(I, 1), (0:size(I, 2) - 1) * 4 + 2);
    p3_save(f, S3, P3, name, {'cycle', 'x bin centre (px)', 'wave |psi|^2 (1 = uniform)'}, [cy(:), cx(:), I(:)]);
end
% 6c
B = o.packets;  st = B(:, 2) == 1 & isfinite(B(:, 6));  un = find(B(:, 2) == 0, 1);
w = B(st, 7);  r = B(st, 8);  a = B(st, 6);  h = B(st, 4);
[f, ax] = p3_fig(S3, 'P3_6c_wave_kept_in_island', sprintf('Wave packets stay in their islands as rays do (largest gap %.0f points): median kept %s (wave), %s (rays), %d packets, down to island area / 2%s%s = %.1f', ...
    100 * max(abs(w - r)), p3_pct(median(w), 0), p3_pct(median(r), 0), numel(w), U.pi, U.hb, min(a)), ...
    sprintf('Gaussian packet (%sx = 20 px, p = 0) on each stable point; share of |%s|%s in the island''s x-range, last 20 cycles; rays drawn from the same Gaussian in x and p', U.sig, U.psi, U.sq), ...
    p3_if(isempty(un), 'Island area from T1 (2-px grid).', sprintf('Island area from T1. Packet on an unstable point (x = %d px, %s30 px window): wave %s, rays %s kept.', round(B(un, 3)), U.pm, p3_pct(B(un, 7), 0), p3_pct(B(un, 8), 0))));
set(ax, 'XScale', 'log');  cs = kd3_steps(numel(hb) + 1);  H = [];  names = {};
for i = 1:numel(hb)
    k = h == hb(i);
    H(end + 1) = plot(ax, a(k), 100 * w(k), 'o', 'Color', cs(i + 1, :), 'MarkerFaceColor', cs(i + 1, :)); %#ok<AGROW>
    names{end + 1} = sprintf('wave, %s = %d', U.hb, hb(i)); %#ok<AGROW>
end
H(end + 1) = plot(ax, a, 100 * r, 'x', 'Color', C.ink2);  names{end + 1} = 'rays (same start)';
plot(ax, [1 1], [0 105], ':', 'Color', C.gray);  ylim(ax, [0 105]);
xlabel(ax, ['island area / 2' U.pi U.hb]);  ylabel(ax, 'kept in the island x-range (%)');
p3_leg(ax, H, names, 'southeast');
p3_save(f, S3, P3, 'P3_6c_wave_kept_in_island', {'seed', 'stable (1) or unstable (0)', 'x0 (px)', 'hbar', 'island area (px2)', 'area / 2 pi hbar', 'wave kept', 'rays kept', 'lowest wave share', 'removed by the absorber'}, B);
% 6d
N = 1:o.cycles;  rq = o.img.share_q_rays;  cov = A(find(A(:, 1) == 0, 1), 5);  k = 50:o.cycles;
wm = arrayfun(@(hh) mean(o.img.(sprintf('share_q_h%d', hh))(k)), hb);
[f, ax] = p3_fig(S3, 'P3_6d_wave_vs_rays', sprintf('The plane wave keeps the rays'' share in the islands: rays %s, wave %s%s%s for %s = %d%s%d (repeated kick, seed 0)', ...
    p3_pct(mean(rq(k)), 0), p3_pct(min(wm), 0), U.en, p3_pct(max(wm), 0), U.hb, min(hb), U.en, max(hb)), ...
    'share of |psi|^2 (wave) or of rays inside the island x-ranges on y = 960, every cycle; plane wave / rays started straight ahead', ...
    sprintf('Grey dotted: share of x the ranges cover (%s). Numbers in the title: mean over cycles 50%s%d.', p3_pct(cov, 0), U.en, o.cycles));
cs = kd3_steps(numel(hb) + 1);  H = [];  names = {};  rows = N(:);
for i = 1:numel(hb)
    v = o.img.(sprintf('share_q_h%d', hb(i)));
    H(end + 1) = plot(ax, N, 100 * v, '-', 'Color', cs(i + 1, :), 'LineWidth', 1.3); %#ok<AGROW>
    names{end + 1} = sprintf('wave, %s = %d', U.hb, hb(i)); %#ok<AGROW>
    rows = [rows, 100 * v(:)]; %#ok<AGROW>
end
H(end + 1) = plot(ax, N, 100 * rq, '--', 'Color', C.orange, 'LineWidth', 1.6);  names{end + 1} = 'rays, repeated kick (quenched)';
H(end + 1) = plot(ax, [0 o.cycles], [1 1] * 100 * cov, ':', 'Color', C.gray, 'LineWidth', 1.5);  names{end + 1} = 'share of x covered by the ranges';
ylim(ax, [0 100]);  xlim(ax, [0 o.cycles]);  xlabel(ax, 'cycle');  ylabel(ax, 'inside island x-ranges (%)');
p3_leg(ax, H, names, 'southeast');
p3_save(f, S3, P3, 'P3_6d_wave_vs_rays', [{'cycle'}, names(1:numel(hb)), {'rays inside (%)'}], [rows, 100 * rq(:)]);
% 6e
Bm = o.by_M;  Ms = [1 2 4 8 0];  xl = {'1', '2', '4', '8', 'fresh kick'};
[f, ax] = p3_fig(S3, 'P3_6e_wave_vs_M', sprintf('Wave channels fade as the kick repeats less often: %s inside at M = 1, %s at M = 8, cover %s (%s = %d)', ...
    p3_pct(mean(Bm(Bm(:, 1) == 1 & Bm(:, 2) == h0, 4)), 0), p3_pct(mean(Bm(Bm(:, 1) == 8 & Bm(:, 2) == h0, 4)), 0), p3_pct(mean(Bm(Bm(:, 1) == 1, 5)), 0), U.hb, h0), ...
    sprintf('plane wave, share of |%s|%s inside the M = 1 island x-ranges, mean over cycles 50%s%d; seeds %s', U.psi, U.sq, U.en, o.cycles, mat2str(o.seeds)), ...
    sprintf('Error bars %s2 SE over seeds.', U.pm));
H = [];  names = {};  rows = zeros(0, 4);
for i = 1:numel(hb)
    m = zeros(1, 5);  e = m;
    for j = 1:5, [m(j), e(j)] = p3_mean_se(Bm(Bm(:, 1) == Ms(j) & Bm(:, 2) == hb(i), 4)); end
    H(end + 1) = p3_eb(ax, (1:5) + (i - 2.5) * 0.06, 100 * m, 100 * e, cs(i + 1, :), false, 'o-'); %#ok<AGROW>
    names{end + 1} = sprintf('wave, %s = %d', U.hb, hb(i)); %#ok<AGROW>
    rows = [rows; hb(i) * ones(5, 1), Ms(:), 100 * m(:), 100 * e(:)]; %#ok<AGROW>
end
H(end + 1) = plot(ax, [0.5 5.5], [1 1] * 100 * mean(Bm(Bm(:, 1) == 1, 5)), ':', 'Color', C.gray, 'LineWidth', 1.5);  names{end + 1} = 'share of x covered by the ranges';
set(ax, 'XTick', 1:5, 'XTickLabel', xl);  xlim(ax, [0.5 5.5]);  ylim(ax, [0 100]);
xlabel(ax, 'kick repeats every M cycles');  ylabel(ax, 'wave inside island x-ranges (%)');
p3_leg(ax, H, names, 'southwest');
p3_save(f, S3, P3, 'P3_6e_wave_vs_M', {'hbar', 'M (0 = fresh kick)', 'wave inside (%)', 'SE (%)'}, rows);
end

% ------------------------------------------------------------------------- T7
function p3_figs_t7(o, P3, S3, ph) %#ok<INUSD>
C = kd3_palette();  U = p3_u();
S = o.sets;  r = [S.r];  lam = [S.lam];  rc = reshape([S.r_ci], 2, []);  lc_ = [S.lc];  g = [S.g];
isg = lc_ == 0.05;
k = sum(r .* lam) / sum(lam.^2);
[f, ax] = p3_fig(S3, 'P3_7a_rate_vs_stretching_rate', sprintf('The fall rate r grows with the stretching rate %s: r %s %.1f %s over kick strengths %g%s%g and lc = %g%s%g', ...
    U.lam, U.ap, k, U.lam, min(g), U.en, max(g), min(lc_), U.en, max(lc_)), ...
    sprintf('r from share = A e^(%sr M) (strict test, M = %d%s%d, weights 1/SE%s); %s = median ln S / %d in the fresh kick; %d seeds per run', ...
    U.mi, min(o.Ms(o.Ms > 0)), U.en, max(o.Ms), U.sq, U.lam, o.cycles, numel(o.seeds)), ...
    sprintf('Error bars: 95%% range from %d resamples of the seeds. Line: r = k %s through zero, least squares.', P3.T4.BOOT, U.lam));
cs = kd3_steps(nnz(isg));  H = [];  names = {};  ig = find(isg);
for i = 1:numel(ig)
    j = ig(i);
    H(end + 1) = p3_errbar(ax, lam(j), r(j), r(j) - rc(1, j), rc(2, j) - r(j), 'o', 'Color', cs(i, :), 'MarkerFaceColor', cs(i, :)); %#ok<AGROW>
    names{end + 1} = sprintf('kick strength %g', g(j)); %#ok<AGROW>
end
for j = find(~isg)
    H(end + 1) = p3_errbar(ax, lam(j), r(j), r(j) - rc(1, j), rc(2, j) - r(j), 'd', 'Color', C.purple, 'MarkerFaceColor', 'w'); %#ok<AGROW>
    names{end + 1} = sprintf('lc = %g (a_rms 0.37)', lc_(j)); %#ok<AGROW>
end
H(end + 1) = plot(ax, [0 0.4], k * [0 0.4], '--', 'Color', C.ink, 'LineWidth', 1.4);  names{end + 1} = sprintf('fit: r = %.1f %s', k, U.lam);
xlim(ax, [0 0.42]);  ylim(ax, [0 max(rc(2, :)) * 1.05]);
xlabel(ax, ['stretching rate ' U.lam ' (per cycle)']);  ylabel(ax, 'fall rate r (per cycle of M)');
p3_leg(ax, H, names, 'northwest');
p3_save(f, S3, P3, 'P3_7a_rate_vs_stretching_rate', {'kick strength', 'lc', 'lambda', 'r', 'r 2.5%', 'r 97.5%'}, [g(:), lc_(:), lam(:), r(:), rc(1, :).', rc(2, :).']);
q = [S.r_over_lam];  qc = reshape([S.ratio_ci], 2, []);  ar = [S.a_rms];  mq = mean(q(isg));
[f, ax] = p3_fig(S3, 'P3_7b_rate_over_lambda', sprintf('r/%s runs from %.1f to %.1f across kick strengths: %s within %s15%% of its mean %.1f', ...
    U.lam, min(q(isg)), max(q(isg)), p3_if(all(abs(q(isg) / mq - 1) <= 0.15), 'constant', 'not constant'), U.pm, mq), ...
    sprintf('r from share = A e^(%sr M) (strict test, weights 1/SE%s), %s from the fresh kick; %d seeds per run; purple: other correlation lengths at the same a_rms', ...
    U.mi, U.sq, U.lam, numel(o.seeds)), sprintf('Error bars: 95%% range from %d resamples of the seeds. Grey band: %s15%% of the mean over kick strengths.', P3.T4.BOOT, U.pm));
fill(ax, [0.1 1.25 1.25 0.1], mq * [0.85 0.85 1.15 1.15], [0.92 0.92 0.92], 'EdgeColor', 'none');
plot(ax, [0.1 1.25], [mq mq], '-', 'Color', C.gray);
H = [];  names = {};
for i = 1:numel(ig)
    j = ig(i);
    H(end + 1) = p3_errbar(ax, ar(j), q(j), q(j) - qc(1, j), qc(2, j) - q(j), 'o', 'Color', cs(i, :), 'MarkerFaceColor', cs(i, :)); %#ok<AGROW>
    names{end + 1} = sprintf('kick strength %g', g(j)); %#ok<AGROW>
end
off = 0;
for j = find(~isg)
    off = off + 0.015;
    H(end + 1) = p3_errbar(ax, ar(j) + off, q(j), q(j) - qc(1, j), qc(2, j) - q(j), 'd', 'Color', C.purple, 'MarkerFaceColor', 'w'); %#ok<AGROW>
    names{end + 1} = sprintf('lc = %g', lc_(j)); %#ok<AGROW>
end
set(ax, 'XScale', 'log', 'XTick', unique(round(100 * ar(isg)) / 100));  xlim(ax, [0.15 1.3]);  ylim(ax, [0 max(qc(2, :)) * 1.05]);
xlabel(ax, 'a_rms = rms of Tau x kick slope');  ylabel(ax, ['r / ' U.lam]);
p3_leg(ax, H, names, 'south');
p3_save(f, S3, P3, 'P3_7b_rate_over_lambda', {'kick strength', 'lc', 'a_rms', 'r', 'lambda', 'r/lambda', '2.5%', '97.5%', 'r equal weights'}, ...
        [g(:), lc_(:), ar(:), r(:), lam(:), q(:), qc(1, :).', qc(2, :).', [S.r_unweighted].']);
end

%% ======================================================================== copied from kick_drift_stage3.m
% Copied from stage3/matlab/kick_drift_stage3.m without changes. One line in kd3_find_branches,
% marked PAPER 3 FIX, was a row/column error in Stage 3 when copied; it is now fixed the same
% way in kick_drift_stage3.m (REPORT.md, section 5.8).

function F = randpot1d_getFFT(c)
    f = fft(ifftshift(c(:).'));
    F = complex(sqrt(abs(f)),0);
end

function u = randpot1d_four(cf)
    n = numel(cf);
    if n < 4, u = zeros(n,1); return; end
    p = (2*rand(1, floor(n/2)-1) - 1)*pi;
    phase = zeros(1,n);
    lo = 2:(n/2);
    hi = (n/2+2):n;
    % Hermitian symmetry: mode k and its conjugate partner n-k must carry
    % OPPOSITE phases. Using +fliplr(p) here gave them the SAME phase, which
    % is even symmetry -- every mode collapsed to a zero-offset cosine, so
    % dp_x came out exactly mirror-symmetric about x=0 and x=n/2 with the
    % realized correlation C(x-x')+C(x+x') instead of the stationary C(x-x').
    if ~isempty(lo), phase(lo) =  p; end
    if ~isempty(hi), phase(hi) = -fliplr(p); end
    cff = cf(:).' .* exp(1i*phase);
    cff(1) = 0;
    u = sqrt(n)*ifft(cff); u = real(u);
    s = std(u); if s<1e-12, s=1e-12; end
    u = (u/s).'; u = u(:);
end

function kk = s2_kicks(mode, seed, C, K, cf_x, K_STD, Tau, cols, nJit)
% The kicks a run with randomSeed = seed applies, cycle by cycle, drawn in the
% loop's order: the kick (annealed), then the dot jitter (2 x nJit uniforms).
rng(seed, 'twister');
kk = cell(1, C);
frozen = [];  dcos = [];
switch mode
    case 'quenched', frozen = K * randpot1d_four(cf_x);
    case 'cosine',   dcos = (K_STD*cols/(2*pi*Tau)) * sin(2*pi*(0:cols-1)'/cols);
end
for it = 1:C
    switch mode
        case 'annealed', kk{it} = K * randpot1d_four(cf_x);
        case 'quenched', kk{it} = frozen;
        case 'cosine',   kk{it} = dcos;
    end
    if nJit > 0, rand(nJit, 1); rand(nJit, 1); end
end
end

% ---------------------------------------------------------------- state
function S = kd3_sigma(a, b, c, d)
% largest singular value of [a b; c d]
t = a.^2 + b.^2 + c.^2 + d.^2;
S = (sqrt(t + 2) + sqrt(max(t - 2, 0))) / 2;
end

function w = kd3_main_width(S3)
% the strip width of the single-width analyses: 4 px when it is in WIDTHS
W = S3.WIDTHS;
if any(W == 4), w = 4; else, w = W(ceil(numel(W) / 2)); end
end

function [lab, t0, t1] = kd3_find_branches(Hm, thr, minlife, nsub)
% Branches of one amount map Hm (moment x strip; bands.find_branches): 8-connected regions
% of amount >= thr, joined across the strip seam (x periodic), that last at least minlife
% cycles. lab: kept regions numbered 1..n (0 elsewhere); t0, t1: first and last moment of
% each kept region, in cycles (moment index / nsub). Run-length labelling, no toolbox.
Bm = Hm >= thr;
[T, nb] = size(Bm);
lab = zeros(T, nb, 'int32');  t0 = zeros(0, 1);  t1 = zeros(0, 1);
D = diff([false(T, 1), Bm, false(T, 1)], 1, 2);          % T x (nb + 1)
[sx, sr] = find(D.' == 1);                                 % run starts (strip, moment), by moment
[ex, ~] = find(D.' == -1);                                 % one past each run's end, same order
if isempty(sx), return; end
ex = ex - 1;
nr = numel(sx);
cnt = accumarray(sr, 1, [T 1]);
first = cumsum([1; cnt(1:end - 1)]);
E = cell(T + 3, 1);
for t = 1:T - 1                                            % runs of consecutive moments that touch
    if cnt(t) == 0 || cnt(t + 1) == 0, continue; end
    ia = first(t) + (0:cnt(t) - 1).';
    ib = first(t + 1) + (0:cnt(t + 1) - 1).';
    ov = (sx(ib).' <= ex(ia) + 1) & (sx(ia) <= ex(ib).' + 1);
    [i, j] = find(ov);
    E{t} = [ia(i(:)), ib(j(:))];   % PAPER 3 FIX: Stage 3 had [ia(i), ib(j)], which errors when
                                   % moment t has one run and t + 1 two or more touching it (find
                                   % on a row returns rows, ia(i) is then a row and ib(j) a column).
                                   % Now fixed the same way in kick_drift_stage3.m.
end
iE = find(ex == nb);  iS = find(sx == 1);                  % the seam: strip nb touches strip 1
if ~isempty(iE) && ~isempty(iS)
    sAt = zeros(T, 1);  sAt(sr(iS)) = iS;
    for dt = -1:1
        t2 = sr(iE) + dt;
        ok = t2 >= 1 & t2 <= T;
        ok(ok) = sAt(t2(ok)) > 0;
        E{T + 2 + dt} = [iE(ok), sAt(t2(ok))];
    end
end
E = vertcat(E{:});
if isempty(E)
    comp = (1:nr).';
else
    E = unique(sort(E, 2), 'rows');
    E = E(E(:, 1) ~= E(:, 2), :);
    if isempty(E)
        comp = (1:nr).';
    else
        G = graph(E(:, 1), E(:, 2), ones(size(E, 1), 1), nr);
        comp = conncomp(G).';
    end
end
ct0 = accumarray(comp, sr, [], @min) - 1;                  % 0-based moments
ct1 = accumarray(comp, sr, [], @max) - 1;
keep = (ct1 / nsub - ct0 / nsub) >= minlife;
if ~any(keep), return; end
newid = zeros(numel(keep), 1);  newid(keep) = 1:nnz(keep);
rid = newid(comp);
Dl = accumarray([sr, sx; sr, ex + 1], [rid; -rid], [T, nb + 1]);
L = cumsum(Dl, 2);
lab = int32(L(:, 1:nb));
t0 = ct0(keep) / nsub;
t1 = ct1(keep) / nsub;
end

function [st, ln] = kd3_runs_of(sg)
% runs of equal value in a circular logical column: start indices (1-based) and lengths
m = numel(sg);
st = find(sg ~= circshift(sg, 1));
if isempty(st), st = 1;  ln = m;  return; end
ln = diff([st; st(1) + m]);
end

function out = kd3_clean(sg, lo, hi, minpx)
% cusps_clean.clean: flip sign islands (runs) whose x-extent is < minpx to the surrounding
% sign, one pass; only when there are at least 3 runs.
out = sg;
[st, ln] = kd3_runs_of(sg);
nr = numel(st);
if nr < 3, return; end
sh = st(1) - 1;
idx = repelem((1:nr).', ln);                               % run id per position, rolled frame
ext = accumarray(idx, circshift(hi, -sh), [nr 1], @max) - accumarray(idx, circshift(lo, -sh), [nr 1], @min);
small = ext < minpx;
if any(small)
    fl = circshift(small(idx), sh);
    out(fl) = ~out(fl);
end
end

function E = kd3_exact_line(kk, yrow, Nmax, S3, ph, opt)
% The exact piecewise-straight launched line (drafts/cusps_clean.py: exact_caustics_track
% and exact_cusps in one pass). The kick is the linear interpolant of dp, so a launched line
% stays piecewise straight; every kick each piece is cut where its image crosses an integer
% x, and a = dx/dx0 is constant on a piece. Caustics = sign changes of a between consecutive
% pieces; sign islands narrower than MINPX px in x are merged first ('cleaned').
%   rec    caustics every CAUSTIC_EVERY moments (cleaned): t, x, ln S, r   [opt.rec]
%   raw, cln   caustic counts at the end of each cycle (NaN after the piece budget)
%   cus    cusp births (cleaned sign, every moment, cycles <= opt.cusps):
%          t, x, launch x, ln S, r, dist (to the nearest caustic of the moment before;
%          circular; isolation iso keeps dist >= iso)
%   fine   raw caustics (no cleaning) at every moment of cycles <= opt.fine: t, x
%   lag_t, lag_fold   folded (a < 0, cleaned) on a launch grid of LAG_DENS points per px,
%          every CAUSTIC_EVERY moments of cycles <= opt.lag
%   len    line length sum(L * sqrt(a^2 + c^2)) at the end of each cycle
Rw = ph.cols;  Tau = ph.Tau;  row0 = ph.row0;  n = Rw;
NS = S3.NSUB;  ev = S3.CAUSTIC_EVERY;  minpx = S3.MINPX;  maxp = S3.MAX_PIECES;
u = (0:n - 1).';  L = ones(n, 1);  x = u;  y = yrow * ones(n, 1);
a = ones(n, 1);  b = zeros(n, 1);  c = zeros(n, 1);  d = ones(n, 1);
E = struct('yrow', yrow, 'Nmax', Nmax, 'raw', NaN(1, Nmax + 1), 'cln', NaN(1, Nmax + 1), ...
           'len', NaN(1, Nmax + 1), 'pieces', NaN(1, Nmax + 1), 'break_at', NaN, ...
           'rec', zeros(0, 4), 'cus', zeros(0, 6), 'fine', zeros(0, 2), 'lag_t', zeros(0, 1), ...
           'lag_fold', false(0, Rw * S3.LAG_DENS));
E.raw(1) = 0;  E.cln(1) = 0;  E.len(1) = Rw;  E.pieces(1) = n;
grid = (0:Rw * S3.LAG_DENS - 1).' / S3.LAG_DENS;
rec = {};  cus = {};  fine = {};  lagT = [];  lagF = {};
for N = 1:Nmax
    dp = kk{N};
    % ---- cut every piece where its image crosses an integer x
    xR = x + a .* L;  lo = min(x, xR);  hi = max(x, xR);
    k0 = floor(lo) + 1;  k1 = ceil(hi) - 1;
    ncut = max(k1 - k0 + 1, 0);
    np = numel(x);
    tot = sum(ncut) + np;
    if tot > maxp
        E.break_at = N;
        break;
    end
    reps = ncut + 1;
    pid = repelem((1:np).', reps);
    cs = cumsum(reps);
    j = (0:tot - 1).' - repelem(cs - reps, reps);           % sub-index inside the piece, 0-based
    clear xR lo hi cs
    asc = a(pid) >= 0;
    kint = k1(pid) - j + 1;
    kint(asc) = k0(pid(asc)) + j(asc) - 1;                  % the integer at the sub-piece's left end
    j0 = j == 0;
    xl = kint;  xl(j0) = x(pid(j0));
    ap = a(pid);  ap(ap == 0) = 1;
    s_l = (xl - x(pid)) ./ ap;  s_l(j0) = 0;
    last = j == reps(pid) - 1;
    s_r = [s_l(2:end); 0];  s_r(last) = L(pid(last));
    clear kint ap asc j0 last k0 k1 ncut
    u_n = u(pid) + s_l;  L_n = s_r - s_l;
    y_n = y(pid) + c(pid) .* s_l;
    a_n = a(pid);  b_n = b(pid);  c_n = c(pid);  d_n = d(pid);
    clear s_l s_r j
    % ---- the kick, by the cell of each sub-piece's midpoint
    xm = xl + 0.5 * a_n .* L_n;
    cel = floor(xm);  i0 = mod(cel, n);
    fp = dp(mod(i0 + 1, n) + 1) - dp(i0 + 1);
    y_n = y_n + dp(i0 + 1) + fp .* (xl - cel);
    clear xm cel i0 pid
    keep = L_n > 0;                                          % zero-length slivers from exact integers
    u_n = u_n(keep);  L_n = L_n(keep);  xl = xl(keep);  y_n = y_n(keep);
    a_n = a_n(keep);  b_n = b_n(keep);  c_n = c_n(keep);  d_n = d_n(keep);  fp = fp(keep);
    clear keep
    cK = fp .* a_n + c_n;  dK = fp .* b_n + d_n;  v = y_n - row0;
    % ---- the drift, moment by moment
    doCus = N <= opt.cusps;  doFine = N <= opt.fine;  doLag = N <= opt.lag;
    if doCus
        aa = a_n;  x1 = xl + aa .* L_n;
        prev = kd3_clean(aa > 0, min(xl, x1), max(xl, x1), minpx);
        prevHi = max(xl, x1);
    end
    for s = 1:NS
        isRec = mod(s, ev) == 0;
        if ~(isRec || doCus || doFine), continue; end
        uu = s / NS;  t = N - 1 + uu;
        aa = a_n + uu * Tau * cK;
        x0 = xl + uu * Tau * v;  x1 = x0 + aa .* L_n;
        lo = min(x0, x1);  hi = max(x0, x1);
        sg = aa > 0;
        if doFine
            bnd = find(sg ~= circshift(sg, -1));
            fine{end + 1} = [t * ones(numel(bnd), 1), mod(x1(bnd), Rw)]; %#ok<AGROW>
        end
        if ~((isRec && (opt.rec || doLag)) || doCus), continue; end
        cl = kd3_clean(sg, lo, hi, minpx);
        if isRec && opt.rec
            bnd = find(cl ~= circshift(cl, -1));
            if ~isempty(bnd)
                bb = b_n(bnd) + uu * Tau * dK(bnd);
                S = kd3_sigma(aa(bnd), bb, cK(bnd), dK(bnd));
                r = 0.5 * log(aa(bnd).^2 + cK(bnd).^2 + 1e-300);
                rec{end + 1} = [t * ones(numel(bnd), 1), mod(x1(bnd), Rw), log(S), r]; %#ok<AGROW>
            end
        end
        if isRec && doLag
            [ums, o] = sort(mod(u_n + 0.5 * L_n, Rw));
            kq = min(max(kd3_searchsorted(ums, grid, 'left'), 0), numel(ums) - 1);
            lagT(end + 1, 1) = t; %#ok<AGROW>
            lagF{end + 1, 1} = ~cl(o(kq + 1)).'; %#ok<AGROW>
        end
        if doCus
            fl = cl ~= prev;
            if any(fl)
                bp = find(prev ~= circshift(prev, -1));
                cx = sort(mod(prevHi(bp), Rw));
                [st, ln] = kd3_runs_of(fl);
                sel = fl(st);  st = st(sel);  ln = ln(sel);
                m = numel(cl);
                lft = mod(st - 2, m) + 1;  rgt = mod(st - 1 + ln, m) + 1;  en = mod(st + ln - 2, m) + 1;
                ok = prev(lft) == prev(st) & prev(rgt) == prev(en) & cl(lft) == prev(lft) & cl(rgt) == prev(rgt);
                if any(ok)
                    st = st(ok);  ln = ln(ok);
                    mid = mod(st - 1 + floor(ln / 2), m) + 1;
                    xb = mod(xl(mid) + uu * Tau * v(mid), Rw);
                    if isempty(cx)
                        dd = Inf(numel(mid), 1);
                    else
                        nc = numel(cx);
                        kq = kd3_searchsorted(cx, xb, 'left');
                        i1 = mod(kq, nc) + 1;
                        i2 = kq;  i2(i2 == 0) = nc;
                        d1 = abs(xb - cx(i1));  d2 = abs(xb - cx(i2));
                        dd = min([d1, Rw - d1, d2, Rw - d2], [], 2);
                    end
                    bb = b_n(mid) + uu * Tau * dK(mid);
                    S = kd3_sigma(aa(mid), bb, cK(mid), dK(mid));
                    r = 0.5 * log(aa(mid).^2 + cK(mid).^2);
                    cus{end + 1} = [t * ones(numel(mid), 1), xb, mod(u_n(mid) + 0.5 * L_n(mid), Rw), ...
                                    log(S), r, dd]; %#ok<AGROW>
                end
            end
            prev = cl;  prevHi = hi;
        end
    end
    % ---- end of the cycle: the whole drift
    x = xl + Tau * v;  y = y_n;
    a = (1 + Tau * fp) .* a_n + Tau * c_n;  c = cK;
    b = (1 + Tau * fp) .* b_n + Tau * d_n;  d = dK;
    u = u_n;  L = L_n;
    clear xl y_n a_n b_n c_n d_n fp cK dK v u_n L_n aa x0 x1 lo hi sg cl
    E.raw(N + 1) = nnz(a .* circshift(a, -1) < 0);
    x1 = x + a .* L;
    cl = kd3_clean(a > 0, min(x, x1), max(x, x1), minpx);
    E.cln(N + 1) = nnz(cl ~= circshift(cl, -1));
    E.len(N + 1) = sum(L .* sqrt(a.^2 + c.^2));
    E.pieces(N + 1) = numel(x);
end
if ~isempty(rec), E.rec = vertcat(rec{:}); end
if ~isempty(cus), E.cus = vertcat(cus{:}); end
if ~isempty(fine), E.fine = vertcat(fine{:}); end
if ~isempty(lagT), E.lag_t = lagT;  E.lag_fold = vertcat(lagF{:}); end
end

function B = kd3_band_rows(n, rows, img0)
% The three bands' rows, from the starting picture's own geometry (lines 113-115): band k is
% the rectangle y = n/2 + off(k) .. n/2 + off(k) + 1 in a frame n + 1 units tall, drawn
% over rows pixels (row = (n + 1 - y) * rows / (n + 1), 0-based from the top). a, b: rows of
% its top and bottom edges; yc: the centre line. img0 is only read for a printed comparison.
off = [2.5 -0.5 -3.5];                       % the offsets of lines 113-115 (red, green, blue)
names = {'red', 'green', 'blue'};
u = rows / (n + 1);
B = struct('name', names, 'a', {0, 0, 0}, 'b', {0, 0, 0}, 'yc', {0, 0, 0});
for k = 1:3
    B(k).a = (n + 1 - (n / 2 + off(k) + 1)) * u;
    B(k).b = (n + 1 - (n / 2 + off(k))) * u;
    B(k).yc = 0.5 * (B(k).a + B(k).b);
end
try
    bb = bandfig_find_bands(img0);
    fprintf('Stage 3 bands (picture geometry): centre rows %.2f %.2f %.2f; from the pixels of img0: %.1f %.1f %.1f\n', ...
            B(1).yc, B(2).yc, B(3).yc, mean(bb(1).rows) - 1, mean(bb(2).rows) - 1, mean(bb(3).rows) - 1);
catch
end
end

% ------------------------------------------------------------------------- small helpers
function k = kd3_searchsorted(a, v, side)
% numpy.searchsorted on a sorted vector a: for each v, the number of a < v ('left') or
% a <= v ('right'). Ties are ordered explicitly (sortrows), so nothing rests on sort stability.
a = a(:);  v = v(:);  na = numel(a);  nv = numel(v);
k = zeros(nv, 1);
if nv == 0, return; end
if na == 0, return; end
if na <= 64                                       % few edges: count directly
    if strcmp(side, 'left')
        for i = 1:na, k = k + (a(i) < v); end
    else
        for i = 1:na, k = k + (a(i) <= v); end
    end
    return;
end
if strcmp(side, 'left'), flag = [zeros(nv, 1); ones(na, 1)]; else, flag = [ones(nv, 1); zeros(na, 1)]; end
[~, o] = sortrows([[v; a], flag]);
isv = o <= nv;
pos = find(isv);
k(o(isv)) = pos - (1:nv).';
end

function r = kd3_pearson(u, v)
u = double(u(:));  v = double(v(:));
u = u - mean(u);  v = v - mean(v);
den = sqrt(sum(u.^2) * sum(v.^2));
if den > 0, r = sum(u .* v) / den; else, r = NaN; end
end

function r = kd3_spearman(u, v)
% Spearman rank correlation (average ranks for ties)
if numel(u) < 3, r = NaN; return; end
r = kd3_pearson(kd3_rank(u), kd3_rank(v));
end

function rk = kd3_rank(v)
% ranks 1..n, ties get their average rank
v = v(:);  n = numel(v);
[s, o] = sort(v);
rk = zeros(n, 1);
r = (1:n).';
d = [true; diff(s) ~= 0];
g = cumsum(d);
avg = accumarray(g, r) ./ accumarray(g, 1);
rk(o) = avg(g);
end

function kd3_write_csv(fn, head, rows)
% one CSV: head = cell of column names; rows = numeric matrix or cell (numbers or text)
fid = fopen(fn, 'w');
if fid < 0, warning('Stage 3: cannot write %s', fn); return; end
fprintf(fid, '%s\n', strjoin(cellfun(@kd3_csv_cell, head, 'UniformOutput', false), ','));
if isnumeric(rows) || islogical(rows), rows = num2cell(double(rows)); end
for i = 1:size(rows, 1)
    c = cell(1, size(rows, 2));
    for j = 1:size(rows, 2), c{j} = kd3_csv_cell(rows{i, j}); end
    fprintf(fid, '%s\n', strjoin(c, ','));
end
fclose(fid);
end

function s = kd3_csv_cell(v)
if ischar(v) || isstring(v)
    s = char(v);
    if any(s == ',') || any(s == '"'), s = ['"' strrep(s, '"', '""') '"']; end
elseif isempty(v) || (isnumeric(v) && isscalar(v) && isnan(v))
    s = '';
elseif islogical(v)
    s = sprintf('%d', v);
elseif isnumeric(v) && isscalar(v)
    s = sprintf('%.6g', v);
else
    s = ['"' mat2str(v, 6) '"'];
end
end

% ------------------------------------------------------------------------- per seed
function f = kd3_a7_fields()
f = {'band', 'seed', 'thr', 't0', 't1', 'born', 'life', 'censored', 'peak', 'n_origins', ...
     'lnS_birth_min', 'lnS_birth_med', 'r_birth_med', 'n_caus_birth'};
end

function A = kd3_a7_table(sim, S3, src)
% The branch table of one source ('band' or 'line'), one row per label id:
%   band, seed, thr; t0, t1 (first and last moment, cycles); born = floor(t0); life = t1 - t0;
%   censored = alive at the end of the run (t1 >= C); peak = the largest amount over the
%   branch's label pixels in its own map; n_origins (kd3_a7_origins); the stretch at birth
%   from the exact centre line's caustics (kd3_a7_birth).
NS = sim.nsub;  C = sim.C;  TH = S3.THRESHOLDS;
w = kd3_main_width(S3);  wim = find(S3.WIDTHS == w, 1);
f = kd3_a7_fields();
blk = cell(numel(TH), 3);
for ti = 1:numel(TH)
    for k = 1:3
        if strcmp(src, 'band')
            b = sim.br.full{ti, k};  Hm = sim.tb.H{wim}{k};
        else
            b = sim.a7line.br{ti, k};  Hm = sim.a7line.H{k};
        end
        n = numel(b.t0);
        t0 = round(double(b.t0(:)) * NS) / NS;  t1 = round(double(b.t1(:)) * NS) / NS;
        pos = b.lab > 0;
        peak = zeros(0, 1);
        if n > 0, peak = accumarray(double(b.lab(pos)), double(Hm(pos)), [n 1], @max, NaN); end
        [mn, md, rm, nc] = kd3_a7_birth(sim.ex(k), b.lab, t0, w, NS, sim.Cm, S3.A7_BIRTH_WINDOW);
        z = ones(n, 1);
        blk{ti, k} = struct('band', k * z, 'seed', sim.seed * z, 'thr', TH(ti) * z, 't0', t0, 't1', t1, ...
                            'born', floor(t0), 'life', (round(t1 * NS) - round(t0 * NS)) / NS, ...
                            'censored', t1 >= C - 1e-9, 'peak', peak, 'n_origins', kd3_a7_origins(b.lab, n), ...
                            'lnS_birth_min', mn, 'lnS_birth_med', md, 'r_birth_med', rm, 'n_caus_birth', nc);
    end
end
A = struct('source', src);
for i = 1:numel(f)
    c = cellfun(@(s) s.(f{i}), blk(:), 'UniformOutput', false);
    A.(f{i}) = vertcat(c{:});
end
end

function no = kd3_a7_origins(lab, n)
% Separate starts inside each label id: a run of strips at one moment (x periodic) carrying
% the id that touches no strip of the same id at the moment before, within +-1 strip (the
% touching rule of kd3_find_branches). The first moment of a branch always counts.
[T, nb] = size(lab);
no = zeros(n, 1);
if n == 0, return; end
pc = zeros(nb, 1);
for t = 1:T
    vc = double(lab(t, :)).';
    if any(vc)
        [st, ln] = kd3_runs_of(vc);
        id = vc(st);
        tch = vc > 0 & ((pc == vc) | (circshift(pc, 1) == vc) | (circshift(pc, -1) == vc));
        sh = st(1) - 1;
        rid = repelem((1:numel(st)).', ln);
        has = accumarray(rid, double(circshift(tch, -sh)), [numel(st) 1], @max) > 0;
        org = id > 0 & ~has;
        if any(org), no = no + accumarray(id(org), 1, [n 1]); end
    end
    pc = vc;
end
end

function [mn, md, rm, nc] = kd3_a7_birth(e, lab, t0, w, NS, Cm, win)
% Stretch at birth of each branch: the exact centre line's caustic records (t, x, ln S, r)
% with t0 <= t <= t0 + win whose moment and strip carry the branch's id (its own strip
% first, then the strip to the left, then to the right). NaN when there is no such record,
% when t0 > Cm (no records), or when the piece budget broke before t0.
n = numel(t0);
mn = NaN(n, 1);  md = mn;  rm = mn;  nc = mn;
rec = double(e.rec);
if n == 0 || isempty(rec), return; end
[T, nb] = size(lab);
ti = min(max(round(rec(:, 1) * NS), 0), T - 1) + 1;
xb = mod(floor(rec(:, 2) / w), nb);
id = zeros(size(ti));
for dx = [0 -1 1]
    f = find(id == 0);
    if isempty(f), break; end
    id(f) = double(lab(sub2ind([T nb], ti(f), mod(xb(f) + dx, nb) + 1)));
end
last = Cm;
if isfinite(e.break_at), last = min(last, double(e.break_at) - 1); end
k = find(id > 0);
j = id(k);
tt = rec(k, 1);
ok = tt >= t0(j) - 1e-9 & tt <= t0(j) + win + 1e-9 & t0(j) <= last + 1e-9;
if ~any(ok), return; end
j = j(ok);  k = k(ok);
mn = accumarray(j, rec(k, 3), [n 1], @min, NaN);
md = accumarray(j, rec(k, 3), [n 1], @median, NaN);
rm = accumarray(j, rec(k, 4), [n 1], @median, NaN);
nc = accumarray(j, 1, [n 1], @sum, NaN);
end

% ------------------------------------------------------------------------- A8, A9 per seed
function [u, f] = kd3_km_core(life, cens)
% Kaplan-Meier: the distinct lives u (sorted) and the survival just after each, f; a
% censored branch stays at risk up to and including its last age
life = life(:);  cens = logical(cens(:));
[u, ~, g] = unique(life);
d = accumarray(g, double(~cens), [numel(u) 1]);
c = accumarray(g, 1, [numel(u) 1]);
nr = flipud(cumsum(flipud(c)));
f = cumprod(1 - d ./ nr);
end

function m = kd3_km_median(life, cens)
% Kaplan-Meier median: the first life at which survival is <= 1/2 (NaN if it never is)
m = NaN;
if isempty(life), return; end
[u, f] = kd3_km_core(life, cens);
j = find(f <= 0.5, 1);
if ~isempty(j), m = u(j); end
end

function C = kd3_palette()
% Named colours. Categorical order is fixed.
C.blue   = kd3_hex('#257de0');   % annealed; the main series
C.orange = kd3_hex('#f47230');   % quenched; second series; S = S_THR contours
C.green  = kd3_hex('#1b9e77');   % cosine; third series
C.purple = kd3_hex('#7a4fd6');   % fourth series; re-entry overlay (was magenta)
C.ink    = kd3_hex('#191919');   % text; theory curves (dashed)
C.ink2   = kd3_hex('#666666');   % axes; secondary text; extra contour levels
C.gray   = kd3_hex('#9c9c9c');   % "all points" and other reference series
C.grid   = kd3_hex('#e6e6e6');   % grid lines
C.cat    = [C.blue; C.orange; C.green; C.purple; C.ink2];
C.mode   = struct('annealed', C.blue, 'quenched', C.orange, 'cosine', C.green);
C.thr    = [kd3_hex('#9ecae1'); kd3_hex('#257de0'); kd3_hex('#08306b')];      % thresholds 1.5, 2, 3
C.width  = [C.orange; C.green; C.purple];                                      % strip widths b = 2, 4, 8
C.quart  = [kd3_hex('#c6dbef'); kd3_hex('#6baed6'); kd3_hex('#2171b5'); kd3_hex('#08306b')];  % least -> most stretched
C.spread_alpha  = 0.18;          % shaded spread over seeds
C.scatter_alpha = 0.35;          % scatter clouds
end

function c = kd3_hex(s)
% '#257de0' -> [0.145 0.490 0.878]
c = reshape(sscanf(s(2:end), '%2x'), 1, 3) / 255;
end

function c = kd3_tint(col, k)
% Lighter version of a colour (mix with white): k = 1 keeps it, k = 0 is white.
% Use for thin per-seed lines behind the mean, instead of 4-element RGBA colours.
c = 1 - k * (1 - col);
end

function m = kd3_ramp(stops, n)
% Linear interpolation between hex stops; n rows.
if nargin < 2 || isempty(n), n = 256; end
K = numel(stops);  P = zeros(K, 3);
for i = 1:K, P(i, :) = kd3_hex(stops{i}); end
if n == 1, m = P(end, :); return; end
m = interp1(linspace(0, 1, K), P, linspace(0, 1, n));
end

function m = kd3_blues(n, trim)
% Sequential (magnitude). trim = true starts at a light blue that still shows on a
% white background: use it for overlays on white and for the S field.
if nargin < 1 || isempty(n), n = 256; end
s = {'#f7fbff', '#deebf7', '#c6dbef', '#9ecae1', '#6baed6', '#4292c6', '#2171b5', '#08519c', '#08306b'};
if nargin > 1 && trim, s = s(3:end); end
m = kd3_ramp(s, n);
end

function m = kd3_steps(n)
% n ordered line colours (cycles, lags, cutoffs): light -> dark, all visible on white.
m = kd3_ramp({'#9ecae1', '#6baed6', '#4292c6', '#2171b5', '#08519c', '#08306b'}, n);
end

function kd3_style(STYLE)
% Global look for EVERY figure made by this file (main script and Stage 3).
% Called once, right after the main script's "clear;". Persists for the MATLAB
% session; the end of the file prints the line that undoes it.
C = kd3_palette();
set(groot, 'defaultFigureColor', 'w', ...
    'defaultFigureColormap', kd3_blues(256), ...
    'defaultAxesColor', 'w', ...
    'defaultAxesColorOrder', C.cat, ...
    'defaultAxesFontSize', 11, ...
    'defaultAxesLineWidth', 0.8, ...
    'defaultAxesXColor', C.ink2, 'defaultAxesYColor', C.ink2, 'defaultAxesZColor', C.ink2, ...
    'defaultAxesGridColor', C.grid, 'defaultAxesGridAlpha', 1, ...
    'defaultAxesMinorGridColor', C.grid, 'defaultAxesMinorGridAlpha', 1, ...
    'defaultAxesTickDir', 'out', ...
    'defaultAxesTitleFontWeight', 'bold', ...
    'defaultTextColor', C.ink, ...
    'defaultLineLineWidth', 1.8);
% Defaults that not every release accepts: try each, skip silently.
opt = {'defaultLegendBox', 'off'; ...
       'defaultErrorbarLineWidth', 1.2; ...
       'defaultErrorbarCapSize', 4; ...
       'defaultAxesTitleHorizontalAlignment', 'left'};      % R2020b+
for i = 1:size(opt, 1)
    try, set(groot, opt{i, 1}, opt{i, 2}); catch, end
end
bm = 'blues';
if nargin > 0 && isfield(STYLE, 'BRIGHT_MAP'), bm = STYLE.BRIGHT_MAP; end
setappdata(groot, 'KD3_BRIGHT_MAP', bm);
end

function [f, ax] = kd3_fig(S3, name, ttl, sub)
% ONE panel = ONE figure. name: file stem ('P1a_weak_stretch_decay');
% ttl: bold one-line title stating the finding in plain words;
% sub: grey one-line note (mode, seeds, cycles, rays or strip width).
C = kd3_palette();
f = figure(kd3_fig_number(name));                   % same name -> same window when redrawn
clf(f);
set(f, 'Name', name, 'NumberTitle', 'off', 'Color', 'w');
if S3.DOCK
    set(f, 'WindowStyle', 'docked');                % one window, a tab per figure
else
    set(f, 'Units', 'pixels', 'Position', [80 80 S3.FIG_W S3.FIG_H]);
end
ax = axes('Parent', f);
hold(ax, 'on');  grid(ax, 'on');  box(ax, 'off');
title(ax, ttl, 'Color', C.ink, 'FontWeight', 'bold');
try, set(ax, 'TitleHorizontalAlignment', 'left'); catch, end
if nargin > 3 && ~isempty(sub)
    if exist('subtitle') > 0 %#ok<EXIST>          % R2020b+
        subtitle(ax, sub, 'Color', C.ink2);
    else
        title(ax, {ttl, sub}, 'Color', C.ink);
    end
end
end

function n = kd3_fig_number(name)
% Stage 3 figure numbers: 60001, 60002, ... (the main file uses 0+, 20000+, 40000+).
% A name keeps its number for the session, so S3.REPLOT_ONLY redraws in place.
persistent nums last
if isempty(nums), nums = containers.Map('KeyType', 'char', 'ValueType', 'double'); last = 60000; end
if ~isKey(nums, name), last = last + 1; nums(name) = last; end
n = nums(name);
end

function kd3_save(f, S3, name)
% Fixed-size PNG whatever the window or dock size, plus an editable .fig.
if ~S3.SAVE, return; end
if ~isfolder(S3.FOLDER), mkdir(S3.FOLDER); end
fn = fullfile(S3.FOLDER, name);
set(f, 'PaperUnits', 'inches', 'PaperPositionMode', 'manual', ...
       'PaperPosition', [0 0 S3.FIG_W S3.FIG_H] / 100);
print(f, [fn '.png'], '-dpng', sprintf('-r%d', S3.DPI));
if S3.SAVE_FIG, savefig(f, [fn '.fig']); end
if ~S3.KEEP_OPEN, close(f); end
end

