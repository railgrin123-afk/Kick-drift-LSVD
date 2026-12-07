%% kd_six_analyses.m -- the kick-drift map and six analyses (MATLAB version of stage3/kdpy)
%
% UNTESTED: written without being run. Mirrors the Python package kdpy (same
% definitions, same file layout); see stage3/README.md for every definition.
% Needs MATLAB R2016b+ (implicit expansion; repelem). exportgraphics (R2020a+) is
% used when present, else print -dpng. No toolbox needed: bwlabel is used when the
% Image Processing Toolbox is there, else an own 8-connected labeller.
%
% One simulation pass per (mode, seed) feeds every analysis that needs it:
%   kicks  rng(seed,'twister') stream, randpot1d_four, 2 x 25600 jitter draws per
%          cycle (exactly as s2_kicks in kick_drift_stage2.m)
%   bands  material every DX x DY px, amount maps at strip widths 2/4/8, centre line
%          with cusps (exact moment a = 0), kick slope history
%   tracers  a parcel every 4 px, S (and lean, place) every cycle
%   caustics exact counts on the piecewise-affine centre lines
% Outputs under S.root:  out/<analysis>/<mode>_seed<k>.mat, results/<analysis>_summary.csv,
% figures/<analysis>_*.png, results/checks.csv.
%
% Random draws other than the kicks use their own streams, never the global one
% after the kicks are made:  RandStream('mt19937ar','Seed',100+seed) for the
% shuffles (Analysis 6A), RandStream('mt19937ar','Seed',1) for the bootstrap
% (Analysis 5). numpy's default_rng cannot be reproduced in MATLAB, so the
% shuffled and bootstrapped numbers differ from Python's in their random part.

clear; close all;

%% ===================== SETTINGS (edit here) =====================
S = struct();
S.analyses   = {'1','2','3','4','5','6a','6b'};
S.modes      = {'annealed','quenched'};
S.seeds      = 0:4;
S.cycles     = 40;          % Analyses 1-4 and 6A
S.dx         = 0.5;         % material every DX px along the band
S.dy         = 1;           % ... and every DY px across it (MATLAB stage 2: 1; reference scripts and checks: 2)
S.nsub       = 20;          % moments per cycle
S.widths     = [2 4 8];     % strip widths (px)
S.thresholds = [1.5 2 3];   % branch: amount >= thr ...
S.minlife    = 1;           % ... for at least this many cycles
S.extra_bands = false;      % also rows 890-936 and 1030-1076
S.line_dens  = 4;           % centre-line points per px
S.deltas     = [0.5 1.0];   % cycles after a cusp at which its fold's brightness is read
S.tracer_step = 4;          % px
S.caustic_nmax = 30;  S.caustic_max_pieces = 1.2e7;  S.caustic_fit = [10 30];
S.a5_seeds = 0:19;  S.a5_cycles = 60;
S.a5_windows = [10 35; 15 45; 20 55];  S.a5_check_windows = [10 35; 10 30; 15 35];
S.a5_fit_from = 20;  S.n_boot = 2000;
S.a6b_first = 3;  S.a6b_last = 30;
S.check_run = false;        % true: the cheap check run (Analyses 3, 4, 6A; annealed; seeds 0,1; 20 cycles; DY 2)
S.summarize_only = false;   % true: skip simulation, summarise out/ as it is
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
S.root = fullfile(here, 'run_matlab');
S.dpi  = 150;
if S.check_run
    S.analyses = {'3','4','6a'};  S.modes = {'annealed'};  S.seeds = [0 1];  S.cycles = 20;  S.dy = 2;
end
FOLD = containers.Map({'1','2','3','4','5','6a','6b'}, {'a1_brightness','a2_stripwidth','a3_cusp_to_branch', ...
    'a4_cusp_theory','a5_branch_decay','a6_dependence','a6_reentry'});

%% ===================== MODEL CONSTANTS (as kick_drift_stage2.m) =====================
P = struct();
P.rows = 1920;  P.cols = 1920;  P.lc = 0.05;
P.K = 0.025 * P.rows;                    % K0/Lp*rows = 48
P.Tau = (0.5 * 1 * P.cols) / (1 * P.rows);   % 0.5
P.row0 = P.rows / 2;  P.P = P.cols / P.Tau;  P.K_STD = 0.5;
P.nJit = numel(6:12:P.rows-1) * numel(6:12:P.cols-1);   % 25600 dots: 2 x nJit uniforms per cycle
xgrid = linspace(-0.5, 0.5, P.cols);
c_x = exp(-(xgrid.^2) / P.lc^2);
P.cf_x = sqrt(abs(fft(ifftshift(c_x))));  P.cf_x = P.cf_x(:);

%% ===================== PLAN: one pass per (mode, seed) =====================
REQ = struct();
jobs = struct('mode', {}, 'seed', {}, 'analyses', {}, 'cycles', {}, 'bands', {}, 'tracers', {}, ...
              'caustics', {}, 'dependence', {}, 'theta', {}, 'place', {});
for ai = 1:numel(S.analyses)
    an = S.analyses{ai};
    r = kd_requirements(an, S);
    REQ.(['a' an]) = r;
    for mi = 1:numel(r.modes)
        for sd = r.seeds
            jj = find(strcmp({jobs.mode}, r.modes{mi}) & [jobs.seed] == sd, 1);
            if isempty(jj)
                jj = numel(jobs) + 1;
                jobs(jj).mode = r.modes{mi};  jobs(jj).seed = sd;  jobs(jj).analyses = {};
                jobs(jj).cycles = 0;  jobs(jj).bands = 0;  jobs(jj).tracers = 0;  jobs(jj).caustics = 0;
                jobs(jj).dependence = 0;  jobs(jj).theta = false;  jobs(jj).place = false;
            end
            jobs(jj).analyses{end+1} = an;
            jobs(jj).cycles = max(jobs(jj).cycles, r.cycles);
            if r.bands,   jobs(jj).bands = max(jobs(jj).bands, r.cycles); end
            if r.tracers, jobs(jj).tracers = max(jobs(jj).tracers, r.cycles); end
            jobs(jj).caustics = max(jobs(jj).caustics, r.caustics);
            jobs(jj).dependence = max(jobs(jj).dependence, r.dependence);
            jobs(jj).theta = jobs(jj).theta || r.theta;
            jobs(jj).place = jobs(jj).place || r.place;
        end
    end
end

%% ===================== SIMULATE AND SAVE RAW NUMBERS =====================
if ~S.summarize_only
    fprintf('%d simulation passes (mode, seed)\n', numel(jobs));
    for ji = 1:numel(jobs)       % (independent: may be turned into parfor)
        job = jobs(ji);
        t0 = tic;
        sim = kd_simulate(job, S, P);
        fprintf('%s seed %d: simulated %d cycles in %.0f s\n', job.mode, job.seed, job.cycles, toc(t0));
        if any(ismember(job.analyses, {'1','2','3'}))
            sim.bt = kd_branch_tables(sim.bands, S.cycles, S.thresholds, S.widths, S.minlife, P.rows);
        end
        if any(strcmp(job.analyses, '5'))
            sim.bt5 = kd_branch_tables(sim.bands, S.a5_cycles, S.thresholds, 4, S.minlife, P.rows);
        end
        for ai = 1:numel(job.analyses)
            an = job.analyses{ai};
            raw = kd_per_seed(an, sim, S, P);
            if ~isfield(raw, 'cycles'), raw.cycles = REQ.(['a' an]).cycles; end
            raw.mode = job.mode;  raw.seed = job.seed;  raw.dy = S.dy;  raw.line_dens = S.line_dens;  raw.nsub = S.nsub;
            fn = fullfile(S.root, 'out', FOLD(an), sprintf('%s_seed%d.mat', job.mode, job.seed));
            if ~exist(fileparts(fn), 'dir'), mkdir(fileparts(fn)); end
            save(fn, '-struct', 'raw', '-v7');
        end
        clear sim
    end
end

%% ===================== SUMMARISE, FIGURES, CHECKS =====================
SUM = struct();
for ai = 1:numel(S.analyses)
    an = S.analyses{ai};
    r = REQ.(['a' an]);
    raws = {};
    for mi = 1:numel(r.modes)
        for sd = r.seeds
            fn = fullfile(S.root, 'out', FOLD(an), sprintf('%s_seed%d.mat', r.modes{mi}, sd));
            if exist(fn, 'file'), raws{end+1} = load(fn); else, fprintf('missing %s\n', fn); end %#ok<SAGROW>
        end
    end
    if isempty(raws), continue; end
    [rows, summ] = kd_summarize(an, raws, S, P);
    summ.info = kd_run_info(raws);
    SUM.(['a' an]) = summ;
    fn = fullfile(S.root, 'results', [FOLD(an) '_summary.csv']);
    kd_write_csv(fn, rows);  fprintf('wrote %s\n', fn);
    try
        kd_figures(an, summ, S);
    catch err
        fprintf('figures of analysis %s failed: %s\n', an, err.message);
    end
end
crow = kd_checks(SUM, S);
kd_write_csv(fullfile(S.root, 'results', 'checks.csv'), crow);
kd_print_checks(crow);

%% =====================================================================
%% LOCAL FUNCTIONS: plan and simulation
%% =====================================================================
function r = kd_requirements(an, S)
r = struct('modes', {S.modes}, 'seeds', S.seeds(:)', 'cycles', S.cycles, 'bands', false, 'tracers', false, ...
           'caustics', 0, 'dependence', 0, 'theta', false, 'place', false);
switch an
    case {'1','2','3'}
        r.bands = true;
    case '4'
        r.bands = true;  r.tracers = true;  r.caustics = min(S.cycles, S.caustic_nmax);
    case '5'
        r.modes = {'annealed'};  r.seeds = S.a5_seeds(:)';  r.cycles = S.a5_cycles;
        r.bands = true;  r.tracers = true;  r.caustics = min(S.a5_cycles, S.caustic_nmax);
    case '6a'
        r.tracers = true;  r.dependence = S.cycles;
    case '6b'
        r.cycles = S.a6b_last + 1;  r.tracers = true;  r.theta = true;  r.place = true;
end
end

function sim = kd_simulate(job, S, P)
sim = struct('mode', job.mode, 'seed', job.seed);
sim.kicks = kd_kicks(job.mode, job.seed, job.cycles, P);
if job.bands > 0
    sim.bands = kd_run_bands(sim.kicks, P, S, job.bands);
end
if job.tracers > 0
    dep_rs = [];
    if job.dependence > 0, dep_rs = RandStream('mt19937ar', 'Seed', 100 + job.seed); end
    sim.tracers = kd_run_tracers(sim.kicks, P, S, job.tracers, job.dependence, dep_rs, job.theta, job.place);
end
if job.caustics > 0
    bd = kd_band_defs(S, P);
    sim.caustics = zeros(numel(bd), job.caustics + 1);
    for k = 1:numel(bd)
        sim.caustics(k, :) = kd_caustics_exact(P, sim.kicks, bd(k).yc, job.caustics, S.caustic_max_pieces);
    end
end
end

function kk = kd_kicks(mode, seed, C, P)
% as s2_kicks in kick_drift_stage2.m: rng(seed,'twister'); quenched frozen kick first;
% per cycle the kick (annealed), then the dot jitter (2 x nJit uniforms)
rng(seed, 'twister');
kk = cell(1, C);
frozen = [];  dcos = [];
switch mode
    case 'quenched', frozen = P.K * kd_randpot1d_four(P.cf_x);
    case 'cosine',   dcos = (P.K_STD*P.cols/(2*pi*P.Tau)) * sin(2*pi*(0:P.cols-1)'/P.cols);
end
for it = 1:C
    switch mode
        case 'annealed', kk{it} = P.K * kd_randpot1d_four(P.cf_x);
        case 'quenched', kk{it} = frozen;
        case 'cosine',   kk{it} = dcos;
    end
    rand(P.nJit, 1);  rand(P.nJit, 1);
end
end

function u = kd_randpot1d_four(cf)
% copy of randpot1d_four in kick_drift_stage2.m (lines 4083-4103)
n = numel(cf);
if n < 4, u = zeros(n,1); return; end
p = (2*rand(1, floor(n/2)-1) - 1)*pi;
phase = zeros(1,n);
lo = 2:(n/2);
hi = (n/2+2):n;
if ~isempty(lo), phase(lo) =  p; end
if ~isempty(hi), phase(hi) = -fliplr(p); end
cff = cf(:).' .* exp(1i*phase);
cff(1) = 0;
u = sqrt(n)*ifft(cff); u = real(u);
s = std(u); if s<1e-12, s=1e-12; end
u = (u/s).'; u = u(:);
end

function st = kd_state(x, y)
x = x(:);  y = y(:);
st = struct('x', x, 'y', y, 'a', ones(size(x)), 'b', zeros(size(x)), 'c', zeros(size(x)), 'd', ones(size(x)));
end

function [st, fp] = kd_kick(st, dp)
% the kick alone: y += f(x), c += f*a, d += f*b (f = slope of the piecewise-linear kick)
n = numel(dp);
xf = floor(st.x);
i0 = mod(xf, n);
d0 = dp(i0 + 1);
fp = dp(mod(i0 + 1, n) + 1) - d0;
st.y = st.y + d0 + fp .* (st.x - xf);
st.c = st.c + fp .* st.a;
st.d = st.d + fp .* st.b;
end

function st = kd_drift(st, P)
st.x = st.x + P.Tau * (st.y - P.row0);
st.a = st.a + P.Tau * st.c;
st.b = st.b + P.Tau * st.d;
end

function s = kd_smax(a, b, c, d)
t = a.^2 + b.^2 + c.^2 + d.^2;
s = (sqrt(t + 2) + sqrt(max(t - 2, 0))) / 2;
end

function th = kd_lean(a, b, c, d)
th = (180/pi) * 0.5 * atan2(2*(a.*c + b.*d), (a.^2 + b.^2) - (c.^2 + d.^2));
end

function bd = kd_band_defs(S, P)
% red / green / blue as bands_branches_cusps.py: rows ceil..floor of the band edges of the
% 41-unit picture (820-866, 960-1006, 1101-1147), centre line at the middle of the edges
u = P.rows / 41;
row_of = @(yd) (41 - yd) * u;
E = [23.5 22.5; 20.5 19.5; 17.5 16.5];
nm = {'red','green','blue'};
bd = struct('name', {}, 'rows', {}, 'yc', {});
for k = 1:3
    a = row_of(E(k,1));  b = row_of(E(k,2));
    bd(k).name = nm{k};  bd(k).rows = ceil(a):S.dy:floor(b);  bd(k).yc = 0.5*(a + b);
end
if S.extra_bands
    bd(4).name = 'extra_890_936';   bd(4).rows = 890:S.dy:936;   bd(4).yc = 913;
    bd(5).name = 'extra_1030_1076'; bd(5).rows = 1030:S.dy:1076; bd(5).yc = 1053;
end
end

function runs = kd_flip_runs(fl)
% runs of consecutive true in a closed (circular) logical vector: [start (1-based), length];
% a run through the end of the line is joined to the run at its start
n = numel(fl);  runs = zeros(0, 2);
if ~any(fl), return; end
if all(fl), runs = [1 n]; return; end
d = diff([0; double(fl(:)); 0]);
s0 = find(d == 1);  e0 = find(d == -1);
runs = [s0, e0 - s0];
if fl(1) && fl(end) && size(runs, 1) > 1
    runs = [runs(end,1), runs(end,2) + runs(1,2); runs(2:end-1, :)];
end
end

function bp = kd_run_bands(kk, P, S, C)
% cusp table columns: 1 band, 2 t, 3 x, 4 y, 5 idx (1-based), 6 launch x, 7 lnS, 8 r, 9 theta,
% 10 moment index at detection (1-based), 11 |a|/|c| at detection, 12 c
R = P.rows;  NS = S.nsub;  T = C*NS + 1;  W = S.widths;  nW = numel(W);
bd = kd_band_defs(S, P);  nbd = numel(bd);
nl = R * S.line_dens;  nd = numel(S.deltas);
LOWC = [1.5 2 3];  lnc = log(LOWC);
H = cell(1, nW);  LS = cell(1, nW);  LR = cell(1, nW);
for wi = 1:nW
    H{wi} = zeros(nbd, T, R/W(wi), 'single');  LS{wi} = H{wi};  LR{wi} = H{wi};
end
low = zeros(nbd, T, 3);  F = zeros(nbd, C, nl, 'single');
line_len = zeros(nbd, C+1);  caus = zeros(nbd, C+1);
cus = zeros(0, 12);  cf = zeros(0, C);  fol = zeros(0, 2*nd);
n_mat = zeros(1, nbd);
for k = 1:nbd
    [X, Y] = meshgrid(0:S.dx:R-S.dx, bd(k).rows);
    st = kd_state(X(:), Y(:));
    n_mat(k) = numel(st.x);
    n0 = numel(st.x) ./ (R ./ W);
    ln = kd_state((0:nl-1)' / S.line_dens, repmat(bd(k).yc, nl, 1));
    xm0 = mod(st.x, R);
    for wi = 1:nW
        nb = R / W(wi);
        kb = min(floor(xm0 / W(wi)), nb - 1) + 1;
        H{wi}(k, 1, :) = reshape(accumarray(kb, 1, [nb 1]) / n0(wi), 1, 1, []);
    end
    low(k, 1, :) = 1;  line_len(k, 1) = R;
    sg_prev = sign(ln.a);
    reqc = cell(T, 1);
    i = 1;
    for N = 1:C
        dp = kk{N};
        st = kd_kick(st, dp);
        [ln, fp] = kd_kick(ln, dp);
        F(k, N, :) = reshape(single(fp), 1, 1, []);
        ym = st.y - P.row0;  yl = ln.y - P.row0;
        for j = 1:NS
            i = i + 1;  s = j / NS;
            x = mod(st.x + s*P.Tau*ym, R);
            a = st.a + s*P.Tau*st.c;  b = st.b + s*P.Tau*st.d;
            lS = log(kd_smax(a, b, st.c, st.d));
            r = 0.5 * log(a.^2 + st.c.^2);
            for wi = 1:nW
                nb = R / W(wi);
                kb = min(floor(x / W(wi)), nb - 1) + 1;
                H{wi}(k, i, :)  = reshape(accumarray(kb, 1,  [nb 1]) / n0(wi), 1, 1, []);
                LS{wi}(k, i, :) = reshape(accumarray(kb, lS, [nb 1]) / n0(wi), 1, 1, []);
                LR{wi}(k, i, :) = reshape(accumarray(kb, r,  [nb 1]) / n0(wi), 1, 1, []);
            end
            low(k, i, :) = reshape(mean(lS <= lnc, 1), 1, 1, []);
            % centre line: births of caustic pairs between moments i-1 and i
            al = ln.a + s*P.Tau*ln.c;
            sg = sign(al);
            runs = kd_flip_runs(sg ~= sg_prev);
            for q = 1:size(runs, 1)
                s0 = runs(q, 1);  L = runs(q, 2);
                if L >= nl, continue; end
                i0 = s0;  i1 = mod(s0 + L - 2, nl) + 1;
                left = mod(s0 - 2, nl) + 1;  right = mod(s0 + L - 1, nl) + 1;
                if ~(sg_prev(left) == sg_prev(i0) && sg_prev(right) == sg_prev(i1)), continue; end
                mid = mod(s0 - 1 + floor((L - 1)/2), nl) + 1;
                cm = ln.c(mid);
                if cm ~= 0, u = -ln.a(mid) / (P.Tau*cm); else, u = s; end
                u = min(max(u, s - 1/NS), s);                 % the moment its own a reaches 0
                a_ = ln.a(mid) + u*P.Tau*cm;  b_ = ln.b(mid) + u*P.Tau*ln.d(mid);  dm = ln.d(mid);
                t = N - 1 + u;
                cus(end+1, :) = [k, t, mod(ln.x(mid) + u*P.Tau*yl(mid), R), ln.y(mid), mid, (mid-1)/S.line_dens, ...
                    log(kd_smax(a_, b_, cm, dm)), 0.5*log(a_^2 + cm^2), kd_lean(a_, b_, cm, dm), i, ...
                    abs(al(mid)) / max(abs(cm), 1e-300), cm]; %#ok<AGROW>
                fh = nan(1, C);  fh(1:N) = double(squeeze(F(k, 1:N, mid)));
                cf(end+1, :) = fh; %#ok<AGROW>
                fol(end+1, :) = nan(1, 2*nd); %#ok<AGROW>
                for di = 1:nd
                    it = round((t + S.deltas(di)) * NS) + 1;
                    if it > i && it <= T, reqc{it}(end+1, :) = [size(cus, 1), di, mid]; end
                end
            end
            sg_prev = sg;
            if ~isempty(reqc{i})
                for q = 1:size(reqc{i}, 1)
                    cid = reqc{i}(q, 1);  di = reqc{i}(q, 2);  mid = reqc{i}(q, 3);
                    fol(cid, 2*di - 1) = i;
                    fol(cid, 2*di) = mod(ln.x(mid) + s*P.Tau*yl(mid), R);
                end
                reqc{i} = [];
            end
        end
        st = kd_drift(st, P);  ln = kd_drift(ln, P);
        line_len(k, N+1) = (R/nl) * sum(sqrt(ln.a.^2 + ln.c.^2));
        sa = ln.a > 0;  caus(k, N+1) = nnz(sa ~= circshift(sa, -1));
    end
end
bp = struct('names', {{bd.name}}, 'yc', [bd.yc], 'n_mat', n_mat, 'cycles', C, 'nsub', NS, 'widths', W, ...
            'R', R, 'low', low, 'F', F, 'line_len', line_len, 'caus_sampled', caus, 'cusps', cus, ...
            'cusp_f', cf, 'follow', fol);
bp.H = H;  bp.LS = LS;  bp.LR = LR;
end

function tr = kd_run_tracers(kk, P, S, C, dep_cycles, dep_rs, need_theta, need_place)
% parcel every TRACER_STEP px, ordered as np.mgrid (x fastest); 6A extras as dependence_collect.py
R = P.rows;  g0 = (0:S.tracer_step:R-1)';  ng = numel(g0);
st = kd_state(repmat(g0, ng, 1), kron(g0, ones(ng, 1)));
n = numel(st.x);
Sm = ones(C+1, n);  TH = [];  PX = [];
if need_theta, TH = zeros(C+1, n, 'single'); end
if need_place, PX = zeros(C+1, n, 'int16'); end
mean_lnS = zeros(C+1, 1);  var_lnS = zeros(C+1, 1);
med_shuf = ones(C+1, 1);  med_reset = ones(C+1, 1);
for N = 1:C
    dp = kk{N};
    if N <= dep_cycles
        i0 = mod(floor(st.x), numel(dp));
        f = dp(mod(i0 + 1, numel(dp)) + 1) - dp(i0 + 1);
        g = 1 + P.Tau*f;
        p = randperm(dep_rs, n)';
        med_shuf(N+1) = median(kd_smax(g.*st.a(p) + P.Tau*st.c(p), g.*st.b(p) + P.Tau*st.d(p), ...
                                       f.*st.a(p) + st.c(p), f.*st.b(p) + st.d(p)));
        med_reset(N+1) = median(kd_smax(g, P.Tau + 0*g, f, 1 + 0*g));
    end
    st = kd_kick(st, dp);
    st = kd_drift(st, P);
    Sm(N+1, :) = kd_smax(st.a, st.b, st.c, st.d)';
    lS = log(Sm(N+1, :));
    mean_lnS(N+1) = mean(lS);  var_lnS(N+1) = var(lS, 1);
    if need_theta, TH(N+1, :) = single(kd_lean(st.a, st.b, st.c, st.d))'; end
    if need_place
        PX(N+1, :) = int16(min(floor(mod(st.y, P.P) / (P.P/8)), 7) * 8 + min(floor(mod(st.x, R) / (R/8)), 7))';
    end
end
tr = struct('S', Sm, 'theta', TH, 'place', PX, 'mean_lnS', mean_lnS, 'var_lnS', var_lnS, 'n', n, ...
            'med_shuf', med_shuf, 'med_reset', med_reset, 'dep_cycles', dep_cycles);
tr.dep_rs = dep_rs;
end

function counts = kd_caustics_exact(P, kk, y_row, Nmax, max_pieces)
% port of caustics_exact (kd_engine.py): exact caustic count on a launched line,
% the line kept as its affine pieces; NaN once the piece budget is exceeded
n = P.cols;  Tau = P.Tau;  row0 = P.row0;
u = (0:n-1)';  L = ones(n, 1);  x = u;  y = repmat(y_row, n, 1);  a = ones(n, 1);  c = zeros(n, 1);
counts = nan(1, Nmax + 1);  counts(1) = 0;
for N = 1:Nmax
    dp = kk{N};
    xR = x + a.*L;  lo = min(x, xR);  hi = max(x, xR);
    k0 = floor(lo) + 1;  k1 = ceil(hi) - 1;
    ncut = max(k1 - k0 + 1, 0);
    tot = sum(ncut) + numel(x);
    if tot > max_pieces, return; end
    reps = ncut + 1;
    pid = repelem((1:numel(x))', reps);
    j = (0:tot-1)' - repelem(cumsum(reps) - reps, reps);
    asc = a(pid) >= 0;
    kint = zeros(tot, 1);
    kint(asc) = k0(pid(asc)) + j(asc) - 1;
    kint(~asc) = k1(pid(~asc)) - j(~asc) + 1;
    j0 = j == 0;
    xl = kint;  xl(j0) = x(pid(j0));
    ap = a(pid);  ap(ap == 0) = 1;
    s_l = (xl - x(pid)) ./ ap;  s_l(j0) = 0;
    last = j == reps(pid) - 1;
    s_r = zeros(tot, 1);  s_r(1:end-1) = s_l(2:end);  s_r(last) = L(pid(last));
    u_n = u(pid) + s_l;  L_n = s_r - s_l;
    y_n = y(pid) + c(pid).*s_l;
    a_n = a(pid);  c_n = c(pid);
    xm = xl + 0.5*a_n.*L_n;
    i0 = mod(floor(xm), n);
    fp = dp(mod(i0 + 1, n) + 1) - dp(i0 + 1);
    xcell = floor(xm);
    y_n = y_n + dp(i0 + 1) + fp.*(xl - xcell);
    x_n = xl + Tau*(y_n - row0);
    a2 = (1 + Tau*fp).*a_n + Tau*c_n;
    c2 = fp.*a_n + c_n;
    keep = L_n > 0;
    u = u_n(keep);  L = L_n(keep);  x = x_n(keep);  y = y_n(keep);  a = a2(keep);  c = c2(keep);
    counts(N + 1) = nnz(a .* circshift(a, -1) < 0);
end
end

%% =====================================================================
%% LOCAL FUNCTIONS: branches and cusps
%% =====================================================================
function bt = kd_branch_tables(bp, C, thrs, widths, minlife, R)
% branches and cusp membership for every (thr, w) on the maps cut at C cycles.
% branch table columns: 1 band, 2 t0, 3 t1, 4 x0, 5 peak, 6 mean, 7 h_birth, 8 lnS_birth,
% 9 lnS_life, 10 r_birth, 11 r_life, 12 censored, 13 id
NS = bp.nsub;  T = C*NS + 1;
cu_all = bp.cusps;
sel = false(size(cu_all, 1), 1);
if ~isempty(cu_all), sel = cu_all(:, 2) <= C; end
cu = cu_all(sel, :);
nbd = numel(bp.names);
bt = struct('sel', sel, 'thrs', thrs, 'widths', widths);
bt.br = cell(numel(thrs), numel(widths));  bt.became = bt.br;  bt.branch = bt.br;
for wi = 1:numel(widths)
    w = widths(wi);  wk = find(bp.widths == w, 1);
    for ti = 1:numel(thrs)
        tabs = zeros(0, 13);  became = false(size(cu, 1), 1);  bid = zeros(size(cu, 1), 1);
        for k = 1:nbd
            Hm  = reshape(bp.H{wk}(k, 1:T, :),  T, []);
            LSm = reshape(bp.LS{wk}(k, 1:T, :), T, []);
            LRm = reshape(bp.LR{wk}(k, 1:T, :), T, []);
            [tab, lab] = kd_find_branches(Hm, LSm, LRm, thrs(ti), minlife, NS, w, R);
            if ~isempty(tab), tab(:, 1) = k;  tabs = [tabs; tab]; end %#ok<AGROW>
            if ~isempty(cu)
                mk = cu(:, 1) == k;
                if any(mk)
                    cb = kd_cusp_branch(cu(mk, :), lab, NS, w);
                    bid(mk) = cb;  became(mk) = cb > 0;
                end
            end
        end
        bt.br{ti, wi} = tabs;  bt.became{ti, wi} = became;  bt.branch{ti, wi} = bid;
    end
end
end

function [tab, labk] = kd_find_branches(Hm, LSm, LRm, thr, minlife, NS, w, R)
% connected regions (8-connectivity, x periodic) of amount >= thr lasting >= minlife cycles;
% 'at birth' = the first half cycle of the branch; material-weighted means of ln S and r
[T, nb] = size(Hm);
[lab, n] = kd_label_periodic(Hm >= thr);
tab = zeros(0, 13);  labk = zeros(T, nb);
if n == 0, return; end
idx = find(lab > 0);
[ii, jj] = ind2sub([T nb], idx);
Lb = lab(idx);
h = double(Hm(idx));  lsv = double(LSm(idx));  lrv = double(LRm(idx));
imin = accumarray(Lb, ii, [n 1], @min);  imax = accumarray(Lb, ii, [n 1], @max);
first = ii <= imin(Lb) + floor(NS/2);
atmin = ii == imin(Lb);
ang = 2*pi*((jj - 1) + 0.5)*w/R;
sx = accumarray(Lb, sin(ang).*atmin, [n 1]);  cx = accumarray(Lb, cos(ang).*atmin, [n 1]);
hs = accumarray(Lb, h, [n 1]);  hmax = accumarray(Lb, h, [n 1], @max);  cnt = accumarray(Lb, 1, [n 1]);
hf = accumarray(Lb, h.*first, [n 1]);  nf = accumarray(Lb, double(first), [n 1]);
lsf = accumarray(Lb, lsv.*first, [n 1]);  lsa = accumarray(Lb, lsv, [n 1]);
lrf = accumarray(Lb, lrv.*first, [n 1]);  lra = accumarray(Lb, lrv, [n 1]);
t0 = (imin - 1)/NS;  t1 = (imax - 1)/NS;
q = find((t1 - t0) >= minlife);
nk = numel(q);
if nk == 0, return; end
x0 = mod(atan2(sx(q), cx(q)) * R/(2*pi), R);
tab = [nan(nk, 1), t0(q), t1(q), x0, hmax(q), hs(q)./cnt(q), hf(q)./nf(q), lsf(q)./hf(q), lsa(q)./hs(q), ...
       lrf(q)./hf(q), lra(q)./hs(q), double(imax(q) == T), (1:nk)'];
newid = zeros(n + 1, 1);  newid(q + 1) = (1:nk)';
labk = reshape(newid(lab + 1), T, nb);
end

function [lab, n] = kd_label_periodic(B)
% 8-connected regions of B, joined across x = 0 (x periodic)
try
    [lab, n] = bwlabel(B, 8);
catch
    [lab, n] = kd_label8(B);
end
if n == 0, return; end
T = size(B, 1);
par = 1:n;
for t = find(lab(:, end) > 0)'
    for t2 = max(t-1, 1):min(t+1, T)
        if lab(t2, 1) > 0
            a = lab(t, end);  while par(a) ~= a, a = par(a); end
            b = lab(t2, 1);   while par(b) ~= b, b = par(b); end
            if a ~= b, par(max(a, b)) = min(a, b); end
        end
    end
end
rt = zeros(1, n);
for q = 1:n
    a = q;  while par(a) ~= a, a = par(a); end
    rt(q) = a;
end
[~, ~, ic] = unique(rt);
n = max(ic);
m = lab > 0;
lab(m) = ic(lab(m));
end

function [lab, n] = kd_label8(B)
% own 8-connected labelling (union-find), used when bwlabel is not available
[T, nb] = size(B);
lab = zeros(T, nb);  par = zeros(1, nnz(B));  nxt = 0;
for t = 1:T
    for j = 1:nb
        if ~B(t, j), continue; end
        nbr = zeros(1, 4);  m = 0;
        if j > 1 && lab(t, j-1) > 0, m = m + 1;  nbr(m) = lab(t, j-1); end
        if t > 1
            for jj = max(j-1, 1):min(j+1, nb)
                if lab(t-1, jj) > 0, m = m + 1;  nbr(m) = lab(t-1, jj); end
            end
        end
        if m == 0
            nxt = nxt + 1;  par(nxt) = nxt;  lab(t, j) = nxt;
        else
            rs = zeros(1, m);
            for q = 1:m
                a = nbr(q);  while par(a) ~= a, a = par(a); end
                rs(q) = a;
            end
            mn = min(rs);  lab(t, j) = mn;  par(rs) = mn;
        end
    end
end
n = 0;
if nxt == 0, return; end
rt = zeros(1, nxt);
for q = 1:nxt
    a = q;  while par(a) ~= a, a = par(a); end
    rt(q) = a;
end
[~, ~, ic] = unique(rt);
n = max(ic);
m = lab > 0;
lab(m) = ic(lab(m));
end

function out = kd_cusp_branch(cu, lab, NS, w)
% the branch (0 = none) each cusp falls in: its moment and strip, or a neighbouring strip
[T, nb] = size(lab);
ti = min(max(round(cu(:, 2)*NS), 0), T - 1) + 1;
xb = mod(floor(cu(:, 3)/w), nb);
out = zeros(size(cu, 1), 1);
for dx = [0 -1 1]
    l_ = lab(sub2ind([T nb], ti, mod(xb + dx, nb) + 1));
    z = out == 0;
    out(z) = l_(z);
end
end

function out = kd_fold_brightness(bp, w, di, C)
% largest amount within +-1 strip of the cusp point's x, di-th delta after the cusp
cu = bp.cusps;  fo = bp.follow;
out = nan(size(cu, 1), 1);
if isempty(cu), return; end
it = fo(:, 2*di - 1);  x = fo(:, 2*di);
ok = isfinite(it) & (it <= C*bp.nsub + 1);
if ~any(ok), return; end
wk = find(bp.widths == w, 1);
Hw = bp.H{wk};
nb = bp.R / w;
k = cu(ok, 1);  ii = it(ok);  j = mod(floor(x(ok)/w), nb);
v = zeros(nnz(ok), 3);
for q = 1:3
    v(:, q) = double(Hw(sub2ind(size(Hw), k, ii, mod(j + q - 2, nb) + 1)));
end
out(ok) = max(v, [], 2);
end

%% =====================================================================
%% LOCAL FUNCTIONS: per-seed raw numbers of each analysis
%% =====================================================================
function out = kd_per_seed(an, sim, S, P)
switch an
    case '1',  out = kd_an1(sim, S);
    case '2',  out = kd_an2(sim, S);
    case '3',  out = kd_an3(sim, S);
    case '4',  out = kd_an4(sim, S, P);
    case '5',  out = kd_an5(sim, S);
    case '6a', out = kd_an6a(sim, S);
    case '6b', out = kd_an6b(sim, S);
end
end

function out = kd_an1(sim, S)
bp = sim.bands;  bt = sim.bt;  C = S.cycles;
cu = bp.cusps(bt.sel, :);
out = struct();
out.t = cu(:, 2);  out.lnS = cu(:, 7);  out.r = cu(:, 8);  out.band = cu(:, 1);  out.deltas = S.deltas;
for di = 1:numel(S.deltas)
    v = kd_fold_brightness(bp, 4, di, C);
    out.(sprintf('amount_d%d', di)) = v(bt.sel);
end
br = bt.br{bt.thrs == 2, bt.widths == 4};
out.br_t0 = br(:, 2);  out.br_h_birth = br(:, 7);  out.br_lnS_birth = br(:, 8);  out.br_r_birth = br(:, 10);
end

function out = kd_an2(sim, S)
bp = sim.bands;  bt = sim.bt;  C = S.cycles;
cu = bp.cusps(bt.sel, :);
out = struct();
out.t = cu(:, 2);  out.lnS = cu(:, 7);  out.r = cu(:, 8);  out.widths = S.widths;  out.deltas = S.deltas;
for wi = 1:numel(S.widths)
    for di = 1:numel(S.deltas)
        v = kd_fold_brightness(bp, S.widths(wi), di, C);
        out.(sprintf('amount_w%d_d%d', S.widths(wi), di)) = v(bt.sel);
    end
    out.(sprintf('became_w%d_thr20', S.widths(wi))) = bt.became{bt.thrs == 2, wi};
end
end

function out = kd_an3(sim, S)
bp = sim.bands;  bt = sim.bt;  C = S.cycles;
cu = bp.cusps(bt.sel, :);
v = kd_fold_brightness(bp, 4, 1, C);
out = struct();
out.t = cu(:, 2);  out.lnS = cu(:, 7);  out.r = cu(:, 8);  out.band = cu(:, 1);  out.amount_b4 = v(bt.sel);
out.delta = S.deltas(1);  out.thresholds = S.thresholds;  out.widths = S.widths;
out.became = false(size(cu, 1), numel(S.thresholds), numel(S.widths));     % cusp x thr x width
for ti = 1:numel(S.thresholds)
    for wi = 1:numel(S.widths)
        out.became(:, ti, wi) = bt.became{ti, wi};
    end
end
end

function out = kd_an4(sim, S, P)
bp = sim.bands;  tr = sim.tracers;  C = S.cycles;
sel = false(size(bp.cusps, 1), 1);
if ~isempty(bp.cusps), sel = bp.cusps(:, 2) <= C; end
cu = bp.cusps(sel, :);  cf = bp.cusp_f(sel, 1:C);
nb = numel(bp.names);
fa = [];
for N = 1:C, fa = [fa; circshift(sim.kicks{N}, -1) - sim.kicks{N}]; end %#ok<AGROW>
out = struct();
out.kappa = P.Tau * sqrt(mean(fa.^2));  out.Tau = P.Tau;  out.nsub = bp.nsub;
out.t = cu(:, 2);  out.x = cu(:, 3);  out.band = cu(:, 1);  out.lnS = cu(:, 7);  out.r = cu(:, 8);
out.c = cu(:, 12);  out.a_detect_rel = cu(:, 11);
out.f1 = zeros(0, 1);  if ~isempty(cf), out.f1 = cf(:, 1); end
out.first_t = nan(1, nb);  out.first_x = nan(1, nb);
for k = 1:nb
    m = find(out.band == k);
    if ~isempty(m)
        [~, jj] = min(out.t(m));
        out.first_t(k) = out.t(m(jj));  out.first_x(k) = out.x(m(jj));
    end
end
ncy = sum(isfinite(cf), 2);
F = double(bp.F(:, 1:C, :));
cs = cat(2, zeros(nb, 1, size(F, 3)), cumsum(F, 2));
for m = 1:3
    v = nan(size(cf, 1), 1);
    for i = 1:size(cf, 1)
        if ncy(i) >= m, v(i) = mean(cf(i, ncy(i)-m+1:ncy(i))); end
    end
    out.(sprintf('cusp_mean_last%d', m)) = v;
    if C >= m
        allm = (cs(:, m+1:end, :) - cs(:, 1:end-m, :)) / m;
        out.(sprintf('all_mean_last%d', m)) = mean(allm(:));
    else
        out.(sprintf('all_mean_last%d', m)) = NaN;
    end
end
out.cusp_last = nan(size(cf, 1), 1);
for i = 1:size(cf, 1), if ncy(i) > 0, out.cusp_last(i) = cf(i, ncy(i)); end, end
out.all_share_neg = mean(F(:) < 0);
out.caustics = sim.caustics(:, 1:min(C, S.caustic_nmax) + 1);
out.mean_lnS = tr.mean_lnS(1:C+1);  out.var_lnS = tr.var_lnS(1:C+1);
cyc = ceil(out.t - 1e-12);
out.cusps_per_cycle = zeros(nb, C + 1);
for k = 1:nb
    cc = cyc(out.band == k);  cc = cc(cc >= 0 & cc <= C);
    out.cusps_per_cycle(k, :) = accumarray(cc + 1, 1, [C + 1, 1])';
end
out.line_len = bp.line_len(:, 1:C+1);
end

function out = kd_an5(sim, S)
bp = sim.bands;  tr = sim.tracers;  bt = sim.bt5;  C = S.a5_cycles;  NS = bp.nsub;  T = C*NS + 1;
out = struct();
out.cycles = C;  out.nsub = NS;  out.thresholds = S.thresholds;  out.low_c = [1.5 2 3];
out.alive = zeros(numel(S.thresholds), C);
for ti = 1:numel(S.thresholds)
    br = bt.br{ti, 1};
    for c = 0:C-1
        out.alive(ti, c + 1) = sum(br(:, 2) <= c + 0.5 & br(:, 3) >= c + 0.5);
    end
end
out.low = squeeze(mean(bp.low(:, 1:T, :), 1));          % moment x c (mean of the bands' shares)
Sm = tr.S(1:C+1, :);
out.lattice_S2 = mean(Sm <= 2, 2);
out.mean_lnS = tr.mean_lnS(1:C+1);  out.var_lnS = tr.var_lnS(1:C+1);
cz = sim.caustics(:, 1:min(C, S.caustic_nmax) + 1);
out.caustics = kd_nanmean(cz, 1);
end

function out = kd_an6a(sim, S)
tr = sim.tracers;  C = S.cycles;  rs = tr.dep_rs;
lnS = log(tr.S(1:C+1, :));
n = size(lnS, 2);
D = diff(lnS, 1, 1);
L = zeros(C + 1, n);
for N = 1:C, L(N+1, :) = L(N, :) + D(N, randperm(rs, n)); end
out = struct();
out.cycles = C;
out.med_real = exp(median(lnS, 2));  out.med_shuf = tr.med_shuf(1:C+1);  out.med_reset = tr.med_reset(1:C+1);
out.lag_real = zeros(C - 1, 1);  out.lag_copy = zeros(C - 1, 1);
for N = 1:C-1
    out.lag_real(N) = kd_pearson(lnS(N+1, :), lnS(N+2, :));
    out.lag_copy(N) = kd_pearson(L(N+1, :), L(N+2, :));
end
out.frac_real = mean(lnS <= log(2), 2);  out.frac_copy = mean(L <= log(2), 2);
if C > 11
    pres = reshape(D(10:C-1, :)', [], 1);       % this cycle's change, cycles 10..C-1
    nxt  = reshape(D(11:C, :)', [], 1);         % the next cycle's change
    nc = zeros(n, C - 10);
    for N = 11:C, nc(:, N - 10) = D(N, randperm(rs, n))'; end
    nxt_c = nc(:);
    NB = 20;
    edges = kd_quantile(pres, linspace(0, 1, NB + 1));
    edges(1) = edges(1) - 1;  edges(end) = edges(end) + 1;
    k = min(max(discretize(pres, edges), 1), NB);
    cnt = max(accumarray(k, 1, [NB 1]), 1);
    out.binx_real = accumarray(k, pres, [NB 1]) ./ cnt;
    out.biny_real = accumarray(k, nxt, [NB 1]) ./ cnt;
    out.biny_copy = accumarray(k, nxt_c, [NB 1]) ./ cnt;
    out.r_real = kd_pearson(pres, nxt);  out.r_copy = kd_pearson(pres, nxt_c);
end
end

function out = kd_an6b(sim, S)
tr = sim.tracers;  C = S.a6b_last + 1;
Sm = tr.S(1:C+1, :);  TH = double(tr.theta(1:C+1, :));  PX = double(tr.place(1:C+1, :));
n = size(Sm, 2);
low = Sm <= 2;
RB = [2 2.1 2.2 2.3 2.4 2.5 2.65 2.8 3 3.5 4 5];  TB = -90:15:90;
RBD = [2 2.1 2.2 2.3 2.4 2.5 2.65 2.8 3 3.5 4 5 7 10 20 100 inf];
nbA = numel(RB) - 1;  nt = numel(TB) - 1;
cnt = zeros(2, nbA);  hit = zeros(2, nbA);  up = zeros(2, 2);  ct = zeros(2, nt);  ht = zeros(2, nt);
num = zeros(3, 4);  den = zeros(3, 4);  raw = zeros(3, 4);
since = zeros(1, n);  tlow = zeros(1, n);  came = false(1, n);
for N = 1:C-1
    r = N + 1;                                      % row of cycle N
    since(low(r, :)) = 0;  since(~low(r, :)) = since(~low(r, :)) + 1;
    tlow = tlow + low(r, :);
    came = came | (low(r, :) & ~low(r - 1, :));
    if N < S.a6b_first, continue; end
    grp = {since == 1, since >= 3};
    for gi = 1:2
        g = grp{gi};
        sel = g & Sm(r, :) > 2 & Sm(r, :) <= 5;
        k = discretize(Sm(r, sel), RB);
        y = double(low(r + 1, sel));
        ok = ~isnan(k);
        cnt(gi, :) = cnt(gi, :) + accumarray(k(ok)', 1, [nbA 1])';
        hit(gi, :) = hit(gi, :) + accumarray(k(ok)', y(ok)', [nbA 1])';
        s2 = g & Sm(r, :) > 2 & Sm(r, :) <= 2.5;
        up(gi, :) = up(gi, :) + [nnz(s2), nnz(abs(TH(r, s2)) >= 75)];
        kt = min(max(discretize(TH(r, s2), TB), 1), nt);
        kt(isnan(kt)) = nt;
        ct(gi, :) = ct(gi, :) + accumarray(kt', 1, [nt 1])';
        ht(gi, :) = ht(gi, :) + accumarray(kt', double(low(r + 1, s2))', [nt 1])';
    end
    o = ~low(r, :);
    if ~any(o), continue; end
    y = double(low(r + 1, o))';
    sb = discretize(Sm(r, o), RBD)' - 1;  sb(isnan(sb)) = numel(RBD) - 1;
    tb = min(floor((TH(r, o) + 90) / 10), 17)';
    pb = PX(r, o)';
    strata = {zeros(size(sb)), sb, sb*18 + tb, (sb*18 + tb)*64 + pb};
    sn = since(o)';  tl = tlow(o)';
    G = {sn == 1, tl > median(tl), came(o)'};
    U = {sn == 1 | sn >= 3, true(size(sn)), true(size(sn))};
    for gi = 1:3
        g = G{gi};  use = U{gi};
        for si = 1:4
            [p, q] = kd_mh_parts(strata{si}(use), g(use), y(use));
            num(gi, si) = num(gi, si) + p;  den(gi, si) = den(gi, si) + q;
        end
        gu = g(use);  yu = y(use);
        raw(gi, :) = raw(gi, :) + [nnz(gu), sum(yu(gu)), nnz(~gu), sum(yu(~gu))];
    end
end
out = struct('n', cnt, 'k', hit, 'up', up, 'nt', ct, 'kt', ht, 'ratio', num ./ den, 'raw', raw, ...
             'RB', RB, 'TB', TB, 'first', S.a6b_first, 'last', S.a6b_last);
end

function [p, q] = kd_mh_parts(strata, g, y)
% Mantel-Haenszel parts as reentry_history_ratios.py
m = max(strata) + 1;
st1 = strata(g) + 1;  st0 = strata(~g) + 1;
n1 = accumarray(st1, 1, [m 1]);  n0 = accumarray(st0, 1, [m 1]);
a = accumarray(st1, y(g), [m 1]);  c = accumarray(st0, y(~g), [m 1]);
T = n1 + n0;  ok = n1 > 0 & n0 > 0;
p = sum(a(ok) .* n0(ok) ./ T(ok));  q = sum(c(ok) .* n1(ok) ./ T(ok));
end

%% =====================================================================
%% LOCAL FUNCTIONS: summaries (one per analysis; same rows as kdpy)
%% =====================================================================
function [rows, summ] = kd_summarize(an, raws, S, P) %#ok<INUSD>
switch an
    case '1',  [rows, summ] = kd_sum1(raws, S);
    case '2',  [rows, summ] = kd_sum2(raws);
    case '3',  [rows, summ] = kd_sum3(raws);
    case '4',  [rows, summ] = kd_sum4(raws, S);
    case '5',  [rows, summ] = kd_sum5(raws, S);
    case '6a', [rows, summ] = kd_sum6a(raws);
    case '6b', [rows, summ] = kd_sum6b(raws);
end
end

function [rows, summ] = kd_sum1(raws, S) %#ok<INUSD>
rows = {};  summ = struct('modes', struct());
W = [0 10; 10 20; 20 30];
preds = {'lnS', 'r'};  pnames = {'ln S at cusp', 'r at cusp (ln e^r)'};
keys = {'slope', 'spearman', 'r2', 'slope_given_time', 'time_coef', 'slope_0_10', 'slope_10_20', 'slope_20_30'};
for mode = kd_modes(raws)
    md = mode{1};  R_ = kd_pick(raws, md);  ns = numel(R_);
    sm = struct();  sm.fits = cell(numel(R_{1}.deltas), 2);  sm.points = cell(1, 2);  sm.binned = cell(1, 2);
    for di = 1:numel(R_{1}.deltas)
        for p_ = 1:2
            per = cell(1, ns);
            for s = 1:ns
                per{s} = kd_fit1(R_{s}.(preds{p_}), R_{s}.(sprintf('amount_d%d', di)), R_{s}.t, W);
            end
            per = [per{:}];
            row = struct('mode', md, 'unit', 'every cusp', 'delta_cycles', R_{1}.deltas(di), 'predictor', pnames{p_}, ...
                         'seeds', ns, 'cusps_used', sum([per.n]), 'cusps_dropped_E_le_0', sum([per.dropped]));
            for q = 1:numel(keys)
                [m, sd] = kd_mean_sd([per.(keys{q})]);
                row.([keys{q} '_mean']) = m;  row.([keys{q} '_spread_over_seeds']) = sd;
            end
            row.kaplan_slope = -1;
            rows{end+1} = row; %#ok<AGROW>
            sm.fits{di, p_} = per;
            if di == 1
                x = [];  E = [];
                for s = 1:ns, x = [x; R_{s}.(preds{p_})(:)];  E = [E; R_{s}.amount_d1(:) - 1]; end %#ok<AGROW>
                ok = isfinite(E) & E > 0;  x = x(ok);  E = E(ok);
                stride = max(1, floor(numel(x) / 4000));
                sm.points{p_} = [x(1:stride:end), E(1:stride:end)];
                if numel(x) >= 20
                    edges = kd_quantile(x, linspace(0, 1, 11));  edges(end) = edges(end) + 1e-9;
                    cen = 0.5 * (edges(1:end-1) + edges(2:end));
                    Y = nan(ns, 10);
                    for s = 1:ns
                        xx = R_{s}.(preds{p_})(:);  ee = R_{s}.amount_d1(:) - 1;  o = isfinite(ee) & ee > 0;
                        kb = min(max(discretize(xx(o), edges), 1), 10);  kb(isnan(kb)) = 1;
                        cnt = accumarray(kb, 1, [10 1]);  sv = accumarray(kb, log(ee(o)), [10 1]);
                        Y(s, cnt > 0) = sv(cnt > 0) ./ cnt(cnt > 0);
                    end
                    sm.binned{p_} = {cen, Y};
                end
            end
        end
    end
    bk = {'br_lnS_birth', 'br_r_birth'};  bn = {'ln S at birth', 'r at birth'};
    for p_ = 1:2
        sl = nan(1, ns);  r2 = sl;  sp = sl;  nn = zeros(1, ns);
        for s = 1:ns
            E = R_{s}.br_h_birth(:) - 1;  x = R_{s}.(bk{p_})(:);  ok = isfinite(E) & E > 0;
            [sl(s), ~, r2(s), nn(s)] = kd_linfit(x(ok), log(E(ok)));
            sp(s) = kd_spearman(x(ok), log(E(ok)));
        end
        row = struct('mode', md, 'unit', 'branches (selection-biased)', 'delta_cycles', 'first half cycle', ...
                     'predictor', bn{p_}, 'seeds', ns, 'cusps_used', sum(nn));
        [row.slope_mean, row.slope_spread_over_seeds] = kd_mean_sd(sl);
        [row.spearman_mean, row.spearman_spread_over_seeds] = kd_mean_sd(sp);
        [row.r2_mean, row.r2_spread_over_seeds] = kd_mean_sd(r2);
        row.kaplan_slope = -1;
        rows{end+1} = row; %#ok<AGROW>
    end
    summ.modes.(md) = sm;
end
end

function res = kd_fit1(x, amount, t, W)
x = x(:);  amount = amount(:);  t = t(:);
E = amount - 1;  fin = isfinite(amount);  ok = fin & E > 0 & isfinite(x);
y = log(max(E, realmin));
res = struct();
[res.slope, res.icpt, res.r2, res.n] = kd_linfit(x(ok), y(ok));
res.dropped = nnz(fin & ~(E > 0));
res.spearman = kd_spearman(x(ok), y(ok));
nm = {'slope_0_10', 'slope_10_20', 'slope_20_30'};
for q = 1:size(W, 1)
    m = ok & t >= W(q, 1) & t < W(q, 2);
    res.(nm{q}) = kd_linfit(x(m), y(m));
end
[~, beta, r2b] = kd_multifit([x(ok), t(ok)], y(ok));
res.slope_given_time = beta(1);  res.time_coef = beta(2);  res.r2_with_time = r2b;
end

function [rows, summ] = kd_sum2(raws)
rows = {};  summ = struct('modes', struct());
pairs = [2 8; 2 4; 4 8];
for mode = kd_modes(raws)
    md = mode{1};  R_ = kd_pick(raws, md);  ns = numel(R_);
    W = R_{1}.widths;  nd = numel(R_{1}.deltas);
    sm = struct('widths', W, 'pairs', pairs);
    sm.ratios = nan(nd, size(pairs, 1), ns);
    for di = 1:nd
        for pq = 1:size(pairs, 1)
            w1 = pairs(pq, 1);  w2 = pairs(pq, 2);
            if ~any(W == w1) || ~any(W == w2), continue; end
            for s = 1:ns
                e1 = R_{s}.(sprintf('amount_w%d_d%d', w1, di)) - 1;
                e2 = R_{s}.(sprintf('amount_w%d_d%d', w2, di)) - 1;
                ok = isfinite(e1) & isfinite(e2) & e1 > 0 & e2 > 0;
                if any(ok), sm.ratios(di, pq, s) = median(e1(ok) ./ e2(ok)); end
            end
            [m, sd] = kd_mean_sd(squeeze(sm.ratios(di, pq, :)));
            rows{end+1} = struct('mode', md, 'test', 'brightness ratio', 'delta_cycles', R_{1}.deltas(di), ...
                'quantity', sprintf('median E(%d)/E(%d)', w1, w2), 'mean', m, 'spread_over_seeds', sd, ...
                'predicted', (w1/w2)^-0.5, 'seeds', ns); %#ok<AGROW>
        end
    end
    keys = {'lnS', 'r'};  names = {'S at cusp', 'e^r at cusp'};
    for p_ = 1:2
        cut = nan(ns, numel(W));  ex = nan(1, ns);
        for s = 1:ns
            for wi = 1:numel(W)
                m = logical(R_{s}.(sprintf('became_w%d_thr20', W(wi))));
                v = R_{s}.(keys{p_});
                if nnz(m) >= 5, cut(s, wi) = exp(kd_quantile(v(m), 0.9)); end
            end
            ex(s) = kd_linfit(log(W(:)), log(cut(s, :)'));
        end
        for wi = 1:numel(W)
            [m, sd] = kd_mean_sd(cut(:, wi));
            rows{end+1} = struct('mode', md, 'test', 'stretch cut-off (90th percentile, became a branch at thr 2)', ...
                'delta_cycles', '', 'quantity', sprintf('%s, b = %d', names{p_}, W(wi)), 'mean', m, ...
                'spread_over_seeds', sd, 'predicted', '', 'seeds', ns); %#ok<AGROW>
        end
        [m, sd] = kd_mean_sd(ex);
        rows{end+1} = struct('mode', md, 'test', 'stretch cut-off exponent', 'delta_cycles', '', ...
            'quantity', sprintf('%s: d ln cut-off / d ln b', names{p_}), 'mean', m, 'spread_over_seeds', sd, ...
            'predicted', -0.5, 'seeds', ns); %#ok<AGROW>
        sm.cut{p_} = cut;  sm.exponent{p_} = ex;
    end
    summ.modes.(md) = sm;
end
end

function [rows, summ] = kd_sum3(raws)
rows = {};  summ = struct('modes', struct());
WIN = [0 5; 5 10; 10 15; 15 20; 20 25; 25 30; 10 20];          % last row: the check window
preds = {'lnS', 'r'};  pnames = {'ln S', 'r'};
for mode = kd_modes(raws)
    md = mode{1};  R_ = kd_pick(raws, md);  ns = numel(R_);
    thrs = R_{1}.thresholds;  W = R_{1}.widths;  w4 = find(W == 4, 1);
    sm = struct('thresholds', thrs, 'widths', W, 'WIN', WIN);
    sm.quart = cell(numel(thrs), 2, size(WIN, 1));
    for ti = 1:numel(thrs)
        for p_ = 1:2
            for wi = 1:size(WIN, 1)
                sh = nan(ns, 4);  ntot = 0;
                for s = 1:ns
                    t = R_{s}.t(:);  m = t >= WIN(wi, 1) & t < WIN(wi, 2);
                    if nnz(m) < 8, continue; end
                    v = R_{s}.(preds{p_})(:);
                    q = kd_quartile_index(v(m));
                    bec = R_{s}.became(m, ti, w4);
                    ntot = ntot + nnz(m);
                    for qq = 1:4, sh(s, qq) = mean(bec(q == qq)); end
                end
                for qq = 1:4
                    [mm, sd] = kd_mean_sd(sh(:, qq));
                    rows{end+1} = struct('mode', md, 'part', 'chance by birth window and stretch quarter', ...
                        'thr', thrs(ti), 'b', 4, 'predictor', pnames{p_}, 'window', sprintf('%d-%d', WIN(wi, :)), ...
                        'quarter', qq, 'quarter_meaning', '1 = least stretched, 4 = most', 'share_mean', mm, ...
                        'share_spread_over_seeds', sd, 'cusps', ntot); %#ok<AGROW>
                end
                sm.quart{ti, p_, wi} = sh;
            end
        end
    end
    sm.pfit = cell(numel(thrs), numel(W));
    for wi = 1:numel(W)
        for ti = 1:numel(thrs)
            lA = [];  bA = [];  per = nan(ns, 3);
            for s = 1:ns
                t = R_{s}.t(:);  m = t >= 5 & t < 25;
                l = R_{s}.lnS(:);  b = R_{s}.became(:, ti, wi);
                lA = [lA; l(m)];  bA = [bA; b(m)]; %#ok<AGROW>
                [per(s, 1), per(s, 2), per(s, 3)] = kd_fit_p(l(m), b(m));
            end
            [Pm, Ss, k, cen, share, cnt] = kd_fit_p(lA, bA);
            pf = struct('Pmax', Pm, 'Ss', Ss, 'k', k, 'cen', cen, 'share', share, 'cnt', cnt, 'per', per);
            sm.pfit{ti, wi} = pf;
            thr = thrs(ti);  w = W(wi);
            row = struct('mode', md, 'part', 'chance against S at the cusp (cycles 5-25)', 'thr', thr, 'b', w, ...
                'Pmax', Pm, 'S_star', Ss, 'k', k, 'cusps', sum(cnt), ...
                'S_star_x_thr_x_sqrt_b', Ss*thr*sqrt(w), 'S_star_x_thr_minus_1_x_sqrt_b', Ss*(thr-1)*sqrt(w));
            [~, row.Pmax_spread_over_seeds] = kd_mean_sd(per(:, 1));
            [~, row.S_star_spread_over_seeds] = kd_mean_sd(per(:, 2));
            [~, row.k_spread_over_seeds] = kd_mean_sd(per(:, 3));
            [~, row.S_star_x_thr_x_sqrt_b_spread_over_seeds] = kd_mean_sd(per(:, 2)*thr*sqrt(w));
            [~, row.S_star_x_thr_minus_1_x_sqrt_b_spread_over_seeds] = kd_mean_sd(per(:, 2)*(thr-1)*sqrt(w));
            rows{end+1} = row; %#ok<AGROW>
        end
    end
    vn = {'thr', 'thr - 1'};  tf = {@(t) t, @(t) t - 1};
    sm.cells = cell(1, 2);
    for v = 1:2
        [al, be] = kd_free_fit(sm.pfit, thrs, W, tf{v}, 0);
        pa = nan(ns, 2);
        for s = 1:ns, [pa(s, 1), pa(s, 2)] = kd_free_fit(sm.pfit, thrs, W, tf{v}, s); end
        [~, sa] = kd_mean_sd(pa(:, 1));  [~, sb] = kd_mean_sd(pa(:, 2));
        rows{end+1} = struct('mode', md, 'part', sprintf('free fit S* ~ (%s)^-alpha b^-beta', vn{v}), ...
            'alpha', al, 'alpha_spread_over_seeds', sa, 'beta', be, 'beta_spread_over_seeds', sb, ...
            'kaplan_alpha', 1, 'kaplan_beta', 0.5); %#ok<AGROW>
        sm.cells{v} = [al, be];
    end
    x = [];  E = [];  top = [];
    for s = 1:ns
        tp = zeros(numel(R_{s}.t), 1);
        for ti = 1:numel(thrs), tp(R_{s}.became(:, ti, w4)) = thrs(ti); end
        x = [x; R_{s}.lnS(:)];  E = [E; R_{s}.amount_b4(:) - 1];  top = [top; tp]; %#ok<AGROW>
    end
    ok = isfinite(E) & E > 0;  x = x(ok);  E = E(ok);  top = top(ok);
    st_ = max(1, floor(numel(x) / 6000));
    sm.scatter = struct('lnS', x(1:st_:end), 'E', E(1:st_:end), 'top', top(1:st_:end), 'delta', R_{1}.delta);
    summ.modes.(md) = sm;
end
end

function [al, be] = kd_free_fit(pfit, thrs, W, tf, s)
% ln S* = c - alpha ln tf(thr) - beta ln b over the cells; s = 0: pooled fits, else seed s
X = [];  y = [];
for wi = 1:numel(W)
    for ti = 1:numel(thrs)
        if s == 0, v = pfit{ti, wi}.Ss; else, v = pfit{ti, wi}.per(s, 2); end
        if isfinite(v) && v > 0 && tf(thrs(ti)) > 0
            X(end+1, :) = [log(tf(thrs(ti))), log(W(wi))]; %#ok<AGROW>
            y(end+1, 1) = log(v); %#ok<AGROW>
        end
    end
end
al = NaN;  be = NaN;
if numel(y) < 4, return; end
[~, beta] = kd_multifit(X, y);
al = -beta(1);  be = -beta(2);
end

function [Pmax, Ss, k, cen, share, cnt] = kd_fit_p(lnS, bec)
% fit Pmax/(1+(S/S*)^k) to the binned chance (ln S bins of 0.25, bins with >= 20 cusps),
% least squares weighted by the bin counts (fminsearch; kdpy uses curve_fit)
edges = 0:0.25:12;  nb = numel(edges) - 1;
lnS = lnS(:);  bec = double(bec(:));
kb = discretize(lnS, edges);  ok = ~isnan(kb);
cnt = accumarray(kb(ok), 1, [nb 1]);  hit = accumarray(kb(ok), bec(ok), [nb 1]);
share = hit ./ cnt;  share(cnt == 0) = NaN;
cen = exp(0.5 * (edges(1:end-1) + edges(2:end)))';
use = cnt >= 20;
Pmax = NaN;  Ss = NaN;  k = NaN;
if nnz(use) >= 4 && max(share(use)) > 0
    cu_ = cen(use);  su = share(use);  w = cnt(use);
    p0 = min(max(max(su), 1e-3), 1 - 1e-3);
    [~, ih] = min(abs(su - p0/2));
    f = @(z) sum(w .* (su - kd_pfun(cu_, 1/(1 + exp(-z(1))), z(2), exp(z(3)))).^2);
    z = fminsearch(f, [log(p0/(1 - p0)), log(cu_(ih)), log(2)], ...
                   optimset('MaxFunEvals', 20000, 'MaxIter', 20000, 'Display', 'off'));
    Pmax = 1/(1 + exp(-z(1)));  Ss = exp(z(2));  k = exp(z(3));
end
end

function p = kd_pfun(Sv, Pmax, lns, k)
p = Pmax ./ (1 + (Sv ./ exp(lns)).^k);
end

function [rows, summ] = kd_sum4(raws, S)
rows = {};  summ = struct('modes', struct());
a = S.caustic_fit(1);  b = S.caustic_fit(2);
for mode = kd_modes(raws)
    md = mode{1};  R_ = kd_pick(raws, md);  ns = numel(R_);
    sm = struct();
    sm.seeds = cellfun(@(r) r.seed, R_);
    kap = cellfun(@(r) r.kappa, R_);  n0 = kap.^(-2/3);
    ft = cell2mat(cellfun(@(r) r.first_t(:)', R_(:), 'UniformOutput', false));
    sm.kappa = kap;  sm.n0 = n0;  sm.first_t = ft;
    fm = mean(ft, 2, 'omitnan')';
    rows{end+1} = kd_r4(md, 'kappa = Tau * rms(kick slope)', kap, 'about 0.37');
    rows{end+1} = kd_r4(md, 'n0 = kappa^(-2/3) (cycles)', n0, '');
    rows{end+1} = kd_r4(md, 'first cusp time, mean over bands (cycles)', fm, '');
    rows{end+1} = kd_r4(md, 'first cusp time / n0', fm ./ n0, '');
    i0 = find(sm.seeds == 0, 1);
    if ~isempty(i0)
        sm.red_first = [R_{i0}.first_x(1), R_{i0}.first_t(1)];
        rows{end+1} = kd_r4(md, 'seed 0, red band, first cusp: x (px)', sm.red_first(1), '');
        rows{end+1} = kd_r4(md, 'seed 0, red band, first cusp: t (cycles)', sm.red_first(2), '');
    end
    pp = nan(1, ns);  sp = pp;  mr = pp;  pts = cell(1, ns);
    for s = 1:ns
        m = R_{s}.t(:) < 4 & R_{s}.f1(:) < 0;
        nlens = 1 ./ (R_{s}.Tau * abs(R_{s}.f1(m)));  tc = R_{s}.t(m);
        if nnz(m) > 2, pp(s) = kd_pearson(tc, nlens);  sp(s) = kd_spearman(tc, nlens); end
        if any(m), mr(s) = median(tc ./ nlens); end
        pts{s} = [nlens(:), tc(:)];
    end
    sm.lens = struct('pearson', pp, 'spearman', sp, 'median_ratio', mr);  sm.lens_points = pts;
    rows{end+1} = kd_r4(md, 'single lens: Pearson of t_cusp with n_lens (cycles 1-4, f1 < 0)', pp, '');
    rows{end+1} = kd_r4(md, 'single lens: Spearman of t_cusp with n_lens', sp, '');
    rows{end+1} = kd_r4(md, 'single lens: median t_cusp / n_lens', mr, '');
    sm.slopes = nan(3, 2, ns);
    for m = 1:3
        cv = cellfun(@(r) mean(r.(sprintf('cusp_mean_last%d', m)), 'omitnan'), R_);
        av = cellfun(@(r) r.(sprintf('all_mean_last%d', m)), R_);
        sm.slopes(m, 1, :) = cv;  sm.slopes(m, 2, :) = av;
        rows{end+1} = kd_r4(md, sprintf('mean kick slope over the last %d kick(s): cusps', m), cv, ''); %#ok<AGROW>
        rows{end+1} = kd_r4(md, sprintf('mean kick slope over the last %d kick(s): all points', m), av, ''); %#ok<AGROW>
    end
    shc = cellfun(@(r) mean(r.cusp_last(isfinite(r.cusp_last)) < 0), R_);
    sha = cellfun(@(r) r.all_share_neg, R_);
    sm.share_neg = [shc(:), sha(:)];
    rows{end+1} = kd_r4(md, 'share with f < 0 at the last kick: cusps', shc, '');
    rows{end+1} = kd_r4(md, 'share with f < 0 at the last kick: all points', sha, '');
    adr = max(cellfun(@(r) max([r.a_detect_rel(:); 0]), R_));
    er = max(cellfun(@(r) max([abs(r.r(:) - log(abs(r.c(:)))); 0]), R_));
    sm.detector = [adr, er, R_{1}.Tau / R_{1}.nsub];
    rows{end+1} = kd_r4(md, 'detector: largest |a| / |c| at the detection moment', adr, ...
                        sprintf('at most Tau/NSUB = %.4f', sm.detector(3)));
    rows{end+1} = kd_r4(md, 'detector: largest |r - ln|c|| at the recorded moment', er, '0 (e^r = |c| when a = 0)');
    g = nan(1, ns);  lam = g;  D = g;
    Ns = (a:b)';
    cnts = [];
    for s = 1:ns
        cc = mean(R_{s}.caustics, 1, 'omitnan');  cnts(s, 1:numel(cc)) = cc; %#ok<AGROW>
        okN = Ns(Ns < numel(cc));
        if numel(okN) >= 3, g(s) = -kd_decay(okN, cc(okN + 1)); end
        okM = Ns(Ns < numel(R_{s}.mean_lnS));
        lam(s) = kd_slope(okM, R_{s}.mean_lnS(okM + 1));  D(s) = kd_slope(okM, R_{s}.var_lnS(okM + 1));
    end
    sm.growth = struct('g', g, 'lam', lam, 'D', D, 'pred', lam + D/2);  sm.counts = cnts;
    rows{end+1} = kd_r4(md, sprintf('caustic count growth per cycle (exact, cycles %d-%d)', a, b), g, '');
    rows{end+1} = kd_r4(md, 'lambda (slope of mean ln S)', lam, '');
    rows{end+1} = kd_r4(md, 'D (slope of variance of ln S)', D, '');
    rows{end+1} = kd_r4(md, 'lambda + D/2', lam + D/2, '');
    C = size(R_{1}.line_len, 2) - 1;
    rate = nan(ns, C);
    for s = 1:ns
        rate(s, :) = 1000 * sum(R_{s}.cusps_per_cycle(:, 2:end), 1) ./ sum(R_{s}.line_len(:, 1:end-1), 1);
    end
    sm.cusp_rate = rate;
    for N = 1:C
        r = kd_r4(md, 'cusps per cycle per 1000 px of current line length', rate(:, N), '');
        r.cycle = N;
        rows{end+1} = r; %#ok<AGROW>
    end
    summ.modes.(md) = sm;
end
end

function r = kd_r4(md, q, v, ref)
[m, sd] = kd_mean_sd(v);
r = struct('mode', md, 'quantity', q, 'mean', m, 'spread_over_seeds', sd, 'reference', ref, 'cycle', '');
end

function [rows, summ] = kd_sum5(raws, S)
rows = {};  summ = struct('modes', struct());
R_ = kd_pick(raws, 'annealed');
if isempty(R_), return; end
ns = numel(R_);  C = R_{1}.cycles;
sm = struct('seeds', cellfun(@(r) r.seed, R_), 'cycles', C, 'nsub', R_{1}.nsub, 'thresholds', R_{1}.thresholds);
sm.main = kd_window_rates(R_, S.a5_windows, S.n_boot);
sm.check = kd_window_rates(R_, S.a5_check_windows, S.n_boot);
tags = {'main windows', 'check windows'};  RS = {sm.main, sm.check};
for tg = 1:2
    res = RS{tg};
    for q = 1:size(res, 1)
        if res(q, 1) == 1, qn = sprintf('visible branches alive (b = 4, thr %g)', res(q, 2));
        else, qn = sprintf('band share with S <= %g', res(q, 2)); end
        rows{end+1} = struct('mode', 'annealed', 'windows', tags{tg}, 'quantity', qn, ...
            'window', sprintf('%d-%d', res(q, 3), res(q, 4)), 'decay_per_cycle', res(q, 5), 'ci95_low', res(q, 6), ...
            'ci95_high', res(q, 7), 'interval', 'bootstrap over seeds, 2000 resamples', 'spread_over_seeds', '', ...
            'seeds', ns); %#ok<AGROW>
    end
end
a0 = S.a5_fit_from;  Ns = (a0:C)';
lat = nan(1, ns);  lam = lat;  D = lat;  gr = lat;
a = S.caustic_fit(1);  b = S.caustic_fit(2);
for s = 1:ns
    lat(s) = kd_decay(Ns, R_{s}.lattice_S2(Ns + 1));
    lam(s) = kd_slope(Ns, R_{s}.mean_lnS(Ns + 1));  D(s) = kd_slope(Ns, R_{s}.var_lnS(Ns + 1));
    cc = R_{s}.caustics;  N2 = (a:b)';  N2 = N2(N2 < numel(cc));
    if numel(N2) >= 3, gr(s) = -kd_decay(N2, cc(N2 + 1)); end
end
lnr = lam.^2 ./ (2*D);
sm.lattice = lat;  sm.lam = lam;  sm.D = D;  sm.lognormal = lnr;  sm.caustic_growth = gr;
sm.alive = zeros(ns, numel(R_{1}.thresholds), C);
sm.low = zeros(ns, size(R_{1}.low, 1), 3);
sm.lattice_S2 = zeros(ns, C + 1);
for s = 1:ns
    sm.alive(s, :, :) = reshape(R_{s}.alive, 1, size(R_{s}.alive, 1), []);
    sm.low(s, :, :) = reshape(R_{s}.low, 1, size(R_{s}.low, 1), []);
    sm.lattice_S2(s, :) = R_{s}.lattice_S2(:)';
end
nm = {'whole tracer lattice: share with S <= 2, decay per cycle', 'lambda (slope of mean ln S)', ...
      'D (slope of variance of ln S)', 'log-normal decay lambda^2 / (2 D)', 'caustic count growth per cycle (exact)'};
V = {lat, lam, D, lnr, gr};
spans = {sprintf('%d-%d', a0, C), sprintf('%d-%d', a0, C), sprintf('%d-%d', a0, C), sprintf('%d-%d', a0, C), ...
         sprintf('%d-%d', a, b)};
for q = 1:5
    [m, sd] = kd_mean_sd(V{q});
    rows{end+1} = struct('mode', 'annealed', 'windows', 'per seed', 'quantity', nm{q}, 'window', spans{q}, ...
        'decay_per_cycle', m, 'ci95_low', '', 'ci95_high', '', 'interval', '', 'spread_over_seeds', sd, ...
        'seeds', ns); %#ok<AGROW>
end
summ.modes.annealed = sm;
end

function res = kd_window_rates(R_, windows, n_boot)
% decay rates with bootstrap intervals; one RandStream('mt19937ar','Seed',1) per set of windows,
% one resample per draw shared by every quantity. res rows: [kind (1 branches, 2 low share), level, a, b, value, lo, hi]
thrs = R_{1}.thresholds;  lowc = R_{1}.low_c;  NS = R_{1}.nsub;  n = numel(R_);
C = size(R_{1}.alive, 2);  T = size(R_{1}.low, 1);
A = zeros(n, numel(thrs), C);  L = zeros(n, T, numel(lowc));
for s = 1:n
    A(s, :, :) = reshape(R_{s}.alive, 1, numel(thrs), []);
    L(s, :, :) = reshape(R_{s}.low, 1, T, []);
end
tt = (0:T-1)' / NS;
rs = RandStream('mt19937ar', 'Seed', 1);
nq = numel(thrs) + numel(lowc);
res = zeros(0, 7);
for wi = 1:size(windows, 1)
    a = windows(wi, 1);  b = windows(wi, 2);
    Dr = nan(n_boot, nq);
    for bb = 1:n_boot
        Dr(bb, :) = kd_rates_once(A, L, tt, randi(rs, n, n, 1), a, b);
    end
    v = kd_rates_once(A, L, tt, (1:n)', a, b);
    for q = 1:nq
        d = Dr(isfinite(Dr(:, q)), q);
        lo = NaN;  hi = NaN;
        if ~isempty(d), lo = kd_quantile(d, 0.025);  hi = kd_quantile(d, 0.975); end
        if q <= numel(thrs), kind = 1;  lev = thrs(q); else, kind = 2;  lev = lowc(q - numel(thrs)); end
        res(end+1, :) = [kind, lev, a, b, v(q), lo, hi]; %#ok<AGROW>
    end
end
end

function v = kd_rates_once(A, L, tt, j, a, b)
nt = size(A, 2);  nc = size(L, 3);
v = nan(1, nt + nc);
for ti = 1:nt, v(ti) = kd_fa(reshape(mean(A(j, ti, :), 1), [], 1), a, b); end
for ci = 1:nc, v(nt + ci) = kd_fl(reshape(mean(L(j, :, ci), 1), [], 1), tt, a, b); end
end

function v = kd_fa(Av, a, b)
% branch_decay_check.fa: decay of Av over cycles a..b-1 (Av(c+1) = alive at mid-cycle c)
v = NaN;
if b > numel(Av), return; end
N = (a:b-1)';  y = Av(a+1:b);  ok = y > 0;
if nnz(ok) < 3, return; end
p = polyfit(N(ok), log(y(ok)), 1);  v = -p(1);
end

function v = kd_fl(Lv, tt, a, b)
% branch_decay_check.fl: decay of Lv(t) over a <= t < b at the moment resolution
v = NaN;
sel = tt >= a & tt < b & Lv > 0;
if tt(end) < b - 1 || nnz(sel) < 3, return; end
p = polyfit(tt(sel), log(Lv(sel)), 1);  v = -p(1);
end

function [rows, summ] = kd_sum6a(raws)
rows = {};  summ = struct('modes', struct());
for mode = kd_modes(raws)
    md = mode{1};  R_ = kd_pick(raws, md);  ns = numel(R_);
    C = R_{1}.cycles;
    A = struct('cycles', C, 'seeds', cellfun(@(r) r.seed, R_));
    fl = {'med_real', 'med_shuf', 'med_reset', 'lag_real', 'lag_copy', 'frac_real', 'frac_copy', ...
          'binx_real', 'biny_real', 'biny_copy', 'r_real', 'r_copy'};
    for q = 1:numel(fl)
        if isfield(R_{1}, fl{q})
            A.(fl{q}) = cell2mat(cellfun(@(r) r.(fl{q})(:)', R_(:), 'UniformOutput', false));
        end
    end
    A.rate_real = kd_rate6a(A.frac_real);  A.rate_copy = kd_rate6a(A.frac_copy);
    for N = [1 10 20 30]
        if N < C
            rows{end+1} = kd_r6(md, sprintf('Pearson ln S(%d) with ln S(%d): real', N, N+1), A.lag_real(:, N), ns); %#ok<AGROW>
            rows{end+1} = kd_r6(md, sprintf('Pearson ln S(%d) with ln S(%d): independent-steps copy', N, N+1), ...
                                A.lag_copy(:, N), ns); %#ok<AGROW>
        end
    end
    for N = [10 20 30 40]
        if N <= C
            rows{end+1} = kd_r6(md, sprintf('median S at cycle %d: real', N), A.med_real(:, N+1), ns); %#ok<AGROW>
            rows{end+1} = kd_r6(md, sprintf('median S at cycle %d: shuffled past', N), A.med_shuf(:, N+1), ns); %#ok<AGROW>
            rows{end+1} = kd_r6(md, sprintf('median S at cycle %d: reset (kick alone)', N), A.med_reset(:, N+1), ns); %#ok<AGROW>
        end
    end
    rows{end+1} = kd_r6(md, 'median S, reset (kick alone): smallest over cycles 1..C', min(A.med_reset(:, 2:end), [], 2), ns); %#ok<AGROW>
    rows{end+1} = kd_r6(md, 'median S, reset (kick alone): largest over cycles 1..C', max(A.med_reset(:, 2:end), [], 2), ns); %#ok<AGROW>
    if isfield(A, 'r_real')
        rows{end+1} = kd_r6(md, sprintf('Pearson of next ln S change with this one (cycles 10..%d pooled): real', C-1), ...
                            A.r_real, ns); %#ok<AGROW>
        rows{end+1} = kd_r6(md, 'Pearson of next ln S change with this one: independent-steps copy', A.r_copy, ns); %#ok<AGROW>
    end
    rows{end+1} = kd_r6(md, 'share with S <= 2: decay per cycle over cycles 20-40, real', A.rate_real, ns); %#ok<AGROW>
    rows{end+1} = kd_r6(md, 'share with S <= 2: decay per cycle over cycles 20-40, independent-steps copy', A.rate_copy, ns); %#ok<AGROW>
    summ.modes.(md) = A;
end
end

function r = kd_r6(md, q, v, ns)
[m, sd] = kd_mean_sd(v);
r = struct('mode', md, 'quantity', q, 'mean', m, 'spread_over_seeds', sd, 'seeds', ns);
end

function rr = kd_rate6a(F)
% dependence_plot.rate: decay of the S <= 2 share over cycles 20..40 inclusive
rr = nan(size(F, 1), 1);
if size(F, 2) <= 40, return; end
Ns = (20:40)';
for s = 1:size(F, 1)
    y = F(s, Ns + 1)';
    if all(y > 0), p = polyfit(Ns, log(y), 1);  rr(s) = -p(1); end
end
end

function [rows, summ] = kd_sum6b(raws)
rows = {};  summ = struct('modes', struct());
for mode = kd_modes(raws)
    md = mode{1};  R_ = kd_pick(raws, md);  ns = numel(R_);
    RB = R_{1}.RB;  TB = R_{1}.TB;  nbA = numel(RB) - 1;
    n = zeros(ns, 2, nbA);  k = n;  rat = zeros(ns, 3, 4);  raw = zeros(ns, 3, 4);
    ct = zeros(2, numel(TB) - 1);  kt = ct;
    for s = 1:ns
        n(s, :, :) = reshape(R_{s}.n, 1, 2, []);  k(s, :, :) = reshape(R_{s}.k, 1, 2, []);
        rat(s, :, :) = reshape(R_{s}.ratio, 1, 3, 4);  raw(s, :, :) = reshape(R_{s}.raw, 1, 3, 4);
        ct = ct + R_{s}.nt;  kt = kt + R_{s}.kt;
    end
    Pc = k ./ n;
    near_rec = sum(n(:, 1, 1:5), 3) ./ raw(:, 1, 1);
    near_lng = sum(n(:, 2, 1:5), 3) ./ raw(:, 1, 3);
    c = 0.5 * (TB(1:end-1) + TB(2:end));
    lean_share = sum(ct(1, c > 15 & c < 60)) / max(sum(ct(1, :)), 1);
    sm = struct('P', Pc, 'n', n, 'k', k, 'ct', ct, 'kt', kt, 'ratio', rat, 'near_rec', near_rec, ...
                'near_lng', near_lng, 'lean_share', lean_share, 'RB', RB, 'TB', TB, ...
                'seeds', cellfun(@(r) r.seed, R_), 'first', R_{1}.first, 'last', R_{1}.last);
    summ.modes.(md) = sm;
    rows{end+1} = kd_r6(md, 'chance of S <= 2 next cycle, S 2-2.1: just left', Pc(:, 1, 1), ns); %#ok<AGROW>
    rows{end+1} = kd_r6(md, 'chance of S <= 2 next cycle, S 2-2.1: out >= 3 cycles', Pc(:, 2, 1), ns); %#ok<AGROW>
    rr = Pc(:, 1, 1) ./ Pc(:, 2, 1);
    r = kd_r6(md, 'ratio just left / out >= 3 cycles at S 2-2.1 (per seed)', rr, ns);
    r.smallest_seed = min(rr);  r.largest_seed = max(rr);
    rows{end+1} = r; %#ok<AGROW>
    rows{end+1} = kd_r6(md, 'share at S <= 2.5 among parcels out now: just left', near_rec, ns); %#ok<AGROW>
    rows{end+1} = kd_r6(md, 'share at S <= 2.5 among parcels out now: out >= 3 cycles', near_lng, ns); %#ok<AGROW>
    rows{end+1} = kd_r6(md, 'share of just-left parcels (S 2-2.5) leaning +15 to +60 deg (pooled)', lean_share, ns); %#ok<AGROW>
    G = {'(i) just left vs out >= 3 cycles', '(ii) many cycles at S <= 2 vs few', '(iii) came back before vs never'};
    CT = {'none', 'same S', 'same S + lean', 'same S + lean + place'};
    for gi = 1:3
        for si = 1:4
            rows{end+1} = kd_r6(md, sprintf('comeback ratio %s, control: %s', G{gi}, CT{si}), rat(:, gi, si), ns); %#ok<AGROW>
        end
    end
    gn = {'just left', 'out >= 3 cycles'};
    for gi = 1:2
        for j = 1:nbA
            rows{end+1} = kd_r6(md, sprintf('chance of S <= 2 next cycle, %s, S %g-%g', gn{gi}, RB(j), RB(j+1)), ...
                                Pc(:, gi, j), ns); %#ok<AGROW>
        end
    end
end
end

%% =====================================================================
%% LOCAL FUNCTIONS: small statistics and files
%% =====================================================================
function md = kd_modes(raws)
all_ = cellfun(@(r) char(r.mode), raws, 'UniformOutput', false);
order = {'annealed', 'quenched', 'cosine'};
md = order(ismember(order, all_));
end

function R_ = kd_pick(raws, md)
R_ = raws(cellfun(@(r) strcmp(char(r.mode), md), raws));
if isempty(R_), return; end
[~, o] = sort(cellfun(@(r) r.seed, R_));
R_ = R_(o);
end

function info = kd_run_info(raws)
info = struct('seeds', struct(), 'cycles', raws{1}.cycles, 'dy', raws{1}.dy, 'line_dens', raws{1}.line_dens);
for i = 1:numel(raws)
    md = char(raws{i}.mode);
    if ~isfield(info.seeds, md), info.seeds.(md) = []; end
    info.seeds.(md) = sort([info.seeds.(md), raws{i}.seed]);
end
end

function [m, sd] = kd_mean_sd(v)
% mean and spread (sd, ddof 1) over seeds, ignoring NaN
v = double(v(:));  v = v(isfinite(v));
m = NaN;  sd = NaN;
if isempty(v), return; end
m = mean(v);
if numel(v) > 1, sd = std(v); end
end

function [s, c, r2, n] = kd_linfit(x, y)
x = double(x(:));  y = double(y(:));
ok = isfinite(x) & isfinite(y);  x = x(ok);  y = y(ok);  n = numel(x);
s = NaN;  c = NaN;  r2 = NaN;
if n < 3 || max(x) == min(x), return; end
p = polyfit(x, y, 1);  s = p(1);  c = p(2);  r2 = kd_pearson(x, y)^2;
end

function [c0, beta, r2] = kd_multifit(X, y)
y = double(y(:));
if size(X, 1) ~= numel(y), X = X'; end
ok = isfinite(y) & all(isfinite(X), 2);  X = X(ok, :);  y = y(ok);
c0 = NaN;  beta = nan(size(X, 2), 1);  r2 = NaN;
if numel(y) < size(X, 2) + 2, return; end
A = [ones(numel(y), 1), X];
coef = A \ y;  res = y - A*coef;
c0 = coef(1);  beta = coef(2:end);  r2 = 1 - (res'*res) / ((y - mean(y))'*(y - mean(y)));
end

function r = kd_pearson(u, v)
u = double(u(:)) - mean(double(u(:)));  v = double(v(:)) - mean(double(v(:)));
den = sqrt(sum(u.^2) * sum(v.^2));
r = NaN;  if den > 0, r = sum(u.*v) / den; end
end

function r = kd_spearman(u, v)
r = NaN;
if numel(u) < 3, return; end
r = kd_pearson(kd_rank(u), kd_rank(v));
end

function r = kd_rank(v)
% ranks, ties given their average rank
v = v(:);  n = numel(v);
[~, o] = sort(v);  r = zeros(n, 1);  r(o) = (1:n)';
[u, ~, g] = unique(v);
if numel(u) < n
    mr = accumarray(g, r, [], @mean);  r = mr(g);
end
end

function q = kd_quantile(x, p)
% numpy.quantile, linear interpolation
x = sort(double(x(:)));  n = numel(x);  q = nan(size(p));
if n == 0, return; end
for i = 1:numel(p)
    h = (n - 1) * p(i);  lo = floor(h);
    q(i) = x(lo + 1) + (h - lo) * (x(min(lo + 2, n)) - x(lo + 1));
end
end

function q = kd_quartile_index(v)
% 1..4: which quarter of the ranks of v each value falls in
v = v(:);  n = numel(v);  q = ones(n, 1);
if n == 0, return; end
[~, o] = sort(v);
q(o) = min(floor((0:n-1)' * 4 / n), 3) + 1;
end

function d = kd_decay(t, y)
% -slope of ln y against t, over the points with y > 0
t = double(t(:));  y = double(y(:));  ok = isfinite(y) & y > 0;
d = NaN;
if nnz(ok) < 3, return; end
p = polyfit(t(ok), log(y(ok)), 1);  d = -p(1);
end

function s = kd_slope(t, y)
t = double(t(:));  y = double(y(:));  ok = isfinite(t) & isfinite(y);
s = NaN;
if nnz(ok) < 3, return; end
p = polyfit(t(ok), y(ok), 1);  s = p(1);
end

function m = kd_nanmean(A, dim)
m = mean(A, dim, 'omitnan');
end

function kd_write_csv(fn, rows)
% rows: cell array of structs; the union of their fields is the header
if ~exist(fileparts(fn), 'dir'), mkdir(fileparts(fn)); end
keys = {};
for i = 1:numel(rows)
    f = fieldnames(rows{i});
    for j = 1:numel(f), if ~any(strcmp(keys, f{j})), keys{end+1} = f{j}; end, end %#ok<AGROW>
end
fid = fopen(fn, 'w');
fprintf(fid, '%s\n', strjoin(keys, ','));
for i = 1:numel(rows)
    cells = cell(1, numel(keys));
    for j = 1:numel(keys)
        if isfield(rows{i}, keys{j}), cells{j} = kd_fmt(rows{i}.(keys{j})); else, cells{j} = ''; end
    end
    fprintf(fid, '%s\n', strjoin(cells, ','));
end
fclose(fid);
end

function s = kd_fmt(v)
if ischar(v) || isstring(v)
    s = char(v);
    if any(s == ',') || any(s == '"'), s = ['"' strrep(s, '"', '""') '"']; end
elseif islogical(v) || isnumeric(v)
    if isempty(v), s = '';
    elseif isscalar(v), s = sprintf('%.6g', double(v));
    else, s = ['"' strjoin(arrayfun(@(z) sprintf('%.6g', z), double(v(:)'), 'UniformOutput', false), ' ') '"'];
    end
else
    s = '';
end
end

%% =====================================================================
%% LOCAL FUNCTIONS: figures (error bars and bands = spread over seeds)
%% =====================================================================
function kd_figures(an, summ, S)
switch an
    case '1',  kd_fig1(summ, S);
    case '2',  kd_fig2(summ, S);
    case '3',  kd_fig3q(summ, S);  kd_fig3e(summ, S);
    case '4',  kd_fig4(summ, S);
    case '5',  kd_fig5(summ, S);
    case '6a', kd_fig6a(summ, S);
    case '6b', kd_fig6b(summ, S);
end
end

function c = kd_col(name)
switch name
    case 'annealed', c = [0.145 0.490 0.878];
    case 'quenched', c = [0.957 0.447 0.188];
    case 'cosine',   c = [0.165 0.616 0.361];
    case 'ink',      c = [0.098 0.098 0.098];
    case 'ink2',     c = [0.4 0.4 0.4];
    case 'gray',     c = [0.612 0.612 0.612];
    case 't1.5',     c = [0.620 0.792 0.882];
    case 't2',       c = [0.145 0.490 0.878];
    case 't3',       c = [0.031 0.188 0.420];
    otherwise,       c = [0 0 0];
end
end

function c = kd_tcol(thr)
c = kd_col(sprintf('t%g', thr));
end

function h = kd_band(ax, x, Y, col, ls, lw)
x = x(:)';
mu = mean(Y, 1, 'omitnan');
if size(Y, 1) > 1
    sd = std(Y, 0, 1, 'omitnan');
    lo = mu - sd;  hi = mu + sd;
    if strcmp(get(ax, 'YScale'), 'log'), lo = max(lo, mu/10); end
    ok = isfinite(lo) & isfinite(hi);
    if any(ok)
        fill(ax, [x(ok), fliplr(x(ok))], [lo(ok), fliplr(hi(ok))], col, 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
             'HandleVisibility', 'off');
    end
end
h = plot(ax, x, mu, ls, 'Color', col, 'LineWidth', lw);
end

function f = kd_newfig(w, h)
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [50 50 w h]);
end

function ax = kd_ax(f, r, c, i)
set(0, 'CurrentFigure', f);                 % (figure(f) would make it visible)
ax = subplot(r, c, i);
hold(ax, 'on');  grid(ax, 'on');  box(ax, 'off');
set(ax, 'GridColor', [0.9 0.9 0.9], 'GridAlpha', 1, 'FontSize', 10);
end

function kd_savefig(f, S, name)
fn = fullfile(S.root, 'figures', name);
if ~exist(fileparts(fn), 'dir'), mkdir(fileparts(fn)); end
try
    exportgraphics(f, fn, 'Resolution', S.dpi);
catch
    set(f, 'PaperPositionMode', 'auto');
    print(f, fn, '-dpng', sprintf('-r%d', S.dpi));
end
close(f);
fprintf('wrote %s\n', fn);
end

function kd_fig1(summ, S)
f = kd_newfig(1300, 560);
preds = {'ln S at the cusp', 'r at the cusp (ln e^r)'};
ttl = {'A  Brightness against S at the cusp', 'B  Brightness against e^r at the cusp'};
for p_ = 1:2
    ax = kd_ax(f, 1, 2, p_);
    md = fieldnames(summ.modes);  txt = {};
    for mi = 1:numel(md)
        sm = summ.modes.(md{mi});  col = kd_col(md{mi});
        if ~isempty(sm.points{p_})
            pt = sm.points{p_};
            plot(ax, pt(:, 1), log(pt(:, 2)), '.', 'Color', [col 0.25], 'MarkerSize', 3, 'HandleVisibility', 'off');
        end
        if ~isempty(sm.binned{p_})
            cen = sm.binned{p_}{1};  Y = sm.binned{p_}{2};
            sd = zeros(size(cen));  if size(Y, 1) > 1, sd = std(Y, 0, 1, 'omitnan'); end
            errorbar(ax, cen, mean(Y, 1, 'omitnan'), sd, 'o', 'Color', col, 'MarkerFaceColor', col, ...
                     'DisplayName', [md{mi} ', decile means']);
        end
        per = sm.fits{1, p_};
        [s, ss] = kd_mean_sd([per.slope]);  c0 = kd_mean_sd([per.icpt]);
        if isfinite(s) && ~isempty(sm.points{p_})
            xx = linspace(min(sm.points{p_}(:, 1)), max(sm.points{p_}(:, 1)), 50);
            plot(ax, xx, c0 + s*xx, '-', 'Color', col, 'LineWidth', 2, ...
                 'DisplayName', sprintf('%s fit: slope %.2f \\pm %.2f', md{mi}, s, ss));
            yref = c0 + s*mean(xx);
            plot(ax, xx, yref - (xx - mean(xx)), ':', 'Color', kd_col('ink2'), 'LineWidth', 1.2, 'HandleVisibility', 'off');
        end
        [rho, rs] = kd_mean_sd([per.spearman]);
        txt{end+1} = sprintf('%s: Spearman %.2f \\pm %.2f', md{mi}, rho, rs); %#ok<AGROW>
    end
    plot(ax, NaN, NaN, ':', 'Color', kd_col('ink2'), 'DisplayName', 'Kaplan: slope -1');
    xlabel(ax, preds{p_});  ylabel(ax, sprintf('ln E, E = amount - 1 (%.1f cycle after the cusp, b = 4)', S.deltas(1)));
    title(ax, ttl{p_});  legend(ax, 'Location', 'northeast', 'Box', 'off');
    text(ax, 0.02, 0.04, strjoin(txt, newline), 'Units', 'normalized', 'Color', kd_col('ink2'), 'FontSize', 9);
end
sgtitle(f, 'Does a new fold''s brightness follow 1/s? Every cusp, not only branches (error bars: spread over seeds)');
kd_savefig(f, S, 'a1_brightness_vs_stretch.png');
end

function kd_fig2(summ, S)
f = kd_newfig(1300, 540);
md = fieldnames(summ.modes);
ax = kd_ax(f, 1, 2, 1);
sm0 = summ.modes.(md{1});  pairs = sm0.pairs;  mk = {'o', 's'};
for mi = 1:numel(md)
    sm = summ.modes.(md{mi});  col = kd_col(md{mi});
    for pq = 1:size(pairs, 1)
        for di = 1:size(sm.ratios, 1)
            [m, sd] = kd_mean_sd(squeeze(sm.ratios(di, pq, :)));
            h = errorbar(ax, pq + 0.12*(mi - 1) + 0.05*(di - 1) - 0.1, m, sd, mk{min(di, 2)}, 'Color', col, ...
                         'MarkerFaceColor', col, 'DisplayName', sprintf('%s, %.1f cycle after', md{mi}, S.deltas(di)));
            if pq > 1, set(h, 'HandleVisibility', 'off'); end
        end
    end
end
for pq = 1:size(pairs, 1)
    h = plot(ax, pq + [-0.3 0.3], (pairs(pq, 1)/pairs(pq, 2))^-0.5 * [1 1], '-', 'Color', kd_col('ink'), 'LineWidth', 2.2, ...
             'DisplayName', 'Kaplan b^{-1/2}');
    if pq > 1, set(h, 'HandleVisibility', 'off'); end
end
set(ax, 'XTick', 1:size(pairs, 1), 'XTickLabel', arrayfun(@(i) sprintf('E(%d)/E(%d)', pairs(i, 1), pairs(i, 2)), ...
        1:size(pairs, 1), 'UniformOutput', false));
ylabel(ax, 'median ratio of excess brightness, per seed');  title(ax, 'A  Same fold, three strip widths');
legend(ax, 'Location', 'northeast', 'Box', 'off');
ax = kd_ax(f, 1, 2, 2);
set(ax, 'XScale', 'log', 'YScale', 'log');
nm = {'S', 'e^r'};  ls = {'-o', '--s'};
for mi = 1:numel(md)
    sm = summ.modes.(md{mi});  col = kd_col(md{mi});  W = sm.widths;
    for p_ = 1:2
        cc = sm.cut{p_};  mu = mean(cc, 1, 'omitnan');
        sd = zeros(size(mu));  if size(cc, 1) > 1, sd = std(cc, 0, 1, 'omitnan'); end
        [e, es] = kd_mean_sd(sm.exponent{p_});
        errorbar(ax, W, mu, sd, ls{p_}, 'Color', col, 'LineWidth', 1.6, ...
                 'DisplayName', sprintf('%s, %s: exponent %.2f \\pm %.2f', md{mi}, nm{p_}, e, es));
        j = find(W == 4, 1);
        if ~isempty(j) && isfinite(mu(j))
            plot(ax, W, mu(j) * (W / 4).^-0.5, ':', 'Color', kd_col('ink2'), 'HandleVisibility', 'off');
        end
    end
end
plot(ax, NaN, NaN, ':', 'Color', kd_col('ink2'), 'DisplayName', 'Kaplan: exponent -0.5');
set(ax, 'XTick', sm0.widths);  xlabel(ax, 'strip width b (px)');
ylabel(ax, 'stretch cut-off: 90th percentile among cusps that became a branch (thr 2)');
title(ax, 'B  Stretch cut-off against strip width');  legend(ax, 'Location', 'southwest', 'Box', 'off');
sgtitle(f, 'Does brightness scale as b^{-1/2}? (error bars: spread over seeds)');
kd_savefig(f, S, 'a2_stripwidth.png');
end

function kd_fig3q(summ, S)
md = fieldnames(summ.modes);  sm0 = summ.modes.(md{1});
thrs = sm0.thresholds;  WIN = sm0.WIN(1:6, :);  xc = mean(WIN, 2)';
f = kd_newfig(500*numel(thrs), 860);
qc = [0.031 0.188 0.420; 0.259 0.573 0.776; 0.992 0.553 0.235; 0.651 0.212 0.012];
pn = {'ln S', 'r'};  lsm = {'-o', '--o', ':o'};
for p_ = 1:2
    for ti = 1:numel(thrs)
        ax = kd_ax(f, 2, numel(thrs), (p_ - 1)*numel(thrs) + ti);
        for mi = 1:numel(md)
            sm = summ.modes.(md{mi});
            for qq = 1:4
                Y = nan(size(sm.quart{ti, p_, 1}, 1), 6);
                for wi = 1:6, Y(:, wi) = sm.quart{ti, p_, wi}(:, qq); end
                mu = 100*mean(Y, 1, 'omitnan');
                sd = zeros(size(mu));  if size(Y, 1) > 1 && mi == 1, sd = 100*std(Y, 0, 1, 'omitnan'); end
                lab = sprintf('quarter %d', qq);
                if qq == 1, lab = [lab ' (least stretched)']; elseif qq == 4, lab = [lab ' (most stretched)']; end
                h = errorbar(ax, xc + 0.25*(qq - 2.5), mu, sd, lsm{min(mi, 3)}, 'Color', qc(qq, :), ...
                             'MarkerFaceColor', qc(qq, :), 'MarkerSize', 4, 'DisplayName', lab);
                if mi > 1, set(h, 'HandleVisibility', 'off'); end
            end
        end
        ylim(ax, [0 100]);  set(ax, 'XTick', xc, 'XTickLabel', arrayfun(@(i) sprintf('%d-%d', WIN(i, :)), 1:6, ...
            'UniformOutput', false));
        xlabel(ax, 'cycle of the cusp');  ylabel(ax, '% of cusps that became a branch');
        title(ax, sprintf('thr %g, quarters of %s', thrs(ti), pn{p_}));
        if p_ == 1 && ti == 1, legend(ax, 'Location', 'northeast', 'Box', 'off'); end
    end
end
sgtitle(f, sprintf(['Which cusps become branches? By birth window and stretch quarter (b = 4). ' ...
    'Solid with error bars: %s (spread over seeds); dashed: other modes'], md{1}));
kd_savefig(f, S, 'a3_quartiles.png');
end

function kd_fig3e(summ, S)
md = fieldnames(summ.modes);  nm = numel(md);
f = kd_newfig(2100, 520*nm);
for mi = 1:nm
    sm = summ.modes.(md{mi});  thrs = sm.thresholds;  W = sm.widths;  w4 = find(W == 4, 1);
    ax = kd_ax(f, nm, 4, (mi - 1)*4 + 1);  set(ax, 'XScale', 'log');
    for ti = 1:numel(thrs)
        p = sm.pfit{ti, w4};  ok = p.cnt >= 20;  col = kd_tcol(thrs(ti));
        plot(ax, p.cen(ok), 100*p.share(ok), 'o', 'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 4, ...
             'HandleVisibility', 'off');
        if isfinite(p.Ss)
            ss = exp(linspace(0, 12, 200));
            plot(ax, ss, 100*kd_pfun(ss, p.Pmax, log(p.Ss), p.k), '-', 'Color', col, 'LineWidth', 2, ...
                 'DisplayName', sprintf('thr %g: S* = %.3g, k = %.2f', thrs(ti), p.Ss, p.k));
        end
    end
    ylim(ax, [0 100]);  xlabel(ax, 'S at the cusp');  ylabel(ax, '% became a branch (b = 4, cycles 5-25)');
    title(ax, sprintf('%s: A  P = Pmax / (1 + (S/S*)^k)', md{mi}));  legend(ax, 'Box', 'off');
    ax = kd_ax(f, nm, 4, (mi - 1)*4 + 2);  set(ax, 'XScale', 'log', 'YScale', 'log');
    mk = {'-o', '-s', '-d', '-^'};
    for wi = 1:numel(W)
        sv = arrayfun(@(ti) sm.pfit{ti, wi}.Ss, 1:numel(thrs));
        sd = arrayfun(@(ti) kd_sd(sm.pfit{ti, wi}.per(:, 2)), 1:numel(thrs));
        errorbar(ax, thrs, sv, sd, mk{min(wi, 4)}, 'DisplayName', sprintf('b = %d', W(wi)));
    end
    set(ax, 'XTick', thrs);  xlabel(ax, 'threshold thr');  ylabel(ax, 'S*');
    title(ax, 'B  S* against threshold and strip width');  legend(ax, 'Box', 'off');
    text(ax, 0.03, 0.06, sprintf('free fit: S* ~ thr^{-%.2f} b^{-%.2f}; Kaplan: thr^{-1} b^{-0.5}', sm.cells{1}), ...
         'Units', 'normalized', 'FontSize', 9, 'Color', kd_col('ink2'));
    ax = kd_ax(f, nm, 4, (mi - 1)*4 + 3);
    cells = [];  for wi = 1:numel(W), for ti = 1:numel(thrs), cells(end+1, :) = [ti wi]; end, end %#ok<AGROW>
    v1 = zeros(size(cells, 1), 1);  v2 = v1;  e1 = v1;  e2 = v1;  lab = cell(size(cells, 1), 1);
    for c = 1:size(cells, 1)
        ti = cells(c, 1);  wi = cells(c, 2);  t = thrs(ti);  w = W(wi);  pf = sm.pfit{ti, wi};
        v1(c) = pf.Ss*t*sqrt(w);  v2(c) = pf.Ss*(t - 1)*sqrt(w);
        e1(c) = kd_sd(pf.per(:, 2)*t*sqrt(w));  e2(c) = kd_sd(pf.per(:, 2)*(t - 1)*sqrt(w));
        lab{c} = sprintf('%g/%d', t, w);
    end
    x = 1:size(cells, 1);
    bar(ax, x - 0.18, v1, 0.34, 'FaceColor', kd_col('annealed'), 'DisplayName', 'S* thr sqrt(b)');
    bar(ax, x + 0.18, v2, 0.34, 'FaceColor', kd_col('quenched'), 'DisplayName', 'S* (thr-1) sqrt(b)');
    errorbar(ax, x - 0.18, v1, e1, 'k.', 'HandleVisibility', 'off');
    errorbar(ax, x + 0.18, v2, e2, 'k.', 'HandleVisibility', 'off');
    set(ax, 'XTick', x, 'XTickLabel', lab, 'XTickLabelRotation', 45);
    xlabel(ax, 'thr / b');  ylabel(ax, 'product (flat if Kaplan holds)');  title(ax, 'C  Kaplan products');
    legend(ax, 'Location', 'northwest', 'Box', 'off');
    ax = kd_ax(f, nm, 4, (mi - 1)*4 + 4);
    sc = sm.scatter;
    lev = [0 thrs];
    for q = 1:numel(lev)
        if q == 1, col = kd_col('gray');  nmq = 'no branch'; else, col = kd_tcol(lev(q));  nmq = sprintf('reached thr %g', lev(q)); end
        m = sc.top == lev(q);
        plot(ax, sc.lnS(m), log(sc.E(m)), '.', 'Color', col, 'MarkerSize', 4, 'DisplayName', nmq);
    end
    for ti = 1:numel(thrs)
        yline(ax, log(thrs(ti) - 1), '--', 'Color', kd_tcol(thrs(ti)), 'HandleVisibility', 'off');
    end
    xlabel(ax, 'ln S at the cusp');  ylabel(ax, sprintf('ln E (%.1f cycle after, b = 4)', sc.delta));
    title(ax, 'D  Brightness against stretch; lines E = thr - 1');  legend(ax, 'Box', 'off');
end
sgtitle(f, 'Which cusps become branches: the chance against S and Kaplan''s scaling');
kd_savefig(f, S, 'a3_equation.png');
end

function s = kd_sd(v)
[~, s] = kd_mean_sd(v);
if ~isfinite(s), s = 0; end
end

function kd_fig4(summ, S)
f = kd_newfig(1800, 1000);
md = fieldnames(summ.modes);  lines_ = {};
ax1 = kd_ax(f, 2, 3, 1);  ax2 = kd_ax(f, 2, 3, 2);  ax3 = kd_ax(f, 2, 3, 3);
ax4 = kd_ax(f, 2, 3, 4);  ax5 = kd_ax(f, 2, 3, 5);
for mi = 1:numel(md)
    sm = summ.modes.(md{mi});  col = kd_col(md{mi});
    ft = sm.first_t(:);  ft = ft(isfinite(ft));
    histogram(ax1, ft, 0:0.25:6, 'FaceColor', col, 'FaceAlpha', 0.5, 'DisplayName', [md{mi} ': first cusp per band and seed']);
    xline(ax1, mean(sm.n0, 'omitnan'), '--', 'Color', col, 'LineWidth', 2, 'DisplayName', ...
          sprintf('%s: n0 = kappa^{-2/3} = %.2f (kappa %.3f)', md{mi}, mean(sm.n0, 'omitnan'), mean(sm.kappa, 'omitnan')));
    for s = 1:numel(sm.lens_points)
        pt = sm.lens_points{s};
        plot(ax2, pt(:, 1), pt(:, 2), '.', 'Color', col, 'MarkerSize', 5, 'HandleVisibility', 'off');
    end
    [p, ps] = kd_mean_sd(sm.lens.pearson);  [mr, mrs] = kd_mean_sd(sm.lens.median_ratio);
    plot(ax2, NaN, NaN, '.', 'Color', col, 'DisplayName', ...
         sprintf('%s: Pearson %.2f \\pm %.2f, median t/n_{lens} %.2f \\pm %.2f', md{mi}, p, ps, mr, mrs));
    for m = 1:3
        [cv, cs] = kd_mean_sd(sm.slopes(m, 1, :));  [av, as] = kd_mean_sd(sm.slopes(m, 2, :));
        h1 = bar(ax3, m - 0.2 + 0.08*(mi - 1), cv, 0.18, 'FaceColor', col, 'DisplayName', [md{mi} ': cusps']);
        h2 = bar(ax3, m + 0.2 + 0.08*(mi - 1), av, 0.18, 'FaceColor', col, 'FaceAlpha', 0.35, 'DisplayName', [md{mi} ': all points']);
        errorbar(ax3, [m - 0.2, m + 0.2] + 0.08*(mi - 1), [cv av], [cs as], 'k.', 'HandleVisibility', 'off');
        if m > 1, set([h1 h2], 'HandleVisibility', 'off'); end
    end
    g = sm.growth;  cn = sm.counts;  N = 0:size(cn, 2) - 1;
    kd_band(ax4, N, log(max(cn, 1e-9)), col, '-', 2);
    [gm, gs] = kd_mean_sd(g.g);  [pm, psd] = kd_mean_sd(g.pred);
    a0 = S.caustic_fit(1);  b0 = S.caustic_fit(2);
    if isfinite(gm) && size(cn, 2) > a0
        y0 = mean(log(max(cn(:, a0 + 1), 1e-9)), 'omitnan');  xx = a0:min(b0, N(end));
        plot(ax4, xx, y0 + gm*(xx - a0), ':', 'Color', kd_col('ink'), 'LineWidth', 1.5, 'HandleVisibility', 'off');
        plot(ax4, xx, y0 + pm*(xx - a0), '--', 'Color', col, 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
    lines_{end+1} = sprintf('%s: count growth %.3f \\pm %.3f per cycle; lambda + D/2 = %.3f \\pm %.3f', md{mi}, gm, gs, pm, psd); %#ok<AGROW>
    kd_band(ax5, 1:size(sm.cusp_rate, 2), sm.cusp_rate, col, '-', 2);
    d = sm.detector;
    t_ = sprintf('%s: detector largest |a|/|c| = %.2e (limit Tau/NSUB = %.3f), largest |r - ln|c|| = %.1e', ...
                 md{mi}, d(1), d(3), d(2));
    if isfield(sm, 'red_first'), t_ = [t_ sprintf('; seed-0 red first cusp x = %.1f px, t = %.3f', sm.red_first)]; end
    lines_{end+1} = t_; %#ok<AGROW>
    [sc, scs] = kd_mean_sd(sm.share_neg(:, 1));  [sa, sas] = kd_mean_sd(sm.share_neg(:, 2));
    lines_{end+1} = sprintf('%s: share with f < 0 at the last kick: cusps %.2f \\pm %.2f, all points %.2f \\pm %.2f', ...
                            md{mi}, sc, scs, sa, sas); %#ok<AGROW>
end
xlabel(ax1, 'time of the first cusp (cycles)');  ylabel(ax1, 'bands x seeds');
title(ax1, 'A  First cusp against n0 ~ kappa^{-2/3}');  legend(ax1, 'Box', 'off', 'FontSize', 8);
plot(ax2, [0 4], [0 4], '-', 'Color', kd_col('ink2'), 'DisplayName', 't = n_{lens}');
xlim(ax2, [0 8]);  ylim(ax2, [0 4.05]);
xlabel(ax2, 'n_{lens} = 1 / (Tau |f1|) (cycles)');  ylabel(ax2, 'time of the cusp (cycles)');
title(ax2, 'B  Single lens: cusps of cycles 1-4 with f1 < 0');  legend(ax2, 'Location', 'southeast', 'Box', 'off', 'FontSize', 8);
yline(ax3, 0, 'Color', kd_col('ink2'), 'HandleVisibility', 'off');
set(ax3, 'XTick', 1:3, 'XTickLabel', {'last kick', 'last 2', 'last 3'});
ylabel(ax3, 'mean kick slope f (px/px)');  title(ax3, 'C  Kick slope the point met before its cusp');
legend(ax3, 'Box', 'off', 'FontSize', 8);
xlabel(ax4, 'cycle N');  ylabel(ax4, 'ln (caustics on the centre line, mean over bands)');
title(ax4, 'D  Caustic count growth (dotted: fit; dashed: lambda + D/2)');
xlabel(ax5, 'cycle N');  ylabel(ax5, 'cusps per cycle per 1000 px of line');  title(ax5, 'E  Cusp rate per unit line length');
ax6 = subplot(2, 3, 6);  axis(ax6, 'off');
text(ax6, 0, 1, ['F  Numbers' newline newline strjoin(lines_, [newline newline])], 'VerticalAlignment', 'top', ...
     'FontSize', 9, 'Interpreter', 'tex');
sgtitle(f, 'Where and when cusps form (bands and error bars: spread over seeds)');
kd_savefig(f, S, 'a4_cusp_theory.png');
end

function kd_fig5(summ, S)
if ~isfield(summ.modes, 'annealed'), return; end
sm = summ.modes.annealed;  C = sm.cycles;
f = kd_newfig(1900, 580);
ax = kd_ax(f, 1, 3, 1);  set(ax, 'YScale', 'log');
w0 = S.a5_windows(1, :);
for ti = 1:numel(sm.thresholds)
    Y = reshape(sm.alive(:, ti, :), size(sm.alive, 1), []);
    col = kd_tcol(sm.thresholds(ti));
    h = kd_band(ax, (0:C-1) + 0.5, max(Y, 1e-3), col, '-', 2);
    set(h, 'DisplayName', sprintf('thr %g', sm.thresholds(ti)));
    mu = mean(Y, 1);  N = w0(1):w0(2)-1;
    if w0(2) <= C
        y = mu(N + 1);  ok = y > 0;
        if nnz(ok) >= 3
            p = polyfit(N(ok), log(y(ok)), 1);
            plot(ax, N + 0.5, exp(polyval(p, N)), ':', 'Color', kd_col('ink'), 'LineWidth', 1.4, 'HandleVisibility', 'off');
        end
    end
end
xlabel(ax, 'cycle');  ylabel(ax, 'visible branches alive at mid-cycle (all bands)');
title(ax, sprintf('A  Visible branches (b = 4), dotted: fit %d-%d', w0));  legend(ax, 'Box', 'off');
ax = kd_ax(f, 1, 3, 2);  set(ax, 'YScale', 'log');
tt = (0:size(sm.low, 2) - 1) / sm.nsub;  lc = [1.5 2 3];
for ci = 1:3
    h = kd_band(ax, tt, sm.low(:, :, ci), kd_tcol(lc(ci)), '-', 2);
    set(h, 'DisplayName', sprintf('band share with S <= %g', lc(ci)));
end
h = kd_band(ax, 0:size(sm.lattice_S2, 2) - 1, sm.lattice_S2, kd_col('ink'), '--', 1.5);
set(h, 'DisplayName', 'whole lattice, S <= 2');
xlabel(ax, 'cycle');  ylabel(ax, 'share of material');  title(ax, 'B  Weakly stretched share');
legend(ax, 'Location', 'southwest', 'Box', 'off');
ax = kd_ax(f, 1, 3, 3);
res = sm.main;  kb = find(res(:, 1) == 1);  lab = cell(1, numel(kb));
for q = 1:numel(kb)
    r = res(kb(q), :);
    errorbar(ax, q, r(5), r(5) - r(6), r(7) - r(5), 'o', 'Color', kd_tcol(r(2)), 'MarkerFaceColor', kd_tcol(r(2)));
    lab{q} = sprintf('thr %g %d-%d', r(2), r(3), r(4));
end
kl = find(res(:, 1) == 2 & res(:, 3) == w0(1) & res(:, 4) == w0(2));
for q = kl'
    if isfinite(res(q, 5))
        yline(ax, res(q, 5), '--', sprintf('S <= %g share %d-%d', res(q, 2), w0), 'Color', kd_tcol(res(q, 2)));
    end
end
[m1, ~] = kd_mean_sd(sm.lognormal);  [m2, ~] = kd_mean_sd(sm.lattice);
if isfinite(m1), yline(ax, m1, ':', sprintf('log-normal lambda^2/(2D) %.3f', m1), 'Color', kd_col('ink')); end
if isfinite(m2), yline(ax, m2, '-.', sprintf('lattice S <= 2 share %.3f', m2), 'Color', kd_col('ink')); end
set(ax, 'XTick', 1:numel(kb), 'XTickLabel', lab, 'XTickLabelRotation', 45);  xlim(ax, [0.4 numel(kb) + 0.6]);
ylabel(ax, 'decay per cycle');  title(ax, 'C  Rates with 95% bootstrap intervals over seeds');
[gm, gs] = kd_mean_sd(sm.caustic_growth);
sgtitle(f, sprintf(['How fast visible branches die out. Annealed, %d seeds, %d cycles. Bands: spread over seeds; ' ...
    'intervals: bootstrap over seeds. Caustic count growth: %.3f \\pm %.3f per cycle'], numel(sm.seeds), C, gm, gs));
kd_savefig(f, S, 'a5_branch_decay.png');
end

function kd_fig6a(summ, S)
md = fieldnames(summ.modes);
if isfield(summ.modes, 'annealed'), A = summ.modes.annealed; else, A = summ.modes.(md{1}); end
C = A.cycles;  N = 0:C;
f = kd_newfig(1300, 960);
ax = kd_ax(f, 2, 2, 1);  set(ax, 'YScale', 'log');
h1 = kd_band(ax, N, A.med_real, kd_col('annealed'), '-', 2);
h2 = kd_band(ax, N, A.med_shuf, kd_col('ink'), '--', 1.6);
h3 = kd_band(ax, N, A.med_reset, kd_col('gray'), '-', 2);
legend(ax, [h1 h2 h3], {'real: its own past', 'its own kick, another parcel''s past', 'past thrown away (one cycle only)'}, ...
       'Location', 'northwest', 'Box', 'off');
xlim(ax, [0 C]);  xlabel(ax, 'cycle N');  ylabel(ax, 'median S over all parcels');
title(ax, 'A  Build-up: real and "someone else''s past"');
if C >= 30
    text(ax, 0.97, 0.05, sprintf('At cycle 30: real %.0f, another parcel''s past %.0f', mean(A.med_real(:, 31)), ...
         mean(A.med_shuf(:, 31))), 'Units', 'normalized', 'HorizontalAlignment', 'right', 'Color', kd_col('ink2'));
end
ax = kd_ax(f, 2, 2, 2);
h1 = kd_band(ax, 1:C-1, A.lag_real, kd_col('annealed'), '-', 2);
h2 = kd_band(ax, 1:C-1, A.lag_copy, kd_col('ink'), '--', 1.6);
legend(ax, [h1 h2], {'real parcels', 'copy with independent steps'}, 'Location', 'southeast', 'Box', 'off');
xlim(ax, [0 C]);  ylim(ax, [0.5 1]);  xlabel(ax, 'cycle N');  ylabel(ax, 'Pearson of ln S(N) with ln S(N+1)');
title(ax, 'B  Today-tomorrow correlation');
ax = kd_ax(f, 2, 2, 3);
for mi = 1:numel(md)
    D = summ.modes.(md{mi});
    if ~isfield(D, 'binx_real'), continue; end
    [r, rs] = kd_mean_sd(D.r_real);
    plot(ax, mean(D.binx_real, 1), mean(D.biny_real, 1), '-o', 'Color', kd_col(md{mi}), 'LineWidth', 2, ...
         'MarkerSize', 4, 'DisplayName', sprintf('%s, real (Pearson %+.3f \\pm %.3f)', md{mi}, r, rs));
end
if isfield(A, 'binx_real')
    plot(ax, mean(A.binx_real, 1), mean(A.biny_copy, 1), '--', 'Color', kd_col('ink'), 'LineWidth', 1.6, ...
         'DisplayName', sprintf('independent steps (Pearson %.3f)', abs(mean(A.r_copy))));
end
yline(ax, 0, 'Color', kd_col('ink2'), 'HandleVisibility', 'off');
xlabel(ax, 'change of ln S during this cycle');  ylabel(ax, 'average change of ln S during the NEXT cycle');
title(ax, 'C  Is the next step tied to this one?');  legend(ax, 'Location', 'southeast', 'Box', 'off');
ax = kd_ax(f, 2, 2, 4);  set(ax, 'YScale', 'log');
for mi = 1:numel(md)
    D = summ.modes.(md{mi});  col = kd_col(md{mi});
    [rr, rrs] = kd_mean_sd(D.rate_real);  [rc, rcs] = kd_mean_sd(D.rate_copy);
    h = kd_band(ax, 0:D.cycles, D.frac_real, col, '-', 2);
    set(h, 'DisplayName', sprintf('%s, real: decays %.3f \\pm %.3f per cycle', md{mi}, rr, rrs));
    h = kd_band(ax, 0:D.cycles, D.frac_copy, col, '--', 1.6);
    set(h, 'DisplayName', sprintf('%s, independent steps: %.3f \\pm %.3f', md{mi}, rc, rcs));
end
xlim(ax, [0 C]);  ylim(ax, [5e-4 1.2]);  xlabel(ax, 'cycle N');  ylabel(ax, 'share of parcels with S <= 2');
title(ax, 'D  What the link does: weakly stretched parcels last longer');  legend(ax, 'Location', 'southwest', 'Box', 'off');
sgtitle(f, sprintf(['Top: what a build-up plot shows. Bottom: what does show dependence. Parcels every %d px; ' ...
    'bands = spread over seeds'], S.tracer_step));
kd_savefig(f, S, 'a6_dependence.png');
end

function kd_fig6b(summ, S)
md = fieldnames(summ.modes);
if isfield(summ.modes, 'annealed'), d = summ.modes.annealed; else, d = summ.modes.(md{1}); end
RB = d.RB;  TB = d.TB;  REC = kd_col('quenched');  LNG = kd_col('annealed');
f = kd_newfig(2200, 580);
ax = kd_ax(f, 1, 4, 1);  set(ax, 'XScale', 'log');
mid = sqrt(RB(1:end-1) .* RB(2:end));
h1 = kd_band(ax, mid, reshape(d.P(:, 1, :), size(d.P, 1), []), REC, '-o', 2);
h2 = kd_band(ax, mid, reshape(d.P(:, 2, :), size(d.P, 1), []), LNG, '-o', 2);
legend(ax, [h1 h2], {'left the S <= 2 set 1 cycle ago', 'out of the set for >= 3 cycles'}, 'Box', 'off');
set(ax, 'XTick', [2 2.5 3 4 5]);  xlim(ax, [2 5]);
xlabel(ax, 'S now');  ylabel(ax, 'chance of S <= 2 next cycle');  title(ax, 'A  Comeback chance at the same S');
text(ax, 0.97, 0.7, sprintf('%.0f%% of just-left parcels sit at S <= 2.5\n(vs %.0f%% of the others)', ...
     100*mean(d.near_rec, 'omitnan'), 100*mean(d.near_lng, 'omitnan')), 'Units', 'normalized', ...
     'HorizontalAlignment', 'right', 'Color', kd_col('ink2'));
ax = kd_ax(f, 1, 4, 2);
c = 0.5 * (TB(1:end-1) + TB(2:end));
bar(ax, c - 3.2, 100*d.ct(1, :)/max(sum(d.ct(1, :)), 1), 0.2, 'FaceColor', REC, 'DisplayName', 'just left');
bar(ax, c + 3.2, 100*d.ct(2, :)/max(sum(d.ct(2, :)), 1), 0.2, 'FaceColor', LNG, 'DisplayName', 'out >= 3 cycles');
set(ax, 'XTick', TB);  xlim(ax, [-92 92]);  xlabel(ax, 'lean of the stretch axis (degrees from the x axis)');
ylabel(ax, '% of parcels (S between 2 and 2.5)');  title(ax, 'B  Lean by group');  legend(ax, 'Box', 'off');
text(ax, 0.03, 0.76, sprintf('%.0f%% of just-left parcels lean\n+15 to +60 deg', 100*d.lean_share), ...
     'Units', 'normalized', 'Color', kd_col('ink2'));
ax = kd_ax(f, 1, 4, 3);
for g = 1:2
    yv = 100 * d.kt(g, :) ./ max(d.ct(g, :), 1);  yv(d.ct(g, :) <= 200) = NaN;
    if g == 1, col = REC; nm = 'just left'; else, col = LNG; nm = 'out >= 3 cycles'; end
    plot(ax, c, yv, '-o', 'Color', col, 'LineWidth', 2, 'MarkerSize', 4, 'DisplayName', nm);
end
set(ax, 'XTick', TB);  xlim(ax, [-92 92]);  xlabel(ax, 'lean of the stretch axis (degrees)');
ylabel(ax, '% back at S <= 2 next cycle (S 2-2.5)');  title(ax, 'C  Comeback against lean');  legend(ax, 'Box', 'off');
ax = kd_ax(f, 1, 4, 4);  set(ax, 'YScale', 'log');
mk = {'-o', '-s', '-^'};  gn = {'(i)', '(ii)', '(iii)'};
for mi = 1:numel(md)
    D = summ.modes.(md{mi});
    for gi = 1:3
        Y = reshape(D.ratio(:, gi, :), size(D.ratio, 1), []);
        mu = mean(Y, 1, 'omitnan');  sd = zeros(size(mu));  if size(Y, 1) > 1, sd = std(Y, 0, 1, 'omitnan'); end
        errorbar(ax, (1:4) + 0.1*(gi - 2) + 0.04*(mi - 1), mu, sd, mk{gi}, 'Color', kd_col(md{mi}), ...
                 'DisplayName', sprintf('%s %s', md{mi}, gn{gi}));
    end
end
yline(ax, 1, 'Color', kd_col('ink2'), 'HandleVisibility', 'off');
set(ax, 'XTick', 1:4, 'XTickLabel', {'none', 'S', 'S + lean', 'S + lean + place'});
xlabel(ax, 'compared within groups with the same ...');  ylabel(ax, 'comeback ratio, history group / the rest');
title(ax, 'D  History effect after matching');  legend(ax, 'Box', 'off', 'FontSize', 8);
sgtitle(f, sprintf(['Does a low-stretch past make a parcel come back? (i) just left vs out >= 3 cycles; (ii) many ' ...
    'cycles at S <= 2 vs few; (iii) came back before vs never. Cycles %d-%d, %d seeds'], d.first, d.last, numel(d.seeds)));
kd_savefig(f, S, 'a6_reentry.png');
end

%% =====================================================================
%% LOCAL FUNCTIONS: checks (same list, tolerances and settings as kdpy/checks.py)
%% =====================================================================
function t = kd_tol(v, spread, digits)
% twice the quoted spread; else 10% of the value, never less than half a unit of the last quoted digit
if ~isempty(spread), t = 2*spread; return; end
t = 0.1*abs(v);
if ~isempty(digits), t = max(t, 0.5*10^(-digits)); end
end

function i = kd_ix(v, x)
i = find(abs(v - x) < 1e-9, 1);
end

function v = kd_a5get(res, kind, lev, a, b)
q = find(res(:, 1) == kind & abs(res(:, 2) - lev) < 1e-9 & res(:, 3) == a & res(:, 4) == b, 1);
v = res(q, 5);
end

function v = kd_minmax(x)
v = [min(x), max(x)];
end

function CK = kd_ck(CK, id, an, what, expected, tol, rng, get, need, src)
CK(end+1) = struct('id', id, 'an', an, 'what', what, 'expected', expected, 'tol', tol, 'rng', rng, ...
                   'get', get, 'need', need, 'src', src);
end

function CK = kd_check_list()
CK = struct('id', {}, 'an', {}, 'what', {}, 'expected', {}, 'tol', {}, 'rng', {}, 'get', {}, 'need', {}, 'src', {});
S10 = 0:9;  S5 = 0:4;
s3 = 'bands_branches_cusps.py (README_reference: 56% vs 13%)';  s4 = 'prompt, Analysis 4';
s5 = 'branch_decay_check.py / prompt, Analysis 5';  s6 = 'dependence_collect.py + dependence_plot.py / prompt, Analysis 6A';
s7 = 'reentry_by_lean_*.py, reentry_history_ratios.py / prompt, Analysis 6B';
nA3 = struct('mode', 'annealed', 'dy', 2, 'min_cycles', 20, 'min_seeds', 2);
CK = kd_ck(CK, 'A3-q1', '3', 'thr 2, b 4, annealed, cusps of cycles 10-20: least-stretched quarter (ln S) became a branch', ...
    0.56, kd_tol(0.56, [], 2), [], ...
    @(U) kd_mean_sd(U.a3.modes.annealed.quart{kd_ix(U.a3.modes.annealed.thresholds, 2), 1, 7}(:, 1)), nA3, s3);
CK = kd_ck(CK, 'A3-q4', '3', 'same, most-stretched quarter', 0.13, kd_tol(0.13, [], 2), [], ...
    @(U) kd_mean_sd(U.a3.modes.annealed.quart{kd_ix(U.a3.modes.annealed.thresholds, 2), 1, 7}(:, 4)), nA3, s3);
nR = struct('mode', 'annealed', 'has_seed', 0, 'line_dens', 4);
CK = kd_ck(CK, 'A4-red-x', '4', 'seed 0 annealed, red band, first cusp x (px)', 765, 10, [], ...
    @(U) U.a4.modes.annealed.red_first(1), nR, s4);
CK = kd_ck(CK, 'A4-red-t', '4', 'seed 0 annealed, red band, first cusp t (cycles)', 2.435, 0.02, [], ...
    @(U) U.a4.modes.annealed.red_first(2), nR, s4);
CK = kd_ck(CK, 'A4-kappa', '4', 'kappa = Tau rms(f), annealed', 0.37, kd_tol(0.37, [], 2), [], ...
    @(U) kd_mean_sd(U.a4.modes.annealed.kappa), struct('mode', 'annealed'), s4);
nG = struct('mode', 'annealed', 'seeds', S10, 'min_cycles', 30);
CK = kd_ck(CK, 'A4-growth-ann', '4', 'annealed: exact caustic count growth, cycles 10-30', 0.242, kd_tol(0.242, 0.009, []), [], ...
    @(U) kd_mean_sd(U.a4.modes.annealed.growth.g), nG, s4);
CK = kd_ck(CK, 'A4-lamD-ann', '4', 'annealed: lambda + D/2, cycles 10-30', 0.234, kd_tol(0.234, 0.006, []), [], ...
    @(U) kd_mean_sd(U.a4.modes.annealed.growth.pred), nG, s4);
nG.mode = 'quenched';
CK = kd_ck(CK, 'A4-growth-que', '4', 'quenched: exact caustic count growth, cycles 10-30', 0.198, kd_tol(0.198, [], 3), [], ...
    @(U) kd_mean_sd(U.a4.modes.quenched.growth.g), nG, s4);
CK = kd_ck(CK, 'A4-lamD-que', '4', 'quenched: lambda + D/2, cycles 10-30', 0.185, kd_tol(0.185, [], 3), [], ...
    @(U) kd_mean_sd(U.a4.modes.quenched.growth.pred), nG, s4);
n5 = struct('seeds', S10, 'a5_cycles', 40, 'dy', 2);
CK = kd_ck(CK, 'A5-10-35', '5', 'visible branches (thr 2) decay, 10-35 [CI 0.089, 0.142]', 0.109, kd_tol(0.109, [], 3), [], ...
    @(U) kd_a5get(U.a5.modes.annealed.check, 1, 2, 10, 35), n5, s5);
CK = kd_ck(CK, 'A5-10-30', '5', 'visible branches (thr 2) decay, 10-30 [CI 0.084, 0.117]', 0.100, kd_tol(0.100, [], 3), [], ...
    @(U) kd_a5get(U.a5.modes.annealed.check, 1, 2, 10, 30), n5, s5);
CK = kd_ck(CK, 'A5-15-35', '5', 'visible branches (thr 2) decay, 15-35 [CI 0.093, 0.166]', 0.122, kd_tol(0.122, [], 3), [], ...
    @(U) kd_a5get(U.a5.modes.annealed.check, 1, 2, 15, 35), n5, s5);
CK = kd_ck(CK, 'A5-low-10-35', '5', 'weakly stretched (S <= 2) band share decay, 10-35 [CI 0.119, 0.138]', 0.128, ...
    kd_tol(0.128, [], 3), [], @(U) kd_a5get(U.a5.modes.annealed.check, 2, 2, 10, 35), n5, s5);
n5b = struct('a5_cycles', 60, 'a5_fit_from', 20);
CK = kd_ck(CK, 'A5-lattice', '5', 'whole lattice: share with S <= 2, decay over cycles 20-60', 0.1085, ...
    kd_tol(0.1085, 0.0018, []), [], @(U) kd_mean_sd(U.a5.modes.annealed.lattice), n5b, s5);
CK = kd_ck(CK, 'A5-lognormal', '5', 'log-normal lambda^2/(2D), cycles 20-60', 0.0717, kd_tol(0.0717, [], 4), [], ...
    @(U) kd_mean_sd(U.a5.modes.annealed.lognormal), n5b, s5);
CK = kd_ck(CK, '6A-lag1', '6a', 'annealed: Pearson ln S(1) with ln S(2), real', 0.58, kd_tol(0.58, [], 2), [], ...
    @(U) kd_mean_sd(U.a6a.modes.annealed.lag_real(:, 1)), struct('mode', 'annealed', 'min_cycles', 2), s6);
CK = kd_ck(CK, '6A-lag10', '6a', 'annealed: Pearson ln S(10) with ln S(11), real', 0.955, kd_tol(0.955, [], 3), [], ...
    @(U) kd_mean_sd(U.a6a.modes.annealed.lag_real(:, 10)), struct('mode', 'annealed', 'min_cycles', 11), s6);
CK = kd_ck(CK, '6A-lag10c', '6a', 'annealed: same, independent-steps copy', 0.949, kd_tol(0.949, [], 3), [], ...
    @(U) kd_mean_sd(U.a6a.modes.annealed.lag_copy(:, 10)), struct('mode', 'annealed', 'min_cycles', 11), s6);
CK = kd_ck(CK, '6A-lag20', '6a', 'annealed: Pearson ln S(20) with ln S(21), real', 0.980, kd_tol(0.980, [], 3), [], ...
    @(U) kd_mean_sd(U.a6a.modes.annealed.lag_real(:, 20)), struct('mode', 'annealed', 'min_cycles', 21), s6);
CK = kd_ck(CK, '6A-lag20c', '6a', 'annealed: same, independent-steps copy', 0.975, kd_tol(0.975, [], 3), [], ...
    @(U) kd_mean_sd(U.a6a.modes.annealed.lag_copy(:, 20)), struct('mode', 'annealed', 'min_cycles', 21), s6);
n6 = struct('mode', 'annealed', 'seeds', S5, 'min_cycles', 30);
CK = kd_ck(CK, '6A-med30', '6a', 'annealed: median S at cycle 30, real', 166, kd_tol(166, [], 0), [], ...
    @(U) kd_mean_sd(U.a6a.modes.annealed.med_real(:, 31)), n6, s6);
CK = kd_ck(CK, '6A-med30s', '6a', 'annealed: median S at cycle 30, shuffled past', 165, kd_tol(165, [], 0), [], ...
    @(U) kd_mean_sd(U.a6a.modes.annealed.med_shuf(:, 31)), n6, s6);
CK = kd_ck(CK, '6A-reset', '6a', 'annealed: median S of the kick alone stays in 1.3-1.5 (smallest, largest over cycles)', ...
    [1.3 1.5], [], [1.3 1.5], @(U) kd_minmax(mean(U.a6a.modes.annealed.med_reset(:, 2:end), 1)), ...
    struct('mode', 'annealed', 'min_cycles', 2), s6);
CK = kd_ck(CK, '6A-next-ann', '6a', 'annealed: Pearson next ln S change with this one (cycles 10-39)', 0.164, ...
    kd_tol(0.164, 0.004, []), [], @(U) kd_mean_sd(U.a6a.modes.annealed.r_real), ...
    struct('mode', 'annealed', 'seeds', S5, 'cycles', 40), s6);
CK = kd_ck(CK, '6A-next-que', '6a', 'quenched: same', 0.164, kd_tol(0.164, 0.051, []), [], ...
    @(U) kd_mean_sd(U.a6a.modes.quenched.r_real), struct('mode', 'quenched', 'seeds', S5, 'cycles', 40), s6);
CK = kd_ck(CK, '6A-next-copy', '6a', 'annealed: same, independent-steps copy (|Pearson|)', 0, 0.01, [], ...
    @(U) abs(kd_mean_sd(U.a6a.modes.annealed.r_copy)), struct('mode', 'annealed', 'cycles', 40), s6);
nD = struct('mode', 'annealed', 'seeds', S5, 'min_cycles', 40);
CK = kd_ck(CK, '6A-dec-ann', '6a', 'annealed: S <= 2 share decay 20-40, real', 0.118, kd_tol(0.118, 0.004, []), [], ...
    @(U) kd_mean_sd(U.a6a.modes.annealed.rate_real), nD, s6);
CK = kd_ck(CK, '6A-dec-annc', '6a', 'annealed: same, independent-steps copy', 0.132, kd_tol(0.132, 0.004, []), [], ...
    @(U) kd_mean_sd(U.a6a.modes.annealed.rate_copy), nD, s6);
nD.mode = 'quenched';
CK = kd_ck(CK, '6A-dec-que', '6a', 'quenched: S <= 2 share decay 20-40, real', 0.048, kd_tol(0.048, 0.011, []), [], ...
    @(U) kd_mean_sd(U.a6a.modes.quenched.rate_real), nD, s6);
CK = kd_ck(CK, '6A-dec-quec', '6a', 'quenched: same, independent-steps copy', 0.115, kd_tol(0.115, 0.018, []), [], ...
    @(U) kd_mean_sd(U.a6a.modes.quenched.rate_copy), nD, s6);
nB = struct('mode', 'annealed', 'seeds', S5);
CK = kd_ck(CK, '6B-rec', '6b', 'annealed: chance of S <= 2 next cycle at S 2-2.1, just left', 0.26, kd_tol(0.26, [], 2), [], ...
    @(U) kd_mean_sd(U.a6b.modes.annealed.P(:, 1, 1)), nB, s7);
CK = kd_ck(CK, '6B-lng', '6b', 'annealed: same, out >= 3 cycles', 0.41, kd_tol(0.41, [], 2), [], ...
    @(U) kd_mean_sd(U.a6b.modes.annealed.P(:, 2, 1)), nB, s7);
CK = kd_ck(CK, '6B-ratio-range', '6b', 'annealed: per-seed ratio just left / out >= 3 at S 2-2.1 within 0.62-0.67 (+-10%)', ...
    [0.62 0.67], [], [0.62*0.9, 0.67*1.1], ...
    @(U) kd_minmax(U.a6b.modes.annealed.P(:, 1, 1) ./ U.a6b.modes.annealed.P(:, 2, 1)), nB, s7);
CK = kd_ck(CK, '6B-near-rec', '6b', 'annealed: share of just-left parcels at S <= 2.5', 0.51, kd_tol(0.51, [], 2), [], ...
    @(U) kd_mean_sd(U.a6b.modes.annealed.near_rec), nB, s7);
CK = kd_ck(CK, '6B-near-lng', '6b', 'annealed: same, out >= 3 cycles', 0.02, kd_tol(0.02, [], 2), [], ...
    @(U) kd_mean_sd(U.a6b.modes.annealed.near_lng), nB, s7);
CK = kd_ck(CK, '6B-lean', '6b', 'annealed: just-left parcels (S 2-2.5) leaning +15 to +60 deg', 0.78, kd_tol(0.78, [], 2), [], ...
    @(U) U.a6b.modes.annealed.lean_share, nB, s7);
V = {[5.3 NaN 1; 0.71 NaN 2; 1.01 0.07 2], [3.3 NaN 1; 0.87 NaN 2; 1.03 0.03 2], [3.6 NaN 1; 0.78 NaN 2; 0.99 0.04 2]};
gn = {'(i)', '(ii)', '(iii)'};  cn = {'none', 'same S', 'same S + lean'};
for gi = 1:3
    for si = 1:3
        v = V{gi}(si, :);
        if isnan(v(2)), tl = kd_tol(v(1), [], v(3)); else, tl = kd_tol(v(1), v(2), []); end
        CK = kd_ck(CK, sprintf('6B-%s-%d', gn{gi}, si - 1), '6b', sprintf('annealed: comeback ratio %s, control: %s', ...
            gn{gi}, cn{si}), v(1), tl, [], @(U) kd_mean_sd(U.a6b.modes.annealed.ratio(:, gi, si)), nB, s7);
    end
end
Q = [5.4 1; 0.66 2; 1.00 2];
for si = 1:3
    CK = kd_ck(CK, sprintf('6B-que-(i)-%d', si - 1), '6b', sprintf('quenched: comeback ratio (i), control: %s', cn{si}), ...
        Q(si, 1), kd_tol(Q(si, 1), [], Q(si, 2)), [], @(U) kd_mean_sd(U.a6b.modes.quenched.ratio(:, 1, si)), ...
        struct('mode', 'quenched', 'seeds', S5), s7);
end
end

function why = kd_unmet(need, info, S)
why = '';
if isfield(need, 'mode')
    if ~isfield(info.seeds, need.mode), why = sprintf('mode %s not run', need.mode); return; end
    seeds = info.seeds.(need.mode);
else
    f = fieldnames(info.seeds);  seeds = [];
    for i = 1:numel(f), seeds = union(seeds, info.seeds.(f{i})); end
end
if isfield(need, 'seeds') && ~isequal(sort(seeds(:))', sort(need.seeds(:))')
    why = sprintf('needs seeds %d-%d', need.seeds(1), need.seeds(end));  return;
end
if isfield(need, 'min_seeds') && numel(seeds) < need.min_seeds, why = sprintf('needs at least %d seeds', need.min_seeds); return; end
if isfield(need, 'has_seed') && ~any(seeds == need.has_seed), why = sprintf('needs seed %d', need.has_seed); return; end
if isfield(need, 'min_cycles') && info.cycles < need.min_cycles
    why = sprintf('needs at least %d cycles (run has %d)', need.min_cycles, info.cycles);  return;
end
if isfield(need, 'cycles') && info.cycles ~= need.cycles
    why = sprintf('needs exactly %d cycles (run has %d)', need.cycles, info.cycles);  return;
end
if isfield(need, 'a5_cycles') && info.cycles ~= need.a5_cycles
    why = sprintf('needs a5_cycles = %d (run has %d)', need.a5_cycles, info.cycles);  return;
end
if isfield(need, 'a5_fit_from') && S.a5_fit_from ~= need.a5_fit_from, why = 'needs a5_fit_from = 20';  return; end
if isfield(need, 'dy') && abs(info.dy - need.dy) > 1e-9, why = sprintf('needs DY = %g (run has %g)', need.dy, info.dy);  return; end
if isfield(need, 'line_dens') && info.line_dens ~= need.line_dens, why = 'needs line_dens = 4';  return; end
end

function rows = kd_checks(SUM, S)
CK = kd_check_list();
rows = cell(1, numel(CK));
for i = 1:numel(CK)
    ck = CK(i);  got = [];  status = 'SKIP';  fld = ['a' ck.an];
    if ~isfield(SUM, fld)
        why = 'analysis not run';
    else
        why = kd_unmet(ck.need, SUM.(fld).info, S);
        if isempty(why)
            try
                got = ck.get(SUM);
            catch err
                why = ['not computed (' err.message ')'];
            end
            if isempty(why)
                if isempty(got) || any(~isfinite(got))
                    why = 'not computed';
                elseif ~isempty(ck.rng)
                    if isscalar(got), got = [got got]; end
                    if got(1) >= ck.rng(1) && got(2) <= ck.rng(2), status = 'PASS'; else, status = 'FAIL'; end
                else
                    if abs(got - ck.expected) <= ck.tol, status = 'PASS'; else, status = 'FAIL'; end
                end
            end
        end
    end
    if ~isempty(ck.rng), tl = sprintf('range %g-%g', ck.rng); else, tl = sprintf('+-%.4g', ck.tol); end
    if numel(ck.expected) == 2, ex = sprintf('%g-%g', ck.expected); else, ex = sprintf('%g', ck.expected); end
    if isempty(got), gs = ''; elseif numel(got) == 2, gs = sprintf('%.4g-%.4g', got); else, gs = sprintf('%.4g', got); end
    if ~strcmp(status, 'SKIP'), why = ''; end
    rows{i} = struct('id', ck.id, 'analysis', ck.an, 'check', ck.what, 'expected', ex, 'tolerance', tl, 'got', gs, ...
                     'status', status, 'why_skipped', why, 'source', ck.src);
end
end

function kd_print_checks(rows)
fprintf('\n%-14s %-6s %-90s %-12s %-12s %-14s %s\n', 'id', 'status', 'check', 'expected', 'tolerance', 'got', '');
np = 0;  nf = 0;  ns = 0;
for i = 1:numel(rows)
    r = rows{i};
    c = r.check;  if numel(c) > 90, c = c(1:90); end
    fprintf('%-14s %-6s %-90s %-12s %-12s %-14s %s\n', r.id, r.status, c, r.expected, r.tolerance, r.got, r.why_skipped);
    np = np + strcmp(r.status, 'PASS');  nf = nf + strcmp(r.status, 'FAIL');  ns = ns + strcmp(r.status, 'SKIP');
end
fprintf('\nPASS %d   FAIL %d   SKIP %d\n', np, nf, ns);
end
