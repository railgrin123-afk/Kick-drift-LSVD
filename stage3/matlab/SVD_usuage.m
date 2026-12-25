%  kick_drift_stage3.m  --  the kick-drift script WITH Stage 2 and the fixed Stage 3 analyses
%  ======================================================================
%  WHAT STAGE 3 ADDS (everything new is a local function named kd3_*, at the end)
%    The fixed analyses of the review (CLAUDE_CODE_FIX_PROMPT.md, Fixes 1-4, the re-entry
%    cutoffs and the eight figures P1-P8), on MATLAB's own kicks (s2_kicks / randpot1d_four
%    of this file, the same draws as the main loop):
%      A1  fold brightness against stretch: every caustic of the exact centre lines; the
%          amount next to it on a SINGLE launched line (64 points per px), the thick band
%          and thin bands of 5 / 15 / 47 rows as second series. Main fit: ln(amount);
%          the excess fit ln(amount - 1) second, with the number of caustics it drops.
%      A2  strip width b = 2, 4, 8: excess ratios E(2)/E(8) etc., single line first.
%      A3  which folds become branches: the CAUSTIC is the unit; "inside a branch" = its
%          moment and strip (or a neighbouring strip) is in a branch region. Halfway S with
%          a floor (P7), never a logistic without one.
%      A4  where and when folds form: exact caustic counts (raw and 1-px cleaned); cusp
%          births only as a sensitivity check at isolation 0 / 2 / 5 / 10 px.
%      A5  branch decay over 60 cycles: the count of regions AND the share of material in
%          branches AND the excess brightness, thresholds 1.5 / 2 / 3.
%      A6a dependence of the stretching steps; A6b re-entry history at low cuts 1.5 / 2 / 3.
%      A7  do long-lived branches form early (birth cohorts, Kaplan-Meier, censoring at the end
%          of the run), and does low stretch at birth predict a long life within a cohort?
%          Thick band over all cycles; the single launched line over all cycles second.
%      A8  of the caustics inside branches, the share from S <= 2, 2-10, 10-100, > 100,
%          against the same share among all caustics (A3's unit and A3's "inside").
%      A9  the halfway S of P7 as a rank of the caustics' S, window by window.
%      A10 algebraic or exponential stretching: free flight alone stretches like N
%          (S_drift(N) = (sqrt(4 + (N Tau)^2) + N Tau) / 2), chaos like e^(lambda N). Per ray and
%          medium (annealed, quenched, cosine): growth-law class, shares below m * S_drift(N) (also
%          against chance: independent random matrices with the same kick slopes), the
%          finite-time exponents, fixed points of the frozen kick, and P7's branch chance against
%          ln(S / S_drift). Only with S3.A10_ONLY (run 5 below).
%      A11 does the stretch at which caustics stop forming branches (S*) move with birth time?
%          ln S*(t) = s0 + gamma ln S_drift(t) per birth window, with each window's own floor and
%          plateau: gamma = 0 (S* fixed) against gamma = 1 (S* moves like free flight), plus a
%          linear-t competitor, per-window S*, a seed bootstrap and leave-one-seed-out, and a
%          model-light alignment score. From the run files only; only with S3.A11_ONLY (run 6).
%          Status: untested; only static checks were run.
%      A12 what sets how long a branch stays visible: stretch at birth, birth time or S / S_drift?
%          Scored on seeds the fit never saw; the stretch with even odds of a long life; and the
%          value of S that best splits short from long lives, against S = 2, for every threshold
%          and strip width. Simulates its own bands (run 7).
%      A13 does a fold's brightness follow its stretch at birth or its stretch now? The fold alone
%          and what is counted in a strip. Simulates its own lines, with a smooth (cubic spline)
%          kick through the same pixel values, because a fold's curvature needs one (run 7).
%      P1-P8 the eight figures of the review, one panel per figure.
%    Our colours: kd3_palette and its helpers (copied at the very end), also used for the
%    colour edits of the main part (dot_cmap, cmap_blue_yellow, band_cmap, contours, ...).
%
%  HOW TO RUN (top of the file: RUN.*; Stage 3 settings: the S3 block below BANDFIG/STAGE2)
%    1  check run, minutes:   RUN.MAIN = false;  S3.CHECK_RUN = true;
%       annealed, seed 0, 20 cycles, tracers plus the red centre line; prints PASS/FAIL.
%    2  full Stage 3:         RUN.MAIN = false;  S3.CHECK_RUN = false;
%       S3.MODES x S3.SEEDS, CYCLES / CAUSTIC_CYCLES; one runs/<mode>_seed<k>.mat per run,
%       then stage3_results.mat, the checks table and every figure (PNG + .fig + CSV).
%    3  redraw only:          S3.REPLOT_ONLY = true;   (reads stage3_results.mat)
%    4  A7-A9 from saved runs: RUN.MAIN = false;  S3.CHECK_RUN = false;  S3.EXTRA_FROM_RUNS = true;
%       reads runs/<mode>_seed<k>.mat (no new simulation; the single line's maps are made
%       again from kicks checked against the file), adds A7-A9 and their checks to
%       stage3_results.mat and draws only the A7-A9 figures. A full run (2) includes A7-A9.
%    5  A10 alone:            RUN.MAIN = false;  S3.CHECK_RUN = false;  S3.EXTRA_FROM_RUNS = false;
%                             S3.A10_ONLY = true;
%       ln S of the tracer rays from runs/<mode>_seed<k>.mat where a full run saved it (tr.lnS),
%       else simulated from the same kicks (S3.A10_MODES x S3.A10_SEEDS; cosine: the first seed);
%       adds A10 and its checks to stage3_results.mat and draws only the A10 figures.
%       A full run (2) does not include A10.
%    6  A11 alone:  RUN.MAIN = false; RUN.STAGE3 = true; S3.CHECK_RUN = false;
%                   S3.EXTRA_FROM_RUNS = false; S3.A10_ONLY = false; S3.A11_ONLY = true;
%       reads runs/<mode>_seed<k>.mat only (no simulation, no new kicks; S3.A11_MODES x
%       S3.A11_SEEDS, modes without run files skipped with a note); fits, bootstrap, checks,
%       A11_fits.csv, A11_table.csv and only the A11 figures. A full run (2) does not include A11.
%       Status: untested; only static checks were run.
%    7  THE PAPER 1 TESTS:  RUN.MAIN = false; RUN.STAGE3 = true; S3.PAPER1 = true;
%       runs A10, A12, A13 and A11 one after the other (the six questions of the paper).
%       A11 reads runs/annealed_seed<k>.mat; missing ones are simulated first (S3.P1_MAKE_RUNS).
%       A12 or A13 alone: S3.PAPER1 = false; S3.A12_ONLY = true (or S3.A13_ONLY = true).
%       One small file per seed is kept (runs_a12, runs_a13): a stopped run goes on where it was.
%       Quick try first (not for the paper): S3.P1_JOBS = {'A12', 'A13'}; S3.A12_SEEDS = 5000:5009;
%       S3.A13_SEEDS = 5000:5009; S3.P1_MAKE_RUNS = false; S3.FOLDER = 'figures_stage3_quicktest';
%       Status: A12 and A13 were run in GNU Octave 8.4 and agree with separate Python code on seeds
%       200-201 and 300-339; they have not been run in MATLAB. Seeds 2000-2039 were never looked at.
%       Changed after that and only parsed, not run: the S_TRY verdict (kd3_a12_choice), the bars of
%       A12b, the titles of A12d and A12e, the following of a lone fold (kd3_a13_seed), and two added
%       controls: brightness at birth in A12 (kd3_a12_predict, A12f) and chance in A10
%       (kd3_a10_chance, A10h).
%    RUN.MAIN = true runs the stage-2 script first, exactly as before; Stage 3 then runs
%    after it (RUN.STAGE3). Stage 3 never reads the main run's results.
%    Output: S3.FOLDER (figures_stage3/) in the folder MATLAB is in.
%
%  STAGE 3 FIGURES (one panel per figure; S3.FIGS = 'all' or a list of prefixes)
%    P1a_weak_stretch_decay        P1b_decay_by_cutoff
%    P2a_comeback_heatmap          P2b_comeback_by_lean
%    P3a_kick_slope_and_folds      P3b_zoom                     P3c_slope_before_folding
%    P4a_caustic_count             P4b_growth_by_band_seed
%    P5a_branch_births             P5b_caustics_in_branch
%    P6a_quarters_lnS              P6b_least_minus_most_lnS     P6c_quarters_r
%    P6d_least_minus_most_r        P6e_least_over_most
%    P7a_band_thresholds           P7b_line_widths              P7c_halfway_table
%    P7d_band_rows                 P7e_peak_definition
%    P8a_single_line               P8b_band                     P8c_edge_positions
%    A1a_brightness_vs_lnS         A1b_brightness_vs_r          A1c_slopes_by_source
%    A2a_width_ratios              A2b_ratio_by_time
%    A4a_births_by_isolation       A4b_births_per_length        A4c_first_birth
%    A4d_exact_vs_sampled
%    A5a_count                     A5b_material_share           A5c_excess
%    A5d_low_share                 A5e_lattice_and_lognormal    A5f_rates_by_window
%    A6a1_median_S                 A6a2_lag_correlation         A6a3_next_step
%    A6a4_share_real_vs_copy
%    A6b1_comeback_by_S            A6b2_lean_by_group           A6b3_comeback_by_lean
%    A6b4_history_ratios           A6b5_cuts_just_left          A6b6_cuts_many_cycles
%    A6b7_cuts_came_back
%    A7a_life_vs_birth             A7b_survival_by_cohort       A7c_long_chance_by_cohort
%    A7d_long_share_by_cohort      A7e_life_vs_birth_stretch    A7f_by_threshold
%    A7g_merging_check             A7h_life_vs_peak
%    A8a_branch_caustics_by_S      A8b_all_caustics_by_S        A8c_enrichment
%    A8d_by_definition
%    A9a_halfway_by_window         A9b_rank_by_window
%    A10a_<mode>_semilog           A10b_<mode>_loglog           A10c_below_free_flight
%    A10d_<mode>_ftle              A10e_class_shares            A10f_<mode>_class_map
%    A10g_branch_chance_vs_free_flight                          A10h_below_free_flight_vs_chance
%    (A10 figures are drawn only by S3.A10_ONLY, run 5; S3.REPLOT_ONLY does not redraw them.)
%    A11a_<mode>_raw               A11b_<mode>_drift            A11c_<mode>_Sstar
%    A11d_gamma_by_definition
%    (A11 figures are drawn only by S3.A11_ONLY, run 6; S3.REPLOT_ONLY does not redraw them.)
%    A12a_<mode>_life_vs_stretch   A12b_<mode>_same_stretch_other_time
%    A12c_<mode>_best_predictor    A12d_<mode>_even_odds_stretch  A12e_<mode>_choice_of_S
%    A12f_<mode>_equal_brightness
%    A13a_fold_alone_by_age        A13b_counted_by_age          A13c_birth_minus_now
%    (A3 is drawn as P5-P7.)
%  ----------------------------------------------------------------------
%  (the stage-2 header, unchanged:)
%  kick_drift_stage2.m  --  the kick-drift script WITH the stage-2 analyses
%  ----------------------------------------------------------------------
%  This is "Kick-drift LSVD" (everything in it unchanged) plus a STAGE 2
%  block that runs after the main run and answers:
%    1  Does the past matter?   1A checkpoint / resume and the wrong way
%       (M reset at cycle 10); 1B memory test (Mantel-Haenszel); 1C does the
%       start cycle matter; 1D seeds and a shifted tracer grid.
%    2  Low stretch without the number 2: 2A P(S <= s) for 40 thresholds;
%       2B relative threshold (quantiles), persistence, branch link;
%       2C the S* = xi/w hypothesis.
%    3  Orientation: 3A theta_now / phi_launch (checked against svd);
%       3B brightness 1/|a| vs S and orientation; 3C re-entry vs
%       orientation; 3D the picture coloured by orientation.
%    4  4A stretch kick by kick; 4B stretch at and around the cusps of the
%       band centre lines (tracked EXACTLY as affine pieces).
%  Settings: STAGE2.* below the BANDFIG settings. One run of this script
%  covers STAGE2.SEEDS (the kicks of every seed are re-drawn from MATLAB's
%  own stream; this run's seed is checked against its own kicks) for this
%  KICK_MODE. Run it once per mode; the cross-mode figures use every mode
%  whose stage2_<mode>.mat is in the same folder.
%  Output: figures_stage2/<mode>/ and figures_stage2/all_modes/ (PNG, in the
%  folder the run starts in), data stage2_<mode>.mat next to
%  full_cycle_data_<mode>.mat. PASS/FAIL checks and run time per part are
%  printed at the end.
%  ----------------------------------------------------------------------
%  kick_drift_plus_Smap_each_cycle_separate.m
%  ----------------------------------------------------------------------
%  WHAT YOU WANT NOW (FINAL):
%   For EVERY cycle, show:
%     (1) BEFORE
%     (2) AFTER KICK
%     (3) AFTER DRIFT
%     (4) BIG FIGURE: ONLY low-stretch DOTS (S <= 2, oranges) for that cycle
%     (5) BIG FIGURE: "S magnitude vs where we started"
%         -> heatmap of S(x0,y0) + colorbar + (optional) contour line S=2
%
%  CORE MATH:
%   • NO stable/unstable anymore.
%   • Compute Nwin-step monodromy M (exact, chain rule).
%   • Stretch metric: S = sigma_max(M) = largest singular value.
%   • Criterion: S > 2  -> stretched
%               S <= 2 -> low-stretch (tube/disk survives over the window)
%
%  IMPORTANT DISPLAY CHOICE:
%   • Contour *lines* alone look like squiggles (level sets).
%   • To see magnitude, we plot a filled heatmap (imagesc) + colorbar,
%     and optionally overlay only ONE contour: S = 2.
% ========================================================================

clear;
RUN.MAIN   = false;     % the stage-2 script, as before
RUN.STAGE3 = true;      % the new analyses (they do not need the main run)
STYLE.BRIGHT_MAP = 'blues';   % brightness maps: 'blues' (as the drafts) or 'magma'
kd3_style(STYLE);
C = kd3_palette();     % the colours of every figure (kd3_palette at the end of the file)
clc;

% -------------------- KICK MODE --------------------
% annealed : a fresh random kick every cycle (the original behaviour)
% quenched : ONE random kick, drawn once and frozen for every cycle -- a
%            time-independent map, so any regular structure can persist
% cosine   : the textbook standard map, kick = A*sin(2*pi*x/cols)
%
% Comparing modes: the number that sets the stretching is the local
% standard-map parameter a = Tau*f'(x), the off-diagonal of the step
% Jacobian -- not kappa = K*Tau, which is a displacement scale. Measured
% rms(a) is 0.3704 for the annealed kick (the zeroed DC bin carries 8.9% of
% its spectral weight, which raises the rms slope 4.7% above the continuous
% value 0.3536) and K_STD/sqrt(2) for the cosine. So K_STD = 0.50 matches the
% annealed stretching to within 5%, and K_STD = 0.524 matches it exactly,
% even though kappa_eff reads 152.8 against 24. a_rms is saved per cycle.
KICK_MODE = 'annealed';   % 'annealed' | 'quenched' | 'cosine'
K_STD     = 0.50;         % cosine mode only: textbook standard-map K
KICK_MODE = validatestring(KICK_MODE, {'annealed','quenched','cosine'});

% Each mode draws into its own block of figure numbers, so all three sets
% can be open at once in one MATLAB session.
switch KICK_MODE
    case 'annealed', FIG_OFFSET = 0;
    case 'quenched', FIG_OFFSET = 20000;
    case 'cosine',   FIG_OFFSET = 40000;
end

% The offsets alone cannot keep the other modes open: this script used to
% start with `close all`, which shut every mode's windows before drawing a
% single figure. Now only THIS mode's block is closed. Memory: a run holds
% several full-frame images in its figures (a 1920x1920 RGB double is 88 MB
% of CData), so three modes open together can add roughly 1 GB; set this
% false to get the old close-everything behaviour.
KEEP_OTHER_MODE_FIGS = true;
if KEEP_OTHER_MODE_FIGS
    figs_ = findobj(groot, 'Type', 'figure');
    for h_ = reshape(figs_, 1, [])
        n_ = h_.Number;
        if ~isempty(n_) && n_ >= FIG_OFFSET && n_ < FIG_OFFSET + 20000
            close(h_);
        end
    end
    clear figs_ h_ n_
else
    close all;
end

randomSeed = 0;
rng(randomSeed,'twister');

%% ---------- A) make the initial image (dotted grid + 3 bands) ----------
n = 40;
f = figure('Units','inches','Position',[1 1 12 12],'Color','w');
ax = axes('Parent', f);

[Xp,Yp] = meshgrid(0:n+1, 0:n+1);
plot(ax, Xp, Yp, 'ko', 'MarkerSize', 4, 'MarkerFaceColor', 'k', 'LineStyle', 'none');
hold(ax,'on');

axis(ax,'equal'); xlim(ax,[0 n+1]); ylim(ax,[0 n+1]); axis(ax,'off');

rectangle(ax, 'Position', [0, n/2 + 2.5,  n+1, 1], 'FaceColor','r', 'EdgeColor','none');
rectangle(ax, 'Position', [0, n/2 - 0.5,  n+1, 1], 'FaceColor','g', 'EdgeColor','none');
rectangle(ax, 'Position', [0, n/2 - 3.5,  n+1, 1], 'FaceColor','b', 'EdgeColor','none');

set(ax,'Units','normalized','Position',[0 0 1 1],'LooseInset',[0 0 0 0]);
exportgraphics(f, 'init_image.png', 'Resolution', 160);
close(f);

%% ---------- B) Kick–drift simulation + S-map ----------
img0 = im2double(imread('init_image.png'));
if max(img0(:))>1.5, img0 = img0/255; end
if size(img0,3)==1, img0 = cat(3,img0,img0,img0); end
if size(img0,3)==4, img0 = img0(:,:,1:3); end

[rows, cols, ~] = size(img0);
% ---- frame size: every pixel setting and the BANDFIG checks assume NFRAME ----
% MATLAB shrinks the 12-inch starting figure on small screens, so
% init_image.png can come out at e.g. 1726 px. Resample (nearest pixel) back
% to the full frame. At NFRAME x NFRAME this does nothing.
NFRAME = 1920;
if rows ~= NFRAME || cols ~= NFRAME
    warning('init_image.png is %dx%d; resampling to %dx%d.', rows, cols, NFRAME, NFRAME);
    ri = round(linspace(1, rows, NFRAME)); ci = round(linspace(1, cols, NFRAME));
    img0 = img0(ri, ci, :); [rows, cols, ~] = size(img0);
end
if mod(rows,2), img0 = img0(2:end,:,:); end
if mod(cols,2), img0 = img0(:,2:end,:); end
[rows, cols, ~] = size(img0);

% -------------------- dynamics parameters --------------------
cycles = 25;
row0   = rows/2;
lc     = 0.05;
K0     = 0.025;
Tau0   = 0.5;
Lx=1.0; Lp=1.0;

% ---- physical <-> pixel conversion ----
% The image is a picture of phase space: row y carries momentum p, column x
% carries position X, with
%     y = row0 + p*rows/Lp        X = x*Lx/cols
% Substituting those into the physical map
%     kick   p' = p + K0*u(X)
%     drift  X' = X + Tau0*p'
% gives the pixel map used by ForwardFullStep:
%     K   = K0*rows/Lp                 (momentum -> rows)
%     Tau = Tau0*Lp*cols/(Lx*rows)     (momentum -> columns, per drift step)
%
% Tau previously read (Tau0*Lx*rows)/(cols*Lp) -- both the Lx/Lp and the
% rows/cols ratios inverted. Because K*Tau is the ONLY combination the
% dynamics depends on (put eta = Tau*(y-row0) and the map becomes the
% standard map  eta' = eta + K*Tau*u(x),  x' = x + eta'), that error made
% the physics scale as rows^2/(cols*Lp^2) when it must not depend on rows or
% Lp at all -- those are display and normalisation choices. The corrected
% form gives K*Tau = K0*Tau0*cols/Lx, with rows and Lp cancelling exactly.
%
% At the settings this script ships with (square 1920x1920 image, Lx=Lp=1)
% both forms evaluate to Tau=0.5, so this changes no existing result; it is
% a trap that springs the moment the image is non-square or Lx/Lp move off 1.
K   = K0/Lp * rows;
Tau = (Tau0*Lp*cols)/(Lx*rows);

% The dynamics depends on exactly two dimensionless numbers. Neither may
% contain rows, cols, Lp or the export resolution; if a result moves when
% those change, something is still mis-converted.
kappa   = K0*Tau0*cols/Lx;    % = K*Tau, the standard-map parameter
epsilon = K0*Tau0/(Lx*lc);    % shear injected per kick / drift's own shear
assert(abs(K*Tau - kappa) < 1e-9*max(1,kappa), ...
       'K*Tau (%.6g) disagrees with kappa (%.6g): unit conversion is inconsistent.', ...
       K*Tau, kappa);
fprintf('Dynamics: kappa = K*Tau = %.4f | epsilon = K0*Tau0/(Lx*lc) = %.4f\n', ...
        kappa, epsilon);

% kappa is the coefficient of the kick SHAPE in eta' = eta + kappa*u(x). The
% shape is normalised differently per mode -- unit STD for the random kick,
% unit AMPLITUDE for sin(2*pi*x/cols) -- so kappa_eff is the right number for
% each mode on its own terms but not a cross-mode measure of kick strength.
% For that, use a_rms (see KICK MODE at the top).
%
% The assert above stays on in every mode. It checks the unit conversion of K
% and Tau, which does not depend on the mode, so it cannot misfire in cosine
% mode -- and cosine mode still depends on Tau, in both the kick amplitude and
% the drift. What changes per mode is which number describes the kick, and
% that is kappa_eff.
switch KICK_MODE
    case 'cosine', kappa_eff = K_STD*cols/(2*pi);
    otherwise,     kappa_eff = K0*Tau0*cols/Lx;
end
if strcmp(KICK_MODE, 'cosine')
    fprintf(['Kick mode: cosine | K_STD = %.4f | kappa_eff = K_STD*cols/(2*pi) ' ...
             '= %.4f  (K0 does not enter this mode)\n'], K_STD, kappa_eff);
else
    fprintf('Kick mode: %s | kappa_eff = %.4f\n', KICK_MODE, kappa_eff);
end
% Pure drift alone (u=0) has M_N = [[1, N*Tau],[0,1]] and sigma_max =
% (b+sqrt(b^2+4))/2 with b = N*Tau, which reaches 2 at b = 1.5 exactly. With
% Tau=0.5 that is cycle 3, so with S_THR=2 nothing can stay "low-stretch"
% past cycle 3 unless the kick partially cancels the drift shear -- worth
% remembering when reading the decay fit, whose window starts there.
fprintf('Pure-drift sigma_max reaches %.2f at N = %.2f cycles (b = N*Tau = 1.5).\n', ...
        2.0, 1.5/Tau);

xgrid = linspace(-0.5, 0.5, cols);
c_x   = exp(-(xgrid.^2)/(lc^2));
cf_x  = randpot1d_getFFT(c_x);

% history
n_frames = 0;   % frame counter (frames themselves are not retained)
dp_x_hist = {};

% -------------------- display toggles --------------------
SHOW_PANELS_EACH_CYCLE = true;
SHOW_LOW_STRETCH_DOTS  = true;

% "S magnitude vs start" plot per cycle
SHOW_S_FIELD_FIG       = true;

% overlay S field on the dot figure (semi-transparent)
OVERLAY_S_FIELD_ON_DOTS = true;

% purple overlay (was magenta): material that dropped from S > S_THR to S <= S_THR
% Banded probe dots scattered over the whole-frame S-field composite
% (fig 4000). Off: at these densities they cover the S-field they are drawn
% on without adding anything it does not already show. The probes are still
% computed and still saved to cycleData; this only stops them being painted
% over fig 4000.
SHOW_DOTS_ON_S_FIELD = false;

SHOW_Y2B_MAGENTA = true;
SParams.TRANS_ALPHA = 0.45;    % transparency for the purple overlay

% MEMORY: with KEEP_FIGS_PER_CYCLE=false every cycle REUSES one window per
% figure kind, so the session holds ~6 figures instead of 6*cycles. Each
% figure retains its image CData (~1920x1920 RGB is tens of MB), so keeping
% one per cycle is what exhausts memory on longer runs. Set true only for
% short runs where you want every cycle side by side.
KEEP_FIGS_PER_CYCLE = false;

% -------------------- CHECKPOINT / RESUME --------------------
% A checkpoint holds everything the cycle loop carries from one cycle to the
% next: every tracked parcel with its monodromy (tracers, launched lines, band
% material, centre lines), the kick history, the random-number state, the
% iterated picture and every accumulator -- the whole workspace except figure
% handles and the cycleData file object. The per-cycle fields already written
% to full_cycle_data_<mode>.mat are copied alongside it. So a run continued
% from a checkpoint is the same run, bit for bit, as one run straight through.
%   CHECKPOINT.EVERY = k   write checkpoint_<MODE_TAG>_cycleNN.mat after every
%                          k-th cycle (0 = never), plus
%                          checkpoint_<MODE_TAG>_cycleNN_results.mat (the copy)
%   CHECKPOINT.KEEP  = n   keep only the n most recent checkpoints (Inf = all).
%                          Each results copy is the full preallocated .mat file,
%                          1-2 GB at 60 cycles, so keeping all of them adds up.
%   RESUME_FROM = 'checkpoint_annealed_cycle10.mat'   continue that run from
%                          the next cycle to its own `cycles` (set `cycles` and
%                          KICK_MODE as in that run; anything else is checked).
% Writing checkpoints changes no number: it only saves.
CHECKPOINT.EVERY = 5;
CHECKPOINT.KEEP  = 1;
RESUME_FROM      = '';

% -------------------- S-map params --------------------
SParams.Nwin      = 25;        % target window length; early cycles auto smaller
SParams.PITCH_YX  = [12 12];   % probe lattice spacing
SParams.JITTER_FR = 0.8;       % jitter as fraction of pitch

% No longer read. The monodromy is built as a product of per-step Jacobians
% whose determinants are identically 1, so det M = 1 by construction and the
% probe guard tests isfinite(M) instead. Recomputing det from the stored M
% would only measure float64 cancellation: median |det-1| is ~1e-15 at N=12,
% but on the most-stretched points at N=40 it reaches 1.6e-2 -- past this
% tolerance -- while S there is exact to 0.0000%, so the test would discard
% good measurements for a rounding artefact.
%
% Under the old finite-difference monodromy it rejected 0.7% of probes at
% N=12, 17.6% at N=25 and 39.5% at N=40, all of it cancellation and none of
% it a property of the dynamics.
SParams.DET_TOL = 5e-3;        % UNUSED (see above); kept so saved metadata stays comparable
% -------------------- low-stretch rule (S_RULE) --------------------
% 'fixed': low-stretch = S <= S_THR_FIXED (2.0, the criterion used so far).
% 'drift': low-stretch = S <= S_drift(N), the stretch of free flight (every
%          kick slope zero, pure drift) over the same N cycles that S covers:
%          S_drift(N) = (sqrt(4 + (N*Tau)^2) + N*Tau)/2 = largest singular
%          value of [1 N*Tau; 0 1]; at Tau = 0.5 it is 2.00 at N = 3, 5.19 at
%          N = 10 and 6.65 at N = 13.
%          The S-field, its blobs, the dots and the purple overlay measure S
%          over the window Nw = min(Nwin, cycle), so they use S_drift(Nw); the
%          hazard tracers, the launched lines (Parts 1, 2, 4) and the BANDFIG
%          bands measure S from cycle 0, so they use S_drift(cycle).
% SParams.S_THR is set again at the start of every cycle (s_rule_thr, end of
% file); S_THR_hist keeps the S-field threshold of every cycle and is saved
% with the run. A 'drift' run puts '_Sdrift' after the mode in every file name
% (RUN_TAG), so the two rules never overwrite each other. Stage 2 and Stage 3
% do not read this setting. Do not resume a checkpoint across rules.
SParams.S_RULE      = 'fixed';     % 'fixed' | 'drift'
SParams.S_THR_FIXED = 2.0;         % the 'fixed' threshold
SParams.S_THR       = SParams.S_THR_FIXED;   % this cycle's threshold (set in the loop)
SParams.S_RULE = validatestring(SParams.S_RULE, {'fixed', 'drift'});
if strcmp(SParams.S_RULE, 'drift')
    RULE_SFX     = '_Sdrift';
    S_RULE_TXT   = 'S \leq S_{drift}(N_w)';          % titles and legends (TeX)
    S_RULE_PLAIN = 'S <= S_drift(Nw)';                % text files
else
    RULE_SFX     = '';
    S_RULE_TXT   = sprintf('S \\leq %.2f', SParams.S_THR_FIXED);
    S_RULE_PLAIN = sprintf('S <= %.2f', SParams.S_THR_FIXED);
end
RUN_TAG = [char(KICK_MODE) RULE_SFX];   % file-name tag: the mode, plus the rule when 'drift'

% -------------------- both rules side by side (RULE_CMP) --------------------
% Independent of S_RULE: every cycle the SAME S-field is judged by both rules
% and drawn on the kick-drift image, left S <= S_THR_FIXED, right
% S <= S_drift(Nw) (teal = low-stretch, yellow = stretched, orange line = the
% threshold; titles: low-stretch share of the frame and blob count). Saved as
% rule_compare_<mode>_cycle_NN.fig. After the run, fig 6460 plots the share and
% the blob count of both rules against cycle, a table is printed, and the
% numbers are saved as rule_cmp in the results file.
RULE_CMP.ENABLE = true;
RULE_CMP.ALPHA  = 0.40;                 % tint over the kick-drift image
RULE_CMP.TEAL   = [33 161 168] / 255;   % low-stretch
RULE_CMP.YELLOW = [242 212 58] / 255;   % stretched

% dots deposited at START (because you want S vs where we started)
SParams.DEPOSIT_AT_FINAL = true;

% -------- S-field (magnitude map) settings (this makes the contour plot clean) -----
% FIELD_STEP sets the lattice S is measured on; cost scales as step^-2.
% 1 measures every pixel, so nothing about the S-field is reconstructed: the
% measured field and the displayed field become the same object, blobs are
% resolved exactly, and there is no sampling error left to argue about. It is
% affordable now only because the sweep is vectorised and the monodromy is
% closed form; under the old scalar loop with an svd per point this setting
% was ~3.7M function calls per cycle.
%
% Above 1, step is a PRECISION knob and not an accuracy one -- the lattice
% fraction is unbiased at every step tested (see Sfield_snapshot). Over 40
% kick realisations the per-run scatter about that run's own 1 px truth was
%     step 2: 0.0002    step 8: 0.0015    step 32: 0.0110
%     step 4: 0.0005    step 16: 0.0042
% against a fraction of ~0.056, i.e. +-0.9% relative at step 4, +-2.7% at
% step 8, +-20% at step 32. Raise it to 2 or 4 if a run is tight on time; the
% headline number barely moves, and only the smallest components are lost.
SParams.FIELD_STEP        = 1;     % 1 = measure every pixel, no reconstruction
% Smoothing is a DISPLAY choice and is applied in log S, to the display copy
% only -- never to the values that get thresholded or counted. 0 disables it.
% It was 1.0 and was applied, in linear S, to the field that everything was
% measured from, which alone deleted 83% of the low-stretch cells.
SParams.FIELD_SMOOTH_SIG  = 0;     % display-only smoothing, in "grid cells", on log S
SParams.FIELD_ALPHA       = 0.28;  % transparency when overlaying on the image
SParams.S_CLIP_MAX        = 15;    % color scale upper cap for display (logarithmic, so high S compressed)

% Contours: to avoid spaghetti, default is ONLY the threshold contour S=2
SParams.SHOW_ONLY_THR_CONTOUR = true;

% -------------------- HAZARD TRACER --------------------
% A lattice of fixed INITIAL conditions carrying its own running monodromy,
% advanced one step per cycle. It exists to answer a question the area series
% cannot: of the material that was low-stretch at N-1, how much leaves by N?
%
% The naive hazard h(N) = 1 - f(N)/f(N-1) is only that conditional rate if
% {S_N <= S_THR} is NESTED in N. It is not. sigma_max(M_N) is not monotone in
% N for a symplectic map -- rotation can undo stretching -- and measured on
% this system, material RE-ENTERS the low-stretch set at a rate rising from
% 2% of it at N=2 to 26% at N=12. The two disagree badly, and in the
% direction that matters:
%
%   N     f(N)    1 - f/f_prev    true P(out|in)    re-entrants
%   2   0.5929       0.361            0.375            2.2%
%   6   0.1899       0.192            0.342           18.6%
%   9   0.0988       0.132            0.345           24.6%
%  12   0.0519       0.187            0.398           26.0%
%
% The naive curve falls from 0.36 to ~0.19 and reads as a DECLINING hazard,
% which would be evidence of a hardy subpopulation. The true conditional
% dropout is flat at ~0.38, which is memoryless. Net decline is smaller than
% gross dropout because re-entrants keep refilling the set, so the naive
% formula answers the annealed-vs-quenched question backwards. Both are
% plotted; the gross rate is the one carrying the physics.
%
% Cost is one map step per cycle over the lattice -- the running monodromy
% means it never re-integrates history -- so this is negligible next to the
% S-field sweep.
% This lattice is the LAGRANGIAN field. It is seeded once on a regular grid of
% initial conditions and accumulated forward, so S is indexed by SEED position
% and the same array element means the same parcel at every cycle. Stored as
% cycleData.S_start and overlaid on img0.
%
% It does NOT replace Sfield_snapshot, and neither can be derived from the
% other. The Lagrangian sweep does carry each parcel's final position, so the
% Eulerian field is in principle "that data re-addressed" -- but those final
% positions are a scattered filamentary cloud, and resampling a scattered
% cloud onto a regular grid means interpolating, which is exactly the pipeline
% that was deleting 85% of the low-stretch set. Getting a regular grid of
% CURRENT positions without interpolating requires starting on that grid and
% integrating backward. So: both, always.
%
%   S_start   seed position    overlay img0         same-parcel statistics
%   S_now     final position   overlay stage2_img   where the material is now
%
% What actually needs S_start is narrower than it looks. Measured on a 960^2
% seed lattice over 12 cycles and 5 kick realisations, the two framings agree
% on the low-stretch AREA FRACTION to within 0.0062 worst case for annealed
% kicks (see the cross-check in the loop for why that holds there but not in
% every mode) -- and their coherence lengths converge
% (74.1 vs 65.2 px at N=1, 17.0 vs 17.7 px at N=12). So the survival curve and
% xi do not need it. What genuinely does is the HAZARD, which asks whether the
% SAME parcel left the low-stretch set, a question no Eulerian field can
% answer because a fixed pixel holds different material each cycle.
%
% Memory: 6 state arrays plus one stored field per cycle. At STEP = 2 that is
% ~44 MB of state and ~44 MB of storage for 12 cycles. STEP = 1 is exact but
% costs 177 MB + 177 MB, which this script has historically not had spare.
LAG.ENABLE = true;
LAG.STEP   = 2;    % seed lattice spacing in px (2 -> 960x960 parcels)

% -------------------- COHERENCE LENGTH --------------------
% xi(N): the separation at which the spatial autocorrelation of log S falls to
% 1/e. Measured radially and along each axis, so the anisotropy is visible --
% that is the filamentation signal area alone cannot show. On this system xi
% falls from ~45 px at N=1 to ~17 px at N=12 while the field goes from
% elongated along y (xi_x/xi_y = 0.49) to near isotropic (1.07).
%
% The correlation is close to exponential over the first 1/e of decay
% (measured R^2 0.80-0.999, typically >0.96), so the fitted decay constant is
% reported alongside the crossing; the crossing is the headline because it
% needs no fit. R^2 is reported so a cycle where the exponential is a poor
% description is visible rather than silent.
XI.ENABLE   = true;
XI.MAX_LAG  = 128;   % largest separation examined, px
% A structured map is organised on the scale of its resonance islands, not
% of filaments: measured for cosine at K_STD = 0.5, xi is ~200-300 px and does
% NOT shrink with N (300 px at N=4, 268 px at N=12, against 75 -> 17 px for
% annealed). At 128 px the 1/e crossing is never reached, xi comes back NaN,
% and every error bar built from it goes with it. So the structured modes
% search further. Annealed keeps 128: its xi never exceeds ~75 px, but its
% cycle-1 exponential fit runs out to 2*xi = 148 px and is capped at 128, so
% widening the search there would change xi_R2 and break bit-identity.
% Caveat at these scales: x is exactly periodic, so xi_x is exact, but y has
% period cols/Tau = 3840 px and the FFT wraps it at 1920, so xi_y and the
% radial xi pick up seam pairs (~d/1920 of them at lag d) and read somewhat low.
if ~strcmp(KICK_MODE, 'annealed')
    XI.MAX_LAG = 480;
end

% ============ MANIFOLDS, CROSSING AGES, DISTRIBUTION OF S (Parts 1, 2, 4) ============
% The multi-seed versions of these analyses are in python/ (kd_engine.py);
% this is the same arithmetic for a single group run. Everything here only
% READS the run. It draws no random numbers from the run's stream (the i.i.d.
% model in 4D saves the generator state and restores it), changes no
% existing variable or figure, and writes only new cycleData fields named
% an_*. Every existing number and figure is therefore bit-identical with
% AN.ENABLE on or off. New figures are 10110-10450 inside this mode's
% FIG_OFFSET block and are saved with the other summary figures.
%
% Conventions: S = sigma_max(M) in closed form, S_THR = SParams.S_THR,
% M = [a b; c d] with rows (x, y), J = [1+Tau*fp, Tau; fp, 1].
AN.ENABLE      = true;
LINE.ROWS      = [row0 - rows/8, row0, row0 + rows/8];  % launched lines of rays (y0)
LINE.DENS      = 8;       % parcels per px along each line, spanning all x
LINE.BIN       = 4;       % px per bin of the projected density rho(x,N)
LINE.SNAP_N    = [5 10 20 40 60];   % phase-plane snapshots of the row0 line
LINE.CHK_DENS  = 512;     % dense row0 line for the 1/|a| vs histogram check
LINE.EXACT_MAX = 4e6;     % piece budget of the exact caustic count (memory ~ 1 GB)
BANDP.BIN      = 4;       % px per bin of the band projections (1B)
BRANCH.FRAC    = 0.10;    % 1C: branches = top 10% of x bins of rho
AGE.MIN_RISK   = 200;     % hazards with fewer parcels at risk are hidden
SDIST.EDGES    = 0:0.05:13;                        % log10 S bins, plus an overflow count
SDIST.S_LIST   = [1.25 1.5 2 3 5 10 20 50 100 1e3 1e4 1e6];
SDIST.QUANTS   = [0.01 0.10 0.25 0.50 0.75 0.90 0.99];
SDIST.BANDS    = [2 5 10 100 1e4];                 % <=2, 2-5, 5-10, 10-100, 100-1e4, >1e4
SDIST.METRIC_F = [0.5 2 4];                        % y -> f*y, i.e. S of D*M/D, D = diag(1,f)
SDIST.FIT_NMIN = 20;                               % 4C fit window N = 20..cycles
IID.ENABLE     = true;    % i.i.d. random-matrix model (4D), run after the loop
IID.SEED       = 12345;   % its own stream; the run's generator state is restored
IID.NKICKS     = 500;     % fresh kicks pooled for the distribution of fp
IID.NSAMP      = 1e7;     % parcels (in chunks of IID.CHUNK)
IID.CHUNK      = 1e6;
IID.NMAX       = 60;

% ============ BANDS: where the red, green and blue material goes (BANDFIG) ============
% Follows the material of the three coloured bands of the starting picture
% forward and draws where it piles up and where it folds. Everything here
% only READS the run: it uses each cycle's dp_x, img0 and the S-field already
% measured, draws no random numbers, and changes no existing variable,
% number or figure. Its figures are PNG only, saved_band_figures/<MODE_TAG>/.
%
% One band at a time:
%   amount(x)   how much of the band lies in each BIN-px-wide vertical strip,
%               divided by the amount there at cycle 0. 1 = evenly spread; the
%               average over x is exactly 1 at every cycle (x is periodic, so
%               nothing is lost). amount_low counts only the material with
%               S <= S_THR, over the same cycle-0 denominator.
%   caustic     a point of the band's centre line where a = M(1,1) = dx_N/dx_0
%               changes sign between neighbouring points: the line is exactly
%               vertical there and its projection onto x folds.
%   cusp        the birth of a pair of caustics. During a drift
%               a(t) = a + t*Tau*c is linear in t (the kick leaves a alone),
%               so the moment a stretch of the line first reaches a = 0 is
%               found exactly; the cusp is at cycle (N-1)+t.
%   branch      a connected region (8-connectivity, x periodic) of the
%               fine-time map where amount >= BRANCH.THR, lasting at least
%               BRANCH.MINLIFE cycles.
BANDFIG.ENABLE       = true;
BANDFIG.CYCLES       = 'all';    % per-cycle figures A and B: 'all', or a list such as [1:5 8 10 13 20 30 40 60]
BANDFIG.BIN          = 4;        % px per vertical strip of amount(x)
BANDFIG.DX           = 0.5;      % band material: a point every DX px in x, across the whole width ...
BANDFIG.DY           = 1;        % ... and every DY px in y, across the band's rows
BANDFIG.LINE_DENS    = 32;       % centre-line points per px (caustics and cusps only)
BANDFIG.MERGE_PX     = 0.5;      % sign changes of a closer than this (launch px) are one caustic
BANDFIG.NSUB         = 20;       % in-between moments per cycle in the branch maps
BANDFIG.ROWCAUS_UPTO = 3;        % caustics on EVERY material row are kept for cycles 1..this (checks)
BANDFIG.FADE         = 0.35;     % fig B: the other two bands are drawn at this strength
BANDFIG.PILE_THR     = 2;        % fig B: strips with amount >= this are shaded cyan
BANDFIG.DIP_THR      = 0.25;     % fig B: strips with amount <= this are shaded orange
BANDFIG.AMT_YLIM     = [0.05 60];
BANDFIG.MAP_CLIM     = [0.05 50];
BANDFIG.DPI_CYCLE    = 150;
BANDFIG.DPI_SUMMARY  = 300;
BANDFIG.FOLDER       = 'saved_band_figures';
BRANCH.THR           = 2;        % branch: amount >= THR ...
BRANCH.MINLIFE       = 1;        % ... for at least MINLIFE cycles
BRANCH.THR_LIST      = [1.5 2 3];  % the branch statistics are repeated at these thresholds
if ~exist('MODE_TAG', 'var'), MODE_TAG = RUN_TAG; end   % RUN_TAG: mode (+ '_Sdrift')
BANDFIG.FILE_SFX = RULE_SFX;     % other modes' saved runs are read with the same rule
if strcmp(SParams.S_RULE, 'drift'), BANDFIG.S_RULE_TXT = S_RULE_PLAIN; end

% ============ STAGE 2 (see the top of this file) ============
% Only READS the run; draws its own random numbers (each seed's kicks, the
% 300 parcels of Part 4A, a few fixed subsamples, the fresh-kick diagnostic)
% after saving this run's random-number state, and restores it at the end.
STAGE2.ENABLE       = false;    % Stage 2 does not use S_RULE; true runs it (slow)
STAGE2.CYCLES       = 30;            % stage-2 length (independent of `cycles`)
STAGE2.SEEDS        = 0:4;           % random seeds analysed (randomSeed's kicks are checked)
STAGE2.TRACER_STEP  = 4;             % px: 480 x 480 = 230,400 parcels (+ the same grid shifted by half)
STAGE2.NSUB         = BANDFIG.NSUB;  % in-between moments per cycle, branch maps
STAGE2.BIN          = BANDFIG.BIN;   % px per strip of amount(x)
STAGE2.MERGE_PX     = 0.5;           % cusp bookkeeping, px of CURRENT arc length
STAGE2.MEM_N        = [5 10 15 20];  % Part 1B cycles
STAGE2.SNAP_N       = [3 5 10 15 20];  % cycles whose positions / band states are kept
STAGE2.S_GRID       = logspace(log10(1.1), 4, 40);   % Part 2A thresholds
STAGE2.Q_LIST       = [0.01 0.05 0.10];              % Part 2B quantiles
STAGE2.LOGS_EDGES   = 0:0.05:12;     % log10 S bins of centre-line material (Part 4B)
STAGE2.PROFILE_U    = -40:40;        % launch px around a cusp (Part 4B iv)
STAGE2.PROFILE_LAGS = [0 1 2 4];     % cycles after the cusp
STAGE2.PROFILE_MAX  = 2500;          % cusps per line with a profile (then an even 20% sample)
STAGE2.N_PICK       = 300;           % Part 4A
STAGE2.PICK_SEED    = 12345;
STAGE2.FRESH_KICKS  = 64;            % diagnostic: next step averaged over fresh kicks
STAGE2.FRESH_SEED   = 999;
STAGE2.REENTRY_REF  = [0.04 0.25 0.31 0.30 0.21 0.12];  % random-matrix model, annealed, N = 8
STAGE2.FOLDER       = 'figures_stage2';
STAGE2.DPI          = 150;

% ---- DOT colours, one per S band (see dot_band_index for the bands) ----
% Hoisted out of the per-cycle loop: these are constants.
% Oranges below S = 2 (darkest = least stretched), blues above (kd3_sbins6).
dot_cmap = kd3_sbins6();
dot_band_labels = {'S < 1.5','1.5 - 1.8','1.8 - 2.0', ...
                   '2.0 - 2.2','2.2 - 2.5','2.5 - 3.0'};
if strcmp(SParams.S_RULE, 'drift')   % 'drift': dots are banded by S / S_THR (S_d = S_drift(Nw))
    dot_band_labels = {'S < 0.75 S_d','0.75 - 0.9 S_d','0.9 - 1.0 S_d', ...
                       '1.0 - 1.1 S_d','1.1 - 1.25 S_d','1.25 - 1.5 S_d'};
end

% S-field colormap: the original one, dark cyan (low S) -> teal -> yellow
% (high S), on the log colour scale of apply_log_S_cmap. Used by every S-field
% figure (continuous S-field, S on the kick-drift image, final field, BANDFIG).
nCmap = 256;
t = linspace(0, 1, nCmap)';
cmap_blue_yellow = [ 0.0*(1-t).^2 + 0.129*2.*t.*(1-t) + 0.993*t.^2, ...
                     0.25*(1-t).^2 + 0.566*2.*t.*(1-t) + 0.906*t.^2, ...
                     0.35*(1-t).^2 + 0.692*2.*t.*(1-t) + 0.144*t.^2 ];


% ---- Stage 3: fixed analyses (see header) ----
S3.CHECK_RUN      = false;          % first run: annealed, seed 0, 20 cycles, checks only
S3.REPLOT_ONLY    = false;         % true: redraw from stage3_results.mat, no simulation
S3.MODES          = {'annealed'};  % add 'quenched' for comparisons
S3.SEEDS          = 0:4;
S3.CYCLES         = 60;            % tracers and branch decay
S3.CAUSTIC_CYCLES = 24;            % exact caustic tracking (pieces grow ~e^0.25 per cycle)
S3.MAX_PIECES     = 8e6;
S3.MINPX          = 1;             % sign islands narrower than this (px) are merged
S3.CAUSTIC_EVERY  = 5;             % sub-steps between caustic records
S3.NSUB           = 20;            % moments per cycle in amount maps
S3.TRACER_DX      = 4;             % px between tracer rays (230,400 rays)
S3.LINE_DENS      = 64;            % points per px on single launched lines
S3.BAND_ROWS      = [1 5 15 47];
S3.WIDTHS         = [2 4 8];
S3.THRESHOLDS     = [1.5 2 3];
S3.LOW_CUTS       = [1.5 2 3];     % re-entry cutoffs
S3.ISOLATION      = [0 2 5 10];    % cusp-birth sensitivity only
S3.FIGS           = 'all';         % or e.g. {'P1','P4','A5'}
S3.DOCK           = true;          % all Stage 3 figures as tabs in one window
S3.OVERVIEW       = false;         % also one compact tiled overview per analysis
S3.KEEP_OPEN      = true;          % false: close each figure after saving
S3.FIG_W = 760;  S3.FIG_H = 520;   % saved size in px at 100 dpi (PNG is scaled by DPI)
S3.SAVE = true;  S3.SAVE_FIG = true;  S3.DPI = 200;
S3.FOLDER         = 'figures_stage3';
S3.PARALLEL       = false;
% ---- Stage 3: further settings (definitions the review leaves open; defaults = the drafts') ----
S3.DX             = 0.5;           % thick band: a material point every DX px along x
S3.DY             = 2;             % thick band: a material row every DY px (drafts/sim3.py used 2)
S3.MINLIFE        = 1;             % a branch must last at least this many cycles
S3.FOLD_CYCLES    = 24;            % A3 / P5-P7: amount maps cut here before branches are found
S3.LAG_UNTIL      = 8;             % P3: Lagrangian fold map kept for cycles 1..this
S3.LAG_DENS       = 2;             % P3: fold-map points per launch px
S3.LINE_F_DENS    = 4;             % P3: points per launch px whose kick slope is kept
S3.FINE_UNTIL     = 3;             % check run: raw caustics at every moment up to this cycle
S3.CUSP_CYCLES    = 20;            % A4: cusp births tracked up to this cycle
S3.SAMPLED_DENS   = [4 32];        % Fix 1 table: the red line sampled at these points per px
S3.SAMPLED_CYCLES = 30;            % ... up to this cycle (at most CYCLES)
S3.LAMD_FIT       = [20 60];       % lambda, D and the P1 decay rates: cycles fitted
S3.CAUSTIC_FIT    = [10 24];       % P4 caustic growth window (the drafts')
S3.CAUSTIC_FIT_LONG = [10 30];     % P4 second window, used when the piece budget reaches it
S3.P1_CUTS        = [1.25 1.5 2 3 5 10];   % P1: S cutoffs of the decay-rate panel
S3.RM_SAMPLES     = 4e5;           % P1: random-matrix products per seed
S3.RM_SEED        = 7;             % P1: MATLAB RandStream seed (numpy's draws cannot be reproduced)
S3.KAPPA_KICKS    = 60;            % kappa = Tau * rms(kick slope) over this many kicks
S3.A6A_FIT        = [20 40];       % A6a: decay of the S <= 2 share fitted over these cycles
S3.A6A_BINS       = 20;            % A6a: quantile bins of this cycle's ln S change
S3.A6B_CYCLES     = [3 30];        % A6b and P2: cycles N whose next cycle is the outcome
S3.A5_WINDOWS     = [10 35; 15 45; 20 55];   % A5 decay windows (cycles a..b-1)
S3.N_BOOT         = 2000;          % A5 bootstrap resamples over seeds
S3.P2_MIN         = 200;           % P2: cells with fewer rays (seeds pooled) are left blank
S3.P6_WIDTH       = 2;             % P6 window width (cycles)
S3.P6_MIN         = 40;            % P6: windows with fewer caustics are skipped
S3.P7_WINDOWS     = [6 24; 6 12; 12 18; 18 24];   % P7 windows (the first one pooled)
S3.P7_MIN         = 100;           % P7: ln S bins with fewer caustics (pooled) are left out
S3.P8             = struct('SEED', 0, 'CYCLE', 5, 'BAND_DENS', 4, 'ROW_DENS', 16);  % P8: the fold shown
S3.ROWS_DENS_MIN  = 4;             % thin bands: at least this many points per px per row
% ---- Stage 3: A7-A9 (CLAUDE_CODE_A7_PROMPT.md; a missing line falls back to the value shown) ----
S3.EXTRA_FROM_RUNS  = false;      % true: A7-A9 from runs/*.mat, no new simulation (needs a finished full run)
S3.A7_COHORTS       = [0 2; 2 6; 6 12; 12 24; 24 40];   % birth-cycle groups (a <= floor(t0) < b)
S3.A7_LONG          = [5 10 20];  % "long-lived" cutoffs in cycles (eligible: born <= CYCLES - L)
S3.A7_BIRTH_WINDOW  = 0.25;       % cycles after t0 in which caustics give the stretch at birth
S3.A7_LINE          = true;       % also the single launched line over all CYCLES (main width)
S3.A7_PEAK_BINS     = [1.5 2 2.5 3 4 6 10 20 Inf];  % peak-brightness bins for A7h
S3.A8_CUTS          = [2 10 100]; % S groups: <= 2, 2-10, 10-100, > 100
S3.A8_WINDOWS       = [0 4; 4 8; 8 12; 12 16; 16 20; 20 24];   % A8 cycle windows (a < t <= b)
S3.A9_WINDOWS       = [6 24; 12 15; 15 18; 18 21; 21 24];       % A9 windows; the first = P7's pooled one
% ---- Stage 3: A10 (CLAUDE_CODE_A10_PROMPT.md; a missing line falls back to the value shown) ----
S3.A10_ONLY        = false;          % true: only A10 (growth laws), from runs/*.mat where possible
S3.A10_MODES       = {'annealed', 'quenched', 'cosine'};   % media whose growth laws A10 compares
S3.A10_SEEDS       = 0:4;            % cosine uses the first seed only
S3.A10_CYCLES      = 60;             % cycles of ln S per ray (loaded runs need at least this many)
S3.A10_PCT         = [1 5 10 25 50 75 90];   % percentiles of S per cycle (A10a, A10b)
S3.A10_DRIFT_MULT  = [1 2];          % shares with S_N <= m * S_drift(N)
S3.A10_HIST_N      = [5 10 20 40 60];        % cycles whose ln S / N is histogrammed (A10d)
S3.A10_FIT         = [20 60];        % per-ray fit window (cycles)
S3.A10_RATE_WIN    = [20 60];        % decay-rate window for the shares
S3.A10_P_MAX       = 2;              % fitted p (ln S against ln N) above this = exponential, else free-flight-like
S3.A10_P_FLAT      = 0.3;            % fitted p below this (and small S) = bounded
S3.A10_BOUNDED_S   = 4;              % max S over the window for "bounded"
S3.A10_LAM_MIN     = 0.02;           % smallest fitted exponent called exponential
% ---- Stage 3: A11 (CLAUDE_CODE_A11_PROMPT_1.md; a missing line falls back to the value shown) ----
S3.A11_ONLY     = false;      % true: only A11, from runs/<mode>_seed<k>.mat
S3.A11_MODES    = {'annealed', 'quenched'};   % modes without run files are skipped with a note
S3.A11_SEEDS    = S3.SEEDS;
S3.A11_WINDOWS  = [4 8; 8 12; 12 16; 16 20];  % birth windows (cycles); each must end <= Cf - MINLIFE - 1
S3.A11_PRIMARY  = 'band_thr20_w4';
S3.A11_DEFS     = 'all';      % every band_thrXX_wY and line_thrXX_wY in these run files
S3.A11_BIN      = 0.75;       % ln S bin width (table, alignment score, figures)
S3.A11_MIN_BIN  = 40;         % caustics per bin (pooled) to enter the table
S3.A11_BOOT     = 2000;       % seed-bootstrap resamples
S3.A11_BOOT_RNG = 11;         % rng(S3.A11_BOOT_RNG, 'twister') before the bootstrap
S3.A11_LNS_ROUND = 0.01;      % fit cells: same seed, record moment and ln S to this; 0 = every caustic alone
S3.A11_POLISH   = 'primary';  % fminsearch polish after the Levenberg-Marquardt fit: 'primary' | 'all' | 'none'
% ---- Stage 3: the Paper 1 tests (A10 + A11 + A12 + A13; run 7 in the header) ----
S3.PAPER1         = true;       % true: run the Paper 1 tests and nothing else of Stage 3
S3.P1_JOBS        = 'all';      % or a list in the order to run, e.g. {'A12', 'A13'}
S3.P1_MAKE_RUNS   = true;       % A11 only: simulate the annealed run files it needs if missing
% A12: what sets a branch's visible life?
S3.A12_ONLY       = false;
S3.A12_MODES      = {'annealed'};       % 'quenched' can be added; the sine kick has only one run
S3.A12_SEEDS      = 2000:2039;          % seeds never used while the test was being developed
S3.A12_CYCLES     = 36;
S3.A12_BORN       = [0.5 30];           % births used (later ones could be cut off by the end)
S3.A12_LONG       = 3;                  % "long-lived": visible for at least this many cycles
S3.A12_LONG_ALL   = [2 3 4 5];          % the same with other cutoffs (secondary)
S3.A12_WINDOWS    = [0.5 3; 3 6; 6 10; 10 15; 15 22; 22 30];   % birth windows of A12b
S3.A12_S_EDGES    = [1 2 4 8 16 32 Inf];                       % stretch bins of A12a, A12b
S3.A12_AFTER      = 3;                  % everything is scored again for births after this cycle
S3.A12_S_TRY      = 2;                  % the low-stretch value to be judged against the best split
S3.A12_BAND_SCALE = 1;                  % band thickness, times the drawn 47 px (try 0.5 and 2)
S3.A12_BOOT       = 2000;               % resamples of whole seeds
% A13: does a fold remember its stretch at birth?
S3.A13_ONLY       = false;
S3.A13_MEDIA      = {'base'};           % 'all' = base, quenched, halfK, dblK, halfxi, dblxi, rough, point
S3.A13_SEEDS      = 2000:2039;
S3.A13_DENS       = 128;                % rays per px on each launched line
S3.A13_BOOT       = 5000;
% ---- Stage 3: the main script's own constants, copied here (never retyped) ----
S3.PHYS = struct('Tau', Tau, 'cols', cols, 'rows', rows, 'row0', row0, 'K', K, 'K_STD', K_STD, ...
                 'cf_x', cf_x, 'nJit', 0, 'kick_mode', KICK_MODE, 'run_seed', randomSeed);
if SHOW_LOW_STRETCH_DOTS          % the main loop draws 2 x nJit dot-jitter uniforms per cycle
    S3.PHYS.nJit = numel(floor(SParams.PITCH_YX(1)/2):SParams.PITCH_YX(1):(rows-1)) * ...
                   numel(floor(SParams.PITCH_YX(2)/2):SParams.PITCH_YX(2):(cols-1));
end
S3.PHYS.bands = kd3_band_rows(n, rows, img0);   % red / green / blue rows (picture of lines 113-115)
if ~RUN.MAIN                      % Stage 3 alone: placed before the first heavy computation
    if RUN.STAGE3, kd3_main(S3); end
    kd3_style_undo_hint();  return;
end

y2b_area_px = zeros(cycles,1);
y2b_frac    = zeros(cycles,1);

S_prev_final    = [];
mask_prev_final = [];



cur = img0;

% -------------------- EXTRA ANALYSIS (AREA + BLOBS) --------------------
% Define which is "blue" vs "yellow" in the S-field
% (This is just analysis naming; it does NOT change your colormap.)
SParams.BLUE_IS_LOW  = true;      % blue-region = (S <= S_THR)
SParams.BLOB_CONN    = 4;         % 4-connected blobs (use 8 if you want)
% BLOB_STEP is no longer used. Blob counting now runs on the FIELD_STEP
% lattice, which is already the sampled grid; decimating that a second time
% only discarded resolution the monodromies had been paid for.
SParams.BLOB_STEP    = 4;         % UNUSED (see above); kept so saved metadata stays comparable

% per-cycle totals from the FULL Sfine grid (exact totals)
area_blue_px   = nan(cycles,1);
area_yellow_px = nan(cycles,1);
frac_blue      = nan(cycles,1);
frac_yellow    = nan(cycles,1);

% per-cycle blob counts + blob size stats (computed on downsampled grid)
n_blue_blobs   = nan(cycles,1);
n_yellow_blobs = nan(cycles,1);

mean_blue_blob_area_px   = nan(cycles,1);
mean_yellow_blob_area_px = nan(cycles,1);

med_blue_blob_area_px    = nan(cycles,1);
med_yellow_blob_area_px  = nan(cycles,1);

max_blue_blob_area_px    = nan(cycles,1);
max_yellow_blob_area_px  = nan(cycles,1);
% -------------------- ranked low-stretch blob areas per cycle --------------------
% The "_fullres" suffix is about UNITS, not sampling: every *_area_px_* below
% is in full-resolution px^2. The components themselves are found on the
% FIELD_STEP lattice, because that is where S was actually measured -- so
% n_low_blobs_fullres is a count of components resolved at FIELD_STEP, and
% components smaller than one lattice cell are not in it. Areas are robust to
% that (the components >= 64 px hold ~94% of the low-stretch area); the bare
% count is not, so read it as bookkeeping rather than as physics.
TOPK_LOW_BLOBS = 5;

% How many blobs get a text label on the blob figures, and how many rows the
% console table prints. Both figures used to label every component and the
% table printed every row. At FIELD_STEP = 1 that is ~5,700 three-line text
% objects with background boxes per figure, drawn on top of each other and
% mostly reading "#5213 / 1px / r=0.6", plus ~5,700 lines of console fprintf
% per run. Blobs are ranked by area, so the first few carry essentially all
% of it (the 13 largest hold 82%); the rest are threshold specks.
% blob_summary_<mode>.txt still gets every row -- only the screen is capped.
TOPK_BLOB_LABELS  = 20;    % text labels drawn on figs 7001 and 8000
TOPN_BLOB_CONSOLE = 50;    % rows printed to the console table

n_low_blobs_fullres              = nan(cycles,1);
total_low_blob_area_px_fullres   = nan(cycles,1);
largest_low_blob_area_px_fullres = nan(cycles,1);
top3_low_blob_area_px_fullres    = nan(cycles,1);
top5_low_blob_area_px_fullres    = nan(cycles,1);

low_blob_rank_area_px_fullres = nan(cycles, TOPK_LOW_BLOBS);

% Every blob's area, per cycle, for the distribution figure. Only aggregate
% statistics were kept before, which cannot show a distribution spanning 3-5
% decades. Cheap: a few thousand doubles per cycle.
blob_area_history = cell(cycles,1);

% -------------------- ADD-ON: store full SVD of monodromy --------------------

% matfile(..., "Writable", true) opens an EXISTING file and writes into it.
% Tagging the name stops one mode mixing into another's file, but a second
% run of the SAME mode would still write into its own previous file: any
% variable the new run does not rewrite survives, and an array the new run
% indexes to a smaller size keeps the old run's tail. So the file is removed
% first and every run starts clean.
matFileName = "full_cycle_data_" + RUN_TAG + ".mat";
% named here, with the MAT file, because the console blob table refers to it
% before the file itself is written
blobSummaryName = "blob_summary_" + RUN_TAG + ".txt";
if isfile(matFileName)
    delete(matFileName);
end
cycleData = matfile(matFileName, "Writable", true);

% Preallocate directly on disk
cycleData.S(rows,cols,cycles) = single(0);
cycleData.mask(rows,cols,cycles) = false;
cycleData.y2bMask(rows,cols,cycles) = false;

%simulation_data
runMetadata = struct();

% Randomness
runMetadata.randomSeed = randomSeed;
runMetadata.rngStateBeforeKicks = rng;

% Physical parameters
runMetadata.K0 = K0;
runMetadata.Tau0 = Tau0;
runMetadata.lc = lc;
runMetadata.Lx = Lx;
runMetadata.Lp = Lp;
runMetadata.kappa   = kappa;      % K*Tau, the standard-map parameter
runMetadata.KICK_MODE  = KICK_MODE;
runMetadata.K_STD      = K_STD;      % used only in cosine mode
runMetadata.kappa_eff  = kappa_eff;  % mode-aware; see the kappa block
runMetadata.FIG_OFFSET = FIG_OFFSET;
runMetadata.epsilon = epsilon;    % the dimensionless control knob
runMetadata.K = K;
runMetadata.Tau = Tau;

% Geometry
runMetadata.n = n;
runMetadata.rows = rows;
runMetadata.cols = cols;
runMetadata.row0 = row0;
runMetadata.xgrid = xgrid;
runMetadata.cycles = cycles;

% Complete S settings
runMetadata.SParams = SParams;

% Hazard tracers and coherence length
runMetadata.LAG = LAG;
runMetadata.XI  = XI;

% Display switches
runMetadata.OVERLAY_S_FIELD_ON_DOTS = OVERLAY_S_FIELD_ON_DOTS;
runMetadata.SHOW_Y2B_MAGENTA = SHOW_Y2B_MAGENTA;
runMetadata.SHOW_LOW_STRETCH_DOTS = SHOW_LOW_STRETCH_DOTS;
runMetadata.SHOW_DOTS_ON_S_FIELD = SHOW_DOTS_ON_S_FIELD;

% Software information
runMetadata.createdAt = datetime('now');
runMetadata.matlabVersion = version;
runMetadata.installedProducts = ver;
runMetadata.codeName = mfilename;

cycleData.metadata = runMetadata;
cycleData.cmap_blue_yellow = cmap_blue_yellow;

% -------------------- ADDITIONAL PER-CYCLE STORAGE --------------------

% The actual kick-drift background used in the coloured composite.
% uint8 is sufficient because this is visualization data.
cycleData.kickDriftRGB(rows,cols,3,cycles) = uint8(0);

% High-to-low S (purple) transition layer

% Window information used to calculate S during each cycle
cycleData.NwinPerCycle(1,cycles) = uint16(0);
cycleData.t0PerCycle(1,cycles)   = uint16(0);

% Initial, unwarped image used by the visualization
initialClipped = min(max(img0,0),1);
cycleData.initialRGB = uint8(round(255*initialClipped));

% These arrays have variable numbers of rows, so keep them as cells during
% the simulation and write them to the MAT-file after the loop.
xyLow_history   = cell(cycles,1);
xyHigh_history  = cell(cycles,1);
dotStats_history = cell(cycles,1);

% -------------------- HAZARD TRACER + COHERENCE LENGTH STORAGE --------------------
% Tracers are a lattice of INITIAL conditions, each carrying its own running
% monodromy M. One step is applied per cycle, so S_N for the SAME material is
% available at every N without ever re-integrating from the start.
haz_f     = nan(cycles,1);   % fraction of tracers with S <= S_THR
S_THR_hist = nan(cycles,1);  % the S-field low-stretch threshold used each cycle (S_RULE)
cmp_thr    = nan(cycles,2);  % RULE_CMP: [S_THR_FIXED, S_drift(Nw)] each cycle
cmp_frac   = nan(cycles,2);  % RULE_CMP: low-stretch share of the measured lattice
cmp_nblobs = nan(cycles,2);  % RULE_CMP: low-stretch blob count (BLOB_CONN-connected)
haz_gross = nan(cycles,1);   % P(leaves the low set at N | was in it at N-1)
haz_net   = nan(cycles,1);   % 1 - f(N)/f(N-1), the naive form
haz_reent = nan(cycles,1);   % share of the low set at N that was NOT low at N-1
haz_nprev = nan(cycles,1);   % size of the conditioning population
xi_rad    = nan(cycles,1);   % coherence length of log S, radial, px
xi_x      = nan(cycles,1);
xi_y      = nan(cycles,1);
xi_R2     = nan(cycles,1);   % quality of the exponential description

xi_start  = nan(cycles,1);   % coherence length of the SEED-indexed field

% -------------------- RE-ENTRY STATISTICS --------------------
% Material RE-ENTERS the low-stretch set, which is why h_net is not a hazard.
% These quantify the re-entry itself, all from the tracers (same parcel).
haz_inflow  = nan(cycles,1);  % fraction of ALL parcels entering the low set
haz_outflow = nan(cycles,1);  % fraction of ALL parcels leaving it
reent_Sprev_hist = cell(cycles,1);  % S at N-1 of every parcel re-entering at N
dwell_reent = nan(cycles,1);  % P(exit at N | entered at N-1)
dwell_est   = nan(cycles,1);  % P(exit at N | low at both N-1 and N-2)
age_risk    = zeros(cycles,1);  % re-entrants at risk, by cycles since entry
age_exits   = zeros(cycles,1);  % ... and how many of them left, pooled
% the same re-entry event measured three ways (fraction of the whole frame)
reent_eul_magenta = nan(cycles,1);  % y2b_frac: Eulerian, as the purple overlay draws it
reent_eul_exact   = nan(cycles,1);  % Eulerian, exact S_{N-1} along each orbit
reent_lag         = nan(cycles,1);  % Lagrangian: haz_reent*haz_f
lag_valid = false(cycles,1); % was t0 still pinned at 0 for this cycle?

if LAG.ENABLE
    lag_ys = 0:LAG.STEP:rows-1;
    lag_xs = 0:LAG.STEP:cols-1;
    lag_ny = numel(lag_ys);  lag_nx = numel(lag_xs);
    [tHX, tHY] = meshgrid(lag_xs, lag_ys);
    tr_x = double(tHX(:));            tr_y = double(tHY(:));
    clear tHX tHY
    tr_a = ones(size(tr_x));          tr_b = zeros(size(tr_x));
    tr_c = zeros(size(tr_x));         tr_d = ones(size(tr_x));
    tr_lowPrev = [];
    tr_Sprev       = [];                        % previous cycle's S (single)
    tr_enteredPrev = false(size(tr_x));         % entered at the previous cycle
    tr_everLeft    = false(size(tr_x));         % has left the set at least once
    tr_age         = zeros(size(tr_x),'uint8'); % cycles since last entry, while low
    cycleData.S_start(lag_ny, lag_nx, cycles) = single(0);
    fprintf(['Lagrangian accumulator: %d parcels at %d px seed spacing ' ...
             '(%d x %d), ~%.0f MB state + %.0f MB stored.\n'], ...
            numel(tr_x), LAG.STEP, lag_ny, lag_nx, ...
            6*numel(tr_x)*8/1e6, lag_ny*lag_nx*cycles*4/1e6);
end

% -------------------- an_*: storage for Parts 1, 2, 4 --------------------
% Index N+1 holds cycle N, N = 0..cycles.
if AN.ENABLE
    an_C     = cycles;
    an_thr   = s_rule_thr(SParams, 0, Tau);   % cycle 0; set again every cycle (S_RULE)
    an_nrow  = numel(LINE.ROWS);
    an_nbL   = round(cols / LINE.BIN);
    an_nbB   = round(cols / BANDP.BIN);
    an_snapN = LINE.SNAP_N(LINE.SNAP_N <= cycles);
    an_jointN = [10 30 60];  an_jointN = an_jointN(an_jointN <= cycles);
    an_RB = -6:0.25:30;  an_SB = 0:0.25:30;        % 4F bins in r and ln S
    % 1A: launched lines, each carrying its own M from M = I
    an_L = cell(an_nrow, 1);
    for r_ = 1:an_nrow
        an_L{r_} = an_line_new((0:cols*LINE.DENS-1).' / LINE.DENS, LINE.ROWS(r_));
    end
    an_Lchk = an_line_new((0:cols*LINE.CHK_DENS-1).' / LINE.CHK_DENS, row0);
    an_rho_hist  = zeros(an_nrow, an_C+1, an_nbL);  % from the histogram of parcels
    an_rho_a     = nan(an_nrow, an_C+1, an_nbL);    % exact, sum of 1/|a| over branches
    an_caus_bin  = false(an_nrow, an_C+1, an_nbL);
    an_caus_grid = zeros(an_nrow, an_C+1);          % sign changes of a between neighbours
    an_mean_r    = zeros(an_nrow, an_C+1);  an_var_r = zeros(an_nrow, an_C+1);
    an_mean_lnS  = zeros(an_nrow, an_C+1);
    an_corr_low  = nan(an_nrow, an_C+1, 2);         % [Pearson Spearman] of rho vs frac S<=thr
    an_corr_negr = nan(an_nrow, an_C+1, 2);         % ... vs local mean of -r
    an_chk_rho_hist = zeros(an_C+1, an_nbL);  an_chk_count = zeros(an_C+1, an_nbL);
    an_chk_rho_a    = nan(an_C+1, an_nbL);    an_chk_caus  = false(an_C+1, an_nbL);
    an_snap  = struct('N', {}, 'x', {}, 'y', {}, 'S', {}, 'a', {});
    an_joint = struct('N', {}, 'H', {}, 'P_lowS', {}, 'P_lowS_given_lowr', {}, ...
                      'P_lowr_given_lowS', {}, 'r_q10', {}, 'P_lowS_given_r10', {}, ...
                      'P_r10_given_lowS', {}, 'violations', {});
    % 1B: band projections of the tracer lattice
    an_band_x = zeros(an_C+1, 3, an_nbB);
    % 1C: do low-stretch rays make the branches? [population, N, removal set, metric]
    % populations: the three lines, then the tracer lattice; removal sets: S <= thr,
    % r <= its 10th percentile, and the same numbers removed evenly (nulls)
    an_br = nan(an_nrow + 1, an_C+1, 4, 10);
    for r_ = 1:an_nrow
        an_br(r_,1,:,:) = reshape(an_branch_stats(mod(an_L{r_}.x, cols), ones(cols*LINE.DENS,1), ...
            zeros(cols*LINE.DENS,1), an_nbL, LINE.BIN, an_thr, BRANCH.FRAC), [1 1 4 10]);
    end
    % 2: crossing ages, per tracer
    an_risk_re = zeros(an_C+1, an_C+1);  an_ev_re = zeros(an_C+1, an_C+1);  % [exit cycle, age]
    an_risk_ex = zeros(an_C+1, an_C+1);  an_ev_ex = zeros(an_C+1, an_C+1);  % [entry cycle, age]
    an_DEPTH   = [2 2.5 3 5 10 20 100 Inf];         % bins of S_{N-1}; the first three + '>5' are reported
    an_DEPTH_LABELS = {'(2,2.5]','(2.5,3]','(3,5]','(5,10]','(10,20]','(20,100]','>100'};
    an_risk_rda = zeros(2, 7, an_C+1);  an_ev_rda = zeros(2, 7, an_C+1);    % [returned before?, depth, age]
    an_n_ent = zeros(an_C+1, 1);  an_n_ext = zeros(an_C+1, 1);
    an_type1 = [0 0];               % [back at N, left at N-1], from consecutive masks
    if LAG.ENABLE
        an_nT      = numel(tr_x);
        an_lowPrev = true(an_nT, 1);              % S_0 = 1: every parcel starts in the set
        an_SprevT  = ones(an_nT, 1);
        an_exitCyc = zeros(an_nT, 1, 'uint16');   % cycle of the last exit
        an_entCyc  = zeros(an_nT, 1, 'uint16');   % cycle of the last entry (0 = original cohort)
        an_nRet    = zeros(an_nT, 1, 'uint16');   % re-entries so far
        an_extPrev = false(an_nT, 1);
        an_band_x(1,:,:) = an_band_hist(tr_x, ones(an_nT,1), cols, BANDP.BIN);
        an_br(an_nrow+1,1,:,:) = reshape(an_branch_stats(mod(tr_x, cols), ones(an_nT,1), zeros(an_nT,1), ...
            an_nbL, LINE.BIN, an_thr, BRANCH.FRAC), [1 1 4 10]);
    end
    % 4: distribution of S on the measured FIELD_STEP lattice
    an_nS     = numel(SDIST.EDGES) - 1;
    an_nF     = numel(SDIST.METRIC_F);
    an_hist   = zeros(an_C+1, an_nS);   an_over = zeros(an_C+1, 1);
    an_nvalid = zeros(an_C+1, 1);       an_Nw4  = nan(an_C+1, 1);
    an_Ple    = nan(an_C+1, numel(SDIST.S_LIST));
    an_mom    = nan(an_C+1, 4);         an_quant = nan(an_C+1, numel(SDIST.QUANTS));
    an_bshare = nan(an_C+1, numel(SDIST.BANDS)+1);
    an_mPle   = nan(an_nF, an_C+1, numel(SDIST.S_LIST));
    an_mHist  = zeros(an_nF, an_C+1, an_nS);
    an_mMean  = nan(an_nF, an_C+1);
    % N = 0: M = I everywhere, S = 1 on every lattice point
    an_nvalid(1) = numel(1:SParams.FIELD_STEP:rows) * numel(1:SParams.FIELD_STEP:cols);
    an_hist(1,1) = an_nvalid(1);  an_Nw4(1) = 0;
    an_Ple(1,:)  = 1;  an_mom(1,:) = [0 0 NaN NaN];  an_quant(1,:) = 0;
    an_bshare(1,:) = [1 zeros(1, numel(SDIST.BANDS))];
    an_mPle(:,1,:) = 1;  an_mHist(:,1,1) = an_nvalid(1);  an_mMean(:,1) = 0;
    % N = 0 rows of the line statistics
    for r_ = 1:an_nrow
        R_ = an_line_record(an_L{r_}, cols, LINE.DENS, LINE.BIN, an_thr);
        an_rho_hist(r_,1,:) = R_.rho_hist;  an_rho_a(r_,1,:) = R_.rho_a;
        an_caus_bin(r_,1,:) = R_.caus_bin;  an_caus_grid(r_,1) = R_.ncaus;
        an_mean_r(r_,1) = R_.mean_r;  an_var_r(r_,1) = R_.var_r;  an_mean_lnS(r_,1) = R_.mean_lnS;
    end
    clear R_
    fprintf(['Parts 1/2/4: %d lines x %d parcels, check line %d parcels, ' ...
             'distribution of S on the %d-px lattice.\n'], an_nrow, cols*LINE.DENS, ...
            cols*LINE.CHK_DENS, SParams.FIELD_STEP);
end

% -------------------- BANDFIG: find the bands, seed their material --------------------
if BANDFIG.ENABLE
    bf = bandfig_setup(img0, rows, cols, cycles, BANDFIG);
    % absolute, so figures still land here if MATLAB's current folder changes mid-run
    bfFolder = fullfile(pwd, BANDFIG.FOLDER, MODE_TAG);
    if ~isfolder(bfFolder), mkdir(bfFolder); end
    if ischar(BANDFIG.CYCLES) && strcmpi(BANDFIG.CYCLES, 'all')
        bfCycles = 1:cycles;
    else
        bfCycles = intersect(round(BANDFIG.CYCLES(:).'), 1:cycles);
    end
end

% -------------------- KICK MODE: what each cycle applies --------------------
% Placed after runMetadata.rngStateBeforeKicks is captured, so that field is
% still the state before ANY kick in every mode.
%
% dp_frozen is drawn ONLY in quenched mode. Drawing it unconditionally would
% consume 959 uniforms from the seeded stream before the loop, and every
% annealed kick after it would come from a shifted stream: emulating MATLAB's
% twister exactly, that changes all 12 annealed kicks by up to 204 px, with
% cycle-1 correlation 0.21 to today's -- an unrelated run. Drawn only here,
% annealed is bit-identical to before, and the frozen kick is EXACTLY
% annealed's cycle-1 kick (same stream position), so the quenched run differs
% from the annealed one only in never redrawing.
dp_frozen = [];
dp_cos    = [];
switch KICK_MODE
    case 'quenched'
        dp_frozen = K * randpot1d_four(cf_x);
    case 'cosine'
        dp_cos = (K_STD*cols/(2*pi*Tau)) * sin(2*pi*(0:cols-1)'/cols);
        % one-time check of the amplitude formula. The dynamics uses the
        % piecewise-linear kick, whose exact slope is the first difference, so
        % max|a| = K_STD*sin(x)/x with x = 2*pi/cols -- short of K_STD by a
        % relative x^2/6 = 1.8e-6 at cols = 1920. That is sampling, not error.
        a_max_cos = Tau * max(abs(diff([dp_cos; dp_cos(1)])));
        fprintf('cosine: requested K_STD = %.6f, achieved max|a| = %.6f  (diff %+.1e)\n', ...
                K_STD, a_max_cos, a_max_cos - K_STD);
        assert(abs(a_max_cos - K_STD) < 1e-4*K_STD, ...
               'cosine kick amplitude is wrong: max|a| = %.6g for K_STD = %.6g.', ...
               a_max_cos, K_STD);
end

% local standard-map parameter a = Tau*f'(x) of the kick actually applied,
% per cycle -- the cross-mode comparator
a_rms_cyc = nan(cycles,1);
a_max_cyc = nan(cycles,1);

% -------------------- RESUME FROM A CHECKPOINT --------------------
itStart = 1;
if ~isempty(RESUME_FROM)
    ckInfo_ = load(RESUME_FROM, 'ckpt_it_', 'ckpt_cycles_', 'ckpt_mode_', 'ckpt_results_');
    if ckInfo_.ckpt_cycles_ ~= cycles || ~strcmp(ckInfo_.ckpt_mode_, KICK_MODE)
        error(['RESUME_FROM: %s was written by a %s run of %d cycles; set KICK_MODE = ''%s'' ' ...
               'and cycles = %d (a resumed run continues to the length it was started with).'], ...
              RESUME_FROM, ckInfo_.ckpt_mode_, ckInfo_.ckpt_cycles_, ckInfo_.ckpt_mode_, ckInfo_.ckpt_cycles_);
    end
    ckOwn_ = struct('RESUME_FROM', RESUME_FROM, 'CHECKPOINT', CHECKPOINT);
    load(RESUME_FROM);                 % every variable the loop carries, as it stood
    RESUME_FROM = ckOwn_.RESUME_FROM;  % this run's own checkpoint settings
    CHECKPOINT  = ckOwn_.CHECKPOINT;
    rng(ckpt_rng_);                    % the random-number state after cycle ckpt_it_
    % the per-cycle fields written so far: the results copy where the checkpoint
    % recorded it, or else next to the checkpoint file (if the folder was moved)
    if ~isfile(ckpt_results_)
        [~, ckN_, ckE_] = fileparts(ckpt_results_);
        ckpt_results_ = fullfile(fileparts(RESUME_FROM), [ckN_ ckE_]);
    end
    ckDst_ = char(cycleData.Properties.Source);   % this run's results file, made above
    copyfile(ckpt_results_, ckDst_, 'f');
    cycleData = matfile(ckDst_, 'Writable', true);
    itStart = ckpt_it_ + 1;
    fprintf('Resumed from %s: continuing with cycle %d of %d.\n', RESUME_FROM, itStart, cycles);
    clear ckInfo_ ckOwn_ ckpt_it_ ckpt_cycles_ ckpt_mode_ ckpt_rng_ ckpt_results_ ckN_ ckE_ ckDst_
end

for it = itStart:cycles
    % ---- this cycle's kick profile ----
    switch KICK_MODE
        case 'annealed', dp_x = K * randpot1d_four(cf_x);
        case 'quenched', dp_x = dp_frozen;
        case 'cosine',   dp_x = dp_cos;
    end
    a_loc_ = Tau * diff([dp_x; dp_x(1)]);     % exact slope of the PL kick
    a_rms_cyc(it) = sqrt(mean(a_loc_.^2));
    a_max_cyc(it) = max(abs(a_loc_));
    clear a_loc_

    % ---- this cycle's low-stretch thresholds (SParams.S_RULE) ----
    % S-field, blobs, dots, purple overlay: S over the window min(Nwin, it);
    % tracers, launched lines, BANDFIG bands: S over cycles 0..it.
    SParams.S_THR  = s_rule_thr(SParams, min(SParams.Nwin, it), Tau);
    S_THR_lag_     = s_rule_thr(SParams, it, Tau);
    S_THR_hist(it) = SParams.S_THR;
    if AN.ENABLE, an_thr = S_THR_lag_; end
    dp_x_hist{end+1} = dp_x; %#ok<SAGROW>

    % ---- advance the hazard tracers one step with THIS cycle's kick ----
    % Same arithmetic as monodromy_S_vec, but incremental: M <- J*M each cycle
    % rather than rebuilding M from t0 every time. Only valid while the
    % analysis window still starts at t0 = 0, i.e. while it <= Nwin; past that
    % the field's window slides and the tracers no longer describe it, which
    % is why the hazard figure stops at min(cycles, Nwin).
    if LAG.ENABLE
        nk_ = numel(dp_x);
        xf_ = floor(tr_x);
        i0_ = mod(xf_, nk_);
        d0_ = dp_x(i0_+1);
        fp_ = dp_x(mod(i0_+1, nk_)+1) - d0_;

        g_  = 1 + Tau*fp_;
        a2_ = g_.*tr_a + Tau*tr_c;   b2_ = g_.*tr_b + Tau*tr_d;
        tr_c = fp_.*tr_a + tr_c;     tr_d = fp_.*tr_b + tr_d;
        tr_a = a2_;                  tr_b = b2_;

        tr_y = tr_y + d0_ + fp_.*(tr_x - xf_);
        tr_x = tr_x + Tau*(tr_y - row0);
        clear xf_ i0_ d0_ fp_ g_ a2_ b2_

        tt_    = tr_a.^2 + tr_b.^2 + tr_c.^2 + tr_d.^2;
        S_lag_ = (sqrt(tt_+2) + sqrt(max(tt_-2,0))) / 2;
        clear tt_
        lowNow_ = S_lag_ <= S_THR_lag_;          % S from cycle 0 (S_RULE)

        % The accumulator's M covers kicks 1..it, which is the window
        % Sfield_snapshot uses only while t0 stays pinned at 0. Past that the
        % field's window slides and the accumulator is measuring different
        % kicks. Rather than abort a long run, the affected cycles are marked
        % invalid and everything downstream skips them -- loud in the log and
        % in the data, without destroying the Eulerian output, which stays
        % correct throughout.
        lag_valid(it) = (it <= SParams.Nwin);
        if ~lag_valid(it) && it == SParams.Nwin + 1
            warning(['S_start accumulator is only valid while t0 = 0 ' ...
                     '(cycles 1-%d). Later cycles are recorded as NaN; ' ...
                     'reseed each cycle if you need a sliding window.'], ...
                    SParams.Nwin);
        end

        if lag_valid(it)
            cycleData.S_start(:,:,it) = reshape(single(S_lag_), lag_ny, lag_nx);

            % coherence length of the SEED-indexed field, for comparison with
            % xi_rad (which is measured on the final-position field)
            if XI.ENABLE
                xi_start(it) = coherence_length( ...
                    reshape(S_lag_, lag_ny, lag_nx), ...
                    true(lag_ny, lag_nx), LAG.STEP, XI.MAX_LAG);
            end
        else
            cycleData.S_start(:,:,it) = NaN('single');
        end

        haz_f(it) = nnz(lowNow_) / numel(lowNow_);
        newAge_ = tr_age + 1;                     % uint8 saturates, never wraps
        if ~isempty(tr_lowPrev)
            ent_ = lowNow_ & ~tr_lowPrev;         % entered the set at this cycle
            ext_ = tr_lowPrev & ~lowNow_;         % left it at this cycle
            nprev_ = nnz(tr_lowPrev);
            haz_nprev(it) = nprev_;
            haz_gross(it) = nnz(ext_) / max(nprev_, 1);
            haz_reent(it) = nnz(ent_) / max(nnz(lowNow_), 1);
            if haz_f(it-1) > 0
                haz_net(it) = 1 - haz_f(it)/haz_f(it-1);
            end

            if lag_valid(it)
                % --- two opposing fluxes, as fractions of ALL parcels ---
                haz_inflow(it)  = nnz(ent_) / numel(lowNow_);
                haz_outflow(it) = nnz(ext_) / numel(lowNow_);

                % --- where re-entrants come from ---
                % For any step, sigma_max(J*M) >= sigma_min(J)*sigma_max(M), and
                % det J = 1 gives sigma_min(J) = 1/sigma_max(J). So a parcel can
                % only re-enter from S_{N-1} <= S_THR*sigma_max(J_N): one step
                % can undo at most one step's worth of stretch. That bound is
                % why re-entrants come from a thin shell just above S_THR.
                % Checked over 318,221 re-entry events: zero violations, and
                % the bound is reached (ratio 0.9999) when the step's
                % contracting direction lines up with the accumulated stretch.
                if strcmp(SParams.S_RULE, 'drift')   % 'drift': S_{N-1} / its threshold S_drift(N-1)
                    reent_Sprev_hist{it} = tr_Sprev(ent_) / s_rule_thr(SParams, it-1, Tau);
                else
                    reent_Sprev_hist{it} = tr_Sprev(ent_);
                end

                % --- dwell: does the cohort that just entered leave faster? ---
                est_ = tr_lowPrev & ~tr_enteredPrev;
                if any(tr_enteredPrev)
                    dwell_reent(it) = nnz(ext_ & tr_enteredPrev) / nnz(tr_enteredPrev);
                end
                if any(est_)
                    dwell_est(it) = nnz(ext_ & est_) / nnz(est_);
                end

                % --- exit probability vs cycles since entry, re-entrants only
                % (they have a defined entry time; the original cohort's age is
                % just N) ---
                mem_ = tr_lowPrev & tr_everLeft;
                if any(mem_)
                    ag_ = min(double(tr_age(mem_)), cycles);
                    age_risk  = age_risk  + accumarray(ag_, 1, [cycles 1]);
                    age_exits = age_exits + accumarray(ag_, double(ext_(mem_)), [cycles 1]);
                end
                reent_lag(it) = haz_reent(it) * haz_f(it);
            end

            tr_everLeft    = tr_everLeft | ext_;
            tr_enteredPrev = ent_;
            newAge_(ent_)  = 1;
            clear ent_ ext_ est_ mem_ ag_
        else
            % First cycle. The hazard series start at N=2 by convention, but
            % every parcel had S_0 = 1 and so was IN the set at N=0: anything
            % not in it now has already left once. N=1 is the largest outflow
            % of the run (~30% of all parcels), so skipping it would drop
            % every later re-entry of that group from the age statistics.
            tr_everLeft = ~lowNow_;
        end
        newAge_(~lowNow_) = 0;
        tr_age     = newAge_;
        tr_lowPrev = lowNow_;
        tr_Sprev   = single(S_lag_);
        clear lowNow_ S_lag_ newAge_
    end

    % ---- Parts 1A, 1B, 2: lines and tracer crossing ages, this cycle ----
    % Reads dp_x and the tracer state only; the S here repeats the tracer
    % block's arithmetic exactly, so it is the same S, bit for bit.
    if AN.ENABLE
        for r_ = 1:an_nrow
            an_L{r_} = an_line_step(an_L{r_}, dp_x, Tau, row0);
            R_ = an_line_record(an_L{r_}, cols, LINE.DENS, LINE.BIN, an_thr);
            an_rho_hist(r_,it+1,:) = R_.rho_hist;  an_rho_a(r_,it+1,:) = R_.rho_a;
            an_caus_bin(r_,it+1,:) = R_.caus_bin;  an_caus_grid(r_,it+1) = R_.ncaus;
            an_mean_r(r_,it+1) = R_.mean_r;  an_var_r(r_,it+1) = R_.var_r;
            an_mean_lnS(r_,it+1) = R_.mean_lnS;
            an_corr_low(r_,it+1,:) = R_.corr_low;  an_corr_negr(r_,it+1,:) = R_.corr_negr;
            an_br(r_,it+1,:,:) = reshape(an_branch_stats(R_.xm, R_.S, 0.5*log(an_L{r_}.a.^2 + an_L{r_}.c.^2), ...
                an_nbL, LINE.BIN, an_thr, BRANCH.FRAC), [1 1 4 10]);
            if r_ == 2 && any(an_snapN == it)          % phase-plane snapshot of the row0 line
                an_snap(end+1) = struct('N', it, 'x', single(R_.xm), 'y', single(an_L{r_}.y), ...
                                        'S', single(R_.S), 'a', single(an_L{r_}.a)); %#ok<SAGROW>
            end
        end
        % 4F: joint distribution of r and ln S on the three lines
        if any(an_jointN == it)
            rr_ = []; ll_ = [];
            for r_ = 1:an_nrow
                rr_ = [rr_; 0.5*log(an_L{r_}.a.^2 + an_L{r_}.c.^2)]; %#ok<AGROW>
                ll_ = [ll_; log(an_sigma(an_L{r_}.a, an_L{r_}.b, an_L{r_}.c, an_L{r_}.d))]; %#ok<AGROW>
            end
            an_joint(end+1) = an_joint_record(it, rr_, ll_, an_RB, an_SB, an_thr); %#ok<SAGROW>
            clear rr_ ll_
        end
        % dense row0 line: exact 1/|a| against the histogram, same bins
        an_Lchk = an_line_step(an_Lchk, dp_x, Tau, row0);
        xb_ = min(floor(mod(an_Lchk.x, cols) / LINE.BIN), an_nbL-1) + 1;
        cnt_ = accumarray(xb_, 1, [an_nbL 1]);
        an_chk_count(it+1,:)    = cnt_.';
        an_chk_rho_hist(it+1,:) = cnt_.' / (LINE.CHK_DENS * LINE.BIN);
        [rho_, cb_] = an_rho_from_a(an_Lchk.x, an_Lchk.a, LINE.BIN, cols);
        an_chk_rho_a(it+1,:) = rho_.';  an_chk_caus(it+1,:) = cb_.';
        clear R_ xb_ cnt_ rho_ cb_

        if LAG.ENABLE
            tt_  = tr_a.^2 + tr_b.^2 + tr_c.^2 + tr_d.^2;
            S_   = (sqrt(tt_+2) + sqrt(max(tt_-2,0))) / 2;
            low_ = S_ <= an_thr;
            ent_ = low_ & ~an_lowPrev;   ext_ = an_lowPrev & ~low_;
            an_n_ent(it+1) = nnz(ent_);  an_n_ext(it+1) = nnz(ext_);
            an_type1 = an_type1 + [nnz(an_extPrev & low_), nnz(an_extPrev)];
            % re-entry: at risk = out of the set at N-1; age = N - exit cycle
            o_ = ~an_lowPrev;
            if any(o_)
                e_  = double(an_exitCyc(o_));  k_ = it - e_;  ev_ = double(low_(o_));
                an_risk_re = an_risk_re + accumarray([e_+1, k_+1], 1,   [an_C+1 an_C+1]);
                an_ev_re   = an_ev_re   + accumarray([e_+1, k_+1], ev_, [an_C+1 an_C+1]);
                db_  = min(max(sum(an_SprevT(o_) > an_DEPTH(1:end-1), 2), 1), 7);
                rep_ = double(an_nRet(o_) >= 1) + 1;          % 2 = has returned before
                an_risk_rda = an_risk_rda + accumarray([rep_, db_, k_+1], 1,   [2 7 an_C+1]);
                an_ev_rda   = an_ev_rda   + accumarray([rep_, db_, k_+1], ev_, [2 7 an_C+1]);
            end
            % exit: at risk = in the set at N-1; age = N - entry cycle
            % (entry cycle 0 is the original cohort, kept separate downstream)
            if any(an_lowPrev)
                g_  = double(an_entCyc(an_lowPrev));  k_ = it - g_;
                ev_ = double(~low_(an_lowPrev));
                an_risk_ex = an_risk_ex + accumarray([g_+1, k_+1], 1,   [an_C+1 an_C+1]);
                an_ev_ex   = an_ev_ex   + accumarray([g_+1, k_+1], ev_, [an_C+1 an_C+1]);
            end
            an_exitCyc(ext_) = it;  an_entCyc(ent_) = it;  an_nRet(ent_) = an_nRet(ent_) + 1;
            an_extPrev = ext_;  an_lowPrev = low_;  an_SprevT = S_;
            an_band_x(it+1,:,:) = an_band_hist(tr_x, S_, cols, BANDP.BIN);
            an_br(an_nrow+1,it+1,:,:) = reshape(an_branch_stats(mod(tr_x, cols), S_, 0.5*log(tr_a.^2 + tr_c.^2), ...
                an_nbL, LINE.BIN, an_thr, BRANCH.FRAC), [1 1 4 10]);
            clear tt_ S_ low_ ent_ ext_ o_ e_ k_ ev_ db_ rep_ g_
        end
    end

    % ---- BANDFIG: carry the three bands' material one cycle (reads dp_x only) ----
    if BANDFIG.ENABLE
        bf = bandfig_step(bf, dp_x, it, Tau, row0, cols, S_THR_lag_, BANDFIG);   % S from cycle 0
    end

    % ---- warp for visualization (pullback) ----
    stage1_img = warp_image(cur, @InverseKick_vert, struct('dp_x', dp_x));

    % Always the pullback. The monodromy always integrates forward, so the
    % old TIME_DIR==-1 branch reversed the picture while leaving the overlay
    % computed forward -- the two would have contradicted each other.
    stage2_img = warp_image(cur, @InverseFullStep, struct('dp_x',dp_x,'row0',row0,'Tau',Tau));

    % Save the exact kick-drift background used by the S-field figures
    frameClipped = min(max(stage2_img,0),1);

    cycleData.kickDriftRGB(:,:,:,it) = ...
        uint8(round(255*frameClipped));

    % MEMORY: img_hist used to keep every cycle's full RGB frame. At
    % ~1920x1920x3 doubles that is ~88 MB per cycle and only the COUNT was
    % ever read, so we keep a counter instead of the frames.
    n_frames = n_frames + 1;

    % ---- (A) 3-panel BEFORE/KICK/DRIFT ----
    if SHOW_PANELS_EACH_CYCLE
        figA = figure(fignum(FIG_OFFSET + 2000, it, KEEP_FIGS_PER_CYCLE)); clf;
        set(figA,'Color','w','Position',[60 60 1500 420], ...
            'Name', sprintf('Cycle %d: before/kick/drift', it));
        tiledlayout(1,3,'TileSpacing','compact','Padding','compact');

        nexttile; imshow(cur, []); axis image off; title(sprintf('cycle %d: BEFORE', it));

        ax2 = nexttile; imshow(stage1_img, []); axis image off; title('AFTER KICK');
        hold(ax2,'on'); plot(ax2, 1:cols, (row0+1) + dp_x(:).', 'LineWidth', 2); hold(ax2,'off');

        nexttile; imshow(stage2_img, []); axis image off; title('AFTER DRIFT');
        drawnow;
        save_cycle_figure(figA,    "before_kick_drift", it, RUN_TAG);
    end

    cur = stage2_img;

    % ---- choose the "most recent" window start for the S-field plot ----
    Tcur = numel(dp_x_hist);
    Nw   = min(SParams.Nwin, Tcur);
    t0_recent = max(0, Tcur - Nw);
    SParams.S_THR  = s_rule_thr(SParams, Nw, Tau);   % the S-field window's threshold (S_RULE)
    S_THR_hist(it) = SParams.S_THR;

    cycleData.NwinPerCycle(1,it) = uint16(Nw);
    cycleData.t0PerCycle(1,it)   = uint16(t0_recent);

    % ---- (B) S magnitude vs start (HEATMAP + COLORBAR + optional S=2 contour) ----
    if SHOW_S_FIELD_FIG
        if AN.ENABLE
            % same field, plus S of D*M/D for the metric rescalings of Part 4E
            [Sfine_final, maskFine_final, Scoarse, maskC, ScoarsePrev, an_Smetric_] = ...
                Sfield_snapshot(dp_x_hist, row0, Tau, rows, cols, ...
                                t0_recent, Nw, SParams, SDIST.METRIC_F);
        else
            [Sfine_final, maskFine_final, Scoarse, maskC, ScoarsePrev] = ...
                Sfield_snapshot(dp_x_hist, row0, Tau, rows, cols, ...
                                t0_recent, Nw, SParams);
        end
        cycleData.S(:,:,it)    = Sfine_final;
        cycleData.mask(:,:,it) = maskFine_final;
        % ---- Part 4: distribution of S on the measured lattice (never the image) ----
        if AN.ENABLE
            an_SmV_ = reshape(an_Smetric_, [], an_nF);
            R_ = an_sdist_row(Scoarse(maskC), an_SmV_(maskC(:), :), SDIST);
            an_Nw4(it+1)  = Nw;              % S here spans kicks t0+1 .. t0+Nw
            an_nvalid(it+1) = R_.n;  an_hist(it+1,:) = R_.hist;  an_over(it+1) = R_.over;
            an_Ple(it+1,:) = R_.Ple;  an_mom(it+1,:) = R_.mom;  an_quant(it+1,:) = R_.quant;
            an_bshare(it+1,:) = R_.bshare;
            an_mPle(:,it+1,:) = reshape(R_.mPle, an_nF, 1, []);
            an_mHist(:,it+1,:) = reshape(R_.mHist, an_nF, 1, []);
            an_mMean(:,it+1) = R_.mMean(:);
            clear R_ an_SmV_ an_Smetric_
        end
        % -------------------- CURRENT-LOCATION ONLY ANALYSIS --------------------

        % Two families of mask, and they are not interchangeable:
        %
        %   *C  (validC/blueC/yellowC) live on the FIELD_STEP lattice and hold
        %       the values actually measured. Every NUMBER comes from these.
        %   Mask (valid/blueMask/yellowMask) live at full resolution and come
        %       from the interpolated display copy. Only pictures use these.
        %
        % They used to be the same object: the fine masks were built from the
        % smoothed, upsampled field and then counted. That reported a
        % low-stretch fraction of 0.012 where the truth is 0.059, because both
        % the smoothing and the linear interpolation erode the low set from
        % its boundary inward (Sfield_snapshot has the measurements). Counting
        % on the lattice removes the bias outright rather than reducing it,
        % and costs nothing.
        if isempty(Sfine_final) || isempty(maskFine_final) || ~any(maskFine_final(:))
            warning('cycle %d: current-location S-field is empty; skipping current-location analysis.', it);

            valid      = false(rows, cols);
            blueMask   = false(rows, cols);
            yellowMask = false(rows, cols);
            validC     = false(size(Scoarse));
            blueC      = validC;
            yellowC    = validC;

        else
            % ---- MEASURED, on the lattice that was evaluated ----
            validC  = maskC & isfinite(Scoarse);
            blueC   = validC & (Scoarse <= SParams.S_THR);
            yellowC = validC & (Scoarse >  SParams.S_THR);

            % ---- DISPLAY ONLY, at full resolution ----
            valid      = maskFine_final & isfinite(Sfine_final);
            blueMask   = valid & (Sfine_final <= SParams.S_THR);   % low stretch at current location
            yellowMask = valid & (Sfine_final >  SParams.S_THR);   % high stretch at current location

        end

        % one measured lattice cell stands for this many full-resolution px
        cellArea = SParams.FIELD_STEP^2;

        % ---- cross-check: do the two framings agree on the AREA? ----
        % S_start indexes material by seed, blueC by current position. They
        % are the low-stretch fraction of two DIFFERENT sets of initial
        % conditions: the window W, and its preimage T^-N(W). Area
        % preservation makes those two sets the same size, but it only makes
        % the fractions equal when W is INVARIANT -- and the display window is
        % not: material flows in and out through its top and bottom edges.
        %
        % The invariant domain is one full momentum period. Every mode is
        % exactly periodic in y with period cols/Tau (shifting y by that moves
        % the next drift by exactly cols), which here is 3840 px, twice the
        % 1920 px window. On a full period the two fractions agree to +-0.0001
        % in ALL three modes. On the half-period window they agree only
        % through statistical homogeneity in y:
        %   annealed   independent stationary kicks are homogeneous in y, so
        %              they track: worst |diff| 0.0062 over 12 cycles x 5
        %              realisations. A miss here really does mean a broken
        %              sweep, so this stays a hard assert.
        %   quenched / cosine   one fixed kick has resonances at fixed momenta,
        %              and the window cuts through them. Cosine at K_STD=0.5
        %              puts the main island mid-window and differs by 0.0243 at
        %              N=3 -- physics, not a bug. Printed, not asserted.
        if LAG.ENABLE && lag_valid(it) && nnz(validC) > 0
            f_start_ = mean(cycleData.S_start(:,:,it) <= SParams.S_THR, 'all');
            f_now_   = nnz(blueC) / nnz(validC);
            if strcmp(KICK_MODE, 'annealed')
                assert(abs(f_start_ - f_now_) < 0.02, ...
                       ['cycle %d: S_start and S_now disagree on the low-stretch ' ...
                        'fraction (%.5f vs %.5f). For annealed kicks they track ' ...
                        'to ~0.006; one of the two sweeps is wrong.'], ...
                       it, f_start_, f_now_);
            else
                fprintf(['  low fraction: seed-indexed %.5f | current-position %.5f ' ...
                         '(%+.4f; not expected to match in %s mode)\n'], ...
                        f_start_, f_now_, f_start_ - f_now_, KICK_MODE);
            end
        end

        % ---- coherence length of log S on the measured lattice ----
        % Lattice lags are converted to pixels inside the helper, so xi is in
        % px whatever FIELD_STEP is.
        if XI.ENABLE && any(validC(:))
            [xi_rad(it), xi_x(it), xi_y(it), xi_R2(it)] = ...
                coherence_length(Scoarse, validC, SParams.FIELD_STEP, XI.MAX_LAG);
        end

        % ---- PURPLE overlay: material that dropped from S > S_THR to S <= S_THR ----
        % This follows the PARCEL, not the screen pixel. Every pixel of the
        % current frame is the end of an orbit, so stepping it back one kick
        % gives where that same material sat at the end of the previous cycle,
        % and S_prev is read there. Comparing S_prev(i,j) against
        % Sfine_final(i,j) directly -- which is what this used to do -- pairs
        % up different parcels: material moves a median ~245 px in one step at
        % these settings, and the two versions agree on under half the pixels
        % they flag.
        %
        % Note the two fields are measured over windows of different length
        % (N = it-1 and N = it), and S grows with N, so this marks material
        % whose stretching fell below threshold DESPITE a longer measurement
        % window. That is the interesting event, and it is rarer than the old
        % version suggested: ~2.5% of the frame at Nwin=12.
        %
        % The threshold is SParams.S_THR. The previous version tested a
        % hard-coded 4.8 while every label around it said 2.
        y2bMask_final = false(rows, cols);
        S_THR_prev_ = s_rule_thr(SParams, min(SParams.Nwin, max(it-1, 0)), Tau);   % the previous cycle's field threshold
        if SHOW_Y2B_MAGENTA && it > 1 && ~isempty(S_prev_final) && any(valid(:))
            % smaller blocks than the upsampler uses: this loop keeps ~8
            % full-block temporaries alive at once, not two
            blk = max(1, floor(5e5 / max(cols,1)));
            for r0b = 1:blk:rows
                r1b = min(rows, r0b + blk - 1);
                [Xb, Yb] = meshgrid(1:cols, r0b:r1b);

                % one exact inverse step with THIS cycle's kick (0-based)
                y1b = Yb - 1;  x1b = Xb - 1;
                xpb = x1b - Tau*(y1b - row0);
                x0f = floor(xpb);
                i0b = mod(x0f, cols);  i1b = mod(i0b + 1, cols);
                dpb = dp_x(i0b+1) + (dp_x(i1b+1) - dp_x(i0b+1)) .* (xpb - x0f);
                ypb = y1b - dpb;

                % wrap onto the displayed torus, back to 1-based, then read
                % S_prev on its own regular grid
                xq = min(max(mod(xpb, cols) + 1, 1), cols);
                yq = min(max(mod(ypb, rows) + 1, 1), rows);
                Sp = interp2(double(S_prev_final), xq, yq, 'linear');

                y2bMask_final(r0b:r1b, :) = valid(r0b:r1b, :) & isfinite(Sp) & ...
                                            (Sp > S_THR_prev_) & ...
                                            (Sfine_final(r0b:r1b, :) <= SParams.S_THR);
            end
            clear Xb Yb y1b x1b xpb x0f i0b i1b dpb ypb xq yq Sp
        end
        % This one number stays at display resolution, unavoidably: the parcel
        % that lands on a given pixel came from an arbitrary point of the
        % previous frame, not from a lattice node, so S_prev has to be
        % interpolated somewhere no matter what. Numerator and denominator are
        % both counted on the same fine grid, so the ratio is at least
        % self-consistent, but it inherits the reconstruction error the
        % lattice-based fractions above no longer have -- read it as a trend
        % across cycles rather than as a calibrated area.
        y2b_area_px(it) = nnz(y2bMask_final);
        denom = nnz(valid);
        if denom > 0, y2b_frac(it) = y2b_area_px(it) / denom; else, y2b_frac(it) = 0; end

        % ---- the same re-entry event, measured three independent ways ----
        % overlay : Eulerian, as drawn (purple) -- one step back, wrap, bilinear read
        %           of last cycle's field (y2b_frac above)
        % exact   : Eulerian, S_{N-1} read off each pixel's OWN orbit inside
        %           this cycle's sweep -- no step back, no wrap, no interpolation
        % tracers : Lagrangian, haz_reent*haz_f
        % They should track. Measured on this run's kicks, exact agrees with
        % the tracers to within +-3% at every cycle, and the overlay runs 4-13%
        % HIGH. Two causes, both in the overlay path:
        %   * y wraps at rows, but the dynamics is not periodic in y with that
        %     period (shifting y by rows moves the next drift by Tau*rows =
        %     cols/2, half a period in x). For the ~2% of pixels whose step back
        %     crosses the top or bottom edge, the wrap reads an unrelated
        %     parcel. That is all of the excess up to N=7.
        %   * the bilinear read interpolates S, a log-normal field, across
        %     gradients that steepen as it filaments. Negligible early, it is
        %     +7% by N=12 and overtakes the wrap.
        % The purple overlay is left exactly as it was so annealed output
        % stays bit-identical; these numbers say how far to trust it.
        %
        % In quenched or cosine mode only the overlay-vs-exact comparison keeps
        % its meaning: both are Eulerian, over the material currently in the
        % window. The tracers count the material that STARTED there, which for
        % a structured map is a different population (see the area
        % cross-check above), so exact-vs-tracers can legitimately part.
        reent_eul_magenta(it) = y2b_frac(it);
        if it > 1 && ~isempty(ScoarsePrev) && nnz(validC) > 0
            reent_eul_exact(it) = nnz(blueC & (ScoarsePrev > s_rule_thr(SParams, Nw-1, Tau))) / nnz(validC);
        end
        clear ScoarsePrev
        if it > 1
            fprintf(['  re-entry, fraction of frame: magenta %.5f | exact Eulerian %.5f ' ...
                     '| tracers %.5f\n'], ...
                    reent_eul_magenta(it), reent_eul_exact(it), reent_lag(it));
        end
        cycleData.y2bMask(:,:,it) = y2bMask_final;

        % -------------------- low-stretch blob areas this cycle --------------------
        % One blob = one connected component of the low-stretch set S <= S_THR,
        % taken on the MEASURED lattice and converted to full-resolution px^2.
        %
        % These used to be components of the full-resolution blueMask, i.e. of
        % the interpolated picture. Structure finer than FIELD_STEP in that
        % image is reconstruction: the upsampler cannot invent detail between
        % two samples, so a component a few px across was an artefact of
        % drawing rather than a measured island.
        %
        % What a blob count can and cannot tell you here: measured against the
        % 1 px truth, the S<=2 set breaks into 348 components whose MEDIAN area
        % is 1 px, so the raw count is dominated by isolated pixels where the
        % field just dips under the threshold. The area is not -- the 27
        % components of >=64 px hold 94% of the low-stretch area and the 13 of
        % >=256 px hold 82%. Treat total/largest/top-k AREA as the physical
        % quantity and the bare COUNT as resolution- and threshold-sensitive.
        CC_low_meas = get_CC_full(blueC, SParams.BLOB_CONN);

        if isempty(CC_low_meas)
            aLow_full = [];
        else
            aLow_full = cellfun(@numel, CC_low_meas(:)) * cellArea;
            aLow_full = sort(aLow_full(:), 'descend');
            blob_area_history{it} = aLow_full;
        end

        n_low_blobs_fullres(it) = numel(aLow_full);

        if ~isempty(aLow_full)
            total_low_blob_area_px_fullres(it)   = sum(aLow_full);
            largest_low_blob_area_px_fullres(it) = aLow_full(1);

            k3 = min(3, numel(aLow_full));
            k5 = min(5, numel(aLow_full));

            top3_low_blob_area_px_fullres(it) = sum(aLow_full(1:k3));
            top5_low_blob_area_px_fullres(it) = sum(aLow_full(1:k5));

            kk = min(TOPK_LOW_BLOBS, numel(aLow_full));
            low_blob_rank_area_px_fullres(it,1:kk) = aLow_full(1:kk);
        else
            total_low_blob_area_px_fullres(it)   = 0;
            largest_low_blob_area_px_fullres(it) = 0;
            top3_low_blob_area_px_fullres(it)    = 0;
            top5_low_blob_area_px_fullres(it)    = 0;
        end

        % -------------------- CURRENT-LOCATION blue/yellow area --------------------
        % Counted on the measured lattice, reported in full-resolution px^2 so
        % the absolute areas keep the units every downstream plot expects.
        % The FRACTION is the lattice estimate directly: the share of sampled
        % points with S <= S_THR is an unbiased estimator of the area fraction
        % of {S <= S_THR}, at any FIELD_STEP (measured bias <= 4e-4 against 1 px
        % truth for steps 2-16, in every case well under its own sampling
        % noise). Counting the upsampled picture instead returned 0.012 where
        % the truth is 0.059.
        area_blue_px(it)   = nnz(blueC)   * cellArea;
        area_yellow_px(it) = nnz(yellowC) * cellArea;
        area_total_px(it)  = nnz(validC)  * cellArea;

        if nnz(validC) > 0
            frac_blue(it)   = nnz(blueC)   / nnz(validC);
            frac_yellow(it) = nnz(yellowC) / nnz(validC);
        else
            frac_blue(it)   = NaN;
            frac_yellow(it) = NaN;
        end

        % -------------------- BLOB COUNTS (CONNECTED COMPONENTS) --------------------
        % Taken on the measured lattice. SParams.BLOB_STEP used to downsample
        % blueMask again here; that is now redundant, because blueC already IS
        % the sampled grid, and stacking a second decimation on top of it only
        % threw away resolution the monodromies had already paid for.
        [nB, aB] = blob_stats_any(blueC,   SParams.BLOB_CONN);
        [nY, aY] = blob_stats_any(yellowC, SParams.BLOB_CONN);

        n_blue_blobs(it)   = nB;
        n_yellow_blobs(it) = nY;

        if ~isempty(aB)
            aBpx = aB(:) * cellArea;
            mean_blue_blob_area_px(it) = mean(aBpx);
            med_blue_blob_area_px(it)  = median(aBpx);
            max_blue_blob_area_px(it)  = max(aBpx);
        end
        if ~isempty(aY)
            aYpx = aY(:) * cellArea;
            mean_yellow_blob_area_px(it) = mean(aYpx);
            med_yellow_blob_area_px(it)  = median(aYpx);
            max_yellow_blob_area_px(it)  = max(aYpx);
        end

        fprintf(['cycle %2d | blue(S<=%.2f): area=%7d (%.3f) blobs=%4d' ...
                 ' | yellow: area=%7d (%.3f) blobs=%4d\n'], ...
            it, SParams.S_THR, area_blue_px(it), frac_blue(it), n_blue_blobs(it), ...
            area_yellow_px(it), frac_yellow(it), n_yellow_blobs(it));

        % ---- RULE_CMP: the same S-field under both rules, side by side ----
        if RULE_CMP.ENABLE && ~isempty(Sfine_final) && any(valid(:))
            spF_ = SParams;  spF_.S_RULE = 'fixed';
            spD_ = SParams;  spD_.S_RULE = 'drift';
            thrC_ = [s_rule_thr(spF_, Nw, Tau), s_rule_thr(spD_, Nw, Tau)];
            cmp_thr(it, :) = thrC_;
            for r_ = 1:2                       % measured lattice, as frac_blue and n_blue_blobs
                lowC_ = validC & (Scoarse <= thrC_(r_));
                cmp_frac(it, r_)   = nnz(lowC_) / max(nnz(validC), 1);
                cmp_nblobs(it, r_) = blob_stats_any(lowC_, SParams.BLOB_CONN);
            end
            fprintf('         both rules: S<=%.2f share %.4f blobs %d | S<=S_drift(%d)=%.2f share %.4f blobs %d\n', ...
                    thrC_(1), cmp_frac(it,1), cmp_nblobs(it,1), Nw, thrC_(2), cmp_frac(it,2), cmp_nblobs(it,2));

            figR = figure(fignum(FIG_OFFSET + 4100, it, KEEP_FIGS_PER_CYCLE)); clf;
            set(figR, 'Color', 'w', 'Position', [60 80 1700 900], ...
                'Name', sprintf('Cycle %d: S <= %.2f vs S <= S_drift(%d) on the kick-drift image', it, thrC_(1), Nw));
            tiledlayout(figR, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
            ruleName_ = {sprintf('S \\leq %.2f  (fixed)', thrC_(1)), ...
                         sprintf('S \\leq S_{drift}(%d) = %.2f', Nw, thrC_(2))};
            for r_ = 1:2
                axR_ = nexttile;
                imshow(min(max(stage2_img, 0), 1)); axis image off; hold(axR_, 'on');
                lowF_ = valid & (Sfine_final <= thrC_(r_));
                overlay_mask_rgb(lowF_,          RULE_CMP.TEAL,   RULE_CMP.ALPHA);
                overlay_mask_rgb(valid & ~lowF_, RULE_CMP.YELLOW, RULE_CMP.ALPHA);
                contour(axR_, Sfine_final, thrC_(r_) * [1 1], 'LineColor', C.orange, 'LineWidth', 1.0);
                title(axR_, sprintf('%s:  teal %.1f%% of the frame,  %d blobs', ruleName_{r_}, ...
                      100 * cmp_frac(it, r_), cmp_nblobs(it, r_)), 'FontSize', 11);
                hold(axR_, 'off');
            end
            sgtitle(figR, sprintf(['cycle %d (%s): the same S-field (window Nw = %d, cycles %d-%d) under both rules' ...
                    '   |   teal = low-stretch, yellow = stretched, orange = the threshold'], ...
                    it, KICK_MODE, Nw, t0_recent, it), 'FontSize', 11);
            drawnow;
            save_cycle_figure(figR, "rule_compare", it, KICK_MODE);
            clear spF_ spD_ thrC_ lowC_ lowF_ axR_ r_ ruleName_
        end

        figS = figure(fignum(FIG_OFFSET + 5000, it, KEEP_FIGS_PER_CYCLE)); clf;
        set(figS,'Color','w','Position',[1000 80 900 900], ...
            'Name', sprintf('Cycle %d: S-field at CURRENT locations (banded regions)', it));

        % ---- build a discrete band label image from Sfine_final ----
        %   1: S<1.0           7: 2.2<S<=2.5
        %   2: 1.0<=S<1.3      8: 2.5<S<=2.7
        %   3: 1.3<=S<1.5      9: 2.7<S<=3.0
        %   4: 1.5<=S<1.8      10: 3.0<S<=3.5
        %   5: 1.8<=S<=2.0     11: 3.5<S<=4.0
        %   6: 2.0<S<=2.2      12: S>4.0
        Sf = Sfine_final * (SParams.S_THR_FIXED / SParams.S_THR);   % 'drift': bands of S / S_THR, scaled to the fixed edges
        Mf = maskFine_final;
        Lband = zeros(size(Sf), 'uint8');
        Lband(Mf & Sf <  1.0)                        = 1;
        Lband(Mf & Sf >= 1.0 & Sf <  1.3)            = 2;
        Lband(Mf & Sf >= 1.3 & Sf <  1.5)            = 3;
        Lband(Mf & Sf >= 1.5 & Sf <  1.8)            = 4;
        Lband(Mf & Sf >= 1.8 & Sf <= 2.0)            = 5;
        Lband(Mf & Sf >  2.0 & Sf <= 2.2)            = 6;
        Lband(Mf & Sf >  2.2 & Sf <= 2.5)            = 7;
        Lband(Mf & Sf >  2.5 & Sf <= 2.7)            = 8;
        Lband(Mf & Sf >  2.7 & Sf <= 3.0)            = 9;
        Lband(Mf & Sf >  3.0 & Sf <= 3.5)            = 10;
        Lband(Mf & Sf >  3.5 & Sf <= 4.0)            = 11;
        Lband(Mf & Sf >  4.0)                         = 12;

        % 12 S bins: oranges below S = 2 (darkest = least stretched), blues above
        band_cmap = kd3_sbins12();

        % The colour definitions are constant, so save them only once.
        if it == 1
            visualization = struct();

            visualization.SColorMap = cmap_blue_yellow;
            visualization.BandColorMap = band_cmap;
            visualization.DotColorMap = dot_cmap;

            visualization.SColorScale = "log";
            visualization.SColorLimits = [1 SParams.S_CLIP_MAX];
            visualization.SAlpha = SParams.FIELD_ALPHA;

            visualization.ContourLevel = SParams.S_THR;
            visualization.ContourColor = C.orange;
            visualization.ContourLineWidth = 1.1;

            visualization.TransitionColor = C.purple;
            visualization.TransitionAlpha = ...
                min(0.60, SParams.TRANS_ALPHA + 0.10);

            visualization.DotMarkerSize = 10;

            visualization.BandEdges = [ ...
                -Inf 1.0 1.3 1.5 1.8 2.0 ...
                2.2 2.5 2.7 3.0 3.5 4.0 Inf];

            visualization.OVERLAY_S_FIELD_ON_DOTS = ...
                OVERLAY_S_FIELD_ON_DOTS;

            cycleData.visualization = visualization;
        end

        hIm = imagesc(double(Lband));
        axis image off;
        set(hIm,'AlphaData', 1.0 * (Lband > 0));   % transparent outside any band
        colormap(figS, band_cmap);
        caxis([1.0, 12.5]);
        cb = colorbar;
        cb.Ticks      = 1:12;
        cb.TickLabels = {'S<1.0','1.0-1.3','1.3-1.5','1.5-1.8','1.8-2.0', ...
                         '2.0-2.2','2.2-2.5','2.5-2.7','2.7-3.0','3.0-3.5', ...
                         '3.5-4.0','S>4.0'};
        if strcmp(SParams.S_RULE, 'drift')
            cb.TickLabels = {'<0.50','0.50-0.65','0.65-0.75','0.75-0.90','0.90-1.0', ...
                             '1.0-1.1','1.1-1.25','1.25-1.35','1.35-1.5','1.5-1.75', ...
                             '1.75-2.0','>2.0'};
            cb.Label.String = sprintf('S / S_{drift}(%d) = S / %.2f', Nw, SParams.S_THR);
        end
        title(sprintf('cycle %d: S at CURRENT location (x_N,y_N) - banded regions | Nwin=%d, t0=%d | S_{THR}=%.2f', ...
              it, Nw, t0_recent, SParams.S_THR));

        hold on;
        % ---- orange S = 2 boundary line on top ----
        contour(Sfine_final, [SParams.S_THR SParams.S_THR], ...
                'LineWidth', 1.8, 'LineColor', C.orange);

        hold off;
        drawnow;
        save_cycle_figure(figS,    "banded_S_field", it, RUN_TAG);

        % ---- S-field at CURRENT (FINAL) locations: standalone heatmap ----
        if ~isempty(Sfine_final)
            figSF = figure(fignum(FIG_OFFSET + 5500, it, KEEP_FIGS_PER_CYCLE)); clf;
            set(figSF,'Color','w','Position',[1050 80 900 900], ...
                'Name', sprintf('Cycle %d: S-field at CURRENT locations', it));

            hImF = imagesc(Sfine_final);
            axis image off;
            set(hImF,'AlphaData', 1.0 * maskFine_final);
            colormap(figSF, cmap_blue_yellow);
            colorbar;
            apply_log_S_cmap(gca, SParams.S_CLIP_MAX);
            title(sprintf('cycle %d: S at CURRENT location (x_N,y_N) | Nwin=%d, t0=%d  [log scale, max=%.1f]', ...
                  it, Nw, t0_recent, SParams.S_CLIP_MAX));

            hold on;

            if SParams.SHOW_ONLY_THR_CONTOUR
                contour(Sfine_final, [SParams.S_THR SParams.S_THR], 'LineColor', C.orange, 'LineWidth', 1.5);
            else
                contour(Sfine_final, [1.2 1.5 2.0 3.0 4.0], 'LineColor', C.ink2, 'LineWidth', 0.6);
            end

            % PURPLE overlay: S > S_THR last cycle, S <= S_THR now
            if SHOW_Y2B_MAGENTA && any(y2bMask_final(:))
                overlay_mask_rgb(y2bMask_final, C.purple, ...
                                 min(0.60, SParams.TRANS_ALPHA + 0.10));
            end

            hold off;
            drawnow;
            save_cycle_figure(figSF,   "continuous_S_field", it, RUN_TAG);
        end

        % ---- 3-PANEL HISTOGRAM of S distribution per cycle ----
        if ~isempty(Sfine_final)
            Svals = Sfine_final(maskFine_final & isfinite(Sfine_final));

            figH = figure(fignum(FIG_OFFSET + 7000, it, KEEP_FIGS_PER_CYCLE)); clf;
            set(figH,'Color','w','Position',[80 540 2350 420], ...
                'Name', sprintf('Cycle %d: S-distribution histograms', it));
            tiledlayout(1,5,'TileSpacing','compact','Padding','compact');

            % --- Panel 1: 0 <= S <= 2.0 (low-stretch zone) ---
            nexttile;
            seg1 = Svals(Svals >= 0 & Svals <= 2.0);
            edges1 = 0:0.05:2.0;
            histogram(seg1, edges1, 'FaceColor', [0.20 0.45 0.85], 'EdgeColor','none');
            hold on;
            if ~isempty(seg1)
                xline(mean(seg1), '--', 'Color',[0.0 0.2 0.6], 'LineWidth',1.5, ...
                      'Label', sprintf('mean=%.3f', mean(seg1)), ...
                      'LabelHorizontalAlignment','left');
            end
            xline(SParams.S_THR, '-', 'Color',[0 0 0], 'LineWidth',1.4, ...
                  'Label',sprintf('S_{THR}=%.2f', SParams.S_THR),'LabelHorizontalAlignment','left');
            xlim([0 2.0]); grid on;
            xlabel('S level'); ylabel('pixel count');
            title(sprintf('Low-stretch (0 <= S <= 2.0)  n=%d', numel(seg1)));

            % --- Panel 2: 2.0 < S <= 6.0 (high-stretch zone) ---
            nexttile;
            seg2 = Svals(Svals > 2.0 & Svals <= 6.0);
            edges2 = 2.0:0.1:6.0;
            histogram(seg2, edges2, 'FaceColor', [0.95 0.55 0.10], 'EdgeColor','none');
            hold on;
            if ~isempty(seg2)
                xline(mean(seg2), '--', 'Color',[0.6 0.25 0.0], 'LineWidth',1.5, ...
                      'Label', sprintf('mean=%.3f', mean(seg2)), ...
                      'LabelHorizontalAlignment','left');
            end
            xlim([2.0 6.0]); grid on;
            xlabel('S level'); ylabel('pixel count');
            title(sprintf('High-stretch (2.0 < S <= 6.0)  n=%d', numel(seg2)));

            % --- Panel 3: S > 6.0 (extreme stretch) - upper limit auto-chosen ---
            nexttile;
            seg3 = Svals(Svals > 6.0);
            if ~isempty(seg3)
                upper3 = min(max(seg3), 100);   % cap at 100 for sanity
                edges3 = 6.0:max(0.25,(upper3-6)/40):upper3;
            else
                upper3 = 30;
                edges3 = 6:1:upper3;
            end
            histogram(seg3, edges3, 'FaceColor', [0.85 0.10 0.10], 'EdgeColor','none');
            hold on;
            if ~isempty(seg3)
                xline(mean(seg3), '--', 'Color',[0.5 0 0], 'LineWidth',1.5, ...
                      'Label', sprintf('mean=%.3f', mean(seg3)), ...
                      'LabelHorizontalAlignment','left');
            end
            xlim([6.0 upper3]); grid on;
            xlabel('S level'); ylabel('pixel count');
            title(sprintf('Extreme (S > 6.0)  n=%d', numel(seg3)));

            % --- Panel 4: 0 <= S <= 2.0  COLOR-CLASSIFIED by rendered cmap color ---
            % Each S<=2 pixel is classified by what color the OLD blue-yellow
            % colormap (before Stage 3; formula below) rendered it as (LOG caxis range):
            %   - if R > B in the rendered RGB -> "yellow-leaning" -> orange bar
            %   - if R <= B                    -> "teal-leaning"   -> blue bar
            nexttile;
            seg4 = Svals(Svals >= 0 & Svals <= 2.0);
            edges4 = 0:0.05:2.0;
            cax_lo = 1.0;  cax_hi = SParams.S_CLIP_MAX;
            % log-scale t (matches 'ColorScale','log' rendering)
            seg4_safe = max(seg4, cax_lo);
            tvals = (log(seg4_safe) - log(cax_lo)) / max(eps, (log(cax_hi) - log(cax_lo)));
            tvals = min(1, max(0, tvals));
            % rendered RGB at each pixel using the OLD blue-yellow formula
            R4 = 0.0 *(1-tvals).^2 + 0.129*2.*tvals.*(1-tvals) + 0.993*tvals.^2;
            B4 = 0.35*(1-tvals).^2 + 0.692*2.*tvals.*(1-tvals) + 0.144*tvals.^2;
            yellow_mask = (R4 > B4);
            seg4_yellow = seg4(yellow_mask);
            seg4_teal   = seg4(~yellow_mask);

            % bin both groups on the same edges, then stack
            counts_teal   = histcounts(seg4_teal,   edges4);
            counts_yellow = histcounts(seg4_yellow, edges4);
            centers4 = 0.5*(edges4(1:end-1)+edges4(2:end));
            hb = bar(centers4, [counts_teal; counts_yellow]', ...
                     'stacked', 'BarWidth', 1.0, 'EdgeColor','none');
            hb(1).FaceColor = [0.20 0.45 0.85];   % teal-side -> blue bar
            hb(2).FaceColor = [0.95 0.55 0.10];   % yellow-side -> orange bar
            hold on;
            xline(SParams.S_THR, '-', 'Color',[0 0 0], 'LineWidth',1.4, ...
                  'Label',sprintf('S_{THR}=%.2f', SParams.S_THR),'LabelHorizontalAlignment','left');
            xlim([0 2.0]); grid on;
            xlabel('S level'); ylabel('pixel count');
            title(sprintf('S<=2 by color in the OLD blue-yellow map  teal=%d  yellow-spill=%d', ...
                          numel(seg4_teal), numel(seg4_yellow)));
            legend({'teal-side (R<=B)','yellow-spill (R>B)'}, ...
                   'Location','northeast','FontSize',8);

            % --- Panel 5: 2.0 < S <= S_CLIP_MAX  COLOR-CLASSIFIED (reverse spillage) ---
            % Check if high-stretch pixels incorrectly render as teal under LOG scale.
            nexttile;
            seg5 = Svals(Svals > 2.0 & Svals <= cax_hi);
            edges5 = 2.0:max(0.1, (cax_hi-2.0)/35):cax_hi;
            seg5_safe = max(seg5, cax_lo);
            tvals5 = (log(seg5_safe) - log(cax_lo)) / max(eps, (log(cax_hi) - log(cax_lo)));
            tvals5 = min(1, max(0, tvals5));
            R5 = 0.0 *(1-tvals5).^2 + 0.129*2.*tvals5.*(1-tvals5) + 0.993*tvals5.^2;
            B5 = 0.35*(1-tvals5).^2 + 0.692*2.*tvals5.*(1-tvals5) + 0.144*tvals5.^2;
            teal_mask5 = (R5 <= B5);
            seg5_teal   = seg5(teal_mask5);
            seg5_yellow = seg5(~teal_mask5);

            counts_teal5   = histcounts(seg5_teal,   edges5);
            counts_yellow5 = histcounts(seg5_yellow, edges5);
            centers5 = 0.5*(edges5(1:end-1)+edges5(2:end));
            hb5 = bar(centers5, [counts_teal5; counts_yellow5]', ...
                      'stacked', 'BarWidth', 1.0, 'EdgeColor','none');
            hb5(1).FaceColor = [0.20 0.45 0.85];   % teal-side -> blue bar
            hb5(2).FaceColor = [0.95 0.55 0.10];   % yellow-side -> orange bar
            hold on;
            xline(SParams.S_THR, '-', 'Color',[0 0 0], 'LineWidth',1.4, ...
                  'Label',sprintf('S_{THR}=%.2f', SParams.S_THR),'LabelHorizontalAlignment','right');
            xlim([2.0 cax_hi]); grid on;
            xlabel('S level'); ylabel('pixel count');
            title(sprintf('2.0<S<=%.1f by color in the OLD blue-yellow map  yellow=%d  blue-spill=%d', ...
                          cax_hi, numel(seg5_yellow), numel(seg5_teal)));
            legend({'blue-spill (R<=B)','yellow-side (R>B)'}, ...
                   'Location','northeast','FontSize',8);

            sgtitle(sprintf('Cycle %d: S-level distributions  (total valid=%d)  log-caxis=[%.2f, %.2f]', ...
                    it, numel(Svals), cax_lo, cax_hi), 'FontWeight','bold');
            drawnow;
            save_cycle_figure(figH,    "S_histograms", it, RUN_TAG);

            % ---- PER-CYCLE BLOB MAP (mirrors final blob figure 7001) ----
            figBlob = figure(fignum(FIG_OFFSET + 8000, it, KEEP_FIGS_PER_CYCLE)); clf;
            set(figBlob,'Color','w','Position',[100 60 1100 950], ...
                'Name', sprintf('Cycle %d: S-field + numbered low-stretch blobs', it));
            hImB = imagesc(Sfine_final);
            set(hImB,'AlphaData', double(maskFine_final));
            axis image off;
            colormap(gca, cmap_blue_yellow); colorbar;
            apply_log_S_cmap(gca, SParams.S_CLIP_MAX);

            % Everything about the blobs here -- the count in the title, the
            % coloured patches, the numbering and the quoted areas -- comes
            % from CC_low_meas, the components of the MEASURED lattice. Only
            % the S heatmap and the S_THR contour behind them are display
            % resolution.
            %
            % These were briefly two different sets: the title quoted the
            % measured count while the overlay numbered the components of the
            % full-resolution display mask, so the figure showed "N blobs" over
            % several hundred numbered labels, with A_k in raw display pixels
            % and never converted through cellArea. Same defect as counting the
            % picture in the first place, just moved into the annotation.
            nB_cyc = numel(CC_low_meas);
            title(sprintf(['cycle %d: s_1(x_N,y_N)  |  S_{THR}=%.1f  |  Nwin=%d  |  ' ...
                           '%d blobs measured at %d px  (%.3f of frame)  |  ' ...
                           '%d largest labelled'], ...
                          it, SParams.S_THR, Nw, n_low_blobs_fullres(it), ...
                          SParams.FIELD_STEP, frac_blue(it), ...
                          min(n_low_blobs_fullres(it), TOPK_BLOB_LABELS)));
            hold on;
            % S=S_THR boundary
            contour(Sfine_final, [SParams.S_THR SParams.S_THR], 'LineColor', C.orange, 'LineWidth', 1.5);

            % sort blobs by area (largest first) and overlay numbered labels
            if nB_cyc > 0
                step_c = SParams.FIELD_STEP;
                areas_cyc = cellfun(@numel, CC_low_meas(:));      % lattice cells
                [areas_sorted, sort_idx] = sort(areas_cyc, 'descend');
                cmap_blobs_cyc = kd3_blobfill(max(nB_cyc,1));
                [Hc, Wc] = size(blueC);                           % lattice dims

                % build a single label image: cell value = blob rank (1..nB_cyc)
                if nB_cyc < 65535
                    label_img = zeros(Hc, Wc, 'uint16');
                else
                    label_img = zeros(Hc, Wc, 'uint32');
                end
                for k = 1:nB_cyc
                    label_img(CC_low_meas{sort_idx(k)}) = k;
                end
                blob_mask_all = label_img > 0;
                rgb_overlay = ind2rgb(label_img, [0 0 0; cmap_blobs_cyc]);
                % lattice image over a full-resolution axis: place it on the
                % pixels it represents, as fig 7001 does
                hBk = image(rgb_overlay, ...
                            'XData', [1, (Wc-1)*step_c + 1], ...
                            'YData', [1, (Hc-1)*step_c + 1]);
                set(hBk,'AlphaData', 0.35 * double(blob_mask_all));
                clear rgb_overlay label_img blob_mask_all;

                % numbered text labels on the largest blobs only. Every
                % component still gets its coloured patch above -- that is one
                % image call -- but a text object per component means ~5,700
                % three-line labels with background boxes stacked on top of
                % each other at FIELD_STEP = 1, most of them reading "1px".
                nLab = min(nB_cyc, TOPK_BLOB_LABELS);
                for k = 1:nLab
                    idx_lin_k = CC_low_meas{sort_idx(k)};
                    [ry_k, rx_k] = ind2sub([Hc Wc], idx_lin_k);
                    cx_k = (mean(rx_k)-1)*step_c + 1;   % lattice -> pixel
                    cy_k = (mean(ry_k)-1)*step_c + 1;
                    A_k  = areas_sorted(k) * cellArea;  % cells -> px^2
                    r_eq_k = sqrt(A_k / pi);
                    text(cx_k, cy_k, ...
                         sprintf('#%d\n%dpx\nr=%.1f', k, A_k, r_eq_k), ...
                         'Color','w','FontSize',7,'FontWeight','bold', ...
                         'HorizontalAlignment','center','VerticalAlignment','middle', ...
                         'BackgroundColor',[0 0 0 0.4]);
                end
            end
            hold off; drawnow;
            save_cycle_figure(figBlob, "blob_map", it, RUN_TAG);

        end
    else
        Sfine_final = []; maskFine_final = [];
    end

    % ---- (C) LOW-STRETCH dots + optional overlay of the S-field ----
    if SHOW_LOW_STRETCH_DOTS
        Pnow = SParams;
        Pnow.Nwin = Nw;

        % dots from your robust voting scheme
        [xyLow, xyHigh, sLow, sHigh, stats] = Smap_dots_snapshot(dp_x_hist, row0, Tau, Pnow, rows, cols);

        % Save the numerical dot information used by the overlay
        xyLow_history{it}  = single(xyLow);
        xyHigh_history{it} = single(xyHigh);
        dotStats_history{it} = stats;

        % ============ FIGURE: S-field at CURRENT (FINAL) locations on kick-drift map ============
        if ~isempty(Sfine_final)
            figC = figure(fignum(FIG_OFFSET + 4000, it, KEEP_FIGS_PER_CYCLE)); clf;
            set(figC,'Color','w','Position',[100 100 900 900], ...
                'Name', sprintf('Cycle %d: S-field at CURRENT locations (on kick-drift)', it));

            imshow(stage2_img, []);
            axis image off;
            hold on;

            % overlay S-field remapped to final (current) positions
            h3 = imagesc(Sfine_final);
            set(h3,'AlphaData', SParams.FIELD_ALPHA * maskFine_final);
            colormap(figC, cmap_blue_yellow);
            colorbar;
            apply_log_S_cmap(gca, SParams.S_CLIP_MAX);

            % contour at S = S_THR on the final-location field
            contour(Sfine_final, [SParams.S_THR SParams.S_THR], 'LineColor', C.orange, 'LineWidth', 1.5);

            % PURPLE overlay: S > S_THR last cycle, S <= S_THR now
            if SHOW_Y2B_MAGENTA && any(y2bMask_final(:))
                overlay_mask_rgb(y2bMask_final, C.purple, ...
                                 min(0.60, SParams.TRANS_ALPHA + 0.10));
            end

            % BANDED DOTS: each dot colored by its S-band
            if SHOW_DOTS_ON_S_FIELD
                plot_banded_dots([xyLow; xyHigh], [sLow; sHigh] * (SParams.S_THR_FIXED / SParams.S_THR), dot_cmap);
            end

            % the probe counts belong in the title only when the probes are
            % actually on the picture
            ttl4000 = sprintf(['cycle %d: S-field at CURRENT locations ' ...
                               '(S_{THR}=%.2f) | Nwin=%d'], ...
                              it, Pnow.S_THR, Pnow.Nwin);
            if SHOW_DOTS_ON_S_FIELD
                ttl4000 = sprintf('%s | probes: low=%d, stretched=%d of %d', ...
                                  ttl4000, stats.n_low, stats.n_high, stats.n_probes);
            end
            title(ttl4000);

            hold off;
            drawnow;
            save_cycle_figure(figC,    "S_on_kick_drift", it, RUN_TAG);
        end

        % store for next cycle comparison
        S_prev_final    = Sfine_final;
        mask_prev_final = maskFine_final;

        % MEMORY: drop this cycle's heavy temporaries before the next
        % iteration allocates its own.
        %
        % CC_low_cycle used to be built here too -- a second get_CC_full over
        % the full-resolution blueMask, holding one index list per component
        % at 1920x1920. Once the figure labels the measured components it has
        % no reader, so the pass is gone rather than merely freed; CC_low_meas
        % does the same job on the lattice at 1/FIELD_STEP^2 the size.
        clear blueMask yellowMask

    end

    % ============ BANDFIG: per-cycle figures A (all bands) and B (one per band) ============
    if BANDFIG.ENABLE && any(bfCycles == it)
        bandfig_fig_amount(bf, it, BANDFIG, MODE_TAG, bfFolder, cols);
        [bfPic_, bfY0_] = bandfig_pullback(img0, dp_x_hist, it, Tau, row0);
        for bfk_ = 1:3
            bandfig_fig_band(bf, bfk_, it, bfPic_, bfY0_, Sfine_final, maskFine_final, SParams, ...
                             cmap_blue_yellow, BANDFIG, MODE_TAG, bfFolder);
        end
        clear bfPic_ bfY0_ bfk_
    end

    % ---- CHECKPOINT after this cycle (saves only; changes nothing) ----
    if CHECKPOINT.EVERY > 0 && mod(it, CHECKPOINT.EVERY) == 0 && it < cycles
        ckpt_it_ = it;  ckpt_cycles_ = cycles;  ckpt_mode_ = KICK_MODE;  ckpt_rng_ = rng;
        % Full paths taken from the results file itself, so the checkpoint is
        % written next to full_cycle_data_<mode>.mat whatever MATLAB's current
        % folder is by now (matFileName is relative to the folder the run
        % started in; browsing into another folder mid-run changes pwd).
        ckpt_src_     = char(cycleData.Properties.Source);
        ckpt_dir_     = fileparts(ckpt_src_);
        ckpt_file_    = fullfile(ckpt_dir_, sprintf('checkpoint_%s_cycle%02d.mat', MODE_TAG, it));
        ckpt_results_ = fullfile(ckpt_dir_, sprintf('checkpoint_%s_cycle%02d_results.mat', MODE_TAG, it));
        copyfile(ckpt_src_, ckpt_results_, 'f');
        ckpt_vars_ = who;
        ckpt_skip_ = false(size(ckpt_vars_));
        for ckpt_i_ = 1:numel(ckpt_vars_)
            ckpt_v_ = eval(ckpt_vars_{ckpt_i_});
            ckpt_skip_(ckpt_i_) = isa(ckpt_v_, 'matlab.graphics.Graphics') || ...
                isa(ckpt_v_, 'matlab.io.MatFile') || strcmp(ckpt_vars_{ckpt_i_}, 'cycleData') || ...
                any(strcmp(ckpt_vars_{ckpt_i_}, {'ckpt_v_', 'ckpt_vars_', 'ckpt_skip_', 'ckpt_i_', ...
                                                 'ckpt_file_', 'ckpt_src_', 'ckpt_dir_'}));
        end
        clear ckpt_v_
        save(ckpt_file_, ckpt_vars_{~ckpt_skip_}, '-v7.3');
        fprintf('Checkpoint after cycle %d: %s and %s\n', it, ckpt_file_, ckpt_results_);
        % keep only the CHECKPOINT.KEEP most recent checkpoints
        ckpt_old_ = it - CHECKPOINT.KEEP * CHECKPOINT.EVERY;
        if isfinite(CHECKPOINT.KEEP) && ckpt_old_ >= 1
            ckpt_del_ = {fullfile(ckpt_dir_, sprintf('checkpoint_%s_cycle%02d.mat', MODE_TAG, ckpt_old_)), ...
                         fullfile(ckpt_dir_, sprintf('checkpoint_%s_cycle%02d_results.mat', MODE_TAG, ckpt_old_))};
            for ckpt_i_ = 1:2
                if isfile(ckpt_del_{ckpt_i_}), delete(ckpt_del_{ckpt_i_}); end
            end
        end
        clear ckpt_it_ ckpt_cycles_ ckpt_mode_ ckpt_rng_ ckpt_file_ ckpt_results_ ckpt_vars_ ...
              ckpt_skip_ ckpt_i_ ckpt_old_ ckpt_del_ ckpt_src_ ckpt_dir_
    end
end

final_img = cur;
% -------------------- SAVE VARIABLE-SIZED RUN DATA --------------------

% Exact random kick profiles used by the dynamics
cycleData.dp_x_hist = dp_x_hist;

% Dot positions and voting statistics
cycleData.xyLow_history = xyLow_history;
cycleData.xyHigh_history = xyHigh_history;
cycleData.dotStats_history = dotStats_history;

% -------------------- PER-CYCLE DIAGNOSTIC SERIES --------------------
% Saved for downstream analysis. haz_gross is the real conditional dropout,
% measured on the same material via the tracer lattice; haz_net is
% 1 - f(N)/f(N-1), which is NOT a hazard here because the low-stretch set is
% not nested in N (see haz_reent, the re-entry rate that breaks it).
cycleData.blob_area_history = blob_area_history;
cycleData.lag_valid = lag_valid;
cycleData.xi_start  = xi_start;
cycleData.haz_f     = haz_f;
cycleData.haz_inflow  = haz_inflow;
cycleData.haz_outflow = haz_outflow;
cycleData.reent_Sprev_hist = reent_Sprev_hist;  % S at N-1 of each re-entrant
cycleData.dwell_reent = dwell_reent;
cycleData.dwell_est   = dwell_est;
cycleData.age_risk    = age_risk;
cycleData.age_exits   = age_exits;
cycleData.reent_eul_magenta = reent_eul_magenta;
cycleData.reent_eul_exact   = reent_eul_exact;
cycleData.reent_lag         = reent_lag;
cycleData.a_rms_cycle = a_rms_cyc;   % rms of Tau*f'(x): the cross-mode comparator
cycleData.a_max_cycle = a_max_cyc;
cycleData.haz_gross = haz_gross;
cycleData.haz_net   = haz_net;
cycleData.haz_reent = haz_reent;
cycleData.haz_nprev = haz_nprev;
cycleData.xi_rad    = xi_rad;
cycleData.xi_x      = xi_x;
cycleData.xi_y      = xi_y;
cycleData.xi_R2     = xi_R2;

% Save the final kick-drift frame separately for convenient access
finalClipped = min(max(final_img,0),1);
cycleData.finalRGB = uint8(round(255*finalClipped));
fprintf('\nSim done: frames=%d, kicks=%d\n', n_frames, numel(dp_x_hist));
% -------------------- ADD-ON: save full SVD history --------------------

% -------------------- NEW FIGURE: blue/yellow area vs cycle --------------------
figure(FIG_OFFSET + 6001); clf;
set(gcf,'Color','w','Position',[120 80 720 420], 'Name','S-field low/high stretch area vs cycle');

plot(1:cycles, frac_blue,   'o-','LineWidth',1.5); hold on;
plot(1:cycles, frac_yellow, 'o-','LineWidth',1.5);
grid on; ylim([0 1]);
xlabel('cycle');
% Valid pixels are the starting locations where we were able to compute a trustworthy S value.
% fraction of valid S-field pixels = ((# of valid pixels S <= 2)/valid
% pixels) + ((# of valid pixels S > 2)/valid pixels) = 1
ylabel('fraction of valid S-field pixels'); %Out of all the start-pixels where we computed S, what percent are low-stretch (or high-stretch)
title(sprintf('Area fractions from S-field: low stretch %s, stretched above it', S_RULE_TXT));
legend(['low stretch (' S_RULE_TXT ')'], 'stretched (above it)', 'Location','best');

% ===================== EXTRA FIGURES: AREA + BLOBS vs CYCLE =====================

% Figure: total area (fraction) blue/yellow vs cycle
figure(FIG_OFFSET + 6100); clf; set(gcf,'Color','w','Position',[100 80 900 420], 'Name','S-field area vs cycle');
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

nexttile;
plot(1:cycles, frac_blue,  'o-','LineWidth',1.4); hold on;
plot(1:cycles, frac_yellow,'o-','LineWidth',1.4);
grid on; ylim([0 1]);
xlabel('cycle'); ylabel('area fraction (within valid S-field)');
title(['Total area fraction: low stretch (' S_RULE_TXT ') vs stretched']);
legend(['low stretch (' S_RULE_TXT ')'], 'stretched (above it)', 'Location','best');

nexttile;
plot(1:cycles, area_blue_px,  'o-','LineWidth',1.4); hold on;
plot(1:cycles, area_yellow_px,'o-','LineWidth',1.4);
grid on;
xlabel('cycle'); ylabel('area (pixels)');
title('Total area in pixels (full-res Sfine)');
legend('low-stretch area','stretched area','Location','best');


% ============ FIGURE: purple transition area vs cycle ============
figure(FIG_OFFSET + 6300); clf;
set(gcf,'Color','w','Position',[120 80 900 420], ...
    'Name', sprintf('Dropped into %s (same material) vs cycle', S_RULE_PLAIN));
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

nexttile;
plot(1:cycles, y2b_frac, 'o-','LineWidth',1.5,'Color',C.purple);
grid on;
xlabel('cycle'); ylabel('fraction of valid pixels');
title(sprintf('Material that fell into %s (was above it)', S_RULE_TXT));

nexttile;
plot(1:cycles, y2b_area_px, 'o-','LineWidth',1.5,'Color',C.purple);
grid on;
xlabel('cycle'); ylabel('pixels (full-res)');
title('Same, as pixel area');

% ===================== ADD-ON FIGURE: all low-stretch blobs total area vs cycle =====================
figure(FIG_OFFSET + 6400); clf;
set(gcf,'Color','w','Position',[140 100 850 450], ...
    'Name','All low-stretch blobs total area vs cycle');

plot(1:cycles, total_low_blob_area_px_fullres, 'o-', 'LineWidth', 1.6);

grid on;
xlabel('cycle');
ylabel('total area of all low-stretch blobs (pixels)');
title(sprintf('All low-stretch blobs total area vs cycle  (%s)', S_RULE_TXT));
legend('all low-stretch blobs total area', 'Location','best');

drawnow;

% ===================== RULE_CMP: both rules against cycle =====================
if RULE_CMP.ENABLE && any(isfinite(cmp_frac(:)))
    figure(FIG_OFFSET + 6460); clf;
    set(gcf, 'Color', 'w', 'Position', [140 100 1300 480], ...
        'Name', 'Low-stretch share and blob count: S <= 2 vs S <= S_drift');
    tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    Nc_ = (1:cycles)';
    lgF_ = sprintf('S \\leq %.2f', SParams.S_THR_FIXED);
    nexttile;
    semilogy(Nc_, cmp_frac(:,1), 'o-', 'Color', C.orange, 'LineWidth', 1.6); hold on;
    semilogy(Nc_, cmp_frac(:,2), 's-', 'Color', C.blue,   'LineWidth', 1.6);
    grid on; xlabel('cycle'); ylabel('low-stretch share of the frame');
    legend(lgF_, 'S \leq S_{drift}(N_w)', 'Location', 'best');
    title(sprintf('%s: the same S-field, two rules (Nwin = %d)', KICK_MODE, SParams.Nwin));
    nexttile;
    semilogy(Nc_, cmp_nblobs(:,1), 'o-', 'Color', C.orange, 'LineWidth', 1.6); hold on;
    semilogy(Nc_, cmp_nblobs(:,2), 's-', 'Color', C.blue,   'LineWidth', 1.6);
    grid on; xlabel('cycle'); ylabel(sprintf('low-stretch blobs (%d-connected)', SParams.BLOB_CONN));
    legend(lgF_, 'S \leq S_{drift}(N_w)', 'Location', 'best');
    title('Number of low-stretch blobs');
    drawnow;

    fprintf('\nBoth rules on the same S-field (low-stretch share of the frame, blob count):\n');
    fprintf('  %-5s | %-8s %-9s %-7s | %-8s %-9s %-7s\n', 'cycle', 'S_THR', 'share', 'blobs', 'S_drift', 'share', 'blobs');
    for q_ = find(isfinite(cmp_frac(:,1)))'
        fprintf('  %-5d | %-8.2f %-9.4f %-7d | %-8.2f %-9.4f %-7d\n', q_, cmp_thr(q_,1), cmp_frac(q_,1), ...
                cmp_nblobs(q_,1), cmp_thr(q_,2), cmp_frac(q_,2), cmp_nblobs(q_,2));
    end
    cycleData.rule_cmp = struct('thr', cmp_thr, 'frac', cmp_frac, 'nblobs', cmp_nblobs, ...
        'columns', {{'fixed', 'drift'}});
    clear Nc_ lgF_ q_
end

% ===================== NEW FIGURES: exponential/log decay starting at the actual intersection cycle =====================
% We find where frac_blue and frac_yellow intersect.
% Then we plot starting at that ACTUAL cycle value cStar, without shifting the x-axis.
%
% So if the intersection is at cStar = 2.4, then the x-axis starts at 2.4,
% and the later data points remain at cycles 3,4,5,...

dBY = frac_blue - frac_yellow;
iCross = find(dBY(1:end-1).*dBY(2:end) <= 0, 1, 'first');

if isempty(iCross)
    warning('No blue/yellow intersection found. Using cycle 1 as start.');
    cStar  = 1;
    iStart = 1;
else
    c1 = iCross;
    c2 = iCross + 1;

    d1 = dBY(c1);
    d2 = dBY(c2);

    % linear interpolation for the crossing location
    if abs(d2 - d1) < 1e-12
        cStar = c1;
    else
        cStar = c1 - d1*(c2 - c1)/(d2 - d1);
    end

    % start the real sampled data at the first full cycle after the crossing
    iStart = c2;
end

fprintf('\n');
fprintf('Blue/yellow intersection estimated at cycle c* = %.4f\n', cStar);
fprintf('Using actual cycle axis starting at c* = %.4f\n', cStar);
% The window length is Nw = min(Nwin, it) and the window start is
% t0 = max(0, it - Nw). So for it <= Nwin the cycle index IS the window
% length N, with t0 pinned at 0; beyond that N saturates at Nwin and t0
% starts sliding instead. Those are two different independent variables,
% and the kick sequence is i.i.d. in t0, so the second regime is flat by
% construction. Fitting an exponential across both is meaningless, so the
% fit is capped at Nwin.
iEnd = min(cycles, SParams.Nwin);
if cycles > SParams.Nwin
    warning(['cycles (%d) exceeds Nwin (%d): cycles %d-%d vary the window ' ...
             'START t0 at fixed N=%d, not the window LENGTH, and are flat by ' ...
             'construction. Restricting the decay fit to cycles %d-%d.'], ...
            cycles, SParams.Nwin, SParams.Nwin+1, cycles, SParams.Nwin, iStart, iEnd);
end
if iEnd - iStart < 1
    warning('Fit window is cycles %d-%d: fewer than 2 points.', iStart, iEnd);
end
fprintf('Fitting window lengths N = %d to %d (t_0 pinned at 0 throughout).\n', iStart, iEnd);

%% ------------------------------------------------------------------------
%%  Figure 6500: LOW-STRETCH AREA (area_blue_px) using ACTUAL cycle axis
%% ------------------------------------------------------------------------
xA = (iStart:iEnd)';            % actual cycle numbers (N-varying regime only)
yA = area_blue_px(iStart:iEnd);

goodA = isfinite(xA) & isfinite(yA) & (yA > 0);

% ---- uncertainty on each area point ----
% The low-stretch set is spatially correlated, so pixels are nowhere near
% independent samples. Treating them as independent understates the error by
% a factor of ~31 here: measured across 12 kick realisations the scatter in
% the area fraction was 0.0129, while a per-pixel binomial predicts 0.00042.
%
% The correct count is the number of independent CORRELATION PATCHES. For a
% field with correlation C(r) = exp(-r/xi) the integral correlation area is
%     A_c = \int C(|r|) d^2r = 2*pi*xi^2,
% so n_eff = A_valid / (2*pi*xi^2) and sigma_p = sqrt(p(1-p)/n_eff). Checked
% against the same 12 realisations: predicted 0.0172 against a measured
% 0.0129, i.e. conservative by ~30% rather than wrong by 30x. xi comes from
% this cycle's own measured correlation, so the bars widen as the field
% filaments and the patches shrink.
sigLogA = nan(cycles,1);
for iq = 1:cycles
    if isfinite(xi_rad(iq)) && xi_rad(iq) > 0 && isfinite(frac_blue(iq)) ...
            && frac_blue(iq) > 0 && frac_blue(iq) < 1 && area_total_px(iq) > 0
        n_eff      = area_total_px(iq) / (2*pi*xi_rad(iq)^2);
        sig_p      = sqrt(frac_blue(iq)*(1-frac_blue(iq)) / max(n_eff,1));
        sigLogA(iq) = sig_p / frac_blue(iq);       % d(log A) = dp/p
    end
end
eA = sigLogA(iStart:iEnd);
eA(~isfinite(eA) | eA <= 0) = NaN;
% points with no usable sigma still get fitted, at the median weight; with
% none usable at all, the fit falls back to unweighted. (Explicit, rather than
% leaning on median([]) returning NaN.)
if any(~isnan(eA))
    eA(isnan(eA)) = median(eA(~isnan(eA)));
else
    eA(:) = 1;
end

if nnz(goodA) >= 2
    wA = 1 ./ eA(goodA).^2;
    [kA, bA, skA, sbA, R2A] = wls_line(xA(goodA), log(yA(goodA)), wA);
    pA = [kA bA];
    logyA_fit = kA*xA(goodA) + bA;
    yA_fit    = exp(logyA_fit);

    A0A  = exp(bA);
    tauA = -1 / kA;
    stauA = skA / kA^2;                 % d(-1/k) = dk/k^2
else
    pA = [NaN NaN];
    logyA_fit = [];
    yA_fit    = [];
    kA = NaN; bA = NaN; A0A = NaN; tauA = NaN;
    skA = NaN; sbA = NaN; R2A = NaN; stauA = NaN;
end

fprintf(['Low-stretch area fit: slope k = %.4f +- %.4f per cycle | ' ...
         'tau = %.3f +- %.3f cycles | R^2 = %.4f\n'], ...
        kA, skA, tauA, stauA, R2A);

% interpolated value exactly at the intersection cycle
yA_cross = interp1(1:cycles, area_blue_px, cStar, 'linear', 'extrap');

figure(FIG_OFFSET + 6500); clf;
set(gcf,'Color','w','Position',[120 100 1150 430], ...
    'Name','Low-stretch area decay starting at actual blue/yellow intersection cycle');
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% --- left: semilogy plot ---
nexttile;
semilogy(cStar, yA_cross, 's', 'Color', C.ink, 'MarkerFaceColor', C.orange, 'MarkerSize',8); hold on;
semilogy(xA(goodA), yA(goodA), 'o-', 'LineWidth',1.5);
if nnz(goodA) >= 2
    semilogy(xA(goodA), yA_fit, '--', 'LineWidth',1.8);
    legend('intersection', 'data', ...
           sprintf('exp fit: A = %.3e exp(%.3f N)', A0A, kA), ...
           'Location','best');
else
    legend('intersection', 'data', 'Location','best');
end
grid on;
xlabel('window length  N  (= cycle index while t_0 is pinned at 0)');
ylabel('low-stretch area (pixels)');
title('Low-stretch area decay vs window length N (semilogy)');
xlim([cStar cycles]);

% --- right: linearized log plot, with error bars and the fitted slope ---
nexttile;
plot(cStar, log(yA_cross), 's', 'Color', C.ink, 'MarkerFaceColor', C.orange, 'MarkerSize',8); hold on;
errorbar(xA(goodA), log(yA(goodA)), eA(goodA), 'o', ...
         'LineWidth',1.3, 'MarkerFaceColor','auto', 'CapSize',5);
if nnz(goodA) >= 2
    plot(xA(goodA), logyA_fit, '--', 'LineWidth',1.8);
    % +-1 sigma band on the fitted LINE (slope and intercept errors, no
    % covariance term -- this is a visual guide, the quoted numbers are exact)
    xb = linspace(min(xA(goodA)), max(xA(goodA)), 50)';
    sb_line = sqrt((skA*xb).^2 + sbA^2);
    plot(xb, kA*xb + bA + sb_line, ':', 'Color',[0.6 0.6 0.6], 'LineWidth',1.0);
    plot(xb, kA*xb + bA - sb_line, ':', 'Color',[0.6 0.6 0.6], 'LineWidth',1.0);
    legend('intersection', 'log(data) \pm 1\sigma', ...
           sprintf('WLS fit: slope = %.4f \\pm %.4f', kA, skA), ...
           '\pm1\sigma on fit', 'Location','best');
else
    legend('intersection', 'log(data)', 'Location','best');
end
grid on;
xlabel('window length  N');
ylabel('log(low-stretch area)');
title({sprintf('Linearised decay: log A = %.4f N %+.3f   (R^2 = %.4f)', ...
               kA, bA, R2A), ...
       sprintf(['slope %.4f \\pm %.4f per cycle   |   tau = %.2f \\pm %.2f cycles' ...
                '   |   half-life %.2f'], ...
               kA, skA, tauA, stauA, log(2)*abs(tauA))}, 'FontSize', 10);
xlim([cStar cycles]);

% Figure 6501 used to repeat this fit on total_low_blob_area_px_fullres.
% That series is sum(cellfun(@numel, CC_low_meas)) * cellArea, and
% get_CC_full applies no size filter, so the components partition blueC
% exactly and the sum is identically nnz(blueC)*cellArea = area_blue_px. It
% was the same fit on the same numbers in a second window. Asserted here so
% that if a size filter is ever added -- a reasonable thing to want, given
% how many components are single cells -- the two stop being interchangeable
% loudly rather than silently.
assert(all(isnan(total_low_blob_area_px_fullres) | ...
           total_low_blob_area_px_fullres == area_blue_px), ...
       ['total_low_blob_area_px_fullres has diverged from area_blue_px; ' ...
        'the blob decomposition no longer partitions blueC.']);

fprintf('Low-stretch area fit: A = %.6e * exp(%.6f * N)\n', A0A, kA);

%% ------------------------------------------------------------------------
%%  Figure 6800: DISTRIBUTION OF LOW-STRETCH BLOB AREAS ACROSS CYCLES
%% ------------------------------------------------------------------------
% The total area vs cycle (fig 6100) says how much low-stretch material there
% is. This says how it is DIVIDED, which is a different story and the one that
% shows fragmentation. Measured on this system the blob-area distribution
% spans 3 to 5.5 decades, so the bins are logarithmic -- on linear bins the
% whole distribution is one bar.
%
% Both weightings are shown because they disagree about what matters:
%   by COUNT, the distribution is dominated by single-cell specks,
%   by AREA,   it is dominated by the few largest blobs.
% At N=2 the single biggest blob holds 52% of all low-stretch area and nothing
% is in blobs under 4 px; by N=12 the biggest holds 2.6% and 11% of the area
% has broken into sub-4 px fragments. That migration IS the fragmentation.
haveB = find(~cellfun(@isempty, blob_area_history(:)'));
if ~isempty(haveB)
    allA = vertcat(blob_area_history{haveB});
    aMin = max(1, min(allA));
    aMax = max(max(allA), aMin*10);   % keep the log edges strictly increasing
    nBin = 28;
    edges = logspace(log10(aMin), log10(aMax*1.0001), nBin+1);
    ctrs  = sqrt(edges(1:end-1).*edges(2:end));

    Hcnt = zeros(numel(haveB), nBin);   % blobs per bin
    Har  = zeros(numel(haveB), nBin);   % share of that cycle's area per bin
    for q = 1:numel(haveB)
        a = blob_area_history{haveB(q)};
        Hcnt(q,:) = histcounts(a, edges);
        bi = discretize(a, edges);
        bi(~isfinite(bi)) = nBin;            % clamp the top edge, never NaN
        bi = min(max(bi,1), nBin);
        wsum = accumarray(bi, a, [nBin 1])';
        if sum(wsum) > 0, Har(q,:) = wsum / sum(wsum); end
    end

    figure(FIG_OFFSET + 6800); clf;
    set(gcf,'Color','w','Position',[80 80 1500 470], ...
        'Name','Blob-area distribution across cycles (see fig 6801 for per-cycle bars)');
    tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
    cmapC = kd3_steps(max(numel(haveB),2));

    nexttile;
    for q = 1:numel(haveB)
        stairs(edges(1:end-1), Hcnt(q,:), 'LineWidth',1.4, 'Color',cmapC(q,:));
        hold on;
    end
    set(gca,'XScale','log','YScale','log'); grid on;
    xlabel('blob area (px^2)'); ylabel('number of blobs');
    title('By COUNT: dominated by specks');
    cb1 = colorbar; cb1.Label.String = 'cycle';
    if haveB(end) > haveB(1), caxis([haveB(1) haveB(end)]); end

    nexttile;
    for q = 1:numel(haveB)
        stairs(edges(1:end-1), Har(q,:), 'LineWidth',1.4, 'Color',cmapC(q,:));
        hold on;
    end
    set(gca,'XScale','log'); grid on;
    xlabel('blob area (px^2)'); ylabel('share of that cycle''s low-stretch area');
    title('By AREA: dominated by the few largest');
    cb2 = colorbar; cb2.Label.String = 'cycle';
    if haveB(end) > haveB(1), caxis([haveB(1) haveB(end)]); end

    nexttile;
    imagesc(1:nBin, haveB, log10(max(Hcnt,0.1)));
    set(gca,'YDir','normal'); colormap(gca, kd3_blues(256)); cb3 = colorbar;
    cb3.Label.String = 'log_{10} blobs per bin';
    xt = round(linspace(1,nBin,6));
    set(gca,'XTick',xt,'XTickLabel',compose('%.0f', ctrs(xt)));
    xlabel('blob area (px^2)'); ylabel('cycle');
    title('Fragmentation map: cycle vs area');

    % ---------------- Figure 6801: THE HISTOGRAM, one panel per cycle -------
    % Figure 6800 above compares cycles by drawing each distribution as an
    % outline, which is readable as a comparison but is not a histogram. This
    % is: real bars, one panel per cycle, so the distribution at each cycle can
    % be read on its own and the sequence shows the drift.
    %
    % Bins are shared across all panels (same log-spaced edges) so the panels
    % are directly comparable -- per-panel binning would make each cycle look
    % alike regardless of how the areas actually moved. Both axes are log: the
    % areas span 3-5 decades and the counts span 4.
    figure(FIG_OFFSET + 6801); clf;
    nC  = numel(haveB);
    ncH = min(4, nC);
    nrH = ceil(nC/ncH);
    set(gcf,'Color','w', ...
        'Position',[60 60 min(360*ncH,1560) min(300*nrH,980)], ...
        'Name','Histogram of low-stretch blob areas, per cycle');
    tiledlayout(nrH, ncH, 'TileSpacing','compact','Padding','compact');

    yTop = max(1, max(Hcnt(:)));
    for q = 1:nC
        nexttile;
        a = blob_area_history{haveB(q)};
        histogram('BinEdges', edges, 'BinCounts', Hcnt(q,:), ...
                  'FaceColor', cmapC(q,:), 'EdgeColor','none', 'FaceAlpha',0.95);
        hold on;
        med_q = median(a);
        xline(med_q, '--', 'Color', C.ink, 'LineWidth',1.2);
        set(gca,'XScale','log','YScale','log');
        xlim([edges(1) edges(end)]);
        ylim([0.7 yTop*1.5]);            % shared, so panels are comparable
        grid on;
        title(sprintf('cycle %d:  n=%d,  med=%.0f,  max=%.0f px^2', ...
                      haveB(q), numel(a), med_q, max(a)), 'FontSize', 9);
        if q > nC - ncH, xlabel('blob area (px^2)'); end
        if mod(q-1, ncH) == 0, ylabel('number of blobs'); end
    end
    sgtitle(sprintf(['Low-stretch (%s) blob-area distribution per cycle' ...
                     '   |   shared log bins, dashed line = median'], ...
                    S_RULE_TXT), 'FontWeight','bold');

    fprintf('\nLow-stretch blob-area distribution:\n');
    fprintf('  %-6s %-8s %-9s %-9s %-11s %-11s %s\n', ...
            'cycle','nblobs','median','p90','max','top1 %area','%area <4px');
    for q = 1:numel(haveB)
        a = blob_area_history{haveB(q)};
        tot = sum(a);
        fprintf('  %-6d %-8d %-9.0f %-9.0f %-11.0f %-10.1f%% %.1f%%\n', ...
                haveB(q), numel(a), median(a), pct_nt(a,90), max(a), ...
                100*max(a)/tot, 100*sum(a(a < 4))/tot);
    end
end

%% ------------------------------------------------------------------------
%%  Figure 6900: LAGRANGIAN S_start -- which SEED material got stretched
%% ------------------------------------------------------------------------
% Indexed by seed position and overlaid on the undeformed img0, this is the
% question the Eulerian field cannot answer: not "where is the low-stretch
% material now" but "which material was it". A fixed pixel of S_now holds
% different material each cycle; a fixed pixel of S_start holds the same
% parcel forever, which is what makes the hazard computable at all.
if LAG.ENABLE && any(lag_valid)
    itL = find(lag_valid, 1, 'last');
    Sst = double(cycleData.S_start(:,:,itL));

    figure(FIG_OFFSET + 6900); clf;
    set(gcf,'Color','w','Position',[100 80 1150 560], ...
        'Name','Lagrangian S indexed by SEED position');
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

    nexttile;
    imshow(initialClipped, []); axis image off; hold on;
    hL = imagesc([1 cols], [1 rows], Sst);
    set(hL,'AlphaData', SParams.FIELD_ALPHA * ones(size(Sst)));
    colormap(gca, cmap_blue_yellow); colorbar;
    apply_log_S_cmap(gca, SParams.S_CLIP_MAX);
    contour(linspace(1,cols,size(Sst,2)), linspace(1,rows,size(Sst,1)), ...
            Sst, s_rule_thr(SParams, itL, Tau) * [1 1], 'LineColor', C.orange, 'LineWidth',1.5);
    title(sprintf(['S at SEED position, N=%d, on img0  |  seed spacing %d px' ...
                   '  |  low fraction %.4f'], ...
                  itL, LAG.STEP, haz_f(itL)));
    hold off;

    nexttile;
    plot(1:cycles, xi_rad,   'o-', 'LineWidth',1.6); hold on;
    plot(1:cycles, xi_start, 's--','LineWidth',1.6);
    grid on;
    xlabel('cycle  (= window length N)');
    ylabel('\xi   (px)');
    legend('\xi from S_{now} (final position)', ...
           '\xi from S_{start} (seed position)', 'Location','best');
    title({'Coherence length in the two framings', ...
           'they converge as the field filaments -- the difference is early-time'}, ...
          'FontSize', 9);
end

%% ------------------------------------------------------------------------
%%  Figure 6600: COHERENCE LENGTH xi(N)
%% ------------------------------------------------------------------------
if XI.ENABLE && any(isfinite(xi_rad))
    figure(FIG_OFFSET + 6600); clf;
    set(gcf,'Color','w','Position',[120 100 1150 430], ...
        'Name','Coherence length of log S vs cycle');
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

    nexttile;
    plot(1:cycles, xi_rad, 'o-', 'LineWidth',1.8); hold on;
    plot(1:cycles, xi_x,   's--','LineWidth',1.2);
    plot(1:cycles, xi_y,   'd--','LineWidth',1.2);
    grid on;
    xlabel('cycle  (= window length N while t_0 = 0)');
    ylabel('\xi   (px, where corr(log S) falls to 1/e)');
    legend('radial','along x','along y','Location','best');
    title('Coherence length of log S');

    nexttile;
    ratio_xy = xi_x ./ xi_y;
    yyaxis left;
    plot(1:cycles, ratio_xy, 'o-', 'LineWidth',1.6); hold on;
    yline(1, ':', 'isotropic', 'Color', C.ink, 'LineWidth',1.1);
    ylabel('\xi_x / \xi_y   (anisotropy)');
    yyaxis right;
    plot(1:cycles, xi_R2, '^--', 'LineWidth',1.2);
    ylabel('R^2 of exponential fit');
    ylim([0 1]);
    grid on;
    xlabel('cycle');
    title({'Anisotropy, and how well an exponential describes the decay', ...
           'ratio far from 1 = filamented; R^2 low = xi is only a scale, not a fit'}, ...
          'FontSize', 9);

    fprintf('\nCoherence length of log S (1/e crossing):\n');
    fprintf('  %-6s %-9s %-9s %-9s %-9s %s\n', ...
            'cycle','xi_rad','xi_x','xi_y','xi_x/xi_y','R^2');
    for iq = 1:cycles
        if isfinite(xi_rad(iq))
            fprintf('  %-6d %-9.1f %-9.1f %-9.1f %-9.2f %.3f\n', ...
                    iq, xi_rad(iq), xi_x(iq), xi_y(iq), ...
                    xi_x(iq)/xi_y(iq), xi_R2(iq));
        end
    end
end

%% ------------------------------------------------------------------------
%%  Figure 6700: HAZARD RATE h(N)
%% ------------------------------------------------------------------------
% The shape is the physics, not the value:
%   flat      -> memoryless. Every survivor faces the same risk each step,
%                regardless of how long it has already lasted.
%   declining -> heterogeneity. The fragile are removed early and a hardier
%                subpopulation is left behind. This is persistent structure.
%   rising    -> wear-out. Damage accumulates and survivors get more fragile.
%
% TWO curves are plotted because they do not agree, and only one is a hazard.
% h_gross follows the SAME MATERIAL (the tracer lattice) and is the genuine
% conditional dropout P(leaves by N | present at N-1). h_net = 1 - f(N)/f(N-1)
% is the net change in set size, which is what the area series alone can see;
% it equals the hazard only if the low-stretch set is nested in N, and it is
% not -- material re-enters, so the set is refilled and the net decline
% understates the gross dropout.
if LAG.ENABLE && any(isfinite(haz_gross))
    iEndH = min(cycles, SParams.Nwin);
    if cycles > SParams.Nwin
        fprintf(['Hazard: showing cycles 1-%d only; past Nwin the analysis ' ...
                 'window slides off t_0 = 0 and the tracers stop describing ' ...
                 'the field.\n'], iEndH);
    end
    Nh = (2:iEndH)';
    hg = haz_gross(Nh);  hn = haz_net(Nh);
    rr = haz_reent(Nh);  np = haz_nprev(Nh);

    % binomial error on the gross hazard, using independent correlation
    % patches rather than tracers (same n_eff argument as the area fit)
    ehg = nan(size(hg));
    for q = 1:numel(Nh)
        iq = Nh(q);
        if isfinite(xi_rad(iq)) && xi_rad(iq) > 0 && isfinite(np(q)) && np(q) > 0
            n_eff_h = (np(q)*LAG.STEP^2) / (2*pi*xi_rad(iq)^2);
            ehg(q)  = sqrt(max(hg(q)*(1-hg(q)),0) / max(n_eff_h,1));
        end
    end

    figure(FIG_OFFSET + 6700); clf;
    set(gcf,'Color','w','Position',[80 100 1650 430], ...
        'Name','Hazard rate h(N): flat = memoryless, declining = structure');
    tiledlayout(1,3,'TileSpacing','compact','Padding','compact');

    nexttile;
    errorbar(Nh, hg, ehg, 'o-', 'LineWidth',1.8, 'CapSize',5); hold on;
    plot(Nh, hn, 's--', 'LineWidth',1.3);
    okh = isfinite(hg) & isfinite(ehg) & ehg > 0;
    if nnz(okh) >= 2
        wh    = 1./ehg(okh).^2;
        hbar  = sum(wh.*hg(okh))/sum(wh);            % best flat hazard
        [kh, ~, skh] = wls_line(Nh(okh), hg(okh), wh);
        yline(hbar, ':', sprintf('flat h = %.3f', hbar), 'Color', C.ink, 'LineWidth',1.4);
        verdict = 'memoryless (flat)';
        if kh - 2*skh > 0
            verdict = 'RISING: wear-out';
        elseif kh + 2*skh < 0
            verdict = 'DECLINING: heterogeneity';
        end
        title({sprintf('Hazard h(N) = P(out at N | in at N-1)   [%s]', verdict), ...
               sprintf('trend %.4f \\pm %.4f per cycle   (flat within %.1f\\sigma)', ...
                       kh, skh, abs(kh)/max(skh,eps))}, 'FontSize', 10);
        fprintf(['\nHazard: gross h = %.4f (flat estimate), trend %.4f +- %.4f ' ...
                 'per cycle -> %s\n'], hbar, kh, skh, verdict);
    else
        title('Hazard h(N)');
    end
    grid on;
    xlabel('window length  N');
    ylabel('per-step conditional dropout');
    legend('h_{gross}: same material \pm1\sigma', ...
           'h_{net} = 1 - f(N)/f(N-1)', 'Location','best');
    ylim([0 1]);

    % --- fluxes: inflow and outflow separately, not just their difference ---
    % Measured on this system the balance shifts over the run: at N=2 the net
    % change is 86% of the outflow (the set is mostly draining, inflow 0.029
    % against outflow 0.202 of all parcels), by N=12 only 37% (0.016 in, 0.025
    % out). It starts as a drain and becomes an exchange -- two comparable
    % opposing fluxes with a small residual. That approach to balance is the
    % thing the net curve alone cannot show.
    nexttile;
    fin  = haz_inflow(Nh);  fout = haz_outflow(Nh);
    plot(Nh, 100*fout, 'v-', 'LineWidth',1.8, 'Color',[0.85 0.33 0.10]); hold on;
    plot(Nh, 100*fin,  '^-', 'LineWidth',1.8, 'Color',[0.00 0.45 0.74]);
    plot(Nh, 100*(fin - fout), ':', 'Color', C.ink, 'LineWidth',1.6);
    yline(0, '-', 'Color', C.ink, 'LineWidth',0.5, 'HandleVisibility','off');
    grid on;
    xlabel('window length  N');
    ylabel('% of ALL parcels per step');
    legend('outflow (left the set)', 'inflow (re-entered)', ...
           'net = inflow - outflow', 'Location','best');
    okf = isfinite(fin) & isfinite(fout) & fout > 0;
    if any(okf)
        rb = abs(fin(okf) - fout(okf)) ./ fout(okf);
        title({'Two opposing fluxes, small residual', ...
               sprintf('|net|/outflow: %.2f at N=%d  ->  %.2f at N=%d', ...
                       rb(1), Nh(find(okf,1,'first')), rb(end), Nh(find(okf,1,'last')))}, ...
              'FontSize', 9);
    else
        title('Two opposing fluxes', 'FontSize', 9);
    end

    nexttile;
    plot(Nh, 100*rr, 'o-', 'LineWidth',1.6); hold on;
    grid on;
    xlabel('window length  N');
    ylabel('re-entrants  (% of the low set at N)');
    title({'Why the two curves differ: material RE-ENTERS the low set', ...
           'nested survival would sit at 0% -- h_{net} is not a hazard'}, ...
          'FontSize', 9);

    % The tracers index material by INITIAL condition while the field indexes
    % it by FINAL position. For annealed kicks the two track closely, which is
    % a live check that the tracers describe the same population as the field;
    % in quenched or cosine mode they need not (see the cross-check in the
    % loop: the window is half a momentum period of a structured map).
    fprintf('\n  %-5s %-11s %-11s %-13s %-9s %-9s %s\n', ...
            'N','h_gross','h_net','re-entrants','f_tracer','f_field','n_prev');
    for q = 1:numel(Nh)
        fprintf('  %-5d %-11.4f %-11.4f %-12.1f%% %-9.5f %-9.5f %d\n', ...
                Nh(q), hg(q), hn(q), 100*rr(q), ...
                haz_f(Nh(q)), frac_blue(Nh(q)), np(q));
    end
end

%% ------------------------------------------------------------------------
%%  Figure 6710: RE-ENTRY -- where it comes from, how long it lasts, and
%%  whether the two independent measurements of it agree
%% ------------------------------------------------------------------------
haveR = find(~cellfun(@isempty, reent_Sprev_hist(:)'));
if LAG.ENABLE && ~isempty(haveR)
    figure(FIG_OFFSET + 6710); clf;
    set(gcf,'Color','w','Position',[80 100 1650 450], ...
        'Name','Re-entry into the low-stretch set');
    tiledlayout(1,3,'TileSpacing','compact','Padding','compact');

    % --- (1) S at N-1 of the parcels that re-entered ---
    % A parcel can only re-enter from S_{N-1} <= S_THR*sigma_max(J_N), since
    % one step can undo at most one step of stretch. Measured: pooled median
    % 2.22, ~80% from within 0.5 of S_THR, tail to ~5.5 where the kick slope
    % is steepest.
    nexttile;
    allSp = double(vertcat(reent_Sprev_hist{haveR}));
    if strcmp(SParams.S_RULE, 'drift')   % stored as S_{N-1} / S_drift(N-1): threshold 1
        thrRef_ = 1;  shell_ = 1.25;  spName_ = 'S_{N-1} / S_{drift}(N-1)';
    else
        thrRef_ = SParams.S_THR_FIXED;  shell_ = SParams.S_THR_FIXED + 0.5;  spName_ = 'S';
    end
    upperS = max(shell_, min(max(allSp), 4 * thrRef_));
    histogram(allSp, linspace(thrRef_, upperS, 61), ...
              'FaceColor',[0.30 0.55 0.85], 'EdgeColor','none', ...
              'Normalization','probability');
    hold on;
    xline(median(allSp), '--', sprintf('median %.3f', median(allSp)), ...
          'Color', C.ink, 'LineWidth',1.4, 'LabelVerticalAlignment','top');
    grid on;
    xlabel(sprintf('%s at N-1 of a parcel that re-entered at N', spName_));
    ylabel('share of re-entry events');
    title({sprintf('Where re-entrants come from  (n = %d, cycles %d-%d)', ...
                   numel(allSp), haveR(1), haveR(end)), ...
           sprintf('%.0f%% from %s \\leq %.2f  --  bounded by S_{THR}\\cdot\\sigma_{max}(J_N)', ...
                   100*mean(allSp <= shell_), spName_, shell_)}, ...
          'FontSize', 9);

    % --- (2) dwell: do re-entrants churn straight back out? ---
    % If the parcels that just entered left much faster than established
    % members, the set would carry a permanent transient population rather
    % than genuine recoveries. Measured: they do not -- exit rate of the
    % just-entered cohort over the established one averages ~1.04 with
    % +-0.13 scatter between cycles, and exit probability stays ~0.33-0.41 at
    % every age since entry. Memoryless, consistent with the flat hazard.
    nexttile;
    Nd = (1:cycles)';
    okd = isfinite(dwell_reent) & isfinite(dwell_est);
    plot(Nd(okd), dwell_reent(okd), 'o-', 'LineWidth',1.7); hold on;
    plot(Nd(okd), dwell_est(okd),   's-', 'LineWidth',1.7);
    okA = age_risk > 0;
    agesA = find(okA);
    hA = age_exits(okA) ./ age_risk(okA);
    plot(agesA, hA, 'd:', 'LineWidth',1.4, 'Color',[0.47 0.67 0.19]);
    grid on; ylim([0 1]);
    xlabel('N  (solid)   /   cycles since re-entry  (dotted)');
    ylabel('probability of leaving at the next step');
    legend('just re-entered (entered at N-1)', 'established (in at N-1 and N-2)', ...
           're-entrants by age since entry', 'Location','best');
    if any(okd)
        ratioD = dwell_reent(okd) ./ dwell_est(okd);
        title({'Dwell: do re-entrants leave faster?', ...
               sprintf('just-entered / established exit rate: %.2f \\pm %.2f', ...
                       mean(ratioD), std(ratioD))}, 'FontSize', 9);
    else
        title('Dwell: do re-entrants leave faster?', 'FontSize', 9);
    end

    % --- (3) consistency: the same event measured three ways ---
    nexttile;
    Nc = (2:cycles)';
    plot(Nc, 100*reent_eul_magenta(Nc), 'o-', 'LineWidth',1.6); hold on;
    plot(Nc, 100*reent_eul_exact(Nc),   's-', 'LineWidth',1.6);
    plot(Nc, 100*reent_lag(Nc),         'd--','LineWidth',1.6);
    grid on;
    xlabel('cycle');
    ylabel('re-entering material  (% of frame)');
    legend('purple overlay (Eulerian, step back + wrap + interp)', ...
           'exact Eulerian (S_{N-1} along each orbit)', ...
           'tracers (Lagrangian, h_{reent} \cdot f)', 'Location','best');
    okc = isfinite(reent_eul_magenta(Nc)) & isfinite(reent_eul_exact(Nc)) ...
          & isfinite(reent_lag(Nc)) & reent_lag(Nc) > 0;
    if any(okc)
        rm = reent_eul_magenta(Nc(okc)) ./ reent_lag(Nc(okc));
        rx = reent_eul_exact(Nc(okc))   ./ reent_lag(Nc(okc));
        title({'One event, three measurements', ...
               sprintf('overlay/tracers %.2f-%.2f   |   exact/tracers %.2f-%.2f', ...
                       min(rm), max(rm), min(rx), max(rx))}, 'FontSize', 9);
    else
        title('One event, three measurements', 'FontSize', 9);
    end

    fprintf('\nRe-entry: S at N-1 of re-entrants, per cycle\n');
    fprintf('  %-5s %-8s %-8s %-8s %-8s %s\n','N','n','median','p10','p90',sprintf('<= %.2f', shell_));
    for q = haveR
        v = double(reent_Sprev_hist{q});
        fprintf('  %-5d %-8d %-8.3f %-8.2f %-8.2f %.1f%%\n', q, numel(v), median(v), ...
                pct_nt(v,10), pct_nt(v,90), 100*mean(v <= shell_));
    end
    fprintf('\nRe-entry measured three ways (fraction of frame)\n');
    fprintf('  %-5s %-10s %-10s %-10s %-14s %s\n', ...
            'N','magenta','exact','tracers','magenta/trac','exact/trac');
    for q = Nc'
        fprintf('  %-5d %-10.5f %-10.5f %-10.5f %-14.2f %.2f\n', q, ...
                reent_eul_magenta(q), reent_eul_exact(q), reent_lag(q), ...
                reent_eul_magenta(q)/reent_lag(q), reent_eul_exact(q)/reent_lag(q));
    end
end

%% ========================================================================
%%  E)  FINAL FULL-RESOLUTION BLOB ANALYSIS
%%      Runs once after the last cycle on the finest available S-field.
%%
%%  Per-blob outputs
%%  ----------------
%%  blob_area    : pixel count
%%  blob_frac    : fraction of total valid S-field pixels
%%  blob_cx/cy   : centroid in image (col, row) coordinates (1-based)
%%  blob_xmin/xmax/ymin/ymax : tight bounding box
%%  blob_r_eq    : equivalent radius   r_eq = sqrt(A/pi)
%%  blob_compact : compactness         C    = 4*pi*A / P^2
%%                 (C=1 for a perfect circle; smaller = more irregular)
%%
%%  Written outputs
%%  ---------------
%%  blob_summary_<mode>.txt - full ranked table including all fields above.
%% ========================================================================
fprintf('\n');
fprintf('=============================================================\n');
fprintf('  FINAL FULL-RESOLUTION BLOB ANALYSIS  (after %d cycles)\n', cycles);
fprintf('=============================================================\n');

%% -- S-field on the final window --
% This used to call Sfield_snapshot again. Its arguments are identical to the
% last in-loop call by construction: there Tcur = cycles, Nw = min(Nwin,
% cycles) and t0 = max(0, cycles - Nw), and here Tcur_fin = numel(dp_x_hist)
% = cycles gives exactly the same three values. Sfield_snapshot is
% deterministic, so it recomputed 57,600 monodromies to reproduce a field the
% loop had already produced. Reuse it.
Tcur_fin = numel(dp_x_hist);
Nw_fin   = min(SParams.Nwin, Tcur_fin);
t0_fin   = max(0, Tcur_fin - Nw_fin);
if SHOW_S_FIELD_FIG && exist('Sfine_final','var') && ~isempty(Sfine_final)
    assert(isequal([Nw_fin, t0_fin], [Nw, t0_recent]), ...
           'Final window differs from the last cycle''s; reuse would be invalid.');
    Sfin    = Sfine_final;
    maskFin = maskFine_final;
    Scfin   = Scoarse;
    maskCfin= maskC;
else
    fprintf('Computing S-field on the final window ...\n');
    [Sfin, maskFin, Scfin, maskCfin] = Sfield_snapshot(dp_x_hist, row0, Tau, rows, cols, ...
                                      t0_fin, Nw_fin, SParams);
end

% Same split as the per-cycle path: the summary is measured on the lattice
% that was actually evaluated, and Sfin is kept only to draw fig 7001.
% Thresholding Sfin here reported a low-stretch fraction ~5x too small,
% because smoothing and linear upsampling both erode the low set inward
% (see Sfield_snapshot for the measurements).
step_fin  = SParams.FIELD_STEP;
cellA_fin = step_fin^2;

SParams.S_THR = s_rule_thr(SParams, Nw_fin, Tau);   % the final window's threshold (S_RULE)
valid_fin     = maskCfin & isfinite(Scfin);
low_mask_fin  = valid_fin & (Scfin <= SParams.S_THR);
high_mask_fin = valid_fin & (Scfin >  SParams.S_THR);

% areas reported in full-resolution px^2; fractions are the lattice estimate
tot_valid  = nnz(valid_fin) * cellA_fin;
tot_low    = nnz(low_mask_fin) * cellA_fin;
tot_high   = nnz(high_mask_fin) * cellA_fin;
frac_low_f = nnz(low_mask_fin)  / max(1, nnz(valid_fin));
frac_high_f= nnz(high_mask_fin) / max(1, nnz(valid_fin));

%% -- connected components on the measured lattice --
fprintf('Running connected-component analysis on the measured lattice ...\n');
CC_final = get_CC_full(low_mask_fin, SParams.BLOB_CONN);
nF       = numel(CC_final);
fprintf('  Found %d low-stretch blob(s) at %d px sampling.\n', nF, step_fin);

%% -- compute per-blob statistics --
[H_im, W_im] = size(low_mask_fin);

blob_area    = zeros(nF,1);
blob_frac    = zeros(nF,1);
blob_cx      = zeros(nF,1);
blob_cy      = zeros(nF,1);
blob_xmin    = zeros(nF,1);
blob_xmax    = zeros(nF,1);
blob_ymin    = zeros(nF,1);
blob_ymax    = zeros(nF,1);
blob_r_eq    = zeros(nF,1);
blob_compact = zeros(nF,1);

for k = 1:nF
    idx_lin  = CC_final{k};
    [ry, rx] = ind2sub([H_im, W_im], idx_lin);
    A_cell = numel(idx_lin);            % in lattice cells
    A      = A_cell * cellA_fin;        % in full-resolution px^2

    % lattice index i sits at pixel (i-1)*step + 1
    blob_area(k)  = A;
    blob_frac(k)  = A / max(1, tot_valid);
    blob_cx(k)    = (mean(rx)-1)*step_fin + 1;
    blob_cy(k)    = (mean(ry)-1)*step_fin + 1;
    blob_xmin(k)  = (min(rx)-1)*step_fin + 1;  blob_xmax(k) = (max(rx)-1)*step_fin + 1;
    blob_ymin(k)  = (min(ry)-1)*step_fin + 1;  blob_ymax(k) = (max(ry)-1)*step_fin + 1;
    blob_r_eq(k)  = sqrt(A / pi);

    % perimeter-based compactness  C = 4*pi*A / P^2.
    % Computed in lattice units and left there: under a change of scale
    % A -> A*s^2 and P -> P*s, so C is scale-invariant and needs no conversion.
    %
    % Cropped to the blob's bounding box. This used to allocate a full
    % H_im x W_im logical per blob and run four full-frame comparisons over
    % it. At FIELD_STEP = 1 that is a 3.7 MB allocation plus ~15 MB of traffic
    % for every component, and by cycle 12 there are ~5,700 of them, 60% being
    % a single pixel whose perimeter is 4. compute_perimeter pads with
    % background on all four sides, so the pixels just outside the box read as
    % background either way and the crop is exactly equivalent -- verified
    % over 3,000 random blobs including ones touching the frame edge, zero
    % mismatches. Cost now scales with the blob, not with the frame.
    r0 = min(ry); r1 = max(ry);
    c0 = min(rx); c1 = max(rx);
    BW_blob = false(r1-r0+1, c1-c0+1);
    BW_blob(sub2ind(size(BW_blob), ry-r0+1, rx-c0+1)) = true;
    P = compute_perimeter(BW_blob);
    if P > 0
        blob_compact(k) = 4*pi*A_cell / P^2;
    else
        blob_compact(k) = NaN;
    end
end

%% -- sort blobs by area (largest first) --
[blob_area, si] = sort(blob_area, 'descend');
blob_frac       = blob_frac(si);
blob_cx         = blob_cx(si);
blob_cy         = blob_cy(si);
blob_xmin       = blob_xmin(si);
blob_xmax       = blob_xmax(si);
blob_ymin       = blob_ymin(si);
blob_ymax       = blob_ymax(si);
blob_r_eq       = blob_r_eq(si);
blob_compact    = blob_compact(si);
CC_sorted       = CC_final(si);

%% -- print ranked table to console --
fprintf('\n');
fprintf('  Total valid pixels  : %d\n', tot_valid);
fprintf('  Low-stretch pixels  : %d  (%.2f%%)\n', tot_low,  frac_low_f *100);
fprintf('  Stretched pixels    : %d  (%.2f%%)\n', tot_high, frac_high_f*100);
fprintf('  Number of blobs     : %d\n\n', nF);

fprintf('  %-5s  %-9s  %-7s  %-7s  %-7s  %-6s  %-9s\n', ...
    'Rank','Area(px)','Frac','Cx','Cy','r_eq','Compact');
fprintf('  %s\n', repmat('-',1,60));
nShow = min(nF, TOPN_BLOB_CONSOLE);
for k = 1:nShow
    fprintf('  %-5d  %-9d  %.4f  %-7.1f  %-7.1f  %-6.2f  %.4f\n', ...
            k, blob_area(k), blob_frac(k), ...
            blob_cx(k), blob_cy(k), blob_r_eq(k), blob_compact(k));
end
if nF > nShow
    fprintf('  ... %d smaller blob(s) not shown; full table in %s\n', ...
            nF - nShow, blobSummaryName);
    fprintf('      (shown blobs hold %.4f of the valid field, all blobs %.4f)\n', ...
            sum(blob_frac(1:nShow)), sum(blob_frac));
end
fprintf('  %s\n', repmat('-',1,60));
% totals stay over ALL blobs, not just the printed ones
fprintf('  Total low-stretch blob area : %d px  (%.4f of valid field)\n', ...
        sum(blob_area), sum(blob_frac));
fprintf('=============================================================\n\n');

%% -- write blob_summary_<mode>.txt --
fid = fopen(blobSummaryName,'w');
fprintf(fid,'FINAL LOW-STRETCH BLOB SUMMARY\n');
fprintf(fid,'Simulation: cycles=%d | Nwin=%d | S_THR=%.2f\n', ...
        cycles, Nw_fin, SParams.S_THR);
fprintf(fid,'Low-stretch rule: %s (%s; S_THR above is the final window''s)\n', SParams.S_RULE, S_RULE_PLAIN);
fprintf(fid,'Image size: %d rows x %d cols\n\n', rows, cols);
fprintf(fid,'Global:\n');
fprintf(fid,'  Total valid pixels  : %d\n',         tot_valid);
fprintf(fid,'  Low-stretch pixels  : %d  (%.6f)\n', tot_low,  frac_low_f);
fprintf(fid,'  Stretched pixels    : %d  (%.6f)\n', tot_high, frac_high_f);
fprintf(fid,'  Number of blobs     : %d\n\n',        nF);
hdr = sprintf('%-5s  %-9s  %-10s  %-8s  %-8s  %-6s  %-6s  %-6s  %-6s  %-7s  %-9s\n', ...
    'Rank','Area(px)','Frac','Cx','Cy','Xmin','Xmax','Ymin','Ymax','r_eq','Compact');
fprintf(fid,'%s%s\n', hdr, repmat('-',1,90));
for k = 1:nF
    fprintf(fid,'%-5d  %-9d  %-10.6f  %-8.2f  %-8.2f  %-6d  %-6d  %-6d  %-6d  %-7.2f  %.6f\n', ...
            k, blob_area(k), blob_frac(k), ...
            blob_cx(k), blob_cy(k), ...
            blob_xmin(k), blob_xmax(k), blob_ymin(k), blob_ymax(k), ...
            blob_r_eq(k), blob_compact(k));
end
fprintf(fid,'\nTotal low-stretch blob area: %d px  (%.6f of valid field)\n', ...
        sum(blob_area), sum(blob_frac));
fclose(fid);
fprintf('Blob table written to  %s\n\n', blobSummaryName);

%% ========================================================================
%%  F)  Final analysis figures
%% ========================================================================

%% -- Fig 7001: Final S-field + S_THR contour + numbered blob overlays --
figure(FIG_OFFSET + 7001); clf;
set(gcf,'Color','w','Position',[100 60 1100 950], ...
    'Name', sprintf('Final s_1 field + blob map  (cycle %d)', cycles));
hIm = imagesc(Sfin);
set(hIm,'AlphaData', double(maskFin));
axis image off;
colormap(gca, cmap_blue_yellow); colorbar;
apply_log_S_cmap(gca, SParams.S_CLIP_MAX);
title(sprintf(['Final s_1(x_N,y_N)  |  S_{THR}=%.1f  |  Nwin=%d  |  %d blobs  ' ...
               '(%d largest labelled)  [FINAL location]'], ...
              SParams.S_THR, Nw_fin, nF, min(nF, TOPK_BLOB_LABELS)));
hold on;
% draw S=S_THR boundary
contour(Sfin, [SParams.S_THR SParams.S_THR], 'LineColor', C.orange, 'LineWidth',1.5);
% semi-transparent coloured fill + text label for each blob
cmap_blobs = kd3_blobfill(max(nF,1));
if nF > 0
    % build a single label image: pixel value = blob rank (1..nF)
    if nF < 65535
        label_img_fin = zeros(H_im, W_im, 'uint16');
    else
        label_img_fin = zeros(H_im, W_im, 'uint32');
    end
    for k = 1:nF
        label_img_fin(CC_sorted{k}) = k;
    end
    blob_mask_fin = label_img_fin > 0;
    rgb_overlay_fin = ind2rgb(label_img_fin, [0 0 0; cmap_blobs]);
    % the label image is on the FIELD_STEP lattice while Sfin behind it is at
    % full resolution, so place it explicitly over the pixels it represents
    % rather than letting it default to the top-left W_im x H_im corner.
    hB_fin = image(rgb_overlay_fin, ...
                   'XData', [1, (W_im-1)*step_fin + 1], ...
                   'YData', [1, (H_im-1)*step_fin + 1]);
    set(hB_fin,'AlphaData', 0.35 * double(blob_mask_fin));
    clear rgb_overlay_fin label_img_fin blob_mask_fin;

    % labels on the largest blobs only; all of them keep their patch
    for k = 1:min(nF, TOPK_BLOB_LABELS)
        text(blob_cx(k), blob_cy(k), ...
             sprintf('#%d\n%dpx\nr=%.1f', k, blob_area(k), blob_r_eq(k)), ...
             'Color','w','FontSize',7,'FontWeight','bold', ...
             'HorizontalAlignment','center','VerticalAlignment','middle', ...
             'BackgroundColor',[0 0 0 0.4]);
    end
end
hold off; drawnow;


%% ------------------------------------------------------------------------
%%  Figure 6950: THE POTENTIAL behind the kicks
%% ------------------------------------------------------------------------
% The kick is the impulse of a delta-kicked potential: H = p^2/2 + V(X)*sum
% delta(t-n) gives p' = p - V'(X), so the kick is MINUS the slope of V and
%     V(x) = - integral dp_x dx.
% Integrated with the trapezoid rule, not cumsum: the dynamics uses the
% piecewise-linear interpolant of dp_x, and the trapezoid is its EXACT
% integral (cumsum sits half a pixel off -- 59 px out of a ~27,000 px range).
% dp_x has exactly zero mean (randpot1d_four zeroes the DC bin), so V comes
% back to its starting value after one width: a genuine periodic potential on
% the ring, closing to ~1e-11 px. Cosine mode gives exactly (A*cols/2pi)*cos.
%
% Units: pixel units, defined so that dp_x = -dV/dx with x in columns. The
% physical potential, in the units of p' = p - dV/dX, is
% V_phys = V * Lp*Lx/(rows*cols). The additive constant is arbitrary; each V
% is shifted to zero mean.
%
% One per CYCLE: annealed draws a new potential every cycle, quenched holds
% one fixed potential, cosine is the textbook cos. V depends on x only -- the
% same at every row.
%
% Reading it: integration weights long wavelengths by 1/k^2, so ~71% of V's
% variance sits in the single box-sized wave and V decorrelates over ~260 px,
% against ~90 px for the kick. The big visible hump is mostly box scale. What
% drives the dynamics is the slope (the kick, -V') and the curvature (the
% stretching, -V'' = f'), which live in the small ripples.
nK = numel(dp_x_hist);
V_hist    = zeros(cols, nK);
V_closure = zeros(1, nK);
for q = 1:nK
    dpq = dp_x_hist{q}(:);
    Vq  = -cumsum([0; (dpq + circshift(dpq, -1))/2]);   % exact integral of the PL kick
    V_closure(q) = Vq(end) - Vq(1);                    % one full width: must be ~0
    Vq  = Vq(1:end-1);
    V_hist(:, q) = Vq - mean(Vq);
end
V_phys_scale = Lp*Lx/(rows*cols);
cycleData.V_hist       = V_hist;         % cols x cycles, pixel units, zero mean
cycleData.V_phys_scale = V_phys_scale;   % V_phys = V_hist * V_phys_scale
fprintf(['\nPotential: %d profiles saved (cycleData.V_hist); rms %.0f px^2, ' ...
         'worst periodic closure %.1e px\n'], ...
        nK, sqrt(mean(V_hist(:).^2)), max(abs(V_closure)));

figure(FIG_OFFSET + 6950); clf;
set(gcf,'Color','w','Position',[80 100 1650 450], ...
    'Name', sprintf('Potential V(x) behind the kicks (%s)', KICK_MODE));
tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
xpx = (0:cols-1)';
switch KICK_MODE
    case 'annealed', modeNote = 'a new random potential every cycle';
    case 'quenched', modeNote = 'one frozen potential, every cycle';
    case 'cosine',   modeNote = 'V = (A cols/2\pi) cos(2\pi x/cols)';
end

% --- (1) every cycle's potential ---
nexttile;
cmapV = kd3_steps(max(nK, 2));
for q = 1:nK
    plot(xpx, V_hist(:, q), 'LineWidth', 1.1, 'Color', cmapV(q,:)); hold on;
end
if nK > 1
    plot(xpx, mean(V_hist, 2), '--', 'Color', C.ink, 'LineWidth', 1.8);
end
grid on; xlim([0 cols-1]);
xlabel('x  (pixel column = position)');
ylabel('V(x)   (pixel units;  \times L_pL_x/(rows\cdotcols) for physical)');
cbV = colorbar; cbV.Label.String = 'cycle';
if nK > 1, caxis([1 nK]); end
title({sprintf('Potential for every cycle  (%s)', KICK_MODE), ...
       [modeNote '   |   dashed = mean over cycles']}, 'FontSize', 9);

% --- (2) the whole run at a glance: cycle against position ---
nexttile;
imagesc(xpx, 1:nK, V_hist.');
set(gca,'YDir','normal'); colormap(gca, kd3_rdbu(256)); cb2V = colorbar;
if max(abs(V_hist(:))) > 0, caxis([-1 1]*max(abs(V_hist(:)))); end   % symmetric: blue = valley
cb2V.Label.String = 'V(x)';
xlabel('x  (pixel column)'); ylabel('cycle');
title({'V(x) through the run', ...
       'annealed: every row differs   |   quenched / cosine: every row the same'}, ...
      'FontSize', 9);

% --- (3) last cycle: the potential and the kick it produces ---
nexttile;
yyaxis left;
plot(xpx, V_hist(:, nK), 'LineWidth', 1.6); ylabel('V(x)');
yyaxis right;
plot(xpx, dp_x_hist{nK}(:), 'LineWidth', 1.1); ylabel('kick dp_x  (rows per kick)');
grid on; xlim([0 cols-1]);
xlabel('x  (pixel column)');
title({sprintf('Cycle %d: potential and kick, dp_x = -dV/dx', nK), ...
       'kick is positive where V slopes down'}, 'FontSize', 9);

%% ==================== Parts 1, 2, 4: results, checks, figures ====================
if AN.ENABLE
    an_Nv = (0:an_C).';
    fprintf('\n==================== Parts 1, 2, 4 (%s) ====================\n', KICK_MODE);

    % ------------------------------------------------ 1A caustics, exact
    % The kick is the piecewise-linear interpolant of dp_x, so one step is
    % affine inside every unit cell of x and the line maps piecewise-affinely:
    % a = dx_N/dx0 is constant on each piece. Tracking the pieces (cut where
    % they cross an integer x) counts every sign change of a exactly; a grid
    % of parcels only gives a lower bound that saturates once the line is
    % longer than the grid can resolve (line length grows as e^{(alpha+beta/4)N}).
    an_caus_exact = nan(an_nrow, an_C+1);  an_pieces = zeros(an_nrow, an_C+1);
    for r_ = 1:an_nrow
        [ce_, np_] = an_caustics_exact(dp_x_hist, Tau, row0, cols, LINE.ROWS(r_), an_C, LINE.EXACT_MAX);
        an_caus_exact(r_,:) = ce_.';  an_pieces(r_,:) = np_.';
    end
    an_caus_fit = nan(an_nrow, 5);    % [fitted growth, alpha, beta, alpha+beta/4, last N fitted]
    fprintf('1A  caustics (exact count on the piecewise-affine line) vs Kaplan Eq. (6):\n');
    for r_ = 1:an_nrow
        sel_ = an_Nv >= 10;
        al_ = an_slope(an_Nv(sel_), an_mean_r(r_, sel_).');
        be_ = 2 * an_slope(an_Nv(sel_), an_var_r(r_, sel_).');
        ce_ = an_caus_exact(r_,:).';
        ok_ = an_Nv >= 10 & isfinite(ce_) & ce_ > 0;
        rt_ = an_slope(an_Nv(ok_), log(ce_(ok_)));
        lastN_ = max([0; an_Nv(ok_)]);
        an_caus_fit(r_,:) = [rt_, al_, be_, al_ + be_/4, lastN_];
        fprintf('    y0 = %6.1f: growth %.4f /cycle (N = 10..%d)  vs  alpha + beta/4 = %.4f  (alpha %.4f, beta %.4f)\n', ...
                LINE.ROWS(r_), rt_, lastN_, al_ + be_/4, al_, be_);
    end
    if an_C < 12
        fprintf('    (fits need N >= 10; run at least 12 cycles)\n');
    end

    % ------------------------------------------------ 1A(iv) correlations
    fprintf('1A(iv) corr across x of rho with frac S<=%g and with mean(-r), mean of %d rows (Pearson):\n', an_thr, an_nrow);
    for Nn_ = intersect([5 10 20 40 60 an_C], 1:an_C)
        fprintf('    N = %2d:  %+.3f   %+.3f\n', Nn_, an_nanmean(an_corr_low(:,Nn_+1,1)), ...
                an_nanmean(an_corr_negr(:,Nn_+1,1)));
    end

    % ------------------------------------------------ 1C: do low-stretch rays make the branches?
    % metrics: 1 share of branch mass, 2 share overall, 3 enrichment, 4 contrast (all),
    % 5 contrast without (same bins), 6 fraction of excess contrast lost,
    % 7 contrast without (own top bins), 8 corr(rho, rho_no), 9 Jaccard, 10 removed
    fprintf(['1C  do low-stretch rays make the branches? (mean of %d lines; branches = top %g%% of bins)\n' ...
             '      N   lowS share  of branches  enrich  contrast all -> noLow  lost   corr  | lowR: enrich lost  corr | null lost\n'], ...
            an_nrow, 100*BRANCH.FRAC);
    for Nn_ = intersect([5 10 20 30 40 60 an_C], 1:an_C)
        b_ = squeeze(an_br(1:an_nrow, Nn_+1, :, :));          % rows x kinds x metrics
        mb_ = @(k, j) an_nanmean(b_(:, k, j));
        fprintf('    %3d   %8.4f   %8.4f   %6.2f   %6.2f -> %6.2f  %+6.3f  %5.3f |      %5.2f %+6.3f %5.3f | %+6.3f\n', ...
                Nn_, mb_(1,2), mb_(1,1), mb_(1,3), mb_(1,4), mb_(1,5), mb_(1,6), mb_(1,8), ...
                mb_(2,3), mb_(2,6), mb_(2,8), mb_(3,6));
    end

    % ------------------------------------------------ Part 2
    an_r_re = sum(an_risk_re, 1).';  an_e_re = sum(an_ev_re, 1).';       % by age (row k+1)
    an_r_ex = sum(an_risk_ex(2:end,:), 1).';  an_e_ex = sum(an_ev_ex(2:end,:), 1).';
    an_r_co = an_risk_ex(1,:).';  an_e_co = an_ev_ex(1,:).';             % original cohort
    an_h_re = an_hazard(an_e_re, an_r_re, AGE.MIN_RISK);
    an_h_ex = an_hazard(an_e_ex, an_r_ex, AGE.MIN_RISK);
    an_h_co = an_hazard(an_e_co, an_r_co, AGE.MIN_RISK);
    an_F_re = an_km(an_h_re);  an_F_ex = an_km(an_h_ex);  an_F_co = an_km(an_h_co);
    an_AGEB = [1 1; 2 2; 3 5; 6 10; 11 20; 21 40; 41 Inf];
    an_AGEB_LABELS = {'1','2','3-5','6-10','11-20','21-40','>40'};
    an_pool = nan(size(an_AGEB,1), 4);    % [h_re, at risk, h_exit, at risk]
    for b_ = 1:size(an_AGEB,1)
        k_ = (an_AGEB(b_,1):min(an_AGEB(b_,2), an_C)) + 1;
        an_pool(b_,:) = [sum(an_e_re(k_))/sum(an_r_re(k_)), sum(an_r_re(k_)), ...
                         sum(an_e_ex(k_))/sum(an_r_ex(k_)), sum(an_r_ex(k_))];
    end
    fprintf('2A  pooled hazards by age (re-entry | exit of entrants):\n');
    for b_ = 1:size(an_AGEB,1)
        fprintf('    age %-6s  h_re %.4f (%9d at risk)   h_exit %.4f (%9d at risk)\n', ...
                an_AGEB_LABELS{b_}, an_pool(b_,1), an_pool(b_,2), an_pool(b_,3), an_pool(b_,4));
    end
    an_KS = [1 2 3 5 10 20 40];
    an_naive = [sum(an_e_re)/an_r_re(2), sum(an_e_ex)/an_r_ex(2), sum(an_e_co)/an_r_co(2)];
    fprintf('2B  Kaplan-Meier F(k) = 1 - prod(1-h), with the naive fraction (censoring ignored):\n');
    fprintf('    %-20s', 'direction');  fprintf(' F(%2d) ', an_KS);  fprintf('  whole run      naive\n');
    an_Fw = nan(3, 2);
    nm_ = {'re-entry', 'exit (entrants)', 'exit (orig. cohort)'};
    FF_ = {an_F_re, an_F_ex, an_F_co};  RR_ = {an_r_re, an_r_ex, an_r_co};
    for d_ = 1:3
        F_ = FF_{d_};  fprintf('    %-20s', nm_{d_});
        for k_ = an_KS
            if k_+1 <= numel(F_), fprintf(' %.3f ', F_(k_+1)); else, fprintf('   -   '); end
        end
        kk_ = find(RR_{d_} >= AGE.MIN_RISK & isfinite(F_), 1, 'last');
        if ~isempty(kk_), an_Fw(d_,:) = [F_(kk_), kk_-1]; end
        fprintf('  %.3f (k=%2d)  %.3f\n', an_Fw(d_,1), an_Fw(d_,2), an_naive(d_));
    end
    % 2C: does "returned before" raise the re-entry hazard at FIXED depth S_{N-1}?
    an_DUSER = {1, 2, 3, 4:7};  an_DUSER_LABELS = {'(2,2.5]','(2.5,3]','(3,5]','>5'};
    an_dep = nan(numel(an_DUSER), 5);    % [ratio, events rep, at risk rep, events first, at risk first]
    for g_ = 1:numel(an_DUSER)
        d_ = an_DUSER{g_};
        x_ = an_risk_rda(2,d_,:); r1_ = sum(x_(:));  x_ = an_ev_rda(2,d_,:); e1_ = sum(x_(:));
        x_ = an_risk_rda(1,d_,:); r0_ = sum(x_(:));  x_ = an_ev_rda(1,d_,:); e0_ = sum(x_(:));
        an_dep(g_,:) = [(e1_/r1_)/(e0_/r0_), e1_, r1_, e0_, r0_];
    end
    e1_ = an_ev_rda(2,:,:); r1_ = an_risk_rda(2,:,:); e0_ = an_ev_rda(1,:,:); r0_ = an_risk_rda(1,:,:);
    an_crude = (sum(e1_(:))/sum(r1_(:))) / (sum(e0_(:))/sum(r0_(:)));
    an_MH = an_mantel_haenszel(squeeze(an_ev_rda(2,:,:)), squeeze(an_risk_rda(2,:,:)), ...
                               squeeze(an_ev_rda(1,:,:)), squeeze(an_risk_rda(1,:,:)));
    fprintf('2C  re-entry hazard ratio, returned before / first time:\n');
    fprintf('    all depths (crude)            %.2f\n', an_crude);
    for g_ = 1:numel(an_DUSER)
        fprintf('    S_{N-1} in %-9s           %.2f   (%d/%d vs %d/%d events/at risk)\n', ...
                an_DUSER_LABELS{g_}, an_dep(g_,1), an_dep(g_,2), an_dep(g_,3), an_dep(g_,4), an_dep(g_,5));
    end
    fprintf('    Mantel-Haenszel, 7 depth bins x age   %.2f\n', an_MH);

    % ------------------------------------------------ PASS/FAIL checks
    fprintf('Checks:\n');
    if LAG.ENABLE
        nre_ = 0;  nex_ = round(an_nT * (1 - haz_f(1)));       % N = 1 exits: everyone was low at N = 0
        for i_ = 2:an_C
            if isfinite(haz_reent(i_)), nre_ = nre_ + round(haz_reent(i_) * haz_f(i_) * an_nT); end
            if isfinite(haz_gross(i_)), nex_ = nex_ + round(haz_gross(i_) * haz_nprev(i_)); end
        end
        an_check('sum of age re-entry events = re-entries from haz_reent', sum(an_ev_re(:)) == nre_, ...
                 sprintf('%d vs %d', sum(an_ev_re(:)), nre_));
        an_check('sum of age exit events = exits from haz_gross (+ N=1)', sum(an_ev_ex(:)) == nex_, ...
                 sprintf('%d vs %d', sum(an_ev_ex(:)), nex_));
        t1_ = an_type1(1) / an_type1(2);  a1_ = an_e_re(2) / an_r_re(2);
        an_check('pooled age-1 re-entry hazard = Type 1 (consecutive masks)', abs(t1_ - a1_) < 1e-12, ...
                 sprintf('%.6f vs %.6f', a1_, t1_));
    end
    cbd_ = an_chk_caus | circshift(an_chk_caus, 1, 2) | circshift(an_chk_caus, -1, 2) | ...
           circshift(an_chk_caus, 2, 2) | circshift(an_chk_caus, -2, 2);
    ok_ = isfinite(an_chk_rho_a) & ~cbd_ & an_chk_count >= 200;  ok_(1,:) = false;
    rel_ = abs(an_chk_rho_a(ok_) ./ an_chk_rho_hist(ok_) - 1);
    an_check('rho from 1/|a| vs histogram within 2% away from caustics', ...
             ~isempty(rel_) && mean(rel_ < 0.02) >= 0.95, ...
             sprintf('%d bins, median |rel| %.4f, %.1f%% within 2%%', numel(rel_), median(rel_), 100*mean(rel_ < 0.02)));
    v_ = sum([an_joint.violations]);
    an_check('S >= e^r on every line parcel (4F)', v_ == 0, sprintf('%d violations', v_));

    % ------------------------------------------------ 4C log-normal tail test
    an_v4 = an_Nw4 == an_Nv;                % cycles where S spans kicks 1..N
    an_fitN = SDIST.FIT_NMIN;
    if nnz(an_v4 & an_Nv >= an_fitN) < 5
        an_fitN = max(1, floor(max(an_Nv(an_v4)) / 2));
        fprintf('4C  (fewer than 5 cycles at N >= %d: fitting N >= %d instead)\n', SDIST.FIT_NMIN, an_fitN);
    end
    sel_ = an_v4 & an_Nv >= an_fitN;
    an_alpha = an_slope(an_Nv(sel_), an_mom(sel_,1));
    an_v     = an_slope(an_Nv(sel_), an_mom(sel_,2));
    an_pred  = an_alpha^2 / (2*an_v);
    an_SFIT  = [1.25 1.5 2 3 5 10];
    an_meas  = nan(size(an_SFIT));
    for s_ = 1:numel(an_SFIT)
        c_ = find(SDIST.S_LIST == an_SFIT(s_));
        P_ = an_Ple(:, c_);  okp_ = sel_ & P_ .* an_nvalid >= 10;
        if nnz(okp_) >= 5, an_meas(s_) = -an_slope(an_Nv(okp_), log(P_(okp_))); end
    end
    fprintf('4C  Kaplan PRL 89 184103: alpha %.4f, v %.4f (N = %d..%d) -> predicted rate alpha^2/2v = %.4f\n', ...
            an_alpha, an_v, an_fitN, max(an_Nv(sel_)), an_pred);
    for s_ = 1:numel(an_SFIT)
        fprintf('    s = %5.2f: measured -dlnP(S<=s)/dN = %.4f   ratio %.2f\n', an_SFIT(s_), an_meas(s_), an_meas(s_)/an_pred);
    end
    % 4E: thresholds 1.5/2/3 are the s columns above; metric rescaling here
    an_metric = nan(an_nF, 4);       % [alpha, rate at s = 1.5, 2, 3]
    for i_ = 1:an_nF
        an_metric(i_,1) = an_slope(an_Nv(sel_), an_mMean(i_, sel_).');
        for s_ = 1:3
            thr3_ = [1.5 2 3];  c_ = find(SDIST.S_LIST == thr3_(s_));
            P_ = squeeze(an_mPle(i_, :, c_)).';  okp_ = sel_ & P_ .* an_nvalid >= 10;
            if nnz(okp_) >= 5, an_metric(i_, s_+1) = -an_slope(an_Nv(okp_), log(P_(okp_))); end
        end
        fprintf('4E  y scaled by %.1f: alpha %.4f, rates at S_THR = 1.5/2/3: %.4f %.4f %.4f\n', ...
                SDIST.METRIC_F(i_), an_metric(i_,:));
    end

    % ------------------------------------------------ 4D i.i.d. random-matrix model
    an_iid = struct();
    if IID.ENABLE
        rngSaved_ = rng;                     % the run's stream is restored below
        rng(IID.SEED, 'twister');
        pool_ = zeros(cols, IID.NKICKS);
        for k_ = 1:IID.NKICKS
            dk_ = K * randpot1d_four(cf_x);
            pool_(:, k_) = circshift(dk_, -1) - dk_;     % the PL kick's exact slope
        end
        an_iid = an_iid_model(pool_(:), Tau, IID, SDIST);
        rng(rngSaved_);
        an_iid.TO_q = 0:0.25:4;
        an_iid.TO_L = an_transfer_L(pool_(:), Tau, an_iid.TO_q, 2048, 301);
        clear pool_ dk_ rngSaved_
        selI_ = (0:IID.NMAX).' >= 20;
        aI_ = an_slope(find(selI_)-1, an_iid.meanlnS(selI_));  vI_ = an_slope(find(selI_)-1, an_iid.varlnS(selI_));
        dI_ = -an_slope(find(selI_)-1, log(an_iid.P_le(selI_, SDIST.S_LIST == 2)));
        an_iid.summary = [aI_, vI_, aI_^2/(2*vI_), dI_];
        fprintf('4D  i.i.d. model (%g samples): alpha %.4f, v %.4f, alpha^2/2v %.4f, decay of P(S<=2) %.4f\n', ...
                IID.NSAMP, an_iid.summary);
        if isfield(an_iid, 'Lq') && size(an_iid.Lq, 1) >= 2
            [~, i40_] = min(abs(an_iid.Nkeep - 40));  [~, i60_] = min(abs(an_iid.Nkeep - 60));
            lse_ = an_iid.Lq .* an_iid.Nkeep(:) + log(an_iid.n);
            an_iid.Lq_diff = (lse_(i60_,:) - lse_(i40_,:)) / (an_iid.Nkeep(i60_) - an_iid.Nkeep(i40_));
            fprintf('    -min L(q) (N 40->60) = %.4f  vs  I(0+) ~ decay rate %.4f\n', -min(an_iid.Lq_diff), dI_);
        end
        for N_ = intersect([10 20 40 60], 1:min(an_C, IID.NMAX))
            fprintf('    N = %2d: P(S<=2) i.i.d. %.3e   this run %.3e\n', N_, ...
                    an_iid.P_le(N_+1, SDIST.S_LIST == 2), an_Ple(N_+1, SDIST.S_LIST == 2));
        end
    end

    % ------------------------------------------------ save
    cycleData.an_settings = struct('LINE', LINE, 'BANDP', BANDP, 'AGE', AGE, 'SDIST', SDIST, 'IID', IID);
    cycleData.an_lines = struct('rho_hist', an_rho_hist, 'rho_a', an_rho_a, 'caus_bin', an_caus_bin, ...
        'caus_grid', an_caus_grid, 'caus_exact', an_caus_exact, 'pieces', an_pieces, ...
        'caus_fit', an_caus_fit, 'mean_r', an_mean_r, 'var_r', an_var_r, 'mean_lnS', an_mean_lnS, ...
        'corr_low', an_corr_low, 'corr_negr', an_corr_negr, 'chk_rho_hist', an_chk_rho_hist, ...
        'chk_rho_a', an_chk_rho_a, 'chk_caus', an_chk_caus, 'chk_count', an_chk_count);
    cycleData.an_snap  = an_snap;
    cycleData.an_joint = an_joint;
    cycleData.an_band_x = an_band_x;
    cycleData.an_br = an_br;
    cycleData.an_part2 = struct('risk_re', an_risk_re, 'ev_re', an_ev_re, 'risk_ex', an_risk_ex, ...
        'ev_ex', an_ev_ex, 'risk_rda', an_risk_rda, 'ev_rda', an_ev_rda, 'n_ent', an_n_ent, ...
        'n_ext', an_n_ext, 'type1', an_type1, 'h_re', an_h_re, 'h_ex', an_h_ex, 'h_co', an_h_co, ...
        'r_re', an_r_re, 'r_ex', an_r_ex, 'r_co', an_r_co, 'F_re', an_F_re, 'F_ex', an_F_ex, ...
        'F_co', an_F_co, 'pool', an_pool, 'naive', an_naive, 'F_whole', an_Fw, 'depth', an_dep, ...
        'crude', an_crude, 'MH', an_MH);
    cycleData.an_sdist = struct('hist', an_hist, 'overflow', an_over, 'n', an_nvalid, 'N', an_Nw4, ...
        'P_le', an_Ple, 'mom', an_mom, 'quant', an_quant, 'bandshare', an_bshare, ...
        'metric_P_le', an_mPle, 'metric_hist', an_mHist, 'metric_mean_lnS', an_mMean, ...
        'alpha', an_alpha, 'v', an_v, 'pred', an_pred, 'meas', an_meas, 'fitN', an_fitN, 'metric', an_metric);
    cycleData.an_iid = an_iid;
    fprintf('Parts 1/2/4 saved to %s as an_settings, an_lines, an_snap, an_joint, an_band_x, an_part2, an_sdist, an_iid.\n', matFileName);

    % ------------------------------------------------ figures 10100-10450
    an_modes = {'annealed', 'quenched', 'cosine'};
    an_mcol  = [0.165 0.471 0.839; 0.922 0.408 0.204; 0.106 0.686 0.478];
    an_me    = find(strcmp(an_modes, KICK_MODE));
    an_xc    = (0:an_nbL-1)*LINE.BIN + LINE.BIN/2;
    an_rowlab = {'row0 - rows/8', 'row0', 'row0 + rows/8'};

    % (1A-i) fig 10100 (branched flow rho(x,N), three panels for the
    % launch rows row0 +- rows/8) is no longer drawn: the BANDFIG figures
    % replace it. Its data is still saved, as an_lines.rho_hist.

    % (1A-ii) manifold in the phase plane, coloured by S, rho underneath
    if ~isempty(an_snap)
        figure(FIG_OFFSET + 10110); clf;
        set(gcf, 'Color', 'w', 'Name', 'Manifold snapshots');
        ns_ = numel(an_snap);
        tiledlayout(2, ns_, 'TileSpacing', 'compact');
        for j_ = 1:ns_
            nexttile(j_);
            scatter(an_snap(j_).x, an_snap(j_).y, 1, log10(double(an_snap(j_).S)), 'filled');
            caxis([0 8]);  title(sprintf('N = %d', an_snap(j_).N));  xlabel('x (px)');
            if j_ == 1, ylabel('y (px, unwrapped)'); end
            if j_ == ns_, cb_ = colorbar; cb_.Label.String = 'log_{10} S'; end
            nexttile(ns_ + j_);
            semilogy(an_xc, squeeze(an_rho_hist(2, an_snap(j_).N+1, :)), '-', 'Color', C.ink);  hold on;
            aa_ = double(an_snap(j_).a);  cs_ = find(aa_ .* circshift(aa_, -1) < 0);
            plot(an_snap(j_).x(cs_), 0.03*ones(size(cs_)), 'r|');  hold off;
            ylim([0.02 200]);  xlabel('x (px)');
            if j_ == 1, ylabel('\rho(x) | caustics'); end
        end
        sgtitle(sprintf('%s: row0 line in the phase plane; red ticks = caustics (sign changes of a)', KICK_MODE));
    end

    % (1A-iii) caustic count vs N against alpha + beta/4
    figure(FIG_OFFSET + 10120); clf;
    set(gcf, 'Color', 'w', 'Name', 'Caustics vs N');
    tiledlayout(1, an_nrow, 'TileSpacing', 'compact');
    for r_ = 1:an_nrow
        nexttile;
        semilogy(an_Nv, an_caus_exact(r_,:), 'o-', 'Color', an_mcol(an_me,:), 'MarkerSize', 3);  hold on;
        semilogy(an_Nv, max(an_caus_grid(r_,:), 0.5), ':', 'Color', [0.4 0.4 0.4]);
        f_ = an_caus_fit(r_,:);
        if isfinite(f_(1)) && an_C >= 10
            n0_ = an_caus_exact(r_, 11);  xx_ = 10:an_C;
            semilogy(xx_, n0_*exp(f_(4)*(xx_-10)), '--', 'Color', C.ink);
            semilogy(xx_, n0_*exp(f_(1)*(xx_-10)), '-.', 'Color', an_mcol(an_me,:));
        end
        hold off;  xlabel('N');  ylabel('caustics on the line');
        legend({'exact (piecewise-affine)', sprintf('grid, %d/px (lower bound)', LINE.DENS), ...
                sprintf('\\alpha+\\beta/4 = %.3f', f_(4)), sprintf('fit = %.3f', f_(1))}, 'Location', 'northwest');
        title(sprintf('launch row %s', an_rowlab{min(r_,3)}));
    end
    sgtitle(sprintf('%s: caustic count vs Kaplan Eq. (6), \\alpha = slope <r>, \\beta = 2 slope var(r), N \\geq 10', KICK_MODE));

    % (1A-iv) correlations across x
    figure(FIG_OFFSET + 10130); clf;
    set(gcf, 'Color', 'w', 'Name', 'rho correlations');
    tiledlayout(1, 2, 'TileSpacing', 'compact');
    nexttile;  plot(an_Nv, squeeze(an_corr_low(:,:,1)).', '-');  yline(0, ':', 'Color', C.ink);
    xlabel('N');  ylabel('Pearson r');  title(sprintf('\\rho vs local fraction S \\leq %g', an_thr));
    legend(an_rowlab(1:min(an_nrow,3)), 'Location', 'best');
    nexttile;  plot(an_Nv, squeeze(an_corr_negr(:,:,1)).', '-');  yline(0, ':', 'Color', C.ink);
    xlabel('N');  ylabel('Pearson r');  title('\rho vs local mean of -r');
    sgtitle(sprintf('%s: correlation across x of the ray density', KICK_MODE));

    % (1C) do low-stretch rays make the branches? all modes run so far, mean of the lines
    an_BR = cell(1, 3);  an_BR{an_me} = an_br;
    for m_ = 1:3
        if m_ == an_me, continue; end
        fn_ = ['full_cycle_data_' an_modes{m_} RULE_SFX '.mat'];
        if exist(fn_, 'file') == 2
            try
                t_ = load(fn_, 'an_br');
                if isfield(t_, 'an_br'), an_BR{m_} = t_.an_br; end
            catch
            end
        end
    end
    figure(FIG_OFFSET + 10140); clf;
    set(gcf, 'Color', 'w', 'Name', 'Do low-stretch rays make the branches?');
    tiledlayout(2, 4, 'TileSpacing', 'compact');
    mt_ = [3 4 6 8];  tl_ = {'(1) enrichment in branches', '(2) contrast: all (-) / without (--)', ...
                              '(2) fraction of excess contrast lost', '(3) corr(\rho, \rho without)'};
    kl_ = {'S \leq S_{THR}', 'r \leq 10th pct'};
    for row_ = 1:2
        for c_ = 1:4
            nexttile((row_-1)*4 + c_);  lg_ = {};
            for m_ = 1:3
                if isempty(an_BR{m_}), continue; end
                Bm_ = an_BR{m_};  nr_ = size(Bm_, 1) - 1;  Nm_ = 0:size(Bm_, 2)-1;
                y_ = squeeze(an_nanmean1(Bm_(1:nr_, :, row_, mt_(c_))));
                plot(Nm_, y_, '-', 'Color', an_mcol(m_,:), 'LineWidth', 1.5);  hold on;
                lg_{end+1} = an_modes{m_}; %#ok<AGROW>
                if c_ == 2
                    y_ = squeeze(an_nanmean1(Bm_(1:nr_, :, row_, 5)));
                    plot(Nm_, y_, '--', 'Color', an_mcol(m_,:), 'LineWidth', 1.2);  lg_{end+1} = '';  %#ok<AGROW>
                end
                if c_ >= 3 && m_ == an_me
                    y_ = squeeze(an_nanmean1(Bm_(1:nr_, :, row_+2, mt_(c_))));
                    plot(Nm_, y_, ':', 'Color', [0.4 0.4 0.4]);  lg_{end+1} = 'null (even thinning)'; %#ok<AGROW>
                end
            end
            hold off;  xlabel('N');
            if c_ == 1, set(gca, 'YScale', 'log');  ylabel(['removed: ' kl_{row_}]); end
            if row_ == 1, title(tl_{c_}); end
            if row_ == 1 && (c_ == 1 || c_ == 3), legend(lg_(~cellfun(@isempty, lg_)), 'Location', 'best'); end
        end
    end
    sgtitle('Do low-stretch rays make the branches? (launched lines; branches = top 10% of x bins of \rho)');

    % (1B) band projections of the tracer lattice
    if LAG.ENABLE
        figure(FIG_OFFSET + 10200); clf;
        set(gcf, 'Color', 'w', 'Name', 'Band projections');
        tiledlayout(2, 3, 'TileSpacing', 'compact');
        bl_ = {'S \leq 2', '2 < S \leq 5', 'S > 5'};
        xB_ = (0:an_nbB-1)*BANDP.BIN + BANDP.BIN/2;
        for b_ = 1:3
            nexttile(b_);
            img_ = squeeze(an_band_x(:, b_, :));  img_(img_ <= 0) = NaN;
            imagesc(xB_, an_Nv, log10(img_));  set(gca, 'YDir', 'normal');  colorbar;
            xlabel('x (px)');  ylabel('cycle N');  title(['log_{10} tracers per bin, ' bl_{b_}]);
        end
        mN_ = intersect([10 30 60], 1:an_C);
        bc_ = [0.165 0.471 0.839; 0.929 0.631 0; 0.890 0.286 0.282];
        for j_ = 1:numel(mN_)
            nexttile(3 + j_);
            for b_ = 1:3
                semilogy(xB_, squeeze(an_band_x(mN_(j_)+1, b_, :)) + 0.5, '-', 'Color', bc_(b_,:));  hold on;
            end
            hold off;  xlabel('x (px)');  title(sprintf('marginal at N = %d', mN_(j_)));
            if j_ == 1, ylabel('tracers per bin (+0.5)'); legend(bl_, 'Location', 'best'); end
        end
        sgtitle(sprintf('%s: band projections onto x (bins of %d px)', KICK_MODE, BANDP.BIN));
    end

    % (2A) hazard vs age, at-risk counts on a second axis
    if LAG.ENABLE
        figure(FIG_OFFSET + 10300); clf;
        set(gcf, 'Color', 'w', 'Name', 'Hazard vs age');
        tiledlayout(1, 3, 'TileSpacing', 'compact');
        HH_ = {an_h_re, an_h_ex, an_h_co};  RR_ = {an_r_re, an_r_ex, an_r_co};
        tl_ = {'re-entry h_{re}(k)', 'exit h_{exit}(k), entrants', 'exit, original cohort'};
        for d_ = 1:3
            nexttile;  k_ = (1:an_C).';
            yyaxis left;   semilogy(k_, HH_{d_}(2:end), 'o-', 'Color', an_mcol(an_me,:), 'MarkerSize', 3);
            ylabel('hazard');
            yyaxis right;  bar(k_, RR_{d_}(2:end), 0.8, 'FaceColor', [0.6 0.6 0.6], 'FaceAlpha', 0.25, 'EdgeColor', 'none');
            set(gca, 'YScale', 'log');  ylabel('at risk');
            xlabel('age k (cycles since the last crossing)');  title(tl_{d_});
        end
        sgtitle(sprintf('%s: age-structured hazards (points with < %d at risk hidden)', KICK_MODE, AGE.MIN_RISK));

        % (2B) Kaplan-Meier
        figure(FIG_OFFSET + 10310); clf;
        set(gcf, 'Color', 'w', 'Name', 'Kaplan-Meier');
        ls_ = {'-', '--', ':'};  FF_ = {an_F_re, an_F_ex, an_F_co};
        for d_ = 1:3
            plot(0:an_C, FF_{d_}, ls_{d_}, 'Color', an_mcol(an_me,:), 'LineWidth', 1.5);  hold on;
        end
        for d_ = 1:3
            F_ = FF_{d_};
            plot([1 2], F_([2 3]), 'o', 'Color', an_mcol(an_me,:), 'MarkerFaceColor', an_mcol(an_me,:));
            if isfinite(an_Fw(d_,1)), plot(an_Fw(d_,2), an_Fw(d_,1), 's', 'Color', an_mcol(an_me,:), 'MarkerSize', 8); end
        end
        hold off;  set(gca, 'XScale', 'log');  xlabel('age k');  ylabel('F(k) = 1 - \Pi(1 - h)');
        legend({'re-entry', 'exit (entrants)', 'exit (original cohort)'}, 'Location', 'southeast');
        title(sprintf('%s: Kaplan-Meier (dots: k = 1, 2; squares: whole run)', KICK_MODE));

        % (2A) pooled bins, three modes side by side (other modes from their saved runs)
        an_P2 = cell(1, 3);
        an_P2{an_me} = struct('pool', an_pool, 'h_re', an_h_re, 'h_ex', an_h_ex);
        for m_ = 1:3
            if m_ == an_me, continue; end
            fn_ = ['full_cycle_data_' an_modes{m_} RULE_SFX '.mat'];
            if exist(fn_, 'file') == 2
                try
                    t_ = load(fn_, 'an_part2');
                    if isfield(t_, 'an_part2'), an_P2{m_} = t_.an_part2; end
                catch
                end
            end
        end
        figure(FIG_OFFSET + 10320); clf;
        set(gcf, 'Color', 'w', 'Name', 'Pooled age bins');
        tiledlayout(1, 2, 'TileSpacing', 'compact');
        for d_ = 1:2
            nexttile;  Y_ = nan(size(an_AGEB,1), 3);
            for m_ = 1:3
                if ~isempty(an_P2{m_}), Y_(:, m_) = an_P2{m_}.pool(:, 2*d_-1); end
            end
            bh_ = bar(Y_, 'grouped');
            for m_ = 1:3, bh_(m_).FaceColor = an_mcol(m_,:); end
            set(gca, 'YScale', 'log', 'XTick', 1:size(an_AGEB,1), 'XTickLabel', an_AGEB_LABELS);
            xlabel('age bin (cycles)');  ylabel('pooled hazard');
            title(ternary_str(d_ == 1, 're-entry', 'exit (entrants)'));
            legend(an_modes, 'Location', 'best');
        end
        sgtitle('Pooled age-bin hazards, three modes (missing bars: that mode has not been run here yet)');

        % (2A) cohort heat map
        figure(FIG_OFFSET + 10330); clf;
        set(gcf, 'Color', 'w', 'Name', 'Cohort heat map');
        H_ = an_ev_re ./ an_risk_re;  H_(an_risk_re < AGE.MIN_RISK) = NaN;
        imagesc(0:an_C, 0:an_C, log10(H_));  set(gca, 'YDir', 'normal');  colorbar;
        xlabel('age k');  ylabel('exit cycle (cohort)');
        title(sprintf('%s: log_{10} re-entry hazard by exit cycle and age', KICK_MODE));

        % (2C) depth-controlled ratios
        figure(FIG_OFFSET + 10340); clf;
        set(gcf, 'Color', 'w', 'Name', 'Depth-controlled re-entry ratio');
        rf_ = nan(1, 7);
        for d_ = 1:7
            x_ = an_ev_rda(2,d_,:); e1_ = sum(x_(:));  x_ = an_risk_rda(2,d_,:); r1_ = sum(x_(:));
            x_ = an_ev_rda(1,d_,:); e0_ = sum(x_(:));  x_ = an_risk_rda(1,d_,:); r0_ = sum(x_(:));
            rf_(d_) = (e1_/r1_) / (e0_/r0_);
        end
        semilogy(1:7, rf_, 'o-', 'Color', an_mcol(an_me,:), 'MarkerFaceColor', an_mcol(an_me,:));  hold on;
        yline(an_crude, ':', sprintf('crude %.2f', an_crude));
        yline(an_MH, '--', sprintf('Mantel-Haenszel depth x age %.2f', an_MH));
        yline(1, '-', 'Color', C.ink);  hold off;
        set(gca, 'XTick', 1:7, 'XTickLabel', an_DEPTH_LABELS);
        xlabel('depth S_{N-1}');  ylabel('h(returned before) / h(first time)');
        title(sprintf('%s: is a returner more likely to return at the same depth?', KICK_MODE));

        % three modes overlaid
        figure(FIG_OFFSET + 10350); clf;
        set(gcf, 'Color', 'w', 'Name', 'Hazards, modes overlaid');
        tiledlayout(1, 2, 'TileSpacing', 'compact');
        fl_ = {'h_re', 'h_ex'};  tt_ = {'re-entry hazard', 'exit hazard (entrants)'};
        for d_ = 1:2
            nexttile;  lg_ = {};
            for m_ = 1:3
                if ~isempty(an_P2{m_})
                    h_ = an_P2{m_}.(fl_{d_});
                    semilogy(1:numel(h_)-1, h_(2:end), '-', 'Color', an_mcol(m_,:), 'LineWidth', 1.5);  hold on;
                    lg_{end+1} = an_modes{m_}; %#ok<AGROW>
                end
            end
            hold off;  xlabel('age k');  ylabel('hazard');  title(tt_{d_});  legend(lg_, 'Location', 'best');
        end
        sgtitle('Age-structured hazards, the modes run so far');
    end

    % (4A) distribution of S
    e_ = SDIST.EDGES;  c10_ = (e_(1:end-1) + e_(2:end))/2;  dl_ = e_(2) - e_(1);
    dens_ = an_hist ./ max(an_nvalid, 1) / dl_;        % per decade
    figure(FIG_OFFSET + 10400); clf;
    set(gcf, 'Color', 'w', 'Name', 'Distribution of S: ridge');
    rN_ = intersect([1 3 5 10 20 30 40 60], 1:an_C);
    for j_ = 1:numel(rN_)
        d_ = dens_(rN_(j_)+1, :);  d_ = d_ / max(max(d_), 1e-12);
        fill([c10_ fliplr(c10_)], [1.2*(j_-1) + d_, 1.2*(j_-1)*ones(size(d_))], an_mcol(an_me,:), ...
             'FaceAlpha', 0.3, 'EdgeColor', an_mcol(an_me,:));  hold on;
        text(-0.2, 1.2*(j_-1) + 0.2, sprintf('N=%d', rN_(j_)), 'HorizontalAlignment', 'right');
    end
    hold off;  xlim([-1.2 10]);  set(gca, 'YTick', []);  xlabel('log_{10} S');
    title(sprintf('%s: distribution of log_{10} S on the measured lattice (each ridge normalised)', KICK_MODE));

    figure(FIG_OFFSET + 10401); clf;
    set(gcf, 'Color', 'w', 'Name', 'Distribution of S: heat map');
    img_ = dens_;  img_(img_ <= 0) = NaN;
    imagesc(c10_, an_Nv, log10(img_));  set(gca, 'YDir', 'normal');  cb_ = colorbar;
    cb_.Label.String = 'log_{10} density per decade';
    xlabel('log_{10} S');  ylabel('N');  title(sprintf('%s: [N x bins] distribution of log_{10} S', KICK_MODE));

    figure(FIG_OFFSET + 10402); clf;
    set(gcf, 'Color', 'w', 'Name', 'Distribution of S: quantile fan');
    Q_ = an_quant / log(10);  okq_ = all(isfinite(Q_), 2);  nq_ = an_Nv(okq_).';  Q_ = Q_(okq_,:);
    fill([nq_ fliplr(nq_)], [Q_(:,1).' fliplr(Q_(:,7).')], an_mcol(an_me,:), 'FaceAlpha', 0.12, 'EdgeColor', 'none');  hold on;
    fill([nq_ fliplr(nq_)], [Q_(:,2).' fliplr(Q_(:,6).')], an_mcol(an_me,:), 'FaceAlpha', 0.20, 'EdgeColor', 'none');
    fill([nq_ fliplr(nq_)], [Q_(:,3).' fliplr(Q_(:,5).')], an_mcol(an_me,:), 'FaceAlpha', 0.35, 'EdgeColor', 'none');
    plot(nq_, Q_(:,4), '-', 'Color', an_mcol(an_me,:), 'LineWidth', 1.5);
    yline(log10(an_thr), '--', 'Color', C.ink);  hold off;
    xlabel('N');  ylabel('log_{10} S');  legend({'1-99%', '10-90%', '25-75%', 'median', 'S_{THR}'}, 'Location', 'northwest');
    title(sprintf('%s: quantile fan of S', KICK_MODE));

    figure(FIG_OFFSET + 10403); clf;
    set(gcf, 'Color', 'w', 'Name', 'Distribution of S: band shares');
    okb_ = all(isfinite(an_bshare), 2);
    area(an_Nv(okb_), an_bshare(okb_,:));  ylim([0 1]);  xlabel('N');  ylabel('share of the lattice');
    legend({'S \leq 2', '2-5', '5-10', '10-100', '100-10^4', '> 10^4'}, 'Location', 'eastoutside');
    title(sprintf('%s: stacked shares of S bands', KICK_MODE));

    % (4B) collapse of (ln S - mean)/sd
    figure(FIG_OFFSET + 10410); clf;
    set(gcf, 'Color', 'w', 'Name', 'Collapse of ln S');
    zz_ = linspace(-5, 5, 400);  lg_ = {};
    for Nn_ = intersect([10 20 30 40 60], 1:an_C)
        mu_ = an_mom(Nn_+1, 1);  sd_ = sqrt(an_mom(Nn_+1, 2));
        z_ = (c10_*log(10) - mu_) / sd_;
        d_ = an_hist(Nn_+1,:) / an_nvalid(Nn_+1) / (dl_*log(10)) * sd_;  d_(d_ <= 0) = NaN;
        semilogy(z_, d_, '-');  hold on;  lg_{end+1} = sprintf('N = %d', Nn_); %#ok<AGROW>
    end
    semilogy(zz_, exp(-zz_.^2/2)/sqrt(2*pi), '--', 'Color', C.ink);  lg_{end+1} = 'N(0,1)';  hold off;
    ylim([1e-6 1]);  xlim([-5 6]);  xlabel('(ln S - mean)/sd');  ylabel('density');  legend(lg_);
    title(sprintf('%s: collapse test (the low tail is cut at S = 1)', KICK_MODE));

    % (4C) log-normal tail test
    figure(FIG_OFFSET + 10420); clf;
    set(gcf, 'Color', 'w', 'Name', '4C tail test');
    lg_ = {};
    for s_ = [1.25 2 5 10]
        P_ = an_Ple(:, SDIST.S_LIST == s_);  P_(P_ <= 0) = NaN;
        plot(an_Nv, -log(P_), '-');  hold on;  lg_{end+1} = sprintf('s = %g', s_); %#ok<AGROW>
    end
    P2_ = an_Ple(:, SDIST.S_LIST == 2);
    if isfinite(an_pred) && an_fitN+1 <= numel(P2_)
        xx_ = an_fitN:an_C;
        plot(xx_, -log(P2_(an_fitN+1)) + an_pred*(xx_ - an_fitN), '--', 'Color', C.ink);
        lg_{end+1} = sprintf('slope \\alpha^2/2v = %.3f', an_pred);
    end
    hold off;  xlabel('N');  ylabel('-ln P(S \leq s)');  legend(lg_, 'Location', 'northwest');
    title(sprintf('%s: measured %.3f vs log-normal %.3f at s = 2 (fit N \\geq %d)', KICK_MODE, ...
                  an_meas(an_SFIT == 2), an_pred, an_fitN));

    % (4D) i.i.d. model
    if IID.ENABLE && isfield(an_iid, 'P_le')
        figure(FIG_OFFSET + 10430); clf;
        set(gcf, 'Color', 'w', 'Name', '4D i.i.d. model');
        tiledlayout(1, 3, 'TileSpacing', 'compact');
        nexttile;  lg_ = {};  cc_ = kd3_steps(4);  j_ = 0;
        for s_ = [1.5 2 5 10]
            j_ = j_ + 1;  c_ = SDIST.S_LIST == s_;
            semilogy(an_Nv, an_Ple(:, c_), '-', 'Color', cc_(j_,:));  hold on;
            semilogy(0:IID.NMAX, an_iid.P_le(:, c_), '--', 'Color', cc_(j_,:));
            lg_ = [lg_, {sprintf('this run, s=%g', s_), sprintf('i.i.d., s=%g', s_)}]; %#ok<AGROW>
        end
        hold off;  xlabel('N');  ylabel('P(S \leq s)');  legend(lg_, 'FontSize', 7);  title('2-D run vs i.i.d. product');
        nexttile;  lc_ = (an_iid.lamE(1:end-1) + an_iid.lamE(2:end))/2;  dlam_ = an_iid.lamE(2) - an_iid.lamE(1);
        lg_ = {};
        for i_ = 1:numel(an_iid.Nkeep)
            p_ = an_iid.lamH(i_,:) / (an_iid.n * dlam_);  I_ = -log(p_) / an_iid.Nkeep(i_);  I_(p_ <= 0) = NaN;
            plot(lc_, I_ - min(I_), '-');  hold on;  lg_{end+1} = sprintf('N = %d', an_iid.Nkeep(i_)); %#ok<AGROW>
        end
        aI_ = an_iid.summary(1);  vI_ = an_iid.summary(2);
        plot(lc_, (lc_ - aI_).^2/(2*vI_), '--', 'Color', C.ink);  lg_{end+1} = 'log-normal';
        yline(an_iid.summary(4), ':');  lg_{end+1} = 'decay of P(S \leq 2)';
        hold off;  xlim([0 0.5]);  ylim([0 0.25]);  xlabel('\lambda = ln S / N');  ylabel('I(\lambda)');
        legend(lg_, 'FontSize', 7);  title('rate function');
        nexttile;
        plot(an_iid.qs, an_iid.Lq(end,:), '-');  hold on;
        if isfield(an_iid, 'Lq_diff'), plot(an_iid.qs, an_iid.Lq_diff, 'o-', 'MarkerSize', 3); end
        plot(an_iid.TO_q, an_iid.TO_L, 's', 'Color', C.ink);
        yline(-an_iid.summary(4), '--', 'Color', C.ink);  hold off;
        xlabel('q');  ylabel('L(q)');  title('generalised Lyapunov exponents');
        legend({sprintf('MC (1/N) ln E S^q, N = %d', an_iid.Nkeep(end)), 'MC, N 40\rightarrow60', ...
                'transfer operator (vector norm)', '-I(0+)'}, 'FontSize', 7, 'Location', 'northwest');
        sgtitle(sprintf('i.i.d. random-matrix model of the annealed kick (%g samples)', IID.NSAMP));
    end

    % (4E) metric rescaling
    figure(FIG_OFFSET + 10440); clf;
    set(gcf, 'Color', 'w', 'Name', '4E metric rescaling');
    c2_ = SDIST.S_LIST == 2;
    semilogy(an_Nv, an_Ple(:, c2_), '-', 'Color', C.ink, 'LineWidth', 1.5);  hold on;  lg_ = {'f = 1'};
    for i_ = 1:an_nF
        semilogy(an_Nv, squeeze(an_mPle(i_, :, c2_)), '-');  lg_{end+1} = sprintf('f = %g', SDIST.METRIC_F(i_)); %#ok<AGROW>
    end
    hold off;  xlabel('N');  ylabel('P(S_f \leq 2),  S_f = \sigma_{max}(D M D^{-1}), D = diag(1,f)');  legend(lg_);
    title(sprintf('%s: threshold fractions move with the metric, decay rates should not', KICK_MODE));

    % (4F) joint distribution of r and ln S on the lines
    if ~isempty(an_joint)
        figure(FIG_OFFSET + 10450); clf;
        set(gcf, 'Color', 'w', 'Name', '4F r vs ln S');
        tiledlayout(1, numel(an_joint), 'TileSpacing', 'compact');
        for j_ = 1:numel(an_joint)
            nexttile;  H_ = an_joint(j_).H.';  H_(H_ <= 0) = NaN;
            imagesc(an_RB(1:end-1) + 0.125, an_SB(1:end-1) + 0.125, log10(H_));  set(gca, 'YDir', 'normal');
            hold on;  plot([0 30], [0 30], '--', 'Color', C.ink);  xline(log(an_thr), '-', 'Color', C.ink2);  yline(log(an_thr), '-', 'Color', C.ink2);  hold off;
            hi_ = max(4, 0.4*an_joint(j_).N);  xlim([-3 hi_]);  ylim([0 hi_]);
            xlabel('r = ln|tangent|');  ylabel('ln S');
            title(sprintf('N = %d: P(S\\leq2 | r\\leq ln2) = %.3f', an_joint(j_).N, an_joint(j_).P_lowS_given_lowr));
        end
        sgtitle(sprintf('%s: r vs ln S on the launched lines (dashed: ln S = r; S \\geq e^r always)', KICK_MODE));
    end
end

cycleData.S_THR_hist = S_THR_hist;           % the S-field threshold of every cycle
cycleData.S_RULE     = SParams.S_RULE;

%% ==================== BANDFIG: figures C and D, checks, save ====================
if BANDFIG.ENABLE
    bfOut = bandfig_finish(bf, BANDFIG, BRANCH, MODE_TAG, bfFolder, KICK_MODE, randomSeed, ...
                           rows, cols, dp_x_hist{1}, Tau, SParams.S_THR);
    cycleData.bandfig      = bfOut.save;
    cycleData.bandfig_maps = bfOut.maps;     % fine-time maps, read by the other modes' comparison figure
    fprintf('BANDFIG: figures in %s/, results saved to %s as bandfig and bandfig_maps.\n', bfFolder, matFileName);
    clear bfOut
end

%% ==================== STAGE 2: the stage-2 questions, figures, checks ====================
if STAGE2.ENABLE
    if ~BANDFIG.ENABLE
        error('STAGE 2 needs BANDFIG.ENABLE = true: it uses the bands BANDFIG finds in img0.');
    end
    stage2Out = stage2_run_all(STAGE2, KICK_MODE, MODE_TAG, randomSeed, dp_x_hist, img0, bf, cf_x, K, K_STD, ...
                               Tau, row0, rows, cols, SParams, cmap_blue_yellow, SHOW_LOW_STRETCH_DOTS, lc, ...
                               fileparts(char(cycleData.Properties.Source)));
end

%% -- save every statistics / summary figure of this mode to disk --
% The per-cycle figures are saved as they are drawn (saved_cycle_figures/).
% These summary figures used to exist only as open windows, so closing one
% or quitting MATLAB lost it. Each is now saved as
%     saved_summary_figures/fig<number>_<what it shows>_<mode>.fig
% and can be reopened any time with openfig(...). The mode is in the name, so
% annealed, quenched and cosine never overwrite each other; re-running the
% SAME mode replaces that mode's files with the new run.
summaryFigs = { ...
    6001, 'area_fraction_low_vs_high_S';      ...
    6100, 'area_fraction_and_pixels_vs_cycle'; ...
    6300, 'magenta_transition_area_vs_cycle';  ...
    6400, 'total_blob_area_vs_cycle';          ...
    6460, 'rule_compare_vs_cycle';             ...
    6500, 'low_stretch_decay_log_fit';         ...
    6600, 'coherence_length_xi';               ...
    6700, 'hazard_rate_and_fluxes';            ...
    6710, 'reentry_statistics';                ...
    6800, 'blob_area_distribution_compare';    ...
    6801, 'blob_area_histogram_per_cycle';     ...
    6900, 'lagrangian_S_start_map';            ...
    6950, 'random_potential';                  ...
    7001, 'final_S_field_blob_map';            ...
    10110, 'manifold_phase_plane_snapshots';   ...
    10120, 'caustic_count_vs_N';               ...
    10130, 'rho_correlations_vs_N';            ...
    10140, 'low_stretch_rays_and_branches';    ...
    10200, 'band_projections_x';               ...
    10300, 'hazard_vs_age';                    ...
    10310, 'kaplan_meier_F';                   ...
    10320, 'pooled_age_bins_three_modes';      ...
    10330, 'cohort_heat_map';                  ...
    10340, 'depth_controlled_reentry_ratio';   ...
    10350, 'hazards_modes_overlaid';           ...
    10400, 'S_distribution_ridge';             ...
    10401, 'S_distribution_heat_map';          ...
    10402, 'S_quantile_fan';                   ...
    10403, 'S_band_shares';                    ...
    10410, 'lnS_collapse_test';                ...
    10420, 'lognormal_tail_test';              ...
    10430, 'iid_random_matrix_model';          ...
    10440, 'metric_rescaling';                 ...
    10450, 'r_vs_lnS_joint'};
sumFolder = "saved_summary_figures";
if ~isfolder(sumFolder)
    mkdir(sumFolder);
end
nSaved = 0;
for q = 1:size(summaryFigs, 1)
    fh = findobj(groot, 'Type', 'figure', 'Number', FIG_OFFSET + summaryFigs{q,1});
    if isempty(fh)
        continue;               % switched off, or no data to draw this run
    end
    fname = sprintf('fig%d_%s_%s.fig', summaryFigs{q,1}, summaryFigs{q,2}, RUN_TAG);
    savefig(fh(1), fullfile(sumFolder, fname));
    nSaved = nSaved + 1;
end
fprintf('Saved %d summary figures to %s/  (file names end in _%s.fig)\n', ...
        nSaved, sumFolder, RUN_TAG);

fprintf('All figures generated.  %s written.\n', blobSummaryName);

% ============ STAGE 3 (after the main run; see the top of this file) ============
if RUN.STAGE3, kd3_main(S3); end
kd3_style_undo_hint();

% ====================== Local functions (end of file) ======================

function [xi_r, xi_x, xi_y, R2fit] = coherence_length(Sc, mask, step, maxLagPx)
% Coherence length of log S: the separation at which the spatial
% autocorrelation falls to 1/e. Returned in PIXELS, radially and along each
% axis separately, plus the R^2 of an exponential description.
%
% log S, not S. S is log-normal here, so its correlation is dominated by the
% rare huge values; log S is the variable whose statistics are near-Gaussian
% and whose correlation length means what it sounds like.
%
% The autocorrelation is computed by FFT and is CIRCULAR, which is right: the
% field lives on a torus. Masked-out points are handled by correlating the
% mask alongside the data and dividing, so a gap contributes no signal rather
% than a zero.
%
% The anisotropy is the point. A filamented field is not isotropic -- it is
% long along the stretching direction and short across it -- and xi_x/xi_y
% shows that directly, where a single radial number would average it away.

xi_r = NaN; xi_x = NaN; xi_y = NaN; R2fit = NaN;

m = double(mask & isfinite(Sc));
if nnz(m) < 64, return; end

L = log(max(double(Sc), 1));      % S = sigma_max >= 1 exactly; guard anyway
L(~logical(m)) = 0;
mu = sum(L(:)) / nnz(m);
L  = (L - mu) .* m;               % demeaned over valid points only

Fd = fft2(L);   Fm = fft2(m);
Rd = real(ifft2(Fd .* conj(Fd)));
Rm = real(ifft2(Fm .* conj(Fm)));
clear Fd Fm L
C  = Rd ./ max(Rm, 1);            % normalise by the overlap count
clear Rd Rm
if C(1,1) <= 0, return; end
C = C / C(1,1);

[ny, nx] = size(C);
Lm = max(2, min(floor(maxLagPx/step), floor(min(ny,nx)/2) - 1));

% --- axis profiles: index 1 is lag 0 ---
xi_x = xi_cross(C(1, 1:Lm+1)) * step;
xi_y = xi_cross(C(1:Lm+1, 1)) * step;

% --- radial profile over a small lag box (both signs, so it is symmetric) ---
sel  = [1:Lm+1, (ny-Lm+1):ny];
selx = [1:Lm+1, (nx-Lm+1):nx];
sub  = C(sel, selx);
dY   = [0:Lm, -Lm:-1]';
dX   = [0:Lm, -Lm:-1];
RR   = round(sqrt(dY.^2 + dX.^2));
keep = RR <= Lm;
Cr   = accumarray(RR(keep)+1, sub(keep), [Lm+1 1], @mean, NaN);
xi_r = xi_cross(Cr) * step;

% --- how well does an exponential describe it, out to ~2 xi? ---
if isfinite(xi_r) && xi_r > 0
    nfit = max(4, min(Lm, ceil(2*xi_r/step)));
    r  = (1:nfit)';
    v  = Cr(2:nfit+1);
    ok = isfinite(v) & (v > 1e-3);
    if nnz(ok) >= 3
        pf   = polyfit(r(ok), log(v(ok)), 1);
        res  = log(v(ok)) - polyval(pf, r(ok));
        tot  = log(v(ok)) - mean(log(v(ok)));
        if sum(tot.^2) > 0
            R2fit = 1 - sum(res.^2)/sum(tot.^2);
        end
    end
end
end

function xi = xi_cross(C)
% First downward crossing of 1/e, linearly interpolated. C(1) is lag 0, so
% C(k) is lag k-1 in LATTICE cells; the caller scales to pixels.
C = C(:);
e = exp(-1);
j = find(C < e, 1, 'first');
if isempty(j) || j == 1
    xi = NaN;
    return;
end
c0 = C(j-1); c1 = C(j);
if c0 <= c1
    xi = j - 2;
else
    xi = (j-2) + (c0 - e)/(c0 - c1);
end
end

function v = pct_nt(x, p)
% Percentile without the Statistics Toolbox (linear interpolation between
% order statistics, matching prctile's default definition closely enough for
% a reported summary).
x = sort(x(:));
n = numel(x);
if n == 0, v = NaN; return; end
if n == 1, v = x; return; end
q = (p/100)*n - 0.5;            % prctile's midpoint convention
q = min(max(q, 0), n-1);
lo = floor(q); hi = min(lo+1, n-1);
v  = x(lo+1) + (q - lo)*(x(hi+1) - x(lo+1));
end

function [k, b, sk, sb, R2] = wls_line(x, y, w)
% Weighted least squares fit of y = k*x + b, with standard errors.
%
% The errors are rescaled by the reduced chi-square, so they reflect the
% scatter actually observed rather than trusting the supplied weights to be
% exactly right -- the weights here come from an effective-sample-size
% argument that is good to tens of percent, not exact.
x = x(:); y = y(:); w = w(:);
S0  = sum(w);      Sx  = sum(w.*x);     Sy = sum(w.*y);
Sxx = sum(w.*x.^2); Sxy = sum(w.*x.*y);
D   = S0*Sxx - Sx^2;
if ~isfinite(D) || D == 0
    k = NaN; b = NaN; sk = NaN; sb = NaN; R2 = NaN; return;
end
k  = (S0*Sxy - Sx*Sy)/D;
b  = (Sxx*Sy - Sx*Sxy)/D;
sk = sqrt(S0/D);
sb = sqrt(Sxx/D);

n = numel(x);
if n > 2
    chi2 = sum(w.*(y - (k*x + b)).^2);
    s2   = chi2/(n-2);
    sk   = sk*sqrt(s2);
    sb   = sb*sqrt(s2);
end
ybar = sum(w.*y)/S0;
den  = sum(w.*(y-ybar).^2);
if den > 0
    R2 = 1 - sum(w.*(y - (k*x+b)).^2)/den;
else
    R2 = NaN;
end
end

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

function Rp = InverseKick_vert(coords, args)
    dp_x = args.dp_x(:); n = numel(dp_x);
    y = coords(:,1); x = coords(:,2);

    x0 = floor(x); i0 = mod(x0, n); i1 = mod(i0+1, n);
    fx = x - x0;
    dpy = dp_x(i0+1) + (dp_x(i1+1)-dp_x(i0+1)).*fx;

    Rp = coords;
    Rp(:,1) = y - dpy;
end

function Rp = InverseFullStep(coords, args)
    dp_x = args.dp_x(:); n = numel(dp_x);
    row0 = args.row0; Tau = args.Tau;

    y1 = coords(:,1);
    x1 = coords(:,2);

    x  = x1 - Tau*(y1 - row0);

    x0 = floor(x); i0 = mod(x0,n); i1 = mod(i0+1,n);
    fx = x - x0;
    dpy = dp_x(i0+1) + (dp_x(i1+1)-dp_x(i0+1)).*fx;

    y  = y1 - dpy;

    Rp = [y, x];
end

function Rp = ForwardFullStep(coords, args)
    dp_x = args.dp_x(:); n = numel(dp_x);
    row0 = args.row0; Tau = args.Tau;

    y = coords(:,1);
    x = coords(:,2);

    x0 = floor(x); i0 = mod(x0,n); i1 = mod(i0+1,n);
    fx = x - x0;
    dpy = dp_x(i0+1) + (dp_x(i1+1)-dp_x(i0+1)).*fx;

    y1 = y + dpy;
    x1 = x + Tau*(y1 - row0);

    Rp = [y1, x1];
end

function out = warp_image(image, map_func, map_args)
    [rows, cols, ch] = size(image);
    img = im2double(image);

    [cc, rr] = meshgrid(0:cols-1, 0:rows-1);
    coords = [rr(:), cc(:)];
    mapped = feval(map_func, coords, map_args);

    ys = mod(mapped(:,1), rows);
    xs = mod(mapped(:,2), cols);

    y0=floor(ys); x0=floor(xs);
    y1=mod(y0+1,rows); x1=mod(x0+1,cols);
    fy=ys-y0; fx=xs-x0;

    y0p=y0+1; y1p=y1+1; x0p=x0+1; x1p=x1+1;
    idx00=sub2ind([rows,cols],y0p,x0p);
    idx01=sub2ind([rows,cols],y0p,x1p);
    idx10=sub2ind([rows,cols],y1p,x0p);
    idx11=sub2ind([rows,cols],y1p,x1p);

    w00=(1-fy).*(1-fx); w01=(1-fy).*fx; w10=fy.*(1-fx); w11=fy.*fx;

    out = zeros(rows,cols,ch);
    for k=1:ch
        P=img(:,:,k);
        v=w00.*P(idx00)+w01.*P(idx01)+w10.*P(idx10)+w11.*P(idx11);
        out(:,:,k)=reshape(v,rows,cols);
    end
end

% ------------------- LOW-STRETCH DOTS (your robust voting version) -------------------
function [xyLow, xyHigh, sLow, sHigh, stats] = Smap_dots_snapshot(dp_x_hist, row0, Tau, P, H, W)
% Sparse markers at the final positions of a jittered probe lattice, each
% carrying the S measured at that probe. One monodromy per probe, one pass,
% and the probes are emitted as a list rather than rasterised into H x W
% accumulators.
%
% The t0 vote is gone. It ran the whole probe sweep once per t0 in
% t0_list = linspace(span-(V-1), span, V) with V = min(VOTE_T0, span+1) and
% span = T - Nwin, accumulated low_votes/high_votes/S_sum/S_cnt over H x W,
% and kept pixels whose vote density reached KEEP_FRAC. Three problems:
%
%   * It could not average anything at the shipped settings. While
%     cycles <= Nwin, span = 0, so V = 1 -- a single pass, and the vote
%     reduced to "keep what one pass found".
%   * The moment cycles exceeds Nwin it switches on, and the cost of this
%     overlay jumps with it: span reaches VOTE_T0-1 by cycle Nwin+4, so the
%     probe sweep runs 5 times instead of once. Nothing warned about the step.
%   * Even when it did run, neighbouring t0 windows share Nwin-1 of their
%     kicks, so it averaged five samples that are ~92% the same measurement.
%     The axis that would actually reduce variance is independent kick
%     realisations, not adjacent start times.
%
% Rasterising also cost 4 H x W double accumulators (~118 MB at 1920x1920)
% and merged probes landing in the same pixel, which discarded ~0.3% of them
% and did so preferentially where stretching piles material onto filaments.
% Emitting the list keeps every probe and its sub-pixel position.

Nwin = min(P.Nwin, numel(dp_x_hist));
T    = numel(dp_x_hist);
if T < 1 || Nwin < 1
    xyLow = zeros(0,2); xyHigh = zeros(0,2);
    sLow  = zeros(0,1); sHigh  = zeros(0,1);
    stats = struct('n_low',0,'n_high',0,'n_probes',0,'n_rejected',0);
    return;
end

t0 = max(0, T - Nwin);          % most recent window

pitch_y = P.PITCH_YX(1);
pitch_x = P.PITCH_YX(2);
ys = floor(pitch_y/2) : pitch_y : (H-1);
xs = floor(pitch_x/2) : pitch_x : (W-1);
[Xg, Yg] = meshgrid(xs, ys);
nP = numel(Xg);

jy = (2*rand(nP,1)-1) * P.JITTER_FR * pitch_y;
jx = (2*rand(nP,1)-1) * P.JITTER_FR * pitch_x;
py = mod(Yg(:) + jy, H);
px = mod(Xg(:) + jx, W);

% One vectorised sweep instead of nP scalar monodromy calls.
% exact monodromy: det is 1 by construction, so the only real failure mode
% is overflow. See Sfield_snapshot for why the determinant is not tested.
[sAll, xN, yN] = monodromy_S_vec(py, px, t0, Nwin, dp_x_hist, Tau, row0);

if P.DEPOSIT_AT_FINAL
    x_dep = xN;      y_dep = yN;
else
    x_dep = px;      y_dep = py;
end
xyAll = [mod(x_dep, W) + 1, mod(y_dep, H) + 1];
xyAll(~isfinite(sAll), :) = NaN;

ok     = isfinite(sAll);
isLow  = ok & (sAll <= P.S_THR);
isHigh = ok & (sAll >  P.S_THR);

xyLow  = xyAll(isLow, :);   sLow  = sAll(isLow);
xyHigh = xyAll(isHigh,:);   sHigh = sAll(isHigh);

stats = struct('n_low', nnz(isLow), 'n_high', nnz(isHigh), ...
               'n_probes', nP, 'n_rejected', nnz(~ok));
end

function [Sfine_final, maskFine_final, Scoarse, maskC, ScoarsePrev, Smetric] = Sfield_snapshot(dp_x_hist, row0, Tau, H, W, t0, Nwin, P, metricF)
% Stretching field S on a regular grid of FINAL (current) positions.
%
% Each grid point is integrated BACKWARD Nwin steps to its initial
% condition, then the forward monodromy is run along that orbit. S therefore
% lands exactly on the regular grid with no scattered interpolation at all.
%
% This replaces a forward remap: a regular grid was placed at the START,
% pushed forward, and S rebuilt at final positions with
% scatteredInterpolant(...,'natural','nearest'). Measured against exact
% backward integration at Nwin=12 on this system, that pipeline
%   * misclassified 43% of the true low-stretch set at the S<=2 threshold
%     (low-stretch fraction 0.034 against a true 0.055), and reported 387
%     blobs where there are 892; median error 21% of S;
%   * had to bridge huge gaps exactly where S is largest: the map is
%     area-preserving with median sigma_max ~10 at Nwin=12, so an 8 px cell
%     arrives as roughly 78 px x 0.8 px and the samples are filamentary.
%     The map also folds, so Delaunay neighbours at final time can come from
%     unrelated initial conditions and interpolating between them invents
%     values;
%   * triangulated mod-wrapped coordinates, so it saw no periodicity and
%     grew skinny triangles inward from all four edges.
%
% The mask is now real. scatteredInterpolant with 'nearest' extrapolation
% never returns NaN, so the old maskFine_final was true on all H*W pixels and
% the DET_TOL check had no effect downstream: rejected probes were silently
% filled in by their neighbours, and tot_valid was just rows*cols. Here a
% rejected probe stays NaN and stays masked.
%
% Cost is unchanged -- one monodromy per grid point either way; the backward
% pass is N cheap scalar steps against the monodromy's single trajectory.
% InverseFullStep is an exact closed-form inverse (round trip measured at
% 2.5e-10 px over 12 steps), so the recovered initial condition is exact.
%
% Scoarse/maskC are returned so statistics can be taken on the probe grid
% that was actually evaluated. Sfine_final is upsampled for DISPLAY only;
% anything finer than FIELD_STEP in it is reconstruction, not measurement.

step = P.FIELD_STEP;
ys = 1:step:H;          % these are FINAL positions now, not start positions
xs = 1:step:W;
ny = numel(ys); nx = numel(xs);

Scoarse = nan(ny, nx);
% ScoarsePrev: S_{N-1} of the parcel at each lattice point, along its own
% orbit -- the exact "was it above threshold last cycle" for the re-entry
% consistency check, with no step-back, no wrap and no interpolation.
wantPrev = (nargout >= 5);
if wantPrev, ScoarsePrev = nan(ny, nx, 'single'); else, ScoarsePrev = []; end
% Smetric (optional, Part 4E): sigma_max of D*M/D, D = diag(1, f), for each f in
% metricF -- the same M in a metric where y is stretched by f. Read off the
% same monodromy, so S itself is untouched.
wantM = (nargout >= 6);
if wantM, Smetric = nan(ny*nx, numel(metricF), 'single'); else, Smetric = []; end
maskC   = false(ny, nx);
Nw      = floor(Nwin);

% ---- blocked vectorised sweep over the lattice ----
% This was a scalar for iy / for ix with a monodromy function call per point.
% At FIELD_STEP = 1 that is 3.69M calls per cycle, each running its own
% interpreted Nwin-step loop; the call and loop overhead, not the arithmetic,
% is what made a fine lattice impractical.
%
% Blocked rather than fully vectorised on purpose. One array per quantity over
% the whole 1920x1920 lattice is 29.5 MB, and the sweep needs x, y, the four
% monodromy entries and ~7 per-step temporaries live at once -- ~400 MB before
% MATLAB's own expression temporaries, on a script that has already had to be
% rescued from out-of-memory failures. A block of 5e5 points holds the working
% set near 60 MB and still amortises the interpreter completely: the speedup
% is set by vector length, and 5e5 is far past the point where that saturates.
nTot = ny*nx;
blk  = min(nTot, 5e5);

for p0 = 1:blk:nTot
    idx = (p0 : min(nTot, p0+blk-1)).';

    % column-major lattice index -> 0-based pixel coordinates.
    % ys(iy) = 1 + (iy-1)*step, so the 0-based coordinate is (iy-1)*step.
    iy = mod(idx-1, ny);
    ix = (idx-1 - iy) / ny;
    y  = iy * step;
    x  = ix * step;

    % ---- backward to the initial condition, then forward monodromy ----
    % The guard below tests FINITENESS, not the determinant. det M = 1 holds
    % by construction, so re-deriving it from the stored M only measures
    % float64 cancellation -- the same defect the exact Jacobian removed.
    % At N=40 that residual reaches 1.6e-2 on the most-stretched points,
    % past DET_TOL, while S there is still exact to 0.0000%; testing it
    % would throw away good measurements for a rounding artefact.
    % Overflow is the one real failure mode and isfinite catches it.
    if wantM
        [Sblk, SpBlk, M4] = S_at_final_positions(y, x, t0, Nw, dp_x_hist, Tau, row0);
        ScoarsePrev(idx) = single(SpBlk);
        for i_ = 1:numel(metricF)
            f_  = metricF(i_);
            tt_ = M4(:,1).^2 + (M4(:,2)/f_).^2 + (M4(:,3)*f_).^2 + M4(:,4).^2;
            Smetric(idx, i_) = single((sqrt(tt_ + 2) + sqrt(max(tt_ - 2, 0))) / 2);
        end
        clear SpBlk M4 tt_
    elseif wantPrev
        [Sblk, SpBlk] = S_at_final_positions(y, x, t0, Nw, dp_x_hist, Tau, row0);
        ScoarsePrev(idx) = single(SpBlk);
        clear SpBlk
    else
        Sblk = S_at_final_positions(y, x, t0, Nw, dp_x_hist, Tau, row0);
    end

    ok = isfinite(Sblk);
    Scoarse(idx(ok)) = Sblk(ok);
    maskC(idx)       = ok;            % rejected points stay NaN -- a real mask
end

% Scoarse and maskC stay RAW from here on: they are the values actually
% measured, and they are what every NUMBER must be computed from. Smoothing
% and upsampling below build a picture, and a picture must not be counted.
%
% Why this matters -- both operations bias the low-stretch set one way only.
% S is log-normal here (measured on this system at N=12: mean log S = 2.45,
% sd 1.21, skew(S) = 7.3, arithmetic/geometric mean ratio 2.35). Gaussian
% smoothing takes an ARITHMETIC mean, and for a log-normal that overestimates
% the typical value by exp(sigma^2/2). The error is not symmetric at the
% threshold: a low island sits at S ~ 1.8 inside a chaotic sea at S ~ 10-100,
% so averaging over the boundary is dominated by the large neighbour and eats
% the island inward, while a chaotic cell next to an island barely moves
% because the island's values are small. Measured on the coarse grid at
% sigma = 1 cell: 83.1% of low cells were pushed ABOVE the threshold, and
% 0.0% of high cells were pulled below it -- pure erosion of the low set.
%
% Linear interpolation in the upsample has the same defect for the same
% reason. Between a sample at S = 1.8 and its neighbour at S = 50, a straight
% line crosses S = 2 after 0.4% of the cell, so the reconstructed island is a
% sliver around each low sample.
%
% Together, thresholding the smoothed+upsampled field reported a low-stretch
% fraction of 0.012 against a true 0.059 -- it deleted 85% of the real
% low-stretch pixels while inventing almost none (1.9% of what it flagged),
% which is exactly the "regions that should be low-stretch shown as
% high-stretch" complaint. Median |dS|/S was 52% over the frame and 147% on
% the true low-stretch set.
%
% Sampling itself is NOT the problem. The fraction of lattice points with
% S <= thr is an unbiased estimator of the area fraction of {S <= thr} for a
% statistically homogeneous field: coarsening adds variance, never bias.
% Measured bias against the 1 px truth over 40 kick realisations, as
% mean +- standard error of the mean:
%     step  2: -0.00003 +- 0.00003    step 16: -0.00038 +- 0.00066
%     step  4: -0.00008 +- 0.00008    step 32: +0.00084 +- 0.00175
%     step  8: -0.00016 +- 0.00024
% |t| < 1 at every step, so none of them is distinguishable from zero -- step
% 32 included, where a single run can land 0.011 away and look like a
% breakdown while the ensemble mean sits at +0.0008. Coarsening costs
% precision, not accuracy. So the
% headline area fraction is correct at ANY FIELD_STEP once it is taken from
% Scoarse; step size buys precision and blob morphology, not accuracy.

% ---- smooth + upsample to full resolution, for DISPLAY ONLY ----
% Regular grid to regular grid: ordinary separable interpolation, no
% triangulation and no seam. NaNs propagate, so the mask survives.
%
% Both the smoothing and the interpolation happen in LOG S, whose geometric
% mean is the unbiased centre for a log-normal, so the contour drawn on the
% picture stays nearer the measured one instead of retreating inside it. It
% also matches the rendering: apply_log_S_cmap puts this on a log colour
% scale, so interpolating the log is what makes the COLOUR interpolate
% linearly between samples. log is safe here -- for a 2x2 with det = 1,
% sigma1*sigma2 = 1 and sigma1 >= sigma2, so S = sigma_max >= 1 exactly.
%
% This narrows the gap but does not close it (measured: thresholding the
% reconstruction recovers 62% of the true low-stretch fraction at step 8 with
% linear interpolation, 69% with log). The remainder is real sub-cell
% structure that no interpolator can recover, which is the whole reason the
% numbers come from Scoarse and not from here.
if ~any(maskC(:))
    Sfine_final    = nan(H, W, 'single');
    maskFine_final = false(H, W);

elseif step == 1 && P.FIELD_SMOOTH_SIG <= 0
    % At FIELD_STEP = 1 the lattice IS the full grid, so there is nothing to
    % reconstruct: interpolating would resample a grid onto itself, and the
    % measured field and the displayed field are the same object. Skip it --
    % it saves a 3.7M-point interp2 and the log/exp round trip per cycle.
    Sfine_final    = single(Scoarse);
    maskFine_final = maskC;

else
    Ldisp = log(Scoarse);
    if P.FIELD_SMOOTH_SIG > 0
        Ldisp = smooth2_gaussian_nan(Ldisp, maskC, P.FIELD_SMOOTH_SIG);
    end

    Sfine_final = zeros(H, W, 'single');
    xrow = min(max(1:W, xs(1)), xs(end));      % clamp: no NaN strip at the far edge
    blk  = max(1, floor(2e6 / max(W,1)));
    for r0b = 1:blk:H
        r1b  = min(H, r0b + blk - 1);
        yrow = min(max(r0b:r1b, ys(1)), ys(end));
        [Xb, Yb] = meshgrid(xrow, yrow);
        Sfine_final(r0b:r1b, :) = single(exp(interp2(xs, ys, Ldisp, Xb, Yb, 'linear')));
    end
    maskFine_final = isfinite(Sfine_final);
end
end

function Sout = smooth2_gaussian_nan(Sin, mask, sigma_cells)
% NaN-aware Gaussian smoothing using conv2 (no toolboxes required).
if sigma_cells <= 0
    Sout = Sin; return;
end

% build 1D gaussian kernel
rad = max(1, ceil(3*sigma_cells));
x = (-rad:rad);
g = exp(-(x.^2)/(2*sigma_cells^2));
g = g / sum(g);

Sin0 = Sin; Sin0(~mask) = 0;
W0   = double(mask);

% separable convolution
num = conv2(conv2(Sin0, g, 'same'), g', 'same');
den = conv2(conv2(W0,   g, 'same'), g', 'same');

Sout = num ./ max(den, 1e-12);
Sout(den < 0.15) = NaN;  % if we had almost no data support, keep it NaN
end

% monodromy_to_Smax (one svd() per point) and monodromy_to_rotation are gone.
% The svd is now the closed form inside monodromy_S_vec; monodromy_to_rotation
% had no callers.

% --------- Dynamics / monodromy backend (vertical-kick) ---------

function dpy = interp_kick_x(x, dp_x)
n = numel(dp_x);
x0=floor(x); i0=mod(x0,n); i1=mod(i0+1,n);
fx=x-x0;
dpy = dp_x(i0+1) + (dp_x(i1+1)-dp_x(i0+1))*fx;
end

function [S, Sprev, M4] = S_at_final_positions(y, x, t0, Nw, dp_hist, Tau, row0)
% S for points given by their FINAL (current) positions: integrate each point
% BACKWARD Nw steps to its initial condition, then run the forward monodromy
% along that orbit. Vectorised over a column of points.
%
% Used by the S-field lattice sweep: S is measured exactly at the point asked
% for, with nothing interpolated from a field.
T = numel(dp_hist);
y = double(y(:)); x = double(x(:));

% undoing  Yc = y + dp(x);  Xc = x + Tau*(Yc - row0)
for k = Nw-1 : -1 : 0
    dp = dp_hist{mod(t0 + k, T) + 1};
    n  = numel(dp);
    x  = x - Tau*(y - row0);
    xf = floor(x);
    i0 = mod(xf, n);
    d0 = dp(i0+1);
    y  = y - (d0 + (dp(mod(i0+1, n)+1) - d0) .* (x - xf));
end

if nargout >= 3
    [S, ~, ~, Sprev, M4] = monodromy_S_vec(y, x, t0, Nw, dp_hist, Tau, row0);
elseif nargout >= 2
    [S, ~, ~, Sprev] = monodromy_S_vec(y, x, t0, Nw, dp_hist, Tau, row0);
else
    S = monodromy_S_vec(y, x, t0, Nw, dp_hist, Tau, row0);
end
end

function [S, xN, yN, Sprev, M4] = monodromy_S_vec(y0, x0, t0, N, dp_hist, Tau, row0)
% Exact monodromy by the chain rule, vectorised over a column of initial
% conditions, returning sigma_max and the final positions. Replaces a
% 5-trajectory central difference (base, +-eps in x, +-eps in y).
%
% One step of the map is
%     Yc = y + f(x)
%     Xc = x + Tau*(Yc - row0)
% so with fp = f'(x), in the (x,y) ordering the FD version used,
%     J = [[1 + Tau*fp, Tau],
%          [       fp,    1 ]]
% and det J = (1 + Tau*fp)*1 - Tau*fp = 1 IDENTICALLY -- for every step, every
% fp, every Tau. So det M = 1 to machine precision and the symplectic
% structure is exact by construction rather than repaired afterwards.
%
% Why the finite difference had to go. M has entries of order sigma, and
% det = M11*M22 - M12*M21 must come out to 1, so two numbers of size sigma^2
% cancel to unity: the determinant loses ~2*log10(sigma) digits that the
% entries never had to lose. Measured against this routine over 20,000 random
% points (reference computed in 80-bit):
%
%   N    median|det-1|   det<=0 rejected   rescaled by symplectify   median S
%   12       7.7e-10           0.7%                6.4%                 9.9
%   25       1.5e-02          17.6%               34.6%                85.6
%   40       1.7e+02          39.5%               48.2%               804.7
%
% The entries themselves stay good far longer than the determinant does --
% sigma_max is a norm, a SUM of squares of the large entries, so it does not
% cancel. Raw FD reproduced S to 0.00% median even at N=25. The damage came
% from the repair: symplectify2x2 (since removed) divided M by sqrt(det)
% whenever |det-1| > DET_TOL, and when det is 174 because of cancellation that
% divides S by 13. With the rescaling applied, as the pipeline applies it, the error
% in S against exact was
%       N=12  median 0.00%, 99th pct 40%
%       N=25  median 0.00%, 90th pct 89%
%       N=40  median 85%
% so the cure was doing the damage, driven by a determinant that was measuring
% floating-point cancellation rather than anything about the dynamics.
%
% On the derivative. f is interp_kick_x, a LINEAR interpolant of dp_x, so its
% exact derivative is the divided difference dp(i1) - dp(i0), constant across
% each cell. That is deliberately NOT the spectral derivative of the
% underlying smooth field: M must be the Jacobian of the map the trajectory
% is actually advanced by, or it stops describing how neighbouring
% trajectories of THIS system separate. The two differ by a median 0.84% in S
% at N=12, 1.8% at N=25 and 2.9% at N=40 -- small, but a bias with no upside,
% and using it would also mean carrying a second history array that could
% fall out of step with dp_x_hist. The divided difference needs no new state
% at all.

T = numel(dp_hist);
x = double(x0(:)); y = double(y0(:));

a = ones(size(x));  b = zeros(size(x));      % M = [a b ; c d], the identity
c = zeros(size(x)); d = ones(size(x));

wantPrev = (nargout >= 4);
Sprev = [];
for k = 0:(floor(N)-1)
    % Optional: S after N-1 steps along THIS orbit, read off the running
    % monodromy just before the last step. Pure read -- a, b, c, d are not
    % touched, so S itself is bit-identical whether or not it is requested.
    if wantPrev && k == floor(N)-1
        tp_   = a.*a + b.*b + c.*c + d.*d;
        Sprev = (sqrt(tp_ + 2) + sqrt(max(tp_ - 2, 0))) / 2;
        clear tp_
    end

    dp = dp_hist{mod(t0 + k, T) + 1};
    n  = numel(dp);

    % value and exact slope of interp_kick_x at x, from one cell lookup
    xf = floor(x);
    i0 = mod(xf, n);
    d0 = dp(i0+1);
    fp = dp(mod(i0+1, n)+1) - d0;

    % M <- J*M
    g  = 1 + Tau*fp;
    a2 = g.*a + Tau*c;   b2 = g.*b + Tau*d;
    c  = fp.*a + c;      d  = fp.*b + d;
    a  = a2;             b  = b2;

    % advance the trajectory with the same kick value
    y = y + d0 + fp.*(x - xf);
    x = x + Tau*(y - row0);
end

% sigma_max in closed form, replacing one svd() call per point.
%
% For a 2x2 with det = 1: sigma1*sigma2 = 1 and sigma1^2 + sigma2^2 = t, the
% squared Frobenius norm, so (sigma1 +- sigma2)^2 = t +- 2 and
%     sigma_max = (sqrt(t+2) + sqrt(t-2))/2.
% t >= 2 always, by AM-GM on sigma1^2 + sigma2^2 >= 2*sigma1*sigma2, so the
% max() only absorbs rounding at sigma_max = 1 exactly.
%
% Not (t + sqrt(t^2-4))/2: that is the larger root of z^2 - t z + 1, which is
% sigma_max SQUARED, and returning it would square the whole field -- an S_THR
% of 2 would silently become sqrt(2) on the true sigma scale. Verified against
% svd over 200,000 random symplectic matrices: this form is exact to 1.4e-16
% median, the squared one is off by a median factor of sigma. This version
% also never forms t^2, which overflows for very large sigma.
t  = a.*a + b.*b + c.*c + d.*d;
S  = (sqrt(t + 2) + sqrt(max(t - 2, 0))) / 2;

xN = x;
yN = y;
if nargout >= 5
    M4 = [a b c d];      % the monodromy itself, rows (x, y)
end
end

function [nBlobs, areas] = blob_stats_any(BW, conn)
% Returns number of connected components + their pixel areas.
% Uses bwconncomp if available; otherwise falls back to a no-toolbox BFS.

BW = logical(BW);
if nargin<2, conn = 4; end

if exist('bwconncomp','file') == 2
    CC = bwconncomp(BW, conn);
    nBlobs = CC.NumObjects;
    areas  = cellfun(@numel, CC.PixelIdxList);
else
    [nBlobs, areas] = blob_stats_nontoolbox(BW, conn);
end
end

function [nBlobs, areas] = blob_stats_nontoolbox(BW, conn)
% Simple BFS connected-components (no toolboxes).
[H,W] = size(BW);
vis = false(H,W);
areas = zeros(0,1);
nBlobs = 0;

for r = 1:H
    for c = 1:W
        if ~BW(r,c) || vis(r,c), continue; end
        nBlobs = nBlobs + 1;

        % dynamic stack of linear indices
        stack = zeros(1024,1,'uint32');
        top = 1;
        stack(top) = uint32(r + (c-1)*H);
        vis(r,c) = true;

        cnt = 0;
        while top > 0
            idx = double(stack(top)); top = top - 1;
            cnt = cnt + 1;

            rr = mod(idx-1, H) + 1;
            cc = floor((idx-1)/H) + 1;

            % 4-connected neighbors
            % up
            if rr > 1 && BW(rr-1,cc) && ~vis(rr-1,cc)
                vis(rr-1,cc) = true;
                top = top + 1; if top>numel(stack), stack(end+1024)=0; end
                stack(top) = uint32((rr-1) + (cc-1)*H);
            end
            % down
            if rr < H && BW(rr+1,cc) && ~vis(rr+1,cc)
                vis(rr+1,cc) = true;
                top = top + 1; if top>numel(stack), stack(end+1024)=0; end
                stack(top) = uint32((rr+1) + (cc-1)*H);
            end
            % left
            if cc > 1 && BW(rr,cc-1) && ~vis(rr,cc-1)
                vis(rr,cc-1) = true;
                top = top + 1; if top>numel(stack), stack(end+1024)=0; end
                stack(top) = uint32(rr + (cc-2)*H);
            end
            % right
            if cc < W && BW(rr,cc+1) && ~vis(rr,cc+1)
                vis(rr,cc+1) = true;
                top = top + 1; if top>numel(stack), stack(end+1024)=0; end
                stack(top) = uint32(rr + (cc)*H);
            end

            if conn == 8
                % diagonals
                for dr = [-1 1]
                    for dc = [-1 1]
                        r2 = rr + dr; c2 = cc + dc;
                        if r2>=1 && r2<=H && c2>=1 && c2<=W && BW(r2,c2) && ~vis(r2,c2)
                            vis(r2,c2) = true;
                            top = top + 1; if top>numel(stack), stack(end+1024)=0; end
                            stack(top) = uint32(r2 + (c2-1)*H);
                        end
                    end
                end
            end
        end

        areas(nBlobs,1) = cnt; %#ok<AGROW>
    end
end
end

function h = overlay_mask_rgb(mask, rgb, alpha)
% Overlay a solid RGB colour wherever mask==true, with transparency alpha.
%
% MEMORY: the colour plane is uint8 rather than double. It only ever holds
% one constant colour, but as a double HxWx3 it cost ~88 MB per call at
% 1920x1920.
mask = logical(mask);
H = size(mask,1); W = size(mask,2);

rgb8   = uint8(round(255 * rgb(:)));
rgbImg = repmat(reshape(rgb8, 1, 1, 3), H, W);

h = image(rgbImg);
set(h, 'AlphaData', alpha * double(mask));
end

function n = fignum(base, it, keep_per_cycle)
% Figure number for a per-cycle figure: one reused window per figure kind,
% or a separate window per cycle when keep_per_cycle is true.
if keep_per_cycle
    n = base + it;
else
    n = base;
end
end

%% ---- full-resolution connected components (cell of linear-index lists) ----
function CC = get_CC_full(BW, conn)
    BW = logical(BW);
    if exist('bwconncomp','file') == 2
        C  = bwconncomp(BW, conn);
        CC = C.PixelIdxList;
    else
        CC = bfs_CC(BW, conn);
    end
end

%% ---- BFS connected components (no Image Processing Toolbox) ----
function CC = bfs_CC(BW, conn)
    [H,W] = size(BW);
    vis   = false(H,W);
    CC    = {};
    for r = 1:H
        for c = 1:W
            if ~BW(r,c) || vis(r,c), continue; end
            stack    = zeros(4096,1,'uint32');
            top      = 1;
            stack(1) = uint32(r + (c-1)*H);
            vis(r,c) = true;
            members  = zeros(0,1,'uint32');
            while top > 0
                idx = double(stack(top)); top = top-1;
                members(end+1,1) = uint32(idx); %#ok<AGROW>
                rr = mod(idx-1,H)+1;
                cc = floor((idx-1)/H)+1;
                % 4-connected neighbours
                nbrs4 = [rr-1,cc; rr+1,cc; rr,cc-1; rr,cc+1];
                ok4   = nbrs4(:,1)>=1 & nbrs4(:,1)<=H & ...
                        nbrs4(:,2)>=1 & nbrs4(:,2)<=W;
                nbrs  = nbrs4(ok4,:);
                if conn == 8
                    nbrsd = [rr-1,cc-1; rr-1,cc+1; rr+1,cc-1; rr+1,cc+1];
                    okd   = nbrsd(:,1)>=1 & nbrsd(:,1)<=H & ...
                            nbrsd(:,2)>=1 & nbrsd(:,2)<=W;
                    nbrs  = [nbrs; nbrsd(okd,:)]; %#ok<AGROW>
                end
                for ni = 1:size(nbrs,1)
                    nr=nbrs(ni,1); nc=nbrs(ni,2);
                    if BW(nr,nc) && ~vis(nr,nc)
                        vis(nr,nc) = true;
                        top = top+1;
                        if top > numel(stack), stack(end+4096) = 0; end
                        stack(top) = uint32(nr+(nc-1)*H);
                    end
                end
            end  % BFS while
            CC{end+1} = double(members); %#ok<AGROW>
        end
    end
end

%% ---- discrete perimeter (4-connected boundary pixel count) ----
function perim = compute_perimeter(BW)
% Boundary LENGTH via crack-following: each foreground pixel contributes one
% unit of length per 4-neighbour that is background.
%
% This previously counted boundary PIXELS (nnz(BW) - nnz(interior)), which is
% a count, not a length, and made the compactness C = 4*pi*A/P^2 exceed 1 --
% impossible for any region by the isoperimetric inequality. A single pixel
% gave P=1 and hence C=4*pi=12.57; 2px gave 6.28, 3px 4.19, 4px 3.14, which
% is what produced the horizontal bands in the old compactness scatter.
% Counting exposed edges instead gives P=4 for one pixel (C=0.785, the
% correct value for a square) and keeps C <= 1 throughout.
%
% Crack length overestimates the perimeter of a curved boundary by up to
% ~4/pi, so C is biased low for near-circular blobs (a digital disk scores
% ~0.62 rather than 1). The bias is systematic, so C stays usable for
% RANKING shapes but should not be read as an absolute circularity.
    BW   = logical(BW);
    [H,W] = size(BW);
    Pad  = false(H+2, W+2);
    Pad(2:end-1, 2:end-1) = BW;
    C = Pad(2:end-1,2:end-1);
    exposed = (C & ~Pad(1:end-2,2:end-1)) + ...   % up
              (C & ~Pad(3:end,  2:end-1)) + ...   % down
              (C & ~Pad(2:end-1,1:end-2)) + ...   % left
              (C & ~Pad(2:end-1,3:end));          % right
    perim = sum(exposed(:));
end

function band = dot_band_index(dot_S)
% THE DOT CRITERION, in one place. Six bands spanning 0 <= S <= 3.0; anything
% above 3.0, and any NaN, returns 0 and is not drawn at all. That is what
% makes a probe "disappear" rather than take a colour.
%
% Band 3 used to read (dot_S >= 1.8 & dot_S < 2.0) while band 4 read
% (dot_S > 2.0), so a probe measuring exactly S = 2.0 fell in no band and
% vanished. Measure-zero in floating point, but 2.0 is S_THR itself, and
% everywhere else in this script S <= S_THR counts as low-stretch, so the
% closed end belongs on band 3.
dot_S = dot_S(:);
band  = zeros(numel(dot_S), 1);
band(dot_S <  1.5)                        = 1;
band(dot_S >= 1.5 & dot_S <  1.8)         = 2;
band(dot_S >= 1.8 & dot_S <= 2.0)         = 3;
band(dot_S >  2.0 & dot_S <= 2.2)         = 4;
band(dot_S >  2.2 & dot_S <  2.5)         = 5;
band(dot_S >= 2.5 & dot_S <= 3.0)         = 6;
end

function plot_banded_dots(xyAll, sAll, dot_cmap, markerSize)
% xyAll    - [N x 2] dot positions [x y] (1-based pixel coords)
% sAll     - [N x 1] the S value MEASURED at each dot
% dot_cmap - 6x3 RGB table, one row per band
%
% sAll used to be the interpolated S-field, and each dot's colour was looked
% up from it at the dot's position. That discarded the value actually
% measured at the probe -- a dot measured low-stretch could land on an
% interpolated cell above the threshold and be drawn in a high band or
% dropped. Colours now come from the measurement.

if isempty(xyAll) || isempty(sAll), return; end
if nargin < 4 || isempty(markerSize), markerSize = 10; end

band = dot_band_index(sAll);

for b = 1:size(dot_cmap,1)
    sel = (band == b);
    if any(sel)
        plot(xyAll(sel,1), xyAll(sel,2), '.', ...
             'MarkerSize', markerSize, 'Color', dot_cmap(b,:));
    end
end
end

function apply_log_S_cmap(ax, S_max)
% Apply logarithmic color scale to S-field plots so the full S range
% [1, S_max] is visible without losing low-S detail.  Sets caxis and
% switches the axes to log color scale.  Caller is responsible for any
% colorbar; MATLAB will choose log-spaced default ticks.
if nargin < 2, S_max = 15; end
caxis(ax, [1, S_max]);
set(ax, 'ColorScale', 'log');
end

function cmap = build_diverging_bwr(N)
% Diverging blue->white->red colormap of length N (for signed scalars
% like rotation angle or trace).
if nargin<1, N = 256; end
cmap = kd3_rdbu(N);              % blue (negative) -> white -> red (kd3_rdbu)
end

function save_cycle_figure(fig, plotName, cycle, kickMode)
% kickMode is part of the filename so runs in different modes never
% overwrite each other's figures.
    folder = "saved_cycle_figures";

    if ~isfolder(folder)
        mkdir(folder)
    end

    filename = sprintf("%s_%s_cycle_%02d.fig", plotName, kickMode, cycle);
    savefig(fig, fullfile(folder, filename));
end

% ==================== Parts 1, 2, 4: local functions (an_*) ====================

function S = an_sigma(a, b, c, d)
% sigma_max of [a b; c d] with det = 1, closed form (see monodromy_S_vec)
t = a.*a + b.*b + c.*c + d.*d;
S = (sqrt(t + 2) + sqrt(max(t - 2, 0))) / 2;
end

function L = an_line_new(x0, yrow)
% a launched line of parcels at height yrow, each with M = I
n = numel(x0);
L.x = x0(:);  L.y = yrow*ones(n, 1);
L.a = ones(n, 1);  L.b = zeros(n, 1);  L.c = zeros(n, 1);  L.d = ones(n, 1);
end

function L = an_line_step(L, dp, Tau, row0)
% one kick-drift step, monodromy first -- the arithmetic of monodromy_S_vec
dp = dp(:);  n = numel(dp);
xf = floor(L.x);  i0 = mod(xf, n);
d0 = dp(i0+1);  fp = dp(mod(i0+1, n)+1) - d0;
g  = 1 + Tau*fp;
a2 = g.*L.a + Tau*L.c;   b2 = g.*L.b + Tau*L.d;
L.c = fp.*L.a + L.c;     L.d = fp.*L.b + L.d;
L.a = a2;                L.b = b2;
L.y = L.y + d0 + fp.*(L.x - xf);
L.x = L.x + Tau*(L.y - row0);
end

function R = an_line_record(L, cols, dens, binw, thr)
% per-cycle statistics of one launched line (Part 1A)
nb  = round(cols / binw);
S   = an_sigma(L.a, L.b, L.c, L.d);
r   = 0.5*log(L.a.^2 + L.c.^2);           % rarefaction: ln of the tangent's length
xm  = mod(L.x, cols);
xb  = min(floor(xm / binw), nb-1) + 1;
cnt = accumarray(xb, 1, [nb 1]);
R.rho_hist = cnt / (dens*binw);           % rays per px per launched px
[R.rho_a, R.caus_bin] = an_rho_from_a(L.x, L.a, binw, cols);
R.ncaus    = nnz(L.a .* circshift(L.a, -1) < 0);
R.mean_r   = mean(r);   R.var_r = mean((r - mean(r)).^2);
R.mean_lnS = mean(log(S));
R.corr_low = [NaN NaN];  R.corr_negr = [NaN NaN];
ok = cnt >= 5;
if nnz(ok) > 10
    fl = accumarray(xb, double(S <= thr), [nb 1]);  fl = fl(ok) ./ cnt(ok);
    nr = accumarray(xb, -r, [nb 1]);                nr = nr(ok) ./ cnt(ok);
    rh = R.rho_hist(ok);
    if std(fl) > 0, R.corr_low = [an_pearson(rh, fl), an_pearson(an_rank(rh), an_rank(fl))]; end
    R.corr_negr = [an_pearson(rh, nr), an_pearson(an_rank(rh), an_rank(nr))];
end
R.S = S;  R.xm = xm;
end

function [rho, caus] = an_rho_from_a(xs, a, binw, cols)
% Exact ray density at bin centres, rho = sum over branches of 1/|a|. Each
% segment between neighbouring parcels is followed and every bin centre it
% crosses gets 1/|a| interpolated at the crossing. A segment longer than two
% bins is not resolved (the line folds between the samples): the bins it
% spans are returned as NaN. caus marks bins next to a sign change of a.
nb = round(cols / binw);
x0 = xs(:);  x1 = circshift(x0, -1);
a0 = a(:);   a1 = circshift(a0, -1);
x1 = x1 + round((x0 - x1)/cols)*cols;     % nearest image on the ring
lo = min(x0, x1);  hi = max(x0, x1);
c0 = binw/2;
mlo = floor((lo - c0)/binw) + 1;
mhi = floor((hi - c0)/binw);
ncr = max(mhi - mlo + 1, 0);
longSeg = (hi - lo) > 2*binw;
bad = an_mark_spans(mlo(longSeg) - 1, mhi(longSeg) + 1, nb);
sel  = find(~longSeg & ncr > 0);
reps = ncr(sel);
seg  = repelem(sel, reps);
offs = (0:sum(reps)-1).' - repelem(cumsum(reps) - reps, reps);
m    = mlo(seg) + offs;
xc   = c0 + m*binw;
dx   = x1(seg) - x0(seg);
tt   = (xc - x0(seg)) ./ dx;   tt(dx == 0) = 0.5;
ac   = a0(seg) + tt.*(a1(seg) - a0(seg));
rho  = accumarray(mod(m, nb) + 1, 1 ./ max(abs(ac), 1e-300), [nb 1]);
cs   = (a0.*a1 < 0) & ~longSeg;
caus = an_mark_spans(mlo(cs) - 1, mhi(cs) + 1, nb);
rho(bad) = NaN;
end

function mark = an_mark_spans(lo, hi, nb)
% bins of a ring of nb covered by any integer interval [lo, hi]
mark = false(nb, 1);
if isempty(lo), return; end
if any(hi - lo + 1 >= nb), mark(:) = true; return; end
lom = mod(lo(:), nb);  len = hi(:) - lo(:) + 1;
d = accumarray([lom + 1; lom + len + 1], [ones(numel(lom),1); -ones(numel(lom),1)], [2*nb+1 1]);
cv = cumsum(d);
mark = (cv(1:nb) + cv(nb+1:2*nb)) > 0;
end

function r = an_pearson(u, v)
u = u(:) - mean(u);  v = v(:) - mean(v);
den = sqrt(sum(u.^2) * sum(v.^2));
if den > 0, r = sum(u.*v) / den; else, r = NaN; end
end

function r = an_rank(v)
% ranks with ties averaged (for Spearman's rho)
[s, i] = sort(v(:));  n = numel(s);  r = zeros(n, 1);  k = 1;
while k <= n
    j = k;
    while j < n && s(j+1) == s(k), j = j + 1; end
    r(i(k:j)) = (k + j)/2;  k = j + 1;
end
end

function m = an_nanmean(x)
x = x(isfinite(x));
if isempty(x), m = NaN; else, m = mean(x); end
end

function k = an_slope(x, y)
ok = isfinite(x(:)) & isfinite(y(:));  k = NaN;
if nnz(ok) >= 3
    x = x(:);  y = y(:);  p = polyfit(x(ok), y(ok), 1);  k = p(1);
end
end

function B = an_band_hist(x, S, cols, binw)
% tracers per x bin in the bands S <= 2, 2 < S <= 5, S > 5 (Part 1B)
nb = round(cols / binw);
xb = min(floor(mod(x(:), cols) / binw), nb-1) + 1;
bd = 1 + double(S(:) > 2) + double(S(:) > 5);
B  = reshape(accumarray([bd, xb], 1, [3 nb]), [1 3 nb]);
end

function J = an_joint_record(N, r, lS, RB, SB, thr)
% Part 4F: joint (r, ln S) histogram on the lines and the conditionals
J.N = N;
ir = discretize(r, RB);  is = discretize(lS, SB);  ok = ~isnan(ir) & ~isnan(is);
J.H = accumarray([ir(ok), is(ok)], 1, [numel(RB)-1, numel(SB)-1]);
lowS = lS <= log(thr);  lowr = r <= log(thr);
q10 = an_quantile(r, 0.10);  r10 = r <= q10;
J.P_lowS = mean(lowS);
J.P_lowS_given_lowr = mean(lowS(lowr));
J.P_lowr_given_lowS = mean(lowr(lowS));          % = 1 exactly: S >= e^r
J.r_q10 = q10;
J.P_lowS_given_r10 = mean(lowS(r10));
J.P_r10_given_lowS = mean(r10(lowS));
J.violations = nnz(lS < r - 1e-9);
end

function q = an_quantile(v, p)
% quantiles with linear interpolation between order statistics, written as
% numpy writes it (a + (b-a)*t, or b - (b-a)*(1-t) for t >= 0.5) so that a
% quantile falling inside a run of tied values returns that value EXACTLY.
% (v(lo)*(1-t) + v(hi)*t can miss it by one ulp, and on the launched lines,
% where every ray of an affine piece has the same r, that drops a whole tie
% group from "r <= 10th percentile".)
v = sort(v(:));  n = numel(v);
pos = p(:).'*(n-1) + 1;  lo = floor(pos);  hi = min(lo + 1, n);  t = pos - lo;
a = reshape(v(lo), 1, []);  b = reshape(v(hi), 1, []);  d = b - a;
q = a + d.*t;
up = t >= 0.5;
q(up) = b(up) - d(up).*(1 - t(up));
end

function R = an_sdist_row(S, Sf, SD)
% Part 4A: one row of the distribution of S on the measured lattice
S = double(S(:));  n = numel(S);
l10 = log10(S);  lnS = log(S);
R.n    = n;
R.hist = histcounts(l10, SD.EDGES);
R.over = nnz(l10 >= SD.EDGES(end));
R.Ple  = mean(S <= SD.S_LIST, 1);
m = mean(lnS);  z = lnS - m;  v = mean(z.^2);
R.mom   = [m, v, mean(z.^3)/v^1.5, mean(z.^4)/v^2 - 3];
R.quant = an_quantile(lnS, SD.QUANTS);
bi = 1 + sum(S > SD.BANDS, 2);
R.bshare = accumarray(bi, 1, [numel(SD.BANDS)+1 1]).' / n;
nF = numel(SD.METRIC_F);
R.mPle = nan(nF, numel(SD.S_LIST));  R.mHist = zeros(nF, numel(SD.EDGES)-1);  R.mMean = nan(nF, 1);
for i = 1:nF
    s = double(Sf(:, i));
    R.mPle(i,:)  = mean(s <= SD.S_LIST, 1);
    R.mHist(i,:) = histcounts(log10(s), SD.EDGES);
    R.mMean(i)   = mean(log(s));
end
end

function h = an_hazard(e, r, minRisk)
h = e ./ r;  h(r < max(minRisk, 1)) = NaN;
end

function F = an_km(h)
% Kaplan-Meier: F(k) = 1 - prod_{j<=k} (1 - h(j)); row k+1 holds age k
F = nan(size(h));  s = 1;
for k = 2:numel(h)
    if ~isfinite(h(k)), break; end
    s = s*(1 - h(k));  F(k) = 1 - s;
end
end

function rr = an_mantel_haenszel(e1, r1, e0, r0)
% Mantel-Haenszel rate ratio of group 1 over group 0 across strata
T = r1 + r0;  ok = T > 0;
rr = sum(e1(ok).*r0(ok)./T(ok)) / sum(e0(ok).*r1(ok)./T(ok));
end

function an_check(name, ok, detail)
if ok, tag = 'PASS'; else, tag = 'FAIL'; end
fprintf('    [%s] %s: %s\n', tag, name, detail);
end

function s = ternary_str(c, a, b)
if c, s = a; else, s = b; end
end

function [counts, npc] = an_caustics_exact(dp_hist, Tau, row0, cols, yrow, Nmax, maxPieces)
% Exact caustic count on a launched line, N = 0..Nmax. The kick is the
% piecewise-linear interpolant of dp, so one step is affine inside every unit
% cell of x and the line maps piecewise-affinely: a is constant on each piece.
% Pieces (left end in launch and phase space, launch length, a, c) are cut
% each step where their image crosses an integer x, then stepped exactly.
% Caustics are the sign changes of a between consecutive pieces. Counts are
% NaN once the piece budget is exceeded.
n = cols;
u = (0:n-1).';  Lp = ones(n,1);  x = u;  y = yrow*ones(n,1);  a = ones(n,1);  c = zeros(n,1);
counts = nan(Nmax+1, 1);  npc = zeros(Nmax+1, 1);  counts(1) = 0;  npc(1) = n;
for N = 1:min(Nmax, numel(dp_hist))
    dp = dp_hist{N}(:);
    xR = x + a.*Lp;
    lo = min(x, xR);  hi = max(x, xR);
    k0 = floor(lo) + 1;  k1 = ceil(hi) - 1;          % integers strictly inside
    ncut = max(k1 - k0 + 1, 0);
    tot  = sum(ncut) + numel(x);
    if tot > maxPieces, return; end
    reps = ncut + 1;
    pid  = repelem((1:numel(x)).', reps);
    j    = (0:tot-1).' - repelem(cumsum(reps) - reps, reps);
    asc  = a(pid) >= 0;
    kint = k1(pid) - j + 1;  kint(asc) = k0(pid(asc)) + j(asc) - 1;
    xl   = kint;  j0 = j == 0;  xl(j0) = x(pid(j0));
    ap   = a(pid);  ap(ap == 0) = 1;
    sl   = (xl - x(pid)) ./ ap;  sl(j0) = 0;
    last = j == reps(pid) - 1;
    sr   = [sl(2:end); 0];  sr(last) = Lp(pid(last));
    un   = u(pid) + sl;  Ln = sr - sl;
    an   = a(pid);  cn = c(pid);
    yn   = y(pid) + cn.*sl;
    xm   = xl + 0.5*an.*Ln;
    cel  = floor(xm);  i0 = mod(cel, n);
    fp   = dp(mod(i0+1, n)+1) - dp(i0+1);
    yn   = yn + dp(i0+1) + fp.*(xl - cel);
    xn   = xl + Tau*(yn - row0);
    a2   = (1 + Tau*fp).*an + Tau*cn;
    c2   = fp.*an + cn;
    keep = Ln > 0;
    u = un(keep);  Lp = Ln(keep);  x = xn(keep);  y = yn(keep);  a = a2(keep);  c = c2(keep);
    counts(N+1) = nnz(a .* circshift(a, -1) < 0);
    npc(N+1) = numel(x);
end
end

function R = an_iid_model(pool, Tau, IID, SD)
% Part 4D: product of i.i.d. step Jacobians with fp drawn from the pooled
% first differences of fresh kicks -- exactly what an annealed parcel sees
% if successive kicks are independent of its position.
Nm = IID.NMAX;  nS = numel(SD.S_LIST);  nch = ceil(IID.NSAMP / IID.CHUNK);
cntP = zeros(Nm+1, nS);  s1 = zeros(Nm+1, 1);  s2 = zeros(Nm+1, 1);
Nkeep = [20 40 60];  Nkeep = Nkeep(Nkeep <= Nm);
qs = -4:0.25:4;  lse = -Inf(numel(Nkeep), numel(qs));
lamE = linspace(0, 1, 401);  lamH = zeros(numel(Nkeep), 400);
done = 0;  np = numel(pool);
for ch = 1:nch
    m = min(IID.CHUNK, IID.NSAMP - done);
    a = ones(m,1);  b = zeros(m,1);  c = zeros(m,1);  d = ones(m,1);
    cntP(1,:) = cntP(1,:) + m;
    for N = 1:Nm
        fp = pool(randi(np, m, 1));
        g  = 1 + Tau*fp;
        a2 = g.*a + Tau*c;  b2 = g.*b + Tau*d;  c = fp.*a + c;  d = fp.*b + d;  a = a2;  b = b2;
        S  = an_sigma(a, b, c, d);
        cntP(N+1,:) = cntP(N+1,:) + sum(S <= SD.S_LIST, 1);
        lnS = log(S);  s1(N+1) = s1(N+1) + sum(lnS);  s2(N+1) = s2(N+1) + sum(lnS.^2);
        kk = find(Nkeep == N);
        if ~isempty(kk)
            lamH(kk,:) = lamH(kk,:) + histcounts(lnS / N, lamE);
            for qi = 1:numel(qs)
                z = qs(qi)*lnS;  zm = max(z);
                v = log(sum(exp(z - zm))) + zm;
                mm = max(lse(kk,qi), v);
                lse(kk,qi) = mm + log(exp(lse(kk,qi) - mm) + exp(v - mm));
            end
        end
    end
    done = done + m;
end
R.P_le = cntP / IID.NSAMP;
R.meanlnS = s1 / IID.NSAMP;  R.varlnS = s2 / IID.NSAMP - R.meanlnS.^2;
R.Nkeep = Nkeep;  R.qs = qs;  R.Lq = (lse - log(IID.NSAMP)) ./ Nkeep(:);
R.lamE = lamE;  R.lamH = lamH;  R.n = IID.NSAMP;
end

function L = an_transfer_L(pool, Tau, qs, nth, nfp)
% Generalised Lyapunov exponent of the VECTOR norm, L(q) = ln rho(T_q),
% T_q f(theta) = E_fp[ |J u_theta|^q f(theta') ] on a grid of directions.
% Equals the sigma_max exponent for q >= 0; for q < 0 sigma_max >= 1
% saturates and this operator does not apply.
e = linspace(min(pool), max(pool), nfp + 1);  w = histcounts(pool, e);
fpv = (e(1:end-1) + e(2:end))/2;  w = w / sum(w);
k = w > 0;  fpv = fpv(k);  w = w(k);  nf = numel(fpv);
th = ((0:nth-1) + 0.5)*pi/nth;  ux = cos(th);  uy = sin(th);
I = zeros(1, 2*nth*nf);  Jc = I;  NR = I;  LIN = I;  WF = I;
for i = 1:nf
    f  = fpv(i);
    vx = (1 + Tau*f)*ux + Tau*uy;  vy = f*ux + uy;
    nr = hypot(vx, vy);  tp = mod(atan2(vy, vx), pi);
    pos = tp/(pi/nth) - 0.5;  j0 = floor(pos);  fr = pos - j0;
    s = (i-1)*2*nth;
    I(s+1:s+2*nth)   = [1:nth, 1:nth];
    Jc(s+1:s+2*nth)  = [mod(j0, nth) + 1, mod(j0 + 1, nth) + 1];
    NR(s+1:s+2*nth)  = [nr, nr];
    LIN(s+1:s+2*nth) = [1 - fr, fr];
    WF(s+1:s+2*nth)  = w(i);
end
L = nan(size(qs));
for i = 1:numel(qs)
    T = sparse(I, Jc, WF.*LIN.*NR.^qs(i), nth, nth);
    L(i) = log(abs(eigs(T, 1)));
end
end

function res = an_branch_stats(xm, S, r, nb, binw, thr, frac)
% Part 1C for one population of rays at one N. rho = rays per x bin; branches
% B = the top frac of bins of rho (all rays). For each removal set -- S <= thr,
% r <= its 10th percentile, and the same numbers of rays removed evenly along
% the population (the nulls; no random numbers, so the run's stream is
% untouched) -- returns [share of branch ray mass in the set, its overall share,
% enrichment, contrast of rho on B, contrast of rho_no on the same B, fraction of
% the excess contrast lost (C_all - C_no)/(C_all - 1), contrast of rho_no on its
% own top bins, corr(rho, rho_no) across x, Jaccard overlap of the branch sets,
% number removed]. Same arithmetic as kd_engine.branch_stats.
n   = numel(xm);
xb  = min(floor(xm(:) / binw), nb-1) + 1;
cnt = accumarray(xb, 1, [nb 1]);
nbr = max(floor(frac*nb + 0.5), 1);
[~, o] = sort(cnt, 'descend');  B = o(1:nbr);          % sort is stable: ties keep x order
C_all = mean(cnt(B)) / mean(cnt);
lowS = S(:) <= thr;  lowR = r(:) <= an_quantile(r, 0.10);
M = {lowS, lowR, an_even_mask(n, nnz(lowS)), an_even_mask(n, nnz(lowR))};
res = nan(4, 10);
for k = 1:4
    m = M{k};  nrem = nnz(m);
    if nrem > 0, crem = accumarray(xb(m), 1, [nb 1]); else, crem = zeros(nb, 1); end
    cno = cnt - crem;
    sb = sum(crem(B)) / sum(cnt(B));  sa = nrem / n;
    enr = NaN;  if sa > 0, enr = sb / sa; end
    Cno = NaN;  Cre = NaN;  B2 = B;
    if sum(cno) > 0
        Cno = mean(cno(B)) / mean(cno);
        [~, o2] = sort(cno, 'descend');  B2 = o2(1:nbr);
        Cre = mean(cno(B2)) / mean(cno);
    end
    lost = NaN;  if C_all > 1, lost = (C_all - Cno) / (C_all - 1); end
    jac = numel(intersect(B, B2)) / numel(union(B, B2));
    res(k,:) = [sb, sa, enr, C_all, Cno, lost, Cre, an_pearson(cnt, cno), jac, nrem];
end
end

function m = an_even_mask(n, k)
% k of n indices spread evenly; rounds half up so Python picks the same set
m = false(n, 1);
if k > 0, m(floor(linspace(0, n-1, k) + 0.5) + 1) = true; end
end

function m = an_nanmean1(X)
% column means ignoring NaN (NaN where a column has none)
ok = isfinite(X);  X(~ok) = 0;
m = sum(X, 1) ./ sum(ok, 1);
end

% ==================== BANDFIG: local functions (bandfig_*) ====================
% The three coloured bands of the starting picture, followed forward. Every
% function here only reads the run (dp_x_hist, img0, the S-field already
% measured); none draws random numbers or writes an existing variable.

function bf = bandfig_setup(img0, rows, cols, C, P)
% Find the bands by colour, and seed each one's material and centre line.
bf.band = bandfig_find_bands(img0);
nb      = round(cols / P.BIN);
bf.nb   = nb;
bf.xc   = ((0:nb-1) + 0.5) * P.BIN;     % strip centres, px (x of the dynamics, 0-based)
bf.C    = C;
bf.amount     = nan(C+1, nb, 3);         % [cycle+1, strip, band]
bf.amount_low = nan(C+1, nb, 3);
bf.fine       = nan(C*P.NSUB + 1, nb, 3, 'single');   % NSUB moments per cycle
bf.caus    = cell(C+1, 3);   % centre-line caustics per cycle: [x y launch_x]
bf.cusps   = cell(1, 3);     % every cusp of the centre line: [time x y launch_x]
bf.rowcaus = cell(C+1, 3);   % x of the caustics on EVERY row of the material (early cycles only)
bf.n0      = zeros(nb, 3);
bf.M = cell(1, 3);  bf.L = cell(1, 3);
for k = 1:3
    r  = bf.band(k).rows;                            % 1-based image rows
    ys = ((r(1):P.DY:r(2)) - 1).';                   % 0-based y of the dynamics
    xs = 0:P.DX:cols-P.DX;
    [X, Y] = meshgrid(xs, ys);                       % [band row, point across]
    np = numel(X);
    bf.M{k} = struct('x', X(:), 'y', Y(:), 'a', ones(np,1), 'b', zeros(np,1), ...
                     'c', zeros(np,1), 'd', ones(np,1), 'ny', numel(ys), 'nx', numel(xs));
    yc = mean(r) - 1;                                % centre line, 0-based y
    xl = (0:cols*P.LINE_DENS-1).' / P.LINE_DENS;
    nl = numel(xl);
    bf.band(k).yc = yc;
    bf.L{k} = struct('x', xl, 'y', yc*ones(nl,1), 'a', ones(nl,1), 'b', zeros(nl,1), ...
                     'c', zeros(nl,1), 'd', ones(nl,1));
    bf.n0(:,k) = bandfig_hist(X(:), cols, P.BIN, nb);
    bf.amount(1,:,k)     = 1;                        % by definition
    bf.amount_low(1,:,k) = 1;                        % S = 1 for every point at cycle 0
    bf.fine(1,:,k)       = 1;
    bf.caus{1,k}    = zeros(0,3);
    bf.cusps{k}     = zeros(0,4);
    bf.rowcaus{1,k} = zeros(0,1);
end
fprintf(['BANDFIG: bands found by colour (1-based rows): red %d-%d, green %d-%d, blue %d-%d; ' ...
         '%d material points per band, centre lines of %d points.\n'], ...
        bf.band(1).rows, bf.band(2).rows, bf.band(3).rows, numel(bf.M{1}.x), numel(bf.L{1}.x));
end

function band = bandfig_find_bands(img0)
% Row range of each coloured band: the longest run of rows that are mostly
% that colour. Nothing is hard-coded, so a resampled or re-rendered starting
% picture still finds its own bands.
names = {'red', 'green', 'blue'};
band  = struct('name', names, 'rgb', {[1 0 0], [0 1 0], [0 0 1]}, ...
               'line', {[0.85 0 0], [0 0.62 0], [0 0 0.90]}, 'rows', {[], [], []}, 'yc', {[], [], []});
R = img0(:,:,1);  G = img0(:,:,2);  B = img0(:,:,3);
for k = 1:3
    switch k
        case 1, on = R > 0.5 & G < 0.5 & B < 0.5;
        case 2, on = G > 0.5 & R < 0.5 & B < 0.5;
        case 3, on = B > 0.5 & R < 0.5 & G < 0.5;
    end
    rowOn = mean(on, 2) > 0.5;
    d = diff([0; double(rowOn(:)); 0]);
    s = find(d == 1);  e = find(d == -1) - 1;
    if isempty(s)
        error('BANDFIG: no %s band found in img0 (no row is mostly %s).', names{k}, names{k});
    end
    [~, j] = max(e - s + 1);
    band(k).rows = [s(j) e(j)];
end
end

function h = bandfig_hist(x, cols, bin, nb, w)
% material per BIN-px strip of x (x periodic); optional 0/1 weights
j = floor(mod(x(:), cols) / bin) + 1;
j(j > nb) = nb;  j(j < 1) = 1;           % mod can round up to cols exactly
if nargin < 5
    h = accumarray(j, 1, [nb 1]);
else
    h = accumarray(j, double(w(:)), [nb 1]);
end
end

function [s, xPrev] = bandfig_map_step(s, dp, nk, Tau, row0)
% One cycle of the map with its monodromy, M <- J*M: the same arithmetic as
% the tracer block, so these are the same numbers.
xf = floor(s.x);
i0 = mod(xf, nk);
d0 = dp(i0+1);
fp = dp(mod(i0+1, nk)+1) - d0;
g  = 1 + Tau*fp;
a2 = g.*s.a + Tau*s.c;   b2 = g.*s.b + Tau*s.d;
s.c = fp.*s.a + s.c;     s.d = fp.*s.b + s.d;
s.a = a2;                s.b = b2;
s.y = s.y + d0 + fp.*(s.x - xf);
xPrev = s.x;                              % x during the kick (the kick moves only y)
s.x = s.x + Tau*(s.y - row0);
end

function bf = bandfig_step(bf, dp, it, Tau, row0, cols, thr, P)
% Carry every band's material and centre line through cycle it.
dp = dp(:);
nk = numel(dp);
for k = 1:3
    % ---- the band's material ----
    s  = bf.M{k};
    [s, xPrev] = bandfig_map_step(s, dp, nk, Tau, row0);
    n0 = bf.n0(:,k);
    for q = 1:P.NSUB                   % in-between moments of this cycle's drift
        t = q / P.NSUB;
        h = bandfig_hist(xPrev + t*Tau*(s.y - row0), cols, P.BIN, bf.nb);
        bf.fine((it-1)*P.NSUB + q + 1, :, k) = single(h ./ n0).';
    end
    tt = s.a.^2 + s.b.^2 + s.c.^2 + s.d.^2;
    S  = (sqrt(tt + 2) + sqrt(max(tt - 2, 0))) / 2;
    bf.amount(it+1, :, k)     = (bandfig_hist(s.x, cols, P.BIN, bf.nb) ./ n0).';
    bf.amount_low(it+1, :, k) = (bandfig_hist(s.x, cols, P.BIN, bf.nb, S <= thr) ./ n0).';
    if it <= P.ROWCAUS_UPTO
        bf.rowcaus{it+1, k} = bandfig_row_caustics(s, cols);
    end
    bf.M{k} = s;

    % ---- the centre line: caustics at the end of the cycle, cusps during its drift ----
    L  = bf.L{k};
    a0 = L.a;                          % a at the start of the drift: the kick leaves a alone
    [L, xPrevL] = bandfig_map_step(L, dp, nk, Tau, row0);
    bf.caus{it+1, k} = bandfig_caustics(L.a, L.x, L.y, P.LINE_DENS, P.MERGE_PX, cols);
    bf.cusps{k} = [bf.cusps{k}; bandfig_cusps(a0, L.a, xPrevL, L.y, it, P.LINE_DENS, P.MERGE_PX, cols, Tau, row0)];
    bf.L{k} = L;
end
end

function xs = bandfig_row_caustics(s, cols)
% x of every sign change of a along each row of a band's material. Each row
% is a closed loop in x (launch x and x + cols are the same point, shifted).
A  = reshape(s.a, s.ny, s.nx);
X  = reshape(s.x, s.ny, s.nx);
nx = s.nx;
nxt = [2:nx 1];
Pz = A > 0;
[r, c] = find(Pz ~= Pz(:, nxt));
if isempty(r), xs = zeros(0,1); return; end
c2 = nxt(c);  c2 = c2(:);
i1 = sub2ind(size(A), r, c);  i2 = sub2ind(size(A), r, c2);
x1 = X(i1);  x2 = X(i2) + cols*(c == nx);
w  = A(i1) ./ (A(i1) - A(i2));
xs = mod(x1 + w.*(x2 - x1), cols);
end

function [cid, ord] = bandfig_circ_clusters(k, n, dens, mergePx)
% Group sorted indices k of a closed loop of n points: members closer than
% mergePx (in launch px, dens points per px) share a group. ord lists the
% members in loop order starting at a group boundary, so every group is one
% contiguous block of ord.
k = k(:);
m = numel(k);
gap = diff([k; k(1) + n]) / dens;        % from each member to the next, around the loop
brk = gap >= mergePx;                    % a new group starts after k(j)
if ~any(brk)
    ord = (1:m).';  cid = ones(m, 1);  return;
end
j0  = find(brk, 1, 'last');
ord = [(j0+1:m) (1:j0)].';
cid = zeros(m, 1);
cid(ord) = cumsum([1; double(brk(ord(1:end-1)))]);
end

function out = bandfig_caustics(a, x, y, dens, mergePx, cols)
% Caustics of a centre line: a = M(1,1) = dx_N/dx_0 changes sign between two
% neighbouring points (the line is vertical there). Sign changes closer than
% mergePx of launch position are one caustic: the piecewise-linear kick makes
% a flicker around 0 on flat stretches. out = [x y launch_x], x wrapped into
% [0, cols), y not wrapped (0-based px).
n   = numel(a);
nxt = [2:n 1].';
Pz  = a > 0;
k   = find(Pz ~= Pz(nxt));
if isempty(k), out = zeros(0,3); return; end
[cid, ord] = bandfig_circ_clusters(k, n, dens, mergePx);
co  = cid(ord);
st  = find([true; diff(co) ~= 0]);
en  = [st(2:end) - 1; numel(ord)];
kk  = k(ord(floor((st + en) / 2)));      % the middle sign change of each group
kp  = nxt(kk);
w   = a(kk) ./ (a(kk) - a(kp));
x2  = x(kp) + cols*(kk == n);
out = [mod(x(kk) + w.*(x2 - x(kk)), cols), y(kk) + w.*(y(kp) - y(kk)), mod((kk - 1 + w)/dens, cols)];
end

function cu = bandfig_cusps(a0, a1, xPrev, y1, it, dens, mergePx, cols, Tau, row0)
% Cusps born during cycle it's drift. The kick leaves a unchanged and the
% drift adds t*Tau*c, so during the drift a(t) = a0 + t*(a1 - a0) exactly,
% t in [0, 1]. A cusp is the birth of a pair of caustics: a run of points
% whose a changes sign during this drift, lying in a stretch that had no
% caustic at the start of the drift (so it ends with two). It is born at the
% first t at which the smallest |a| of that run reaches 0, and at that point's
% x at that moment. Points are followed by launch index, not by screen x.
% cu = [time x y launch_x]: time = (it-1) + t in cycles; y is the row the
% point sits on during the drift (0-based px, not wrapped).
n  = numel(a0);
fl = find((a0 > 0) ~= (a1 > 0));
cu = zeros(0, 4);
if isempty(fl), return; end
nxt = [2:n 1].';
s0  = a0 > 0;
k0  = find(s0 ~= s0(nxt));                % caustics at the start of the drift
w   = ceil(mergePx * dens);
near = false(n, 1);                       % within mergePx of one: that caustic moving
if ~isempty(k0)
    idx = mod(bsxfun(@plus, k0(:), -w:(1+w)) - 1, n) + 1;
    near(idx(:)) = true;
end
[cid, ord] = bandfig_circ_clusters(fl, n, dens, mergePx);
co = cid(ord);
st = find([true; diff(co) ~= 0]);
en = [st(2:end) - 1; numel(ord)];
for j = 1:numel(st)
    m = fl(ord(st(j):en(j)));
    if any(near(m)), continue; end
    t = a0(m) ./ (a0(m) - a1(m));
    t(~(t > 0 & t <= 1)) = Inf;
    [tm, q] = min(t);
    if ~isfinite(tm), continue; end
    p = m(q);
    cu(end+1, :) = [it-1+tm, mod(xPrev(p) + tm*Tau*(y1(p) - row0), cols), y1(p), mod((p-1)/dens, cols)]; %#ok<AGROW>
end
end

function [pic, Y0] = bandfig_pullback(img0, dp_hist, N, Tau, row0)
% The EXACT picture at cycle N: every pixel of the current frame is traced
% back N steps to where its material was at cycle 0 and coloured from img0
% there (bilinear, on the torus, as warp_image reads). Y0 is that starting y,
% which says which band the pixel's material came from.
%
% Same closed-form inverse step as S_at_final_positions. Sfield_snapshot's
% own backward pass is NOT reused: it goes back only Nw = min(Nwin, N)
% steps, so past cycle Nwin it ends at cycle N - Nwin rather than at img0,
% and above FIELD_STEP = 1 it does not visit every pixel.
[H, W, ch] = size(img0);
pic = zeros(H, W, ch);
Y0  = zeros(H, W);
blk = max(1, floor(5e5 / W));
for r0 = 1:blk:H
    r1 = min(H, r0 + blk - 1);
    [xx, yy] = meshgrid(0:W-1, (r0:r1) - 1);
    x = xx(:);  y = yy(:);
    for k = N:-1:1
        dp = dp_hist{k};  n = numel(dp);
        x  = x - Tau*(y - row0);
        xf = floor(x);
        i0 = mod(xf, n);
        d0 = dp(i0+1);
        y  = y - (d0 + (dp(mod(i0+1, n)+1) - d0) .* (x - xf));
    end
    nr = r1 - r0 + 1;
    Y0(r0:r1, :) = reshape(y, nr, W);
    % bilinear read of img0 at (y, x), wrapped onto the torus
    ys = mod(y, H);  xs = mod(x, W);
    ys(ys >= H) = 0;  xs(xs >= W) = 0;       % mod can round up to H or W exactly
    y0 = floor(ys);  x0 = floor(xs);
    y1 = mod(y0 + 1, H);  x1 = mod(x0 + 1, W);
    fy = ys - y0;  fx = xs - x0;
    i00 = y0 + 1 + H*x0;  i01 = y0 + 1 + H*x1;
    i10 = y1 + 1 + H*x0;  i11 = y1 + 1 + H*x1;
    w00 = (1-fy).*(1-fx);  w01 = (1-fy).*fx;  w10 = fy.*(1-fx);  w11 = fy.*fx;
    for c = 1:ch
        Pc = img0(:,:,c);
        v  = w00.*Pc(i00) + w01.*Pc(i01) + w10.*Pc(i10) + w11.*Pc(i11);
        pic(r0:r1, :, c) = reshape(v, nr, W);
    end
end
pic = min(max(pic, 0), 1);
end

function h = bandfig_strips(ax, xc, bin, mask, rgb, alpha, ylim)
% shade the BIN-px strips where mask is true, as one patch per run of strips
h = [];
mask = logical(mask(:).');
d  = diff([0 double(mask) 0]);
s  = find(d == 1);  e = find(d == -1) - 1;
if isempty(s), return; end
x1 = xc(s) - bin/2;  x2 = xc(e) + bin/2;
X  = [x1; x2; x2; x1];
Y  = repmat([ylim(1); ylim(1); ylim(2); ylim(2)], 1, numel(s));
h  = patch('Parent', ax, 'XData', X, 'YData', Y, 'FaceColor', rgb, 'FaceAlpha', alpha, ...
           'EdgeColor', 'none');
end

function bandfig_cbar(cb, ticks, labels, txt)
% colorbar ticks and label, in MATLAB and in Octave
try
    set(cb, 'Ticks', ticks, 'TickLabels', labels);
catch
    set(cb, 'YTick', ticks, 'YTickLabel', labels);
end
try
    set(get(cb, 'Label'), 'String', txt);
catch
    ylabel(cb, txt);
end
end

function bandfig_suptitle(f, txt)
% a title over a whole figure (sgtitle without tiledlayout): centred text in
% a hidden axes along the top edge
ax = axes('Parent', f, 'Units', 'normalized', 'Position', [0 0.965 1 0.03], 'Visible', 'off', ...
          'XLim', [0 1], 'YLim', [0 1]);
text(ax, 0.5, 0.5, txt, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
     'FontWeight', 'bold', 'FontSize', 13, 'Interpreter', 'none');
end

function bandfig_save(f, folder, name, dpi)
exportgraphics(f, fullfile(folder, name), 'Resolution', dpi);
close(f);
end

function m = bandfig_cmap_bw(rgb, n)
% black -> band colour -> white
t = linspace(0, 1, n).';
m = zeros(n, 3);
lo = t <= 0.5;
m(lo, :)  = (t(lo) / 0.5) * rgb;
m(~lo, :) = repmat(rgb, nnz(~lo), 1) + ((t(~lo) - 0.5) / 0.5) * (1 - rgb);
end

function m = bandfig_magma(n)
% the magma colour map (17 anchors, interpolated)
A = [0.0015 0.0005 0.0139; 0.0396 0.0311 0.1335; 0.1131 0.0655 0.2768; ...
     0.2117 0.0620 0.4186; 0.3167 0.0717 0.4854; 0.4147 0.1104 0.5047; ...
     0.5128 0.1482 0.5076; 0.6136 0.1818 0.4985; 0.7164 0.2150 0.4753; ...
     0.8169 0.2559 0.4365; 0.9043 0.3196 0.3881; 0.9609 0.4183 0.3596; ...
     0.9867 0.5356 0.3822; 0.9961 0.6537 0.4462; 0.9969 0.7696 0.5349; ...
     0.9924 0.8843 0.6401; 0.9871 0.9914 0.7495];
m = interp1(linspace(0, 1, size(A,1)), A, linspace(0, 1, n));
end

function [tk, tl] = bandfig_logticks(lim)
v  = [0.05 0.1 0.2 0.5 1 2 5 10 20 50 100];
v  = v(v >= lim(1)*0.999 & v <= lim(2)*1.001);
tk = log10(v);
tl = arrayfun(@(z) sprintf('%g', z), v, 'UniformOutput', false);
end

function bandfig_fig_amount(bf, it, P, tag, folder, cols)
% Figure A: amount(x) of the three bands at this cycle, with this cycle's
% caustics (ticks) and the cusps born during it (stars).
lo = P.AMT_YLIM(1);  hi = P.AMT_YLIM(2);
f  = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [40 40 1560 600]);
ax = axes('Parent', f, 'Units', 'pixels', 'Position', [80 75 1100 455]);
hold(ax, 'on');
hl = [];
for k = 1:3
    hl = [hl, plot(ax, bf.xc, max(bf.amount(it+1, :, k), lo), '-', 'Color', bf.band(k).line, 'LineWidth', 1.3)]; %#ok<AGROW>
end
C = kd3_palette();
plot(ax, [0 cols], [1 1], ':', 'Color', C.ink, 'LineWidth', 1);
tickY = lo * [1.05 1.22; 1.30 1.52; 1.62 1.90];        % one row of ticks per band
starY = hi * [0.60 0.43 0.31];
for k = 1:3
    c = bf.caus{it+1, k};
    if ~isempty(c)
        nc = size(c, 1);
        X  = [c(:,1).'; c(:,1).'; nan(1, nc)];
        Y  = repmat([tickY(k,1); tickY(k,2); NaN], 1, nc);
        plot(ax, X(:), Y(:), '-', 'Color', bf.band(k).line, 'LineWidth', 1.2);
    end
    cu = bf.cusps{k};
    cu = cu(cu(:,1) > it-1 & cu(:,1) <= it, :);
    if ~isempty(cu)
        plot(ax, cu(:,2), starY(k)*ones(size(cu,1), 1), 'p', 'LineStyle', 'none', 'MarkerSize', 13, ...
             'MarkerFaceColor', bf.band(k).rgb, 'MarkerEdgeColor', C.ink);
    end
end
hStar = plot(ax, NaN, NaN, 'p', 'LineStyle', 'none', 'MarkerSize', 12, ...
             'MarkerFaceColor', [0.65 0.65 0.65], 'MarkerEdgeColor', C.ink);
hTick = plot(ax, NaN, NaN, '|', 'LineStyle', 'none', 'MarkerSize', 12, 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2);
set(ax, 'YScale', 'log', 'XLim', [0 cols], 'YLim', [lo hi], 'Box', 'on', 'Layer', 'top', 'FontSize', 10);
xlabel(ax, 'x (px)');
ylabel(ax, 'amount in the strip (1 = as at the start)');
title(ax, sprintf('Cycle %d: amount of each band in each %d-px-wide vertical strip (1 = same as at the start)', ...
                  it, P.BIN), 'FontSize', 12);
lg = legend(ax, [hl hStar hTick], {'line: amount of the red band', 'line: amount of the green band', ...
            'line: amount of the blue band', 'star: cusp born this cycle (band colour)', ...
            'tick: caustic, band seen edge-on (band colour)'}, 'Location', 'northeast');
set(lg, 'Units', 'pixels', 'Position', [1190 330 360 140], 'FontSize', 9);
text(ax, 1.012, 0.0, sprintf('%s kicks', tag), 'Units', 'normalized', 'FontSize', 9, ...
     'Color', [0.35 0.35 0.35], 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
bandfig_save(f, folder, sprintf('bands_amount_%s_cycle%03d.png', tag, it), P.DPI_CYCLE);
end

function bandfig_fig_band(bf, k, it, pic0, Y0, Sf, Mf, SP, cmapS, P, tag, folder)
% Figure B: one band at one cycle. Top: the exact picture with the stretch
% overlay of fig 4000, this band in full colour, the other two faded, its
% piled-up material cyan, its caustics and new cusps marked. Bottom: its
% amount(x) on the same x axis.
[H, W, ~] = size(pic0);
lo  = P.AMT_YLIM(1);  hi = P.AMT_YLIM(2);
amt = bf.amount(it+1, :, k);
pile = amt >= P.PILE_THR;
dip  = amt <= P.DIP_THR;
name = bf.band(k).name;

% ---- which band each pixel's material started in (exact pullback) ----
yy = Y0 + 1;                                            % 1-based start row
own = false(H, W);  others = false(H, W);
for q = 1:3
    r = bf.band(q).rows;
    inq = yy >= r(1) - 0.5 & yy <= r(2) + 0.5;
    if q == k, own = inq; else, others = others | inq; end
end
colBin = min(floor((0:W-1) / P.BIN) + 1, bf.nb);
cyanM  = bsxfun(@and, own, pile(colBin));               % this band, over a branch strip
pic = pic0;
cyan = [0 1 1];
for c = 1:3
    Pc = pic(:,:,c);
    Pc(others) = 1 - P.FADE*(1 - Pc(others));
    Pc(cyanM)  = cyan(c);
    pic(:,:,c) = Pc;
end
clear own others cyanM yy
if ~isempty(Sf)
    % the stretch overlay of fig 4000: cmap_blue_yellow on log S over
    % [1, S_CLIP_MAX], at opacity FIELD_ALPHA where S was measured, plus the
    % white S = S_THR contour. The blend is done here, on the picture, rather
    % than with an AlphaData layer, so the figure is the same in every
    % renderer (Octave's printer ignores image AlphaData).
    nC = size(cmapS, 1);
    u  = log(max(double(Sf), 1)) / log(SP.S_CLIP_MAX);
    ci = min(nC, floor(min(max(u, 0), 1) * nC) + 1);
    ci(~isfinite(ci)) = 1;
    al = SP.FIELD_ALPHA * double(Mf & isfinite(Sf));
    for c = 1:3
        pic(:,:,c) = (1 - al).*pic(:,:,c) + al.*reshape(cmapS(ci, c), H, W);
    end
    clear u ci al
end

f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [20 20 1320 1490]);
axT = axes('Parent', f, 'Units', 'pixels', 'Position', [90 545 860 860]);
image('Parent', axT, 'XData', [0 W-1], 'YData', [0 H-1], 'CData', pic);
hold(axT, 'on');
set(axT, 'YDir', 'reverse', 'DataAspectRatio', [1 1 1], 'XLim', [-0.5 W-0.5], 'YLim', [-0.5 H-0.5], ...
    'Layer', 'top', 'FontSize', 10);
if ~isempty(Sf)
    C = kd3_palette();
    contour(axT, 0:W-1, 0:H-1, double(Sf), [SP.S_THR SP.S_THR], 'LineColor', C.orange, 'LineWidth', 1.5);
    % colour bar of the overlay, drawn as its own small axes
    axC = axes('Parent', f, 'Units', 'pixels', 'Position', [965 545 18 860]);
    image('Parent', axC, 'XData', [0 1], 'YData', [0 log10(SP.S_CLIP_MAX)], ...
          'CData', reshape(cmapS, [], 1, 3));
    sv = [1 1.5 2 3 5 10 15 20 50];  sv = sv(sv <= SP.S_CLIP_MAX);
    set(axC, 'YDir', 'normal', 'XTick', [], 'YAxisLocation', 'right', 'XLim', [0 1], ...
        'YLim', [0 log10(SP.S_CLIP_MAX)], 'YTick', log10(sv), ...
        'YTickLabel', arrayfun(@(z) sprintf('%g', z), sv, 'UniformOutput', false), 'FontSize', 9);
    ylabel(axC, sprintf('stretch S, shown at %g%% opacity (log scale); white line: S = %g', ...
                        100*SP.FIELD_ALPHA, SP.S_THR));
end
bandfig_strips(axT, bf.xc, P.BIN, pile, [0.55 1 1], 0.20, [-0.5 H-0.5]);
bandfig_strips(axT, bf.xc, P.BIN, dip,  [1 0.70 0.35], 0.20, [-0.5 H-0.5]);
c = bf.caus{it+1, k};
if ~isempty(c)
    plot(axT, c(:,1), c(:,2), 'o', 'LineStyle', 'none', 'MarkerSize', 6, 'MarkerEdgeColor', kd3_pal('ink'), ...
         'MarkerFaceColor', 'none', 'LineWidth', 1.0);
end
cu = bf.cusps{k};
cu = cu(cu(:,1) > it-1 & cu(:,1) <= it, :);
if ~isempty(cu)
    plot(axT, cu(:,2), cu(:,3), 'p', 'LineStyle', 'none', 'MarkerSize', 17, ...
         'MarkerFaceColor', [1 0.92 0], 'MarkerEdgeColor', kd3_pal('ink'), 'LineWidth', 1.1);
end
xlabel(axT, 'x (px)');  ylabel(axT, 'y (px)');
title(axT, {sprintf('Cycle %d, %s band: the band''s material, where it piles up (cyan),', it, name), ...
            'and where it folds (circles = caustics, stars = cusps)'}, 'FontSize', 12);

% ---- bottom: amount(x) of this band ----
axB = axes('Parent', f, 'Units', 'pixels', 'Position', [90 75 860 370]);
hold(axB, 'on');
hP = bandfig_strips(axB, bf.xc, P.BIN, pile, [0.55 1 1], 0.45, [lo hi]);
hD = bandfig_strips(axB, bf.xc, P.BIN, dip,  [1 0.70 0.35], 0.45, [lo hi]);
hA = plot(axB, bf.xc, max(amt, lo), '-', 'Color', bf.band(k).line, 'LineWidth', 1.4);
C = kd3_palette();
hT = plot(axB, [-0.5 W-0.5], P.PILE_THR*[1 1], '--', 'Color', C.ink, 'LineWidth', 1);
plot(axB, [-0.5 W-0.5], [1 1], ':', 'Color', C.ink, 'LineWidth', 1);
set(axB, 'YScale', 'log', 'XLim', [-0.5 W-0.5], 'YLim', [lo hi], 'Box', 'on', 'Layer', 'top', 'FontSize', 10);
% "upright here" over the tallest peaks, "flat and thin here" over the deepest dip
pk = find(amt >= P.PILE_THR & amt >= [amt(end) amt(1:end-1)] & amt >= [amt(2:end) amt(1)]);
[~, o] = sort(amt(pk), 'descend');  pk = pk(o);
keep = [];
for j = pk
    if numel(keep) >= 3, break; end
    if all(abs(bf.xc(j) - bf.xc(keep)) > 80), keep(end+1) = j; end %#ok<AGROW>
end
for j = keep
    text(axB, bf.xc(j), amt(j)*1.35, 'upright here', 'FontSize', 8, 'FontWeight', 'bold', ...
         'HorizontalAlignment', bandfig_halign(bf.xc(j), W), 'VerticalAlignment', 'bottom');
end
[mn, jd] = min(amt);
if mn < 1
    text(axB, bf.xc(jd), max(mn, lo)*2.8, 'flat and thin here', 'FontSize', 8, 'FontWeight', 'bold', ...
         'HorizontalAlignment', bandfig_halign(bf.xc(jd), W), 'VerticalAlignment', 'bottom');
end
xlabel(axB, 'x (px)');
ylabel(axB, sprintf('amount of the %s band in each %d-px strip', name, P.BIN));
hC = plot(axB, NaN, NaN, 'o', 'LineStyle', 'none', 'MarkerSize', 6, 'MarkerEdgeColor', C.ink, 'MarkerFaceColor', 'none');
hS2 = plot(axB, NaN, NaN, 'p', 'LineStyle', 'none', 'MarkerSize', 12, 'MarkerFaceColor', [1 0.92 0], 'MarkerEdgeColor', C.ink);
hh = [hA, hT];
ll = {sprintf('amount of the %s band (1 = as at the start)', name), ...
      sprintf('branch threshold (amount = %g)', P.PILE_THR)};
if ~isempty(hP), hh = [hh, hP]; ll{end+1} = sprintf('piles up here (amount >= %g)', P.PILE_THR); end
if ~isempty(hD), hh = [hh, hD]; ll{end+1} = sprintf('deepest dips (amount <= %g)', P.DIP_THR); end
hh = [hh, hC, hS2];
ll = [ll, {'caustic: the band is vertical here', 'cusp: a fold is born here this cycle'}];
lg = legend(axB, hh, ll, 'Location', 'northeast');
set(lg, 'Units', 'pixels', 'Position', [962 240 350 190], 'FontSize', 9);
text(axB, 1.012, 0.0, sprintf('%s kicks', tag), 'Units', 'normalized', 'FontSize', 9, ...
     'Color', [0.35 0.35 0.35], 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
bandfig_save(f, folder, sprintf('band_%s_%s_cycle%03d.png', name, tag, it), P.DPI_CYCLE);
end

function a = bandfig_halign(x, W)
if x < 0.08*W, a = 'left'; elseif x > 0.92*W, a = 'right'; else, a = 'center'; end
end

function bandfig_fig_stacked(bf, A, P, tag, folder, lowOnly, thr)
% Figure C: amount(x, N) of each band, every cycle stacked, cycle 0 at the bottom.
C = size(A, 1) - 1;
clim = P.MAP_CLIM;
[tk, tl] = bandfig_logticks(clim);
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [10 10 1900 980]);
for k = 1:3
    ax = axes('Parent', f, 'Units', 'pixels', 'Position', [70 + (k-1)*620, 90, 500, 760]);
    imagesc(ax, bf.xc, 0:C, log10(max(A(:,:,k), clim(1))));
    set(ax, 'YDir', 'normal', 'FontSize', 10);
    colormap(ax, bandfig_cmap_bw(bf.band(k).rgb, 256));
    caxis(ax, log10(clim));
    cb = colorbar(ax);
    bandfig_cbar(cb, tk, tl, 'amount in the strip (1 = as at the start)');
    xlabel(ax, 'x (px)');  ylabel(ax, 'cycle');
    nm = bf.band(k).name;  nm(1) = upper(nm(1));
    title(ax, sprintf('%s band, every cycle stacked', nm), 'FontSize', 12);
end
if lowOnly
    rule_txt_ = sprintf('S <= %g', thr);
    if isfield(P, 'S_RULE_TXT'), rule_txt_ = P.S_RULE_TXT; end
    bandfig_suptitle(f, sprintf(['%s kicks: amount of each band in each %d-px strip, every cycle stacked ' ...
                     '(cycle 0 at the bottom) - only the low-stretch material (%s)'], tag, P.BIN, rule_txt_));
    fn = sprintf('bands_stacked_low_stretch_%s_cycles000-%03d.png', tag, C);
else
    bandfig_suptitle(f, sprintf(['%s kicks: amount of each band in each %d-px strip, every cycle stacked ' ...
                     '(cycle 0 at the bottom; 1 = as at the start)'], tag, P.BIN));
    fn = sprintf('bands_stacked_%s_cycles000-%03d.png', tag, C);
end
bandfig_save(f, folder, fn, P.DPI_SUMMARY);
end

function [list, lab] = bandfig_branches(A, thr, minLife, xc, tt, cols)
% Branches of a fine-time map A [time, strip]: connected regions
% (8-connectivity, x periodic) where A >= thr, lasting at least minLife cycles.
% list = [id, start time, end time, start x, peak amount], sorted by start;
% lab = the same regions labelled by id.
[T, nb] = size(A);
CC = get_CC_full(A >= thr, 8);
n  = numel(CC);
lab0 = zeros(T, nb);
for j = 1:n, lab0(CC{j}) = j; end
% join regions that touch across x = 0 (8-connectivity)
par = 1:n;
for t = 1:T
    l1 = lab0(t, nb);
    if l1 == 0, continue; end
    for t2 = max(1, t-1):min(T, t+1)
        l2 = lab0(t2, 1);
        if l2 == 0, continue; end
        r1 = l1;  while par(r1) ~= r1, r1 = par(r1); end
        r2 = l2;  while par(r2) ~= r2, r2 = par(r2); end
        if r1 ~= r2, par(max(r1, r2)) = min(r1, r2); end
    end
end
root = zeros(1, n);
for j = 1:n
    r = j;  while par(r) ~= r, r = par(r); end
    root(j) = r;
end
rows_ = zeros(0, 5);  pix = {};
for r = unique(root)
    idx = vertcat(CC{root == r});
    [ti, xi] = ind2sub([T nb], idx);
    t0 = min(ti);  t1 = max(ti);
    life = tt(t1) - tt(t0);
    if life < minLife, continue; end
    ang = 2*pi*xc(xi(ti == t0)) / cols;             % start x: circular mean
    xs  = mod(atan2(mean(sin(ang)), mean(cos(ang))) * cols / (2*pi), cols);
    rows_(end+1, :) = [0, tt(t0), tt(t1), xs, max(A(idx))]; %#ok<AGROW>
    pix{end+1} = idx; %#ok<AGROW>
end
[~, o] = sort(rows_(:,2));
list = rows_(o, :);
list(:,1) = (1:size(list,1)).';
lab = zeros(T, nb);
for j = 1:numel(o), lab(pix{o(j)}) = j; end
end

function s = bandfig_branch_summary(list)
if isempty(list)
    s = [0 NaN NaN];
else
    life = list(:,3) - list(:,2);
    s = [size(list,1), median(life), max(life)];
end
end

function bandfig_draw_branch_map(ax, fine, xc, tt, list, lab, cu, clim, cmap)
imagesc(ax, xc, tt, log10(max(double(fine), clim(1))));
set(ax, 'YDir', 'normal', 'FontSize', 10);
colormap(ax, cmap);  caxis(ax, log10(clim));
hold(ax, 'on');
if any(lab(:) > 0)
    contour(ax, xc, tt, double(lab > 0), [0.5 0.5], '-', 'LineColor', kd3_outline_color(), 'LineWidth', 0.9);
end
for j = 1:size(list, 1)
    text(ax, list(j,4), list(j,2), sprintf('%d', list(j,1)), 'Color', kd3_outline_color(), 'FontSize', 7, ...
         'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
end
if ~isempty(cu)
    plot(ax, cu(:,2), cu(:,1), 'p', 'LineStyle', 'none', 'MarkerSize', 6, ...
         'MarkerFaceColor', [1 0.92 0], 'MarkerEdgeColor', kd3_pal('ink'), 'LineWidth', 0.3);
end
set(ax, 'XLim', [0 xc(end) + (xc(2) - xc(1))/2], 'YLim', [0 tt(end)]);
xlabel(ax, 'x (px)');  ylabel(ax, 'time (cycles)');
end

function bandfig_fig_branches(bf, brList, brLab, P, BR, tag, folder, tt)
% Figure D: the fine-time maps with branches outlined and numbered, the cusps
% as stars, and under each map the start cycle and lifetime of every branch.
C = bf.C;
clim = P.MAP_CLIM;
[tk, tl] = bandfig_logticks(clim);
mag = kd3_brightmap(256);
PAL = kd3_palette();  [~, oWord] = kd3_outline_color();
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [10 10 1900 1460]);
for k = 1:3
    nm = bf.band(k).name;  nm(1) = upper(nm(1));
    axM = axes('Parent', f, 'Units', 'pixels', 'Position', [70 + (k-1)*620, 480, 500, 840]);
    bandfig_draw_branch_map(axM, bf.fine(:,:,k), bf.xc, tt, brList{k}, brLab{k}, bf.cusps{k}, clim, mag);
    cb = colorbar(axM);
    bandfig_cbar(cb, tk, tl, 'amount in the strip (1 = as at the start)');
    title(axM, sprintf('%s band: %d in-between moments per cycle', nm, P.NSUB), 'FontSize', 12);
    axS = axes('Parent', f, 'Units', 'pixels', 'Position', [70 + (k-1)*620, 70, 500, 320]);
    L = brList{k};
    s = bandfig_branch_summary(L);
    if ~isempty(L)
        scatter(axS, L(:,2), L(:,3) - L(:,2), 40, log10(L(:,5)), 'filled', 'MarkerEdgeColor', PAL.ink);
        colormap(axS, mag);
        caxis(axS, log10([BR.THR max(BR.THR*1.01, max(L(:,5)))]));
        cb2 = colorbar(axS);
        [tk2, tl2] = bandfig_logticks([BR.THR max(L(:,5))]);
        bandfig_cbar(cb2, tk2, tl2, 'peak amount');
    end
    set(axS, 'XLim', [0 C], 'Box', 'on', 'FontSize', 10);
    grid(axS, 'on');
    xlabel(axS, 'start (cycle)');  ylabel(axS, 'lifetime (cycles)');
    title(axS, sprintf('%d branches, median lifetime %.1f, longest %.1f cycles', s(1), s(2), s(3)), 'FontSize', 11);
end
bandfig_suptitle(f, sprintf(['%s kicks: branches (%s outline, numbered: amount >= %g for at least %g cycle) ' ...
                 'and cusps (yellow stars), cycles 0-%d'], tag, oWord, BR.THR, BR.MINLIFE, C));
bandfig_save(f, folder, sprintf('branches_and_cusps_%s_cycles000-%03d.png', tag, C), P.DPI_SUMMARY);
end

function bandfig_fig_compare(bf, P, BR, tag, folder, mode, cols)
% Figure D, second part: the same map for each band in annealed and in
% quenched side by side, when both are available (this run, or the other
% mode's saved full_cycle_data_<mode>.mat).
modes = {'annealed', 'quenched'};
mp = cell(1, 2);
for m = 1:2
    if strcmp(modes{m}, mode)
        mp{m} = struct('fine', bf.fine, 'xc', bf.xc, 'NSUB', P.NSUB, 'cusps', {bf.cusps});
    else
        sfx_ = '';  if isfield(P, 'FILE_SFX'), sfx_ = P.FILE_SFX; end
        fn = ['full_cycle_data_' modes{m} sfx_ '.mat'];
        if exist(fn, 'file') == 2
            try
                t_ = load(fn, 'bandfig_maps');
                if isfield(t_, 'bandfig_maps'), mp{m} = t_.bandfig_maps; end
            catch
            end
        end
    end
end
if isempty(mp{1}) || isempty(mp{2}), return; end
clim = P.MAP_CLIM;
[tk, tl] = bandfig_logticks(clim);
mag = kd3_brightmap(256);  [~, oWord] = kd3_outline_color();
for k = 1:3
    nm = bf.band(k).name;  nmU = nm;  nmU(1) = upper(nmU(1));
    f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [10 10 1300 1040]);
    s = zeros(2, 3);  Cm = zeros(1, 2);
    for m = 1:2
        A  = double(mp{m}.fine(:,:,k));
        tt = (0:size(A,1)-1).' / mp{m}.NSUB;
        Cm(m) = round(tt(end));
        [L, lab] = bandfig_branches(A, BR.THR, BR.MINLIFE, mp{m}.xc, tt, cols);
        s(m,:) = bandfig_branch_summary(L);
        ax = axes('Parent', f, 'Units', 'pixels', 'Position', [70 + (m-1)*630, 80, 520, 820]);
        bandfig_draw_branch_map(ax, A, mp{m}.xc, tt, L, lab, mp{m}.cusps{k}, clim, mag);
        cb = colorbar(ax);
        bandfig_cbar(cb, tk, tl, 'amount in the strip (1 = as at the start)');
        title(ax, sprintf('%s: %d branches, median lifetime %.1f, longest %.1f cycles', ...
                          modes{m}, s(m,1), s(m,2), s(m,3)), 'FontSize', 11);
    end
    bandfig_suptitle(f, sprintf('%s band, annealed vs quenched kicks: branches (%s, amount >= %g) and cusps (yellow stars)', ...
                     nmU, oWord, BR.THR));
    bandfig_save(f, folder, sprintf('branches_annealed_vs_quenched_%s_%s_cycles000-%03d.png', nm, tag, max(Cm)), ...
                 P.DPI_SUMMARY);
end
end

function res = bandfig_checks(bf, brSum, BR, mode, seed, rows, cols, dp1, Tau)
% STEP 8 checks. PASS/FAIL lines; the reference values are for the annealed,
% seed 0, 1920 x 1920 run, so those lines are skipped for any other run.
res = struct('name', {}, 'pass', {}, 'detail', {});
C  = bf.C;
xc = bf.xc;
ref = strcmp(mode, 'annealed') && seed == 0 && rows == 1920 && cols == 1920;
fprintf('\n==================== BANDFIG checks (%s, seed %d, %dx%d, %d cycles) ====================\n', ...
        mode, seed, rows, cols, C);
fprintf('bands found: red rows %d-%d, green %d-%d, blue %d-%d (expected about 820-866, 960-1007, 1100-1147)\n', ...
        bf.band(1).rows, bf.band(2).rows, bf.band(3).rows);

% 1: amount averages to 1 at every cycle, every band
err = 0;
for k = 1:3, err = max(err, max(abs(mean(bf.amount(:,:,k), 2) - 1))); end
res = bandfig_report(res, 'amount(x) averages to 1 within 1e-3 at every cycle, every band', err < 1e-3, ...
                     sprintf('largest |mean - 1| = %.2e', err));

% 2: red band, cycle 3: peaks of about 4 near x = 160, 720, 1530; a dip of about 0.2 near 1130
if ref && C >= 3
    a3 = bf.amount(4, :, 1);
    for x0 = [160 720 1530]
        w = abs(xc - x0) <= 40;  xw = xc(w);  [v, j] = max(a3(w));
        res = bandfig_report(res, sprintf('red band, cycle 3: peak of about 4 near x = %d', x0), ...
                             v >= 3.2 && v <= 4.8 && abs(xw(j) - x0) <= 25, ...
                             sprintf('max %.2f at x = %.0f', v, xw(j)));
    end
    w = abs(xc - 1130) <= 40;  xw = xc(w);  [v, j] = min(a3(w));
    res = bandfig_report(res, 'red band, cycle 3: dip of about 0.2 near x = 1130', ...
                         v >= 0.1 && v <= 0.3 && abs(xw(j) - 1130) <= 25, sprintf('min %.2f at x = %.0f', v, xw(j)));
else
    fprintf('  SKIP  red band cycle-3 peaks/dip (reference values are for annealed, seed 0, 1920 frame, >= 3 cycles)\n');
end

% 3: red band: a cusp at x = 765 +- 10 px, time 2.44 +- 0.02 cycles
if ref && C >= 3
    cu = bf.cusps{1};
    hit = abs(cu(:,2) - 765) <= 10 & abs(cu(:,1) - 2.44) <= 0.02;
    [~, j] = min(abs(cu(:,2) - 765)/10 + abs(cu(:,1) - 2.44)/0.02);
    if isempty(j), dt = 'no cusps at all'; else, dt = sprintf('nearest: x = %.1f, time %.3f', cu(j,2), cu(j,1)); end
    res = bandfig_report(res, 'red band: a cusp at x = 765 +- 10 px, time 2.44 +- 0.02 cycles', any(hit), dt);
else
    fprintf('  SKIP  red band cusp at x = 765, t = 2.44 (reference run only)\n');
end

% 4: green band, cycle 3: amount about 1.7 near x = 262, and no caustic in 220-290 on any row
if ref && C >= 3
    g3 = bf.amount(4, :, 2);
    w = abs(xc - 262) <= 15;  xw = xc(w);  [v, j] = max(g3(w));
    res = bandfig_report(res, 'green band, cycle 3: amount about 1.7 near x = 262', v >= 1.5 && v <= 1.9, ...
                         sprintf('max %.2f at x = %.0f', v, xw(j)));
    xr = bf.rowcaus{4, 2};  xl = bf.caus{4, 2};
    nr = nnz(xr >= 220 & xr <= 290);  nl = 0;
    if ~isempty(xl), nl = nnz(xl(:,1) >= 220 & xl(:,1) <= 290); end
    res = bandfig_report(res, 'green band, cycle 3: no caustic within x = 220-290 on any row of the band', ...
                         nr == 0 && nl == 0, sprintf('%d on the %d material rows, %d on the centre line', ...
                         nr, diff(bf.band(2).rows) + 1, nl));
else
    fprintf('  SKIP  green band cycle-3 checks (reference run only)\n');
end

% 5: no caustics anywhere at cycle 1
if C >= 1
    n1 = 0;
    for k = 1:3, n1 = n1 + numel(bf.rowcaus{2, k}) + size(bf.caus{2, k}, 1); end
    amin = 1 + Tau * min(diff([dp1(:); dp1(1)]));     % a after one cycle, over the whole plane
    res = bandfig_report(res, 'no caustics anywhere at cycle 1', n1 == 0, ...
                         sprintf(['%d on all band rows and centre lines; after one cycle a = 1 + Tau*f''(x0) ' ...
                                  '>= %.3f everywhere in the plane'], n1, amin));
end

% 6: branch statistics (reported, not pass/fail)
fprintf('Branch statistics (fine-time maps, %d moments per cycle, MINLIFE %g cycle):\n', ...
        round((size(bf.fine, 1) - 1) / max(C, 1)), BR.MINLIFE);
fprintf('    threshold   band    branches   median lifetime   longest\n');
for i = 1:numel(BR.THR_LIST)
    for k = 1:3
        s = brSum(i, k, :);
        fprintf('    %6.2f     %-6s  %6d      %8.2f         %8.2f\n', BR.THR_LIST(i), bf.band(k).name, s(1), s(2), s(3));
    end
end
iMain = find(abs(BR.THR_LIST - 2) < 1e-12, 1);
if ~isempty(iMain)
    s = squeeze(brSum(iMain, 1, :));
    switch mode
        case 'annealed', ex = 'roughly 29 branches, median about 2 cycles';
        case 'quenched', ex = 'roughly 25 branches, median about 4 cycles';
        otherwise,       ex = 'no reference values';
    end
    fprintf(['  REPORT red band (threshold 2, MINLIFE %g, cycles 0-%d): %d branches, median lifetime %.2f cycles\n' ...
             '         [reference: %s, from branches.py: cycles 0-40, material every 2 px in y, x not wrapped]\n'], ...
            BR.MINLIFE, C, s(1), s(2), ex);
end
nP = nnz([res.pass]);  nF = numel(res) - nP;
fprintf('BANDFIG checks: %d passed, %d failed.\n', nP, nF);
if nF > 0
    warning('BANDFIG: %d check(s) FAILED -- see the lines marked FAIL above.', nF);
end
end

function res = bandfig_report(res, name, pass, detail)
if pass, tag = 'PASS'; else, tag = 'FAIL'; end
fprintf('  %s  %s  (%s)\n', tag, name, detail);
res(end+1) = struct('name', name, 'pass', logical(pass), 'detail', detail);
end

function out = bandfig_finish(bf, P, BR, tag, folder, mode, seed, rows, cols, dp1, Tau, thr)
% After the run: figures C and D, the branch statistics, the STEP 8 checks,
% and what goes into the .mat file.
C  = bf.C;
tt = (0:C*P.NSUB).' / P.NSUB;                    % time of each row of the fine-time maps, cycles

% ---- figure C: every cycle stacked; then only the low-stretch material ----
bandfig_fig_stacked(bf, bf.amount,     P, tag, folder, false, thr);
bandfig_fig_stacked(bf, bf.amount_low, P, tag, folder, true,  thr);

% ---- branches, at every threshold in BRANCH.THR_LIST and at BRANCH.THR ----
nT = numel(BR.THR_LIST);
brAll = cell(nT, 3);  brSum = nan(nT, 3, 3);     % brSum: [threshold, band, (count, median, longest)]
for i = 1:nT
    for k = 1:3
        brAll{i,k} = bandfig_branches(double(bf.fine(:,:,k)), BR.THR_LIST(i), BR.MINLIFE, bf.xc, tt, cols);
        brSum(i,k,:) = reshape(bandfig_branch_summary(brAll{i,k}), 1, 1, 3);
    end
end
brList = cell(1, 3);  brLab = cell(1, 3);
for k = 1:3
    [brList{k}, brLab{k}] = bandfig_branches(double(bf.fine(:,:,k)), BR.THR, BR.MINLIFE, bf.xc, tt, cols);
end

% ---- figure D, and the annealed / quenched comparison when both exist ----
bandfig_fig_branches(bf, brList, brLab, P, BR, tag, folder, tt);
bandfig_fig_compare(bf, P, BR, tag, folder, mode, cols);

% ---- STEP 8 checks ----
chk = bandfig_checks(bf, brSum, BR, mode, seed, rows, cols, dp1, Tau);

% ---- STEP 9: what is saved ----
s = struct();
s.settings        = P;              % BANDFIG
s.branch_settings = BR;             % BRANCH (THR, MINLIFE, THR_LIST; FRAC belongs to Part 1C)
s.MODE_TAG        = tag;
s.mode            = mode;
s.seed            = seed;
s.band            = bf.band;        % name, colour, rows (1-based image rows), yc (centre line, 0-based y)
s.x_strip_centres = bf.xc;          % px, x of the dynamics (0-based)
s.amount          = bf.amount;      % [cycle+1, strip, band]
s.amount_low      = bf.amount_low;  % the same, only material with S <= S_THR
s.caustics        = bf.caus;        % {cycle+1, band}: [x y launch_x] on the centre line
s.cusps           = bf.cusps;       % {band}: [time x y launch_x]; time in cycles, (N-1)+t
s.row_caustics_early = bf.rowcaus(1:min(C, P.ROWCAUS_UPTO)+1, :);   % x on every material row
s.branches        = brList;         % {band}: [id, start time, end time, start x, peak amount] at BRANCH.THR
s.branches_by_thr = brAll;          % {threshold, band}, thresholds BRANCH.THR_LIST
s.branch_summary  = brSum;          % [threshold, band, (count, median lifetime, longest)]
s.fine_time       = tt;             % time of each row of the fine-time maps (maps in bandfig_maps)
s.checks          = chk;
out.save = s;
m = struct();
m.fine  = bf.fine;                  % [time, strip, band], single
m.xc    = bf.xc;
m.NSUB  = P.NSUB;
m.cusps = bf.cusps;
m.mode  = mode;
m.band  = bf.band;
out.maps = m;
end

% ==================== STAGE 2: local functions (stage2_* and s2_*) ====================
% Does the past matter, low stretch without the number 2, orientation, two
% new plots. Everything here only READS the run: it re-draws each seed's kicks
% from MATLAB's own stream (the same draws, in the same order, as the cycle
% loop: kick, then the dot-lattice jitter), checks that those equal this run's
% own kicks, and restores the random-number state when it is done.

function s2out = stage2_run_all(P, mode, tag, runSeed, dpRun, img0, bf, cf_x, K, K_STD, Tau, row0, ...
                                rows, cols, SP, cmapS, dotsOn, lc, resDir)
rngRun = rng;                                     % restored at the end
tAll = tic;
nJit = 0;
if dotsOn
    nJit = numel(floor(SP.PITCH_YX(1)/2):SP.PITCH_YX(1):(rows-1)) * ...
           numel(floor(SP.PITCH_YX(2)/2):SP.PITCH_YX(2):(cols-1));
end
C = P.CYCLES;
folder = fullfile(pwd, P.FOLDER, tag);
allf   = fullfile(pwd, P.FOLDER, 'all_modes');
if ~isfolder(folder), mkdir(folder); end
if ~isfolder(allf), mkdir(allf); end
tm = cell(0, 2);
chk = struct('name', {}, 'pass', {}, 'detail', {});
res = cell(1, numel(P.SEEDS));
R0 = [];
fprintf('\n==================== STAGE 2: %s, seeds %s, %d cycles ====================\n', ...
        mode, mat2str(P.SEEDS), C);
for si = 1:numel(P.SEEDS)
    sd = P.SEEDS(si);
    fprintf('-- seed %d\n', sd);
    t0 = tic;
    kk = s2_kicks(mode, sd, max(C, 15), K, cf_x, K_STD, Tau, cols, nJit);
    tm = s2_tadd(tm, 're-draw the kicks', toc(t0));
    if sd == runSeed
        nov = min(numel(dpRun), numel(kk));
        dmax = 0;
        for i = 1:nov, dmax = max(dmax, max(abs(kk{i}(:) - dpRun{i}(:)))); end
        chk = s2_report(chk, sprintf('re-drawn kicks equal this run''s own (seed %d, cycles 1-%d)', sd, nov), ...
                        dmax == 0, sprintf('max |diff| = %g', dmax));
    end
    t0 = tic;  R = s2_engine(kk(1:C), C, P, bf, Tau, row0, rows, cols);
    tm = s2_tadd(tm, 'run (tracers, bands, exact centre lines)', toc(t0));
    o = struct('seed', sd);
    t0 = tic;  o.p1a = s2_part1a(kk(1:15), P, bf, Tau, row0, rows, cols);
    tm = s2_tadd(tm, '1A checkpoint 10 + resume 5 vs 15 straight', toc(t0));
    t0 = tic;  o.p1b = s2_part1b(R, P, rows);                tm = s2_tadd(tm, '1B memory test', toc(t0));
    t0 = tic;  o.p1c = s2_part1c(kk, mode, C, P, Tau, row0, rows, cols);
    tm = s2_tadd(tm, '1C start cycle (annealed, every pixel)', toc(t0));
    t0 = tic;  o.p1d = struct('main', s2_headline(R.rec.S_T), 'shifted', s2_headline(R.rec.S_T2));
    tm = s2_tadd(tm, '1D headline numbers, shifted grid', toc(t0));
    t0 = tic;  o.p2a = s2_part2a(R, P);                      tm = s2_tadd(tm, '2A P(S <= s) for 40 thresholds', toc(t0));
    t0 = tic;  o.p2b = s2_part2b(R, P);                      tm = s2_tadd(tm, '2B quantiles, persistence, branch link', toc(t0));
    t0 = tic;  o.p3a = s2_part3a(R);                         tm = s2_tadd(tm, '3A orientation checks against svd', toc(t0));
    t0 = tic;  o.p3b = s2_part3b(R);                         tm = s2_tadd(tm, '3B brightness vs S and orientation', toc(t0));
    t0 = tic;  o.p3c = s2_part3c(R);                         tm = s2_tadd(tm, '3C re-entry vs orientation', toc(t0));
    t0 = tic;  o.p4a = s2_part4a(R);                         tm = s2_tadd(tm, '4A stretch kick by kick', toc(t0));
    s5 = median(o.p2b.sq(min(11, end):end, 2));
    t0 = tic;  o.p4b = s2_part4b(R, P, s5, cols);            tm = s2_tadd(tm, '4B cusps on the exact centre lines', toc(t0));
    t0 = tic;  o.p2c = s2_part2c(o.p4b, o.p2b.sq, lc, cols, bf);  tm = s2_tadd(tm, '2C the S* hypothesis', toc(t0));
    o.P1 = o.p2a.P(2, :);
    if si == 1 && strcmp(mode, 'annealed')
        t0 = tic;  o.fresh = s2_fresh_diag(R, kk, P, K, cf_x, Tau, row0, rows);
        tm = s2_tadd(tm, 'diagnostic: next step over fresh kicks', toc(t0));
    end
    % P(S <= s) at cycle 1 in the other of annealed / quenched (same first kick)
    if any(strcmp(mode, {'annealed', 'quenched'}))
        other = 'quenched';  if strcmp(mode, 'quenched'), other = 'annealed'; end
        k1 = s2_kicks(other, sd, 1, K, cf_x, K_STD, Tau, cols, nJit);
        T1 = s2_tracers(P.TRACER_STEP, 0, rows, cols);
        T1 = bandfig_map_step(T1, k1{1}(:), numel(k1{1}), Tau, row0);
        S1 = an_sigma(T1.a, T1.b, T1.c, T1.d);
        P1o = mean(S1 <= P.S_GRID, 1);
        chk = s2_report(chk, sprintf('P(S <= s) at cycle 1 identical in %s and %s, seed %d', mode, other, sd), ...
                        isequal(P1o, o.P1), sprintf('max |diff| = %g', max(abs(P1o - o.P1))));
    end
    am = R.rec.amount;  fm = R.rec.fine;
    e1 = abs(mean(am, 3) - 1);  e2 = abs(mean(fm, 3) - 1);  worst = max([e1(:); e2(:)]);
    chk = s2_report(chk, sprintf('band amounts average to 1 at every cycle and moment, seed %d', sd), ...
                    worst < 1e-9, sprintf('max |mean - 1| = %.1e', worst));
    d = o.p1a.diffs;  w_ = max(struct2array_(d));
    chk = s2_report(chk, sprintf('stage-2 resume bit-identical, seed %d (10 + 5 == 15)', sd), w_ == 0, ...
                    sprintf('max |diff| = %g over positions, M, S, band amounts, fine maps, cusps', w_));
    a3 = o.p3a;
    chk = s2_report(chk, sprintf('angles vs svd and the identity for a, seed %d', sd), ...
                    a3.err_u < 1e-8 && a3.err_v < 1e-8 && a3.ident < 1e-10, ...
                    sprintf('max angle error u1 %.1e, v1 %.1e rad; identity %.1e relative to S; %d parcels', ...
                            a3.err_u, a3.err_v, a3.ident, a3.n));
    res{si} = o;
    if si == 1, R0 = R; end
    clear R kk
end
% ---- checks over seeds ----
if strcmp(mode, 'annealed')
    rr = zeros(size(res{1}.p1b.rr, 1), 3);
    for si = 1:numel(res), rr = rr + res{si}.p1b.rr(:, :, 2) / numel(res); end
    Ns = res{1}.p1b.N;  det = '';
    for i = 1:numel(Ns), det = [det sprintf('cycle %d: %.3f %.3f %.3f; ', Ns(i), rr(i, :))]; end %#ok<AGROW>
    chk = s2_report(chk, 'annealed memory ratio within 1 +- 0.05 once orientation is included', ...
                    max(abs(rr(:) - 1)) <= 0.05, ['risk ratios, 3 history groups, S + orientation: ' det]);
    j8 = find(res{1}.p3c.N == 8, 1);
    if ~isempty(j8)
        Pu = zeros(1, 6);  nu = zeros(1, 6);
        for si = 1:numel(res), Pu = Pu + res{si}.p3c.p_unsigned(j8, :) / numel(res); nu = nu + res{si}.p3c.n_unsigned(j8, :); end
        se = sqrt(Pu .* (1 - Pu) ./ max(nu, 1));
        chk = s2_report(chk, 're-entry vs orientation near the random-matrix reference (annealed, cycle 8)', ...
                        all(abs(Pu - P.REENTRY_REF) <= max(0.05, 2*se)), ...
                        sprintf('2-D: %s vs reference %s (tolerance max(0.05, 2 SE) per bin)', ...
                                sprintf('%.2f ', Pu), sprintf('%.2f ', P.REENTRY_REF)));
    end
    if isfield(res{1}, 'fresh')
        f = res{1}.fresh;
        fprintf(['  DIAGNOSTIC (not a check): the same numbers with the NEXT kick replaced by the average over %d fresh,\n' ...
                 '  independent kicks (a separate random stream; the run''s own stream is restored afterwards):\n'], P.FRESH_KICKS);
        for i = 1:numel(f.N)
            fprintf('    cycle %2d, risk ratios (S + orientation), real kick: %.3f %.3f %.3f | fresh-kick average: %.3f %.3f %.3f | sd of one kick: %.3f %.3f %.3f\n', ...
                    f.N(i), f.rr_real(i, :), f.rr_mean(i, :), f.rr_sd(i, :));
        end
        fprintf('    cycle 8 re-entry by orientation, real kick: %s| fresh-kick average: %s| reference: %s\n', ...
                sprintf('%.2f ', f.reent_real), sprintf('%.2f ', f.reent_mean), sprintf('%.2f ', P.REENTRY_REF));
    end
end
% ---- save this mode's results, then the figures (other modes from their saved files) ----
s2save = struct('mode', mode, 'tag', tag, 'seeds', P.SEEDS, 'cycles', C, 'settings', P, 'res', {res});
save(fullfile(resDir, ['stage2_' tag '.mat']), 's2save', '-v7');
t0 = tic;
allm = s2_load_modes(resDir, tag, s2save);
s2_fig_1a(res{1}.p1a, mode, folder, P.DPI);
s2_fig_1b(res, mode, folder, P.DPI);
if strcmp(mode, 'annealed'), s2_fig_1c(res, P, folder, P.DPI); end
s2_fig_2a_heat(res, P, mode, folder, P.DPI);
s2_fig_3b(res{1}.p3b, mode, folder, P.DPI);
s2_fig_3d(R0, img0, cmapS, mode, folder, P.DPI);
s2_fig_2a_rate(allm, P, allf, P.DPI);
s2_fig_2b(allm, P, allf, P.DPI);
s2_fig_3c(allm, P, allf, P.DPI);
s2_fig_4a(allm, allf, P.DPI);
s2_fig_4b(allm, res{1}.p2c.S_star, allf, P.DPI);
if strcmp(mode, 'annealed'), s2_fig_4b_example(R0, res{1}.p4b, img0, cmapS, allf, P.DPI); end
tm = s2_tadd(tm, 'figures', toc(t0));
nF = nnz(~[chk.pass]);
fprintf('STAGE 2 checks: %d passed, %d failed.\n', nnz([chk.pass]), nF);
if nF > 0, warning('STAGE 2: %d check(s) FAILED -- see the lines marked FAIL above.', nF); end
fprintf('Stage 2 run time per part (s):\n');
for i = 1:size(tm, 1), fprintf('  %-50s %8.1f\n', tm{i, 1}, tm{i, 2}); end
fprintf('  %-50s %8.1f\n', 'total', toc(tAll));
fprintf('Stage 2: figures in %s and %s; data in %s\n', folder, allf, fullfile(resDir, ['stage2_' tag '.mat']));
s2out = struct('checks', chk, 'time', {tm}, 'file', fullfile(resDir, ['stage2_' tag '.mat']));
rng(rngRun);
end

function v = struct2array_(s)
f = fieldnames(s);  v = zeros(1, numel(f));
for i = 1:numel(f), v(i) = s.(f{i}); end
end

function tm = s2_tadd(tm, name, dt)
fprintf('    %-46s %7.1f s\n', name, dt);
i = find(strcmp(tm(:, 1), name), 1);
if isempty(i), tm(end+1, :) = {name, dt}; else, tm{i, 2} = tm{i, 2} + dt; end
end

function chk = s2_report(chk, name, pass, detail)
if pass, t = 'PASS'; else, t = 'FAIL'; end
fprintf('  %s  %s  (%s)\n', t, name, detail);
chk(end+1) = struct('name', name, 'pass', logical(pass), 'detail', detail);
end

% ---------------------------------------------------------------- kicks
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
function T = s2_tracers(step, off, rows, cols)
[X, Y] = meshgrid(0:step:cols-1, 0:step:rows-1);
n = numel(X);
T = struct('x', X(:) + off, 'y', Y(:) + off, 'a', ones(n,1), 'b', zeros(n,1), 'c', zeros(n,1), 'd', ones(n,1));
end

function L = s2_line_new(yrow, cols)
u = (0:cols-1)';  n = cols;
L = struct('u', u, 'L', ones(n,1), 'x', u, 'y', yrow*ones(n,1), 'a', ones(n,1), 'b', zeros(n,1), ...
           'c', zeros(n,1), 'd', ones(n,1));
end

function [th, ph] = s2_orient(a, b, c, d)
% th: orientation of the long axis now (u1) in the picture, degrees in
% (-90, 90]: 0 = upright (along the row axis y), + = leaning right (top end to
% the right; y points down the picture). ph: angle of v1, the launch direction
% stretched most, from the horizontal as seen in the picture (+ = rising to the
% right), in (-90, 90].
al = 0.5 * atan2(2*(a.*c + b.*d), (a.^2 + b.^2) - (c.^2 + d.^2));
be = 0.5 * atan2(2*(a.*b + c.*d), (a.^2 + c.^2) - (b.^2 + d.^2));
ad = al * 180/pi;
th = ad + 90;  th(ad > 0) = ad(ad > 0) - 90;
ph = -be * 180/pi;  ph(ph <= -90) = ph(ph <= -90) + 180;
end

function st = s2_init(C, P, bf, rows, cols)
nb = round(cols / P.BIN);
st.N = 0;  st.nb = nb;
st.T  = s2_tracers(P.TRACER_STEP, 0, rows, cols);
st.T2 = s2_tracers(P.TRACER_STEP, P.TRACER_STEP/2, rows, cols);
n = numel(st.T.x);
st.B = cell(1, 3);  st.L = cell(1, 3);  st.n0 = zeros(nb, 3);
for k = 1:3
    r = bf.band(k).rows;
    [X, Y] = meshgrid(0:0.5:cols-0.5, (r(1):r(2)) - 1);
    m = numel(X);
    st.B{k} = struct('x', X(:), 'y', Y(:), 'a', ones(m,1), 'b', zeros(m,1), 'c', zeros(m,1), 'd', ones(m,1));
    st.n0(:, k) = bandfig_hist(X(:), cols, P.BIN, nb);
    st.L{k} = s2_line_new(bf.band(k).yc, cols);
end
rng(P.PICK_SEED, 'twister');                        % caller restores the run's state
[~, o] = sort(rand(n, 1));  st.pick = sort(o(1:P.N_PICK));
ne = numel(P.LOGS_EDGES) - 1;
rec.S_T  = zeros(C+1, n);   rec.S_T(1, :) = 1;
rec.S_T2 = zeros(C+1, n);   rec.S_T2(1, :) = 1;
rec.th_T = zeros(C+1, n, 'single');
rec.lnJ  = zeros(C, P.N_PICK);
rec.xy = cell(1, C);  rec.Tsnap = cell(1, C);  rec.bsnap = cell(1, C);
rec.amount = ones(C+1, 3, nb);  rec.amount_low = ones(C+1, 3, nb);
rec.fine = ones(C*P.NSUB + 1, 3, nb);
rec.blink = zeros(C, 7);
rec.cusps = {zeros(0, 8), zeros(0, 8), zeros(0, 8)};
rec.mat = zeros(C, ne, 3);
rec.caus = zeros(C+1, 3);  rec.pieces = zeros(C+1, 3);  rec.pieces(1, :) = cols;
rec.prof = {zeros(0, 4, numel(P.PROFILE_U), 'single'), zeros(0, 4, numel(P.PROFILE_U), 'single'), ...
            zeros(0, 4, numel(P.PROFILE_U), 'single')};
rec.pend = {zeros(0, 5), zeros(0, 5), zeros(0, 5)};
rec.ncusp = [0 0 0];
st.rec = rec;
end

function R = s2_engine(kk, C, P, bf, Tau, row0, rows, cols)
R = s2_init(C, P, bf, rows, cols);
for N = 1:C
    R = s2_step(R, kk{N}, P, Tau, row0, cols);
end
R.kicks = kk;  R.Tau_ = Tau;  R.row0_ = row0;  R.L0_y = [bf.band.yc];
end

function st = s2_step(st, dp, P, Tau, row0, cols)
% one cycle of every population: tracers (and the shifted grid), band
% material, and the exact centre lines; records what the analyses read
dp = dp(:);  nk = numel(dp);  nb = st.nb;
N = st.N + 1;  rec = st.rec;
xpk = st.T.x(st.pick);  xf = floor(xpk);  i0 = mod(xf, nk);
fpp = dp(mod(i0+1, nk)+1) - dp(i0+1);
rec.lnJ(N, :) = log(an_sigma(1 + Tau*fpp, Tau*ones(size(fpp)), fpp, ones(size(fpp))));
st.T  = bandfig_map_step(st.T,  dp, nk, Tau, row0);
st.T2 = bandfig_map_step(st.T2, dp, nk, Tau, row0);
amt = zeros(3, nb);  amtLo = zeros(3, nb);
for k = 1:3
    [b, xPrev] = bandfig_map_step(st.B{k}, dp, nk, Tau, row0);
    for q = 1:P.NSUB
        rec.fine((N-1)*P.NSUB + q + 1, k, :) = reshape(bandfig_hist(xPrev + (q/P.NSUB)*Tau*(b.y - row0), cols, P.BIN, nb) ./ st.n0(:, k), 1, 1, nb);
    end
    amt(k, :) = (bandfig_hist(b.x, cols, P.BIN, nb) ./ st.n0(:, k)).';
    Sb = an_sigma(b.a, b.b, b.c, b.d);
    amtLo(k, :) = (bandfig_hist(b.x, cols, P.BIN, nb, Sb <= 2) ./ st.n0(:, k)).';
    st.B{k} = b;
end
ST = an_sigma(st.T.a, st.T.b, st.T.c, st.T.d);
th = s2_orient(st.T.a, st.T.b, st.T.c, st.T.d);
rec.S_T(N+1, :) = ST;  rec.th_T(N+1, :) = single(th);
rec.S_T2(N+1, :) = an_sigma(st.T2.a, st.T2.b, st.T2.c, st.T2.d);
rec.amount(N+1, :, :) = reshape(amt, 1, 3, nb);  rec.amount_low(N+1, :, :) = reshape(amtLo, 1, 3, nb);
if any(P.SNAP_N == N)
    rec.xy{N} = single([mod(st.T.x, cols), st.T.y]);
    bs = cell(1, 3);
    for k = 1:3
        b = st.B{k};
        [thb, phb] = s2_orient(b.a, b.b, b.c, b.d);
        bs{k} = struct('a', single(b.a), 'S', single(an_sigma(b.a, b.b, b.c, b.d)), 'th', single(thb), 'ph', single(phb));
    end
    rec.bsnap{N} = bs;
end
if any(N == [5 8 10]), rec.Tsnap{N} = st.T; end
% Part 2B branch link: band material over strips with amount >= 2, in the
% least-stretched q% of the whole frame (tracers)
qs = an_quantile(ST, P.Q_LIST);
tot = zeros(1, 4);
for k = 1:3
    b = st.B{k};
    jb = min(floor(mod(b.x, cols) / P.BIN) + 1, nb);
    on = amt(k, jb).' >= 2;
    Sb = an_sigma(b.a(on), b.b(on), b.c(on), b.d(on));
    tot = tot + [nnz(on), nnz(Sb <= qs(1)), nnz(Sb <= qs(2)), nnz(Sb <= qs(3))];
end
rec.blink(N, :) = [qs, tot];
% the exact centre lines: cusps, material by S, S profiles around cusps
ed = P.LOGS_EDGES;  ne = numel(ed) - 1;
for k = 1:3
    [Ln, D] = s2_line_step(st.L{k}, dp, Tau, row0, cols);
    st.L{k} = Ln;
    cu = s2_line_cusps(D, N, Tau, row0, cols, P.MERGE_PX);
    rec.cusps{k} = [rec.cusps{k}; cu];
    [a0, b0, c0, d0] = s2_drift_M(D, 0);  [a1, b1, c1, d1] = s2_drift_M(D, 1);
    h = zeros(1, ne);
    for lg = {log10(an_sigma(a0, b0, c0, d0)), log10(an_sigma(a1, b1, c1, d1))}
        v = lg{1};  ok = v >= ed(1) & v <= ed(end);
        j = min(floor((v(ok) - ed(1)) / (ed(2) - ed(1))) + 1, ne);
        h = h + 0.5 * accumarray(j, D.L(ok), [ne 1]).';
    end
    rec.mat(N, :, k) = h;
    s1 = D.a1 > 0;
    rec.caus(N+1, k) = nnz(s1 ~= s1([2:end 1]));
    rec.pieces(N+1, k) = numel(D.a1);
    % S profiles: queue each kept cusp's requests by the cycle they fall in
    nP = numel(P.PROFILE_U);
    for i = 1:size(cu, 1)
        ci = rec.ncusp(k) + i - 1;
        if ci >= P.PROFILE_MAX && mod(ci * 2654435761, 1000) >= 200, continue; end
        rec.prof{k}(end+1, :, :) = NaN(1, 4, nP, 'single');
        row = size(rec.prof{k}, 1);
        for li = 1:numel(P.PROFILE_LAGS)
            tt = cu(i, 1) + P.PROFILE_LAGS(li);
            if tt > floor(tt), cyc = ceil(tt); else, cyc = tt; end
            rec.pend{k}(end+1, :) = [cyc, row, li, tt - (cyc - 1), cu(i, 4)];
        end
    end
    rec.ncusp(k) = rec.ncusp(k) + size(cu, 1);
    due = rec.pend{k}(:, 1) == N;
    pr = rec.pend{k}(due, :);
    for i = 1:size(pr, 1)
        rec.prof{k}(pr(i, 2), pr(i, 3), :) = reshape(single(s2_line_S_at(D, pr(i, 4), pr(i, 5) + P.PROFILE_U(:), cols)), 1, 1, nP);
    end
    rec.pend{k} = rec.pend{k}(~due, :);
end
st.N = N;  st.rec = rec;
end

% ---------------------------------------------------------------- exact centre line
function [Pn, D] = s2_line_step(P, dp, Tau, row0, n)
% One cycle of a piecewise-affine line: every piece cut where its image
% crosses an integer x (the kick is affine inside each unit cell), then kicked
% and drifted. D records, per piece, M at the start of the drift (a0, b0, ck,
% dk -- the kick changes c and d only) and at its end (a1, b1); during the
% drift M(t) = [a0 + t(a1-a0), b0 + t(b1-b0); ck, dk] exactly.
dp = dp(:);
x = P.x;  y = P.y;  a = P.a;  b = P.b;  c = P.c;  d = P.d;  u = P.u;  L = P.L;
xR = x + a .* L;
lo = min(x, xR);  hi = max(x, xR);
k0 = floor(lo) + 1;  k1 = ceil(hi) - 1;
reps = max(k1 - k0 + 1, 0) + 1;
tot = sum(reps);
pid = repelem((1:numel(x))', reps);
j = (1:tot)' - repelem(cumsum(reps) - reps, reps) - 1;      % 0-based sub-index
ap = a(pid);
asc = ap >= 0;
kint = (k0(pid) + j - 1) .* asc + (k1(pid) - j + 1) .* ~asc;
xl = x(pid);  sub = j > 0;  xl(sub) = kint(sub);
den = ap;  den(den == 0) = 1;
s_l = zeros(tot, 1);  s_l(sub) = (xl(sub) - x(pid(sub))) ./ den(sub);
last = j == reps(pid) - 1;
s_r = [s_l(2:end); 0];  s_r(last) = L(pid(last));
u_n = u(pid) + s_l;  L_n = s_r - s_l;
y_n = y(pid) + c(pid) .* s_l;
b_n = b(pid);  c_n = c(pid);  d_n = d(pid);
xm = xl + 0.5 * ap .* L_n;
cell_ = floor(xm);  i0 = mod(cell_, n);
fp = dp(mod(i0 + 1, n) + 1) - dp(i0 + 1);
y_k = y_n + dp(i0 + 1) + fp .* (xl - cell_);
g = 1 + Tau * fp;
a1 = g .* ap + Tau * c_n;  b1 = g .* b_n + Tau * d_n;
ck = fp .* ap + c_n;       dk = fp .* b_n + d_n;
x1 = xl + Tau * (y_k - row0);
kp = L_n > 0;
D = struct('u', u_n(kp), 'L', L_n(kp), 'xl', xl(kp), 'yk', y_k(kp), 'a0', ap(kp), 'b0', b_n(kp), ...
           'ck', ck(kp), 'dk', dk(kp), 'a1', a1(kp), 'b1', b1(kp));
Pn = struct('u', D.u, 'L', D.L, 'x', x1(kp), 'y', D.yk, 'a', D.a1, 'b', D.b1, 'c', D.ck, 'd', D.dk);
end

function [a, b, c, d] = s2_drift_M(D, t, idx)
if nargin < 3
    a = D.a0 + t .* (D.a1 - D.a0);  b = D.b0 + t .* (D.b1 - D.b0);  c = D.ck;  d = D.dk;
else
    a = D.a0(idx) + t .* (D.a1(idx) - D.a0(idx));  b = D.b0(idx) + t .* (D.b1(idx) - D.b0(idx));
    c = D.ck(idx);  d = D.dk(idx);
end
end

function c = s2_count_le(sorted, v)
% number of elements of the sorted column `sorted` that are <= each v
m = numel(sorted);  v = v(:);
[~, o] = sort([sorted(:); v]);                 % stable: ties keep sorted's entries first
pos = zeros(numel(o), 1);  pos(o) = 1:numel(o);
[~, ov] = sort(v);  rk = zeros(numel(v), 1);  rk(ov) = 1:numel(v);
c = pos(m+1:end) - rk;
end

function c = s2_count_lt(sorted, v)
% number of elements of `sorted` that are < each v
m = numel(v);  v = v(:);
[~, o] = sort([v; sorted(:)]);                 % stable: ties put v first
pos = zeros(numel(o), 1);  pos(o) = 1:numel(o);
[~, ov] = sort(v);  rk = zeros(m, 1);  rk(ov) = 1:m;
c = pos(1:m) - rk;
end

function [order, st, en] = s2_circ_groups(gapnext, merge)
m = numel(gapnext);  brk = gapnext(:) >= merge;
if ~any(brk), order = (1:m)';  st = 1;  en = m;  return; end
j0 = find(brk, 1, 'last');
order = [(j0+1:m) (1:j0)]';
bo = brk(order);
st = [1; find(bo(1:end-1)) + 1];
en = [st(2:end) - 1; m];
end

function cu = s2_line_cusps(D, N, Tau, row0, cols, merge)
% Cusps born during cycle N's drift: runs of pieces whose a changes sign in
% this drift that lie away from every caustic present at its start (so the
% stretch ends with two more caustics), each born at the first t at which a
% piece of the run reaches a = 0. Distances (merging runs split by flicker,
% nearness to an existing caustic) are px of CURRENT arc length. Rows:
% [time, x, y, launch_u, S, theta_now, phi_launch, piece].
a0 = D.a0;  a1 = D.a1;  ck = D.ck;  n = numel(a0);
cu = zeros(0, 8);
flip = (a0 > 0) ~= (a1 > 0);
if ~any(flip), return; end
l0 = D.L .* hypot(a0, ck);  l1 = D.L .* hypot(a1, ck);
pos0 = [0; cumsum(l0)];  tot0 = pos0(end);
pos1 = [0; cumsum(l1)];  tot1 = pos1(end);
s0 = a0 > 0;
kb = find(s0 ~= s0([2:n 1]));
cpos = sort(mod(pos0(kb + 1), tot0));
fi = find(flip);
gap = [pos1(fi(2:end)) - pos1(fi(1:end-1) + 1); tot1 - pos1(fi(end) + 1) + pos1(fi(1))];
[order, st, en] = s2_circ_groups(gap, merge);
fo = fi(order);
lo_ = pos0(fo(st)) - merge;  hi_ = pos0(fo(en) + 1) + merge;
if ~isempty(cpos)
    span = min(hi_ - lo_, tot0);
    lo_m = mod(lo_, tot0);  hi_m = lo_m + span;
    c1 = s2_count_le(cpos, min(hi_m, tot0)) - s2_count_lt(cpos, lo_m);
    c2 = (hi_m > tot0) .* s2_count_le(cpos, hi_m - tot0);
    near = (c1 + c2) > 0;
else
    near = false(numel(st), 1);
end
tstar = a0(fo) ./ (a0(fo) - a1(fo));
tstar(~(tstar > 0 & tstar <= 1)) = Inf;
ng = numel(st);
gid = repelem((1:ng)', en - st + 1);
gmin = accumarray(gid, tstar, [ng 1], @min);
idxv = (1:numel(tstar))';  idxv(tstar ~= gmin(gid)) = Inf;
fh = accumarray(gid, idxv, [ng 1], @min);
ok = ~near & isfinite(gmin);
if ~any(ok), return; end
p = fo(fh(ok));  t = gmin(ok);
[aa, bb, cc, dd] = s2_drift_M(D, t, p);
S_ = an_sigma(aa, bb, cc, dd);
[th, ph] = s2_orient(aa, bb, cc, dd);
x = mod(D.xl(p) + t .* Tau .* (D.yk(p) - row0), cols);     % a(t) = 0: the piece stands vertical
y = D.yk(p) + cc .* D.L(p) / 2;
u = mod(D.u(p) + D.L(p) / 2, cols);
cu = [N - 1 + t, x, y, u, S_, th, ph, p];
end

function S = s2_line_S_at(D, t, uq, cols)
uq = mod(uq(:), cols);
idx = min(max(s2_count_le(D.u, uq), 1), numel(D.u));
[a, b, c, d] = s2_drift_M(D, t, idx);
S = an_sigma(a, b, c, d);
end

% ---------------------------------------------------------------- Part 1
function o = s2_part1a(kk, P, bf, Tau, row0, rows, cols)
% checkpoint after 10 cycles (MATLAB copies the whole state struct), continue
% 5 more; against 15 straight. Then the WRONG way: M reset at cycle 10.
st = s2_init(15, P, bf, rows, cols);
for N = 1:10, st = s2_step(st, kk{N}, P, Tau, row0, cols); end
saved = st;
for N = 11:15, st = s2_step(st, kk{N}, P, Tau, row0, cols); end
rs = saved;
for N = 11:15, rs = s2_step(rs, kk{N}, P, Tau, row0, cols); end
md = @(u, v) max([0; abs(double(u(:)) - double(v(:)))]);
f = {'x', 'y', 'a', 'b', 'c', 'd'};
dif = struct();
for i = 1:numel(f)
    dif.(['tracers_' f{i}]) = md(st.T.(f{i}), rs.T.(f{i}));
    dif.(['shifted_' f{i}]) = md(st.T2.(f{i}), rs.T2.(f{i}));
    v = 0;  w = 0;
    for k = 1:3
        v = max(v, md(st.B{k}.(f{i}), rs.B{k}.(f{i})));
        w = max(w, md(st.L{k}.(f{i}), rs.L{k}.(f{i})));
    end
    dif.(['band_' f{i}]) = v;  dif.(['line_' f{i}]) = w;
end
dif.S = md(st.rec.S_T, rs.rec.S_T);
dif.amount = md(st.rec.amount, rs.rec.amount);
dif.fine = md(st.rec.fine, rs.rec.fine);
cA = [st.rec.cusps{1}; st.rec.cusps{2}; st.rec.cusps{3}];  cB = [rs.rec.cusps{1}; rs.rec.cusps{2}; rs.rec.cusps{3}];
if isequal(size(cA), size(cB)), dif.cusps = md(cA, cB); else, dif.cusps = Inf; end
w = saved.T;  n = numel(w.x);
w.a = ones(n, 1);  w.b = zeros(n, 1);  w.c = zeros(n, 1);  w.d = ones(n, 1);
for N = 11:15, w = bandfig_map_step(w, kk{N}(:), numel(kk{N}), Tau, row0); end
S_true = an_sigma(st.T.a, st.T.b, st.T.c, st.T.d);
S10    = an_sigma(saved.T.a, saved.T.b, saved.T.c, saved.T.d);
S_wr   = an_sigma(w.a, w.b, w.c, w.d);
prod_  = S10 .* S_wr;
lt = S_true <= 2;  lw = S_wr <= 2;
rng(7, 'twister');  [~, o_] = sort(rand(n, 1));  sub = o_(1:min(20000, n));
o = struct('diffs', dif, 'n', n, 'violations', nnz(S_true > prod_ * (1 + 1e-12)), ...
           'n_low_true', nnz(lt), 'n_low_wrong', nnz(lw), 'n_changed', nnz(lt ~= lw), ...
           'n_wrong_says_low', nnz(lw & ~lt), 'n_wrong_says_high', nnz(~lw & lt), ...
           'frac_at_bound', mean(S_true >= 0.99 * prod_), ...
           'sc_true', S_true(sub), 'sc_prod', prod_(sub), 'sc_wrong', S_wr(sub));
end

function tb = s2_theta_bin(th)
tb = min(max(ceil((th + 90) / 15) - 1, 0), 11);           % 12 signed bins of 15 deg, 0..11
end

function [rr, lo, hi, n1s, n0s] = s2_mh_rr(sid, g, y)
% Mantel-Haenszel risk ratio of y, group g over not-g, strata sid (1-based),
% with the Greenland-Robins 95% interval
m = max(sid);
n1 = accumarray(sid(g), ones(nnz(g), 1), [m 1]);   n0 = accumarray(sid(~g), ones(nnz(~g), 1), [m 1]);
a  = accumarray(sid(g & y), ones(nnz(g & y), 1), [m 1]);  c = accumarray(sid(~g & y), ones(nnz(~g & y), 1), [m 1]);
nn = n1 + n0;  ok = n1 > 0 & n0 > 0;
n1 = n1(ok);  n0 = n0(ok);  a = a(ok);  c = c(ok);  nn = nn(ok);
Rn = sum(a .* n0 ./ nn);  Sd = sum(c .* n1 ./ nn);
n1s = sum(n1);  n0s = sum(n0);
if Rn <= 0 || Sd <= 0, rr = NaN; lo = NaN; hi = NaN; return; end
rr = Rn / Sd;
Pv = sum((n1 .* n0 .* (a + c) - a .* c .* nn) ./ nn.^2);
se = sqrt(max(Pv, 0) / (Rn * Sd));
lo = rr * exp(-1.96 * se);  hi = rr * exp(1.96 * se);
end

function dmed = s2_strat_median_diff(sid, g, v)
% pooled difference of median v, group 1 - group 0, within strata (weights n1 n0 / n)
m = max(sid);
m1 = accumarray(sid(g), v(g), [m 1], @median, NaN);   c1 = accumarray(sid(g), 1, [m 1]);
m0 = accumarray(sid(~g), v(~g), [m 1], @median, NaN); c0 = accumarray(sid(~g), 1, [m 1]);
ok = c1 >= 5 & c0 >= 5;
if ~any(ok), dmed = NaN; return; end
w = c1(ok) .* c0(ok) ./ (c1(ok) + c0(ok));
dmed = sum(w .* (m1(ok) - m0(ok))) / sum(w);
end

function o = s2_part1b(R, P, rows)
S = R.rec.S_T;  C = size(S, 1) - 1;  low = S <= 2;
edges = 2.^((1:7) / 3);                                   % 8 bins of S; 2 is an edge
Ns = P.MEM_N(P.MEM_N + 1 <= C & P.MEM_N >= 2);
Ns = Ns(arrayfun(@(N) ~isempty(R.rec.xy{N}), Ns));
nN = numel(Ns);
o = struct('N', Ns, 'rr', nan(nN, 3, 3), 'lo', nan(nN, 3, 3), 'hi', nan(nN, 3, 3), ...
           'n1', zeros(nN, 3, 3), 'n0', zeros(nN, 3, 3), 'dmed', nan(nN, 3, 3));
ent = ~low(1:end-1, :) & low(2:end, :);                    % row k: entered the low set at cycle k
for i = 1:nN
    N = Ns(i);
    Sn = S(N+1, :).';  Sx = S(N+2, :).';
    yb = Sx <= 2;  yc = log(Sx ./ Sn);
    sb = sum(Sn >= edges, 2);
    tb = s2_theta_bin(double(R.rec.th_T(N+1, :).'));
    xy = double(R.rec.xy{N});
    pb = min(floor(mod(xy(:, 2), rows) / 240), 7) * 8 + min(floor(xy(:, 1) / 240), 7);
    sids = {sb + 1, sb*12 + tb + 1, (sb*12 + tb)*64 + pb + 1};
    gre = any(ent(1:N, :), 1).';
    Sp = S(N-1, :).';                                      % S two cycles ago
    med = accumarray(sb + 1, Sp, [8 1], @median, NaN);
    gpr = Sp > med(sb + 1);
    cross = low(2:N+1, :) ~= low(1:N, :);
    anyc = any(cross, 1).';
    [~, age] = max(flipud(cross), [], 1);  age = age.';     % 1 = crossed at this cycle
    G = {gre, true(size(gre)); gpr, true(size(gpr)); age == 1, anyc & (age == 1 | age >= 3)};
    for gi = 1:3
        g = G{gi, 1};  use = G{gi, 2};
        for si = 1:3
            sid = sids{si};
            [o.rr(i, gi, si), o.lo(i, gi, si), o.hi(i, gi, si), o.n1(i, gi, si), o.n0(i, gi, si)] = ...
                s2_mh_rr(sid(use), g(use), yb(use));
            o.dmed(i, gi, si) = s2_strat_median_diff(sid(use), g(use), yc(use));
        end
    end
end
end

function o = s2_part1c(kk, mode, C, P, Tau, row0, rows, cols)
o = struct('t0', [], 'P', zeros(0, numel(P.S_GRID)), 'note', '');
if ~strcmp(mode, 'annealed')
    o.note = 'identical by construction (same kick every cycle)';
    fprintf('    1C: %s\n', o.note);
    return;
end
if C >= 30, t0s = [0 10 20]; else, t0s = [0 5]; end
t0s = t0s(t0s + 10 <= C);
[X, Y] = meshgrid(0:cols-1, 0:rows-1);  X = X(:);  Y = Y(:);  n = numel(X);
o.t0 = t0s;  o.P = zeros(numel(t0s), numel(P.S_GRID));
for i = 1:numel(t0s)
    cnt = zeros(1, numel(P.S_GRID));
    for s0 = 1:1e6:n
        idx = s0:min(n, s0 + 1e6 - 1);  m = numel(idx);
        st = struct('x', X(idx), 'y', Y(idx), 'a', ones(m,1), 'b', zeros(m,1), 'c', zeros(m,1), 'd', ones(m,1));
        for k = t0s(i)+1 : t0s(i)+10
            st = bandfig_map_step(st, kk{k}(:), numel(kk{k}), Tau, row0);
        end
        cnt = cnt + sum(an_sigma(st.a, st.b, st.c, st.d) <= P.S_GRID, 1);
    end
    o.P(i, :) = cnt / n;
end
end

function h = s2_headline(S)
C = size(S, 1) - 1;  P2 = mean(S <= 2, 2);
h = struct();
for N = [5 10 15 20 30]
    if N <= C, h.(sprintf('share_S_le_2_cycle%d', N)) = P2(N+1); end
end
Ns = 10:C;
if numel(Ns) >= 3 && all(P2(Ns+1) > 0)
    p = polyfit(Ns(:), log(P2(Ns+1)), 1);  h.decay_rate_S_le_2 = -p(1);
end
if C >= 11
    q = an_quantile(S(11, :), 0.05);  qn = an_quantile(S(12, :), 0.05);
    h.q5_cycle10 = q;
    h.least5_still_in_next = mean(S(12, S(11, :) <= q) <= qn);
end
end

% ---------------------------------------------------------------- Part 2
function o = s2_part2a(R, P)
S = R.rec.S_T;  C = size(S, 1) - 1;  n = size(S, 2);
o.P = zeros(C+1, numel(P.S_GRID));
for N = 0:C, o.P(N+1, :) = mean(S(N+1, :).' <= P.S_GRID, 1); end
o.rate = nan(1, numel(P.S_GRID));
Ns = (10:C)';
for j = 1:numel(P.S_GRID)
    p = o.P(Ns + 1, j);  ok = p * n >= 20;
    if nnz(ok) >= 3, c = polyfit(Ns(ok), log(p(ok)), 1);  o.rate(j) = -c(1); end
end
end

function o = s2_part2b(R, P)
S = R.rec.S_T;  C = size(S, 1) - 1;  nq = numel(P.Q_LIST);
o.sq = zeros(C+1, nq);
for N = 0:C, o.sq(N+1, :) = an_quantile(S(N+1, :), P.Q_LIST); end
o.pers = nan(nq, C+1, 3);                                  % [q, N, k = 1 3 5]
ks = [1 3 5];
for qi = 1:nq
    for N = 1:C
        inn = S(N+1, :) <= o.sq(N+1, qi);
        for ki = 1:3
            if N + ks(ki) <= C
                o.pers(qi, N+1, ki) = mean(S(N+ks(ki)+1, inn) <= o.sq(N+ks(ki)+1, qi));
            end
        end
    end
end
bl = R.rec.blink;                                          % rows N = 1..C
o.branch_share = bl(:, 5:7) ./ max(bl(:, 4), 1);
o.branch_enrich = o.branch_share ./ P.Q_LIST;
o.branch_n = bl(:, 4);
end

function o = s2_part2c(b4, sq, lc, cols, bf)
% The S* hypothesis: xi = lc*cols (the kick's correlation length), w = band thickness
o.xi = lc * cols;  o.w = diff(bf.band(1).rows) + 1;  o.S_star = o.xi / o.w;
e = b4.rate_edges;  c = 10.^(0.5 * (e(1:end-1) + e(2:end)));
below = c >= o.S_star/1.5 & c < o.S_star;  above = c >= o.S_star & c < o.S_star*1.5;
ra_ = b4.rate(above);  rb_ = b4.rate(below);
o.rate_ratio = s2_nanmean(ra_(:)) / s2_nanmean(rb_(:));
br = b4.branches;
o.cuts = {sprintf('S* = %.2f', o.S_star), 'S = 2', '5% quantile of S at that moment'};
o.sep = nan(3, 3);                                         % [cut, (median lifetime above - below, n below, n above)]
if isempty(br), return; end
life = br(:, 3) - br(:, 2);  Sc = br(:, 8);  ok = isfinite(Sc);
tc = br(:, 10);  tcz = tc;  tcz(~ok) = 0;
s5 = interp1(0:size(sq, 1)-1, sq(:, 2), min(tcz, size(sq, 1)-1));
cv = {o.S_star*ones(size(Sc)), 2*ones(size(Sc)), s5};
for i = 1:3
    lo_ = ok & Sc <= cv{i};  hi_ = ok & Sc > cv{i};
    o.sep(i, 2:3) = [nnz(lo_), nnz(hi_)];
    if nnz(lo_) >= 3 && nnz(hi_) >= 3, o.sep(i, 1) = median(life(hi_)) - median(life(lo_)); end
end
end

% ---------------------------------------------------------------- Part 3
function o = s2_part3a(R)
A = [R.T.a; R.B{1}.a; R.B{2}.a; R.B{3}.a];  B = [R.T.b; R.B{1}.b; R.B{2}.b; R.B{3}.b];
Cc = [R.T.c; R.B{1}.c; R.B{2}.c; R.B{3}.c];  D = [R.T.d; R.B{1}.d; R.B{2}.d; R.B{3}.d];
n = 100000;
rng(11, 'twister');  [~, ord] = sort(rand(numel(A), 1));  i = ord(1:n);
a = A(i);  b = B(i);  c = Cc(i);  d = D(i);
alS = zeros(n, 1);  beS = zeros(n, 1);  s1 = zeros(n, 1);
for k = 1:n
    [U, Sg, V] = svd([a(k) b(k); c(k) d(k)]);
    alS(k) = atan2(U(2, 1), U(1, 1));  beS(k) = atan2(V(2, 1), V(1, 1));  s1(k) = Sg(1, 1);
end
al = 0.5 * atan2(2*(a.*c + b.*d), (a.^2 + b.^2) - (c.^2 + d.^2));
be = 0.5 * atan2(2*(a.*b + c.*d), (a.^2 + c.^2) - (b.^2 + d.^2));
wrap = @(e) abs(mod(e + pi/2, pi) - pi/2);
S = an_sigma(a, b, c, d);
u1 = [cos(al) sin(al)];  v1 = [cos(be) sin(be)];
Mv1 = [a.*v1(:,1) + b.*v1(:,2), c.*v1(:,1) + d.*v1(:,2)];
sg = sign(sum(u1 .* Mv1, 2));  sg(sg == 0) = 1;  u1 = u1 .* sg;
u2 = [-u1(:, 2) u1(:, 1)];  v2 = [-sin(be) cos(be)];
Mv2 = [a.*v2(:,1) + b.*v2(:,2), c.*v2(:,1) + d.*v2(:,2)];
sg = sign(sum(u2 .* Mv2, 2));  sg(sg == 0) = 1;  u2 = u2 .* sg;
a_rec = S .* u1(:, 1) .* v1(:, 1) + (1 ./ S) .* u2(:, 1) .* v2(:, 1);
o = struct('err_u', max(wrap(al - alS)), 'err_v', max(wrap(be - beS)), 'ident', max(abs(a_rec - a) ./ S), ...
           'S_rel', max(abs(S - s1) ./ s1), 'n', n, 'min_S', min(S));
end

function r2 = s2_cv_r2(key, y, half)
% 2-fold cross-validated share of the variance of y explained by the mean of
% y in each bin (key = integer bin ids, 1-based)
m = max(key);  sse = 0;
for f = 1:2
    if f == 1, tr = half; else, tr = ~half; end
    te = ~tr;
    s = accumarray(key(tr), y(tr), [m 1]);  nn = accumarray(key(tr), 1, [m 1]);
    mu = s ./ max(nn, 1);  mu(nn == 0) = mean(y(tr));
    sse = sse + sum((y(te) - mu(key(te))).^2);
end
r2 = 1 - sse / sum((y - mean(y)).^2);
end

function o = s2_part3b(R)
eS = linspace(0, 6, 25);  nS = numel(eS) - 1;
o = struct('N', [], 'heat', zeros(0, nS, 12), 'r2', zeros(0, 4), 'eS', eS);
for N = [3 5 10 15]
    if N > numel(R.rec.bsnap) || isempty(R.rec.bsnap{N}), continue; end
    sn = R.rec.bsnap{N};
    a = double([sn{1}.a; sn{2}.a; sn{3}.a]);  S = double([sn{1}.S; sn{2}.S; sn{3}.S]);
    th = double([sn{1}.th; sn{2}.th; sn{3}.th]);  ph = double([sn{1}.ph; sn{2}.ph; sn{3}.ph]);
    ok = a ~= 0;
    y = log10(1 ./ abs(a(ok)));  lS = log10(S(ok));  th = th(ok);  ph = ph(ok);
    sb = min(max(floor((lS - eS(1)) / (eS(2) - eS(1))) + 1, 1), nS);
    tb = s2_theta_bin(th) + 1;
    hid = (sb - 1) * 12 + tb;
    med = accumarray(hid, y, [nS*12 1], @median, NaN);  cnt = accumarray(hid, 1, [nS*12 1]);
    med(cnt < 20) = NaN;
    qS = an_quantile(lS, linspace(0, 1, 25));  qS = qS(2:end-1);
    kS = sum(lS >= qS, 2);                                     % 24 quantile bins of S
    kT = min(floor((th + 90) / 7.5), 23);  kP = min(floor((ph + 90) / 7.5), 23);
    rng(3, 'twister');  half = rand(numel(y), 1) < 0.5;
    r2 = [s2_cv_r2(kS + 1, y, half), s2_cv_r2(kT + 1, y, half), s2_cv_r2(kS*24 + kT + 1, y, half), ...
          s2_cv_r2((kS*24 + kT)*24 + kP + 1, y, half)];
    o.N(end+1) = N;
    o.heat(end+1, :, :) = reshape(reshape(med, 12, nS).', 1, nS, 12);
    o.r2(end+1, :) = r2;
end
end

function o = s2_part3c(R)
S = R.rec.S_T;  C = size(S, 1) - 1;
Ns = [5 8 10 15];  Ns = Ns(Ns + 1 <= C);
o = struct('N', Ns, 'p_signed', zeros(numel(Ns), 12), 'n_signed', zeros(numel(Ns), 12), ...
           'p_unsigned', zeros(numel(Ns), 6), 'n_unsigned', zeros(numel(Ns), 6));
for i = 1:numel(Ns)
    N = Ns(i);
    sel = S(N+1, :) > 2 & S(N+1, :) <= 2.5;
    y = double(S(N+2, sel) <= 2).';
    th = double(R.rec.th_T(N+1, sel)).';
    tb = s2_theta_bin(th) + 1;
    ns = accumarray(tb, 1, [12 1]);  ks = accumarray(tb, y, [12 1]);
    ub = min(floor(abs(th) / 15), 5) + 1;
    nu = accumarray(ub, 1, [6 1]);  ku = accumarray(ub, y, [6 1]);
    o.p_signed(i, :) = ks ./ max(ns, 1);  o.n_signed(i, :) = ns;
    o.p_unsigned(i, :) = ku ./ max(nu, 1);  o.n_unsigned(i, :) = nu;
end
end

function f = s2_fresh_diag(R, kk, P, K, cf_x, Tau, row0, rows)
% DIAGNOSTIC: the 1B ratios (S + orientation) and the 3C re-entry numbers with
% the NEXT kick replaced by the average over P.FRESH_KICKS fresh, independent
% kicks. Every parcel sees the same single kick at each step, so one kick's
% luck shows up in all of them at once; averaging over fresh kicks removes it.
rng(P.FRESH_SEED, 'twister');
fresh = cell(1, P.FRESH_KICKS);
for i = 1:P.FRESH_KICKS, fresh{i} = K * randpot1d_four(cf_x); end
S = R.rec.S_T;  low = S <= 2;
ent = ~low(1:end-1, :) & low(2:end, :);
edges = 2.^((1:7) / 3);
Ns = [5 10];  Ns = Ns(Ns + 1 <= size(S, 1) - 1 & arrayfun(@(N) N <= numel(R.rec.Tsnap) && ~isempty(R.rec.Tsnap{N}), Ns));
f = struct('N', Ns, 'rr_real', nan(numel(Ns), 3), 'rr_mean', nan(numel(Ns), 3), 'rr_sd', nan(numel(Ns), 3));
for i = 1:numel(Ns)
    N = Ns(i);  T = R.rec.Tsnap{N};
    Sn = S(N+1, :).';  sb = sum(Sn >= edges, 2);
    th = s2_orient(T.a, T.b, T.c, T.d);  sid = sb*12 + s2_theta_bin(th) + 1;
    Sp = S(N-1, :).';  med = accumarray(sb + 1, Sp, [8 1], @median, NaN);
    cross = low(2:N+1, :) ~= low(1:N, :);  anyc = any(cross, 1).';
    [~, age] = max(flipud(cross), [], 1);  age = age.';
    G = {any(ent(1:N, :), 1).', true(size(Sn)); Sp > med(sb + 1), true(size(Sn)); age == 1, anyc & (age == 1 | age >= 3)};
    yreal = s2_next_low(T, {kk{N+1}}, Tau, row0);
    ys = zeros(numel(Sn), P.FRESH_KICKS);
    for j = 1:P.FRESH_KICKS, ys(:, j) = s2_next_low(T, fresh(j), Tau, row0); end
    for gi = 1:3
        g = G{gi, 1};  u = G{gi, 2};
        f.rr_real(i, gi) = s2_mh_frac(sid(u), g(u), yreal(u));
        f.rr_mean(i, gi) = s2_mh_frac(sid(u), g(u), mean(ys(u, :), 2));
        one = arrayfun(@(j) s2_mh_frac(sid(u), g(u), ys(u, j)), 1:min(32, P.FRESH_KICKS));
        f.rr_sd(i, gi) = std(one);
    end
end
f.reent_real = nan(1, 6);  f.reent_mean = nan(1, 6);
if numel(R.rec.Tsnap) >= 8 && ~isempty(R.rec.Tsnap{8}) && size(S, 1) >= 10
    T = R.rec.Tsnap{8};  Sn = S(9, :).';
    th = s2_orient(T.a, T.b, T.c, T.d);
    sel = Sn > 2 & Sn <= 2.5;  ub = min(floor(abs(th(sel)) / 15), 5) + 1;
    yreal = s2_next_low(T, {kk{9}}, Tau, row0);
    ym = zeros(numel(Sn), 1);
    for j = 1:P.FRESH_KICKS, ym = ym + s2_next_low(T, fresh(j), Tau, row0) / P.FRESH_KICKS; end
    f.reent_real = (accumarray(ub, yreal(sel), [6 1]) ./ accumarray(ub, 1, [6 1])).';
    f.reent_mean = (accumarray(ub, ym(sel), [6 1]) ./ accumarray(ub, 1, [6 1])).';
end
end

function y = s2_next_low(T, kick, Tau, row0)
s = bandfig_map_step(T, kick{1}(:), numel(kick{1}), Tau, row0);
y = double(an_sigma(s.a, s.b, s.c, s.d) <= 2);
end

function rr = s2_mh_frac(sid, g, y)
m = max(sid);
n1 = accumarray(sid(g), 1, [m 1]);  n0 = accumarray(sid(~g), 1, [m 1]);
a = accumarray(sid(g), y(g), [m 1]);  c = accumarray(sid(~g), y(~g), [m 1]);
nn = n1 + n0;  ok = n1 > 0 & n0 > 0;
rr = sum(a(ok) .* n0(ok) ./ nn(ok)) / sum(c(ok) .* n1(ok) ./ nn(ok));
end

% ---------------------------------------------------------------- Part 4
function o = s2_part4a(R)
S = R.rec.S_T;  lp = log(S(:, R.pick));
high = S(:, R.pick) > 2;
ever = any(high, 1);
fate = zeros(1, size(lp, 2));
for i = 1:size(lp, 2)
    if ever(i)
        f = find(high(:, i), 1);
        if any(~high(f:end, i)), fate(i) = 1; else, fate(i) = 2; end
    end
end
q = zeros(3, size(S, 1));
for N = 1:size(S, 1), q(:, N) = an_quantile(log(S(N, :)), [0.1 0.5 0.9]).'; end
o = struct('lnS_pick', lp, 'fate', fate, 'lnJ', R.rec.lnJ, 'q', q);
end

function d = s2_circ_dx(a, b, cols)
d = abs(mod(a - b + cols/2, cols) - cols/2);
end

function o = s2_part4b(R, P, s5, cols)
fine = R.rec.fine;  C = R.N;
T = size(fine, 1);  tt = (0:T-1).' / P.NSUB;
nb = size(fine, 3);  xc = ((0:nb-1) + 0.5) * P.BIN;
ne = numel(P.LOGS_EDGES) - 1;
cus = zeros(0, 9);  brs = zeros(0, 10);  prof = zeros(0, 4, numel(P.PROFILE_U), 'single');
mat = zeros(1, ne);  matc = zeros(C, ne);
for k = 1:3
    cu = R.rec.cusps{k};
    A = reshape(fine(:, k, :), T, nb);
    [bl, lab] = bandfig_branches(A, 2, 1, xc, tt, cols);
    if ~isempty(bl)
        bl(:, 6) = accumarray(lab(lab > 0), A(lab > 0), [size(bl, 1) 1], @mean);
    else
        bl = zeros(0, 6);
    end
    mat = mat + sum(R.rec.mat(:, :, k), 1);  matc = matc + R.rec.mat(:, :, k);
    mb = -ones(size(cu, 1), 1);
    if ~isempty(cu) && ~isempty(bl)
        dt = abs(cu(:, 1) - bl(:, 2).');  dx = s2_circ_dx(cu(:, 2), bl(:, 4).', cols);
        dd = (dt / 0.5).^2 + (dx / 20).^2;  dd(dt > 0.5 | dx > 20) = Inf;
        [dmin, j] = min(dd, [], 2);
        mb(isfinite(dmin)) = j(isfinite(dmin));
    end
    bS = nan(size(bl, 1), 1);  bth = bS;  bt = bS;
    for jb = 1:size(bl, 1)
        ii = find(mb == jb);
        if ~isempty(ii)
            dd2 = ((cu(ii, 1) - bl(jb, 2)) / 0.5).^2 + (s2_circ_dx(cu(ii, 2), bl(jb, 4), cols) / 20).^2;
            [~, q] = min(dd2);  i0 = ii(q);
            bS(jb) = cu(i0, 5);  bth(jb) = cu(i0, 6);  bt(jb) = cu(i0, 1);
        end
    end
    cus = [cus; cu(:, 1:7), k*ones(size(cu, 1), 1), mb]; %#ok<AGROW>
    brs = [brs; bl, k*ones(size(bl, 1), 1), bS, bth, bt]; %#ok<AGROW>
    prof = cat(1, prof, R.rec.prof{k});
end
% columns of brs: [id, start, end, start x, peak, mean, band, S at cusp, theta at cusp, cusp time]
ncy = accumarray(min(max(floor(cus(:, 1)) + 1, 1), C), 1, [C 1]);
w = matc ./ max(sum(matc, 2), 1e-300);
o.mat_at_cusps = sum(w .* ncy, 1);
ed = P.LOGS_EDGES;
lg = log10(cus(:, 5));
o.hist_cusps = accumarray(min(max(floor((lg - ed(1)) / (ed(2) - ed(1))) + 1, 1), ne), 1, [ne 1]).';
e2 = 0:0.1:6;  n2 = numel(e2) - 1;
fold = @(h) h(1:2:2*n2) + h(2:2:2*n2);
fm = fold(mat);  o.rate = fold(o.hist_cusps) ./ max(fm, 1e-300);  o.rate(fm < 50) = NaN;
o.rate_edges = e2;  o.mat = mat;  o.cusps = cus;  o.branches = brs;  o.profiles = prof;  o.s5 = s5;
o.n_cusps = size(cus, 1);  o.n_matched = nnz(cus(:, 9) > 0);
o.n_branches = size(brs, 1);  o.n_branches_with_cusp = nnz(isfinite(brs(:, 8)));
end

% ---------------------------------------------------------------- figures
function allm = s2_load_modes(resDir, tag, own)
% this mode from memory, the other modes from their saved stage2_<mode>.mat
modes = {'annealed', 'quenched', 'cosine'};
allm = struct('mode', {}, 'res', {});
for i = 1:3
    if strcmp(modes{i}, own.mode)
        allm(end+1) = struct('mode', own.mode, 'res', {own.res}); %#ok<AGROW>
    else
        fn = fullfile(resDir, ['stage2_' modes{i} '.mat']);
        if isfile(fn)
            try
                t = load(fn, 's2save');
                allm(end+1) = struct('mode', modes{i}, 'res', {t.s2save.res}); %#ok<AGROW>
            catch
            end
        end
    end
end
end

function c = s2_mcol(mode)
switch mode
    case 'annealed', c = [0.122 0.467 0.706];
    case 'quenched', c = [1.000 0.498 0.055];
    otherwise,       c = [0.173 0.627 0.173];
end
end

function s = s2_mname(mode)
switch mode
    case 'annealed', s = 'annealed (new random kick every cycle)';
    case 'quenched', s = 'quenched (one random kick, repeated)';
    otherwise,       s = 'periodic (sine kick)';
end
end

function f = s2_figure(w, h)
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [20 20 w h]);
end

function h = s2_seedband(ax, x, Y, col, ls)
% mean over seeds as a line, +- sd as a band (one seed: just the line)
if nargin < 5, ls = '-'; end
x = x(:).';
m = s2_nanmean(Y);
if size(Y, 1) > 1
    s = s2_nanstd(Y);  ok = isfinite(m) & isfinite(s);
    if any(ok)
        patch('Parent', ax, 'XData', [x(ok) fliplr(x(ok))], 'YData', [m(ok) - s(ok), fliplr(m(ok) + s(ok))], ...
              'FaceColor', col, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    end
end
h = plot(ax, x, m, ls, 'Color', col, 'LineWidth', 1.6);
end

function s2_fig_1a(o, mode, folder, dpi)
f = s2_figure(1500, 680);
lim = [1, max([o.sc_prod; o.sc_true]) * 1.2];
ax = s2_sub(1, 2, 1);  hold(ax, 'on');
plot(ax, o.sc_prod, o.sc_true, '.', 'Color', [0 0 0], 'MarkerSize', 2);
C = kd3_palette();
h = plot(ax, lim, lim, '-', 'Color', C.ink, 'LineWidth', 1.5);
set(ax, 'XScale', 'log', 'YScale', 'log', 'Box', 'on');
xlabel(ax, 'S10 x S(11-15): stretch to cycle 10 times the stretch of cycles 11-15 alone');
ylabel(ax, 'true S15 (one M through all 15 cycles)');
title(ax, 'Keeping M: the product only bounds the truth from above');
legend(ax, h, {'y = x: the upper bound S15 <= S10 x S(11-15)'}, 'Location', 'northwest');
ax = s2_sub(1, 2, 2);  hold(ax, 'on');
plot(ax, o.sc_wrong, o.sc_true, '.', 'Color', [0 0 0], 'MarkerSize', 2);
plot(ax, lim, lim, '-', 'Color', C.ink, 'LineWidth', 1);
plot(ax, [2 2], lim, '-', 'Color', C.orange);  plot(ax, lim, [2 2], '-', 'Color', C.orange);
set(ax, 'XScale', 'log', 'YScale', 'log', 'Box', 'on');
xlabel(ax, 'S(11-15): M reset to the identity at cycle 10 (the WRONG way)');
ylabel(ax, 'true S15');
title(ax, {sprintf('Forgetting M at cycle 10: %d of %d parcels (%.1f%%)', o.n_changed, o.n, 100*o.n_changed/o.n), ...
           'change low (S <= 2) / not-low class (blue lines: S = 2)'});
bandfig_suptitle(f, ['Does the past matter? ' s2_mname(mode) ': true stretch vs restarting the count at cycle 10']);
bandfig_save(f, folder, '1A_restart_vs_true_stretch.png', dpi);
end

function s2_fig_1b(res, mode, folder, dpi)
f = s2_figure(1500, 1050);
Ns = res{1}.p1b.N;  ns = numel(res);
C = kd3_palette();
mk = {'o', 's', '^'};  cl = C.cat(1:3, :);
groups = {'re-entered before vs never', 'S two cycles ago above vs below the bin median', '1 vs >= 3 cycles since the last crossing'};
strata = {'S', 'S + orientation', 'S + orientation + position'};
for gi = 1:3
    ax = s2_sub(2, 2, gi);  hold(ax, 'on');
    hh = [];
    for si = 1:3
        v = zeros(ns, numel(Ns));
        for k = 1:ns, v(k, :) = res{k}.p1b.rr(:, gi, si).'; end
        m = mean(v, 1);
        if ns > 1
            e = 2.776 * std(v, 0, 1) / sqrt(ns);  lo = m - e;  hi = m + e;
        else
            lo = res{1}.p1b.lo(:, gi, si).';  hi = res{1}.p1b.hi(:, gi, si).';
        end
        xs = Ns + (si - 2) * 0.35;
        plot(ax, [xs; xs], [lo; hi], '-', 'Color', cl(si, :));
        hh = [hh, plot(ax, xs, m, mk{si}, 'Color', cl(si, :), 'MarkerFaceColor', cl(si, :))]; %#ok<AGROW>
    end
    patch('Parent', ax, 'XData', [Ns(1)-1 Ns(end)+1 Ns(end)+1 Ns(1)-1], 'YData', [0.95 0.95 1.05 1.05], ...
          'FaceColor', [0 0.6 0], 'FaceAlpha', 0.12, 'EdgeColor', 'none');
    plot(ax, [Ns(1)-1 Ns(end)+1], [1 1], '-', 'Color', C.ink);
    set(ax, 'XTick', Ns, 'XLim', [Ns(1)-1 Ns(end)+1], 'Box', 'on');
    xlabel(ax, 'cycle N (current state)');
    ylabel(ax, {'risk ratio of S <= 2 at N+1', '(group 1 / group 0, Mantel-Haenszel)'});
    title(ax, groups{gi});
    if gi == 1
        legend(ax, hh, strcat({'controlling for '}, strata), 'Location', 'best');
        if ns > 1, bt = 'bars: 95% interval over seeds'; else, bt = 'bars: 95% interval within the run (too narrow: one kick per step)'; end
        title(ax, {groups{gi}, bt});
    end
end
ax = s2_sub(2, 2, 4);  hold(ax, 'on');  hh = [];
for gi = 1:3
    v = zeros(ns, numel(Ns));
    for k = 1:ns, v(k, :) = res{k}.p1b.dmed(:, gi, 2).'; end
    hh = [hh, plot(ax, Ns + (gi - 2)*0.3, mean(v, 1), [mk{gi} '-'], 'Color', cl(gi, :))]; %#ok<AGROW>
end
plot(ax, [Ns(1)-1 Ns(end)+1], [0 0], '-', 'Color', C.ink);
set(ax, 'XTick', Ns, 'XLim', [Ns(1)-1 Ns(end)+1], 'Box', 'on');
xlabel(ax, 'cycle N');
ylabel(ax, {'difference in median ln(S_{N+1} / S_N)', '(group 1 - group 0, within S + orientation bins)'});
title(ax, 'Next-step stretch growth, same comparison');
legend(ax, hh, groups, 'Location', 'best', 'FontSize', 8);
bandfig_suptitle(f, sprintf('Does the past matter beyond the current M? %s  (1 = no memory; green band 1 +- 0.05)', mode));
bandfig_save(f, folder, '1B_memory_test.png', dpi);
end

function s2_fig_1c(res, P, folder, dpi)
if isempty(res{1}.p1c.t0), return; end
f = s2_figure(1000, 720);  ax = axes('Parent', f);  hold(ax, 'on');
t0 = res{1}.p1c.t0;  cl = kd3_steps(numel(t0) + 1);  hh = [];  lab = {};
for i = 1:numel(t0)
    Pm = zeros(numel(res), numel(P.S_GRID));
    for k = 1:numel(res), Pm(k, :) = res{k}.p1c.P(i, :); end
    hh = [hh, plot(ax, P.S_GRID, mean(Pm, 1), '-', 'Color', cl(i, :), 'LineWidth', 2)]; %#ok<AGROW>
    plot(ax, repmat(P.S_GRID, numel(res), 1).', Pm.', 'o', 'Color', cl(i, :), 'MarkerSize', 3);
    lab{end+1} = sprintf('window of kicks %d-%d', t0(i) + 1, t0(i) + 10); %#ok<AGROW>
end
set(ax, 'XScale', 'log', 'YScale', 'log', 'Box', 'on');  grid(ax, 'on');
xlabel(ax, 's');  ylabel(ax, 'P(S <= s) after 10 kicks, every pixel');
title(ax, {'Does the start cycle matter? Annealed: 10-kick windows starting at different cycles', '(dots = individual seeds)'});
legend(ax, hh, lab, 'Location', 'southeast');
bandfig_save(f, folder, '1C_start_cycle.png', dpi);
end

function s2_fig_2a_heat(res, P, mode, folder, dpi)
Pm = zeros(size(res{1}.p2a.P));
for k = 1:numel(res), Pm = Pm + res{k}.p2a.P / numel(res); end
f = s2_figure(1050, 720);  ax = axes('Parent', f);
L = log10(max(Pm, 1e-12));  L(Pm <= 0) = NaN;
imagesc(ax, log10(P.S_GRID), 0:size(Pm, 1)-1, L);
set(ax, 'YDir', 'normal');  colormap(ax, kd3_blues(256));  caxis(ax, [-5 0]);
C = kd3_palette();
hold(ax, 'on');
contour(ax, log10(P.S_GRID), 0:size(Pm, 1)-1, log10(max(Pm, 1e-12)), [-4 -3 -2 -1], '-', 'LineColor', C.ink2, 'LineWidth', 0.6);
plot(ax, log10([2 2]), [0 size(Pm, 1)-1], ':', 'Color', C.orange);
tk = [1 2 5 10 100 1000 1e4];  set(ax, 'XTick', log10(tk), 'XTickLabel', arrayfun(@(v) sprintf('%g', v), tk, 'UniformOutput', false));
cb = colorbar(ax);
bandfig_cbar(cb, -5:0, {'1e-5', '1e-4', '0.001', '0.01', '0.1', '1'}, 'P(S <= s)   (white lines: 1e-4, 1e-3, 0.01, 0.1)');
xlabel(ax, 'threshold s');  ylabel(ax, 'cycle N');
title(ax, ['Share of the picture with S <= s, for every s and every cycle: ' s2_mname(mode)]);
bandfig_save(f, folder, '2A_share_below_s_heat_map.png', dpi);
end

function s2_fig_2a_rate(allm, P, folder, dpi)
f = s2_figure(1050, 720);  ax = axes('Parent', f);  hold(ax, 'on');  hh = [];  lab = {};
for i = 1:numel(allm)
    r = allm(i).res;  Y = zeros(numel(r), numel(P.S_GRID));
    for k = 1:numel(r), Y(k, :) = r{k}.p2a.rate; end
    hh = [hh, s2_seedband(ax, P.S_GRID, Y, s2_mcol(allm(i).mode))]; %#ok<AGROW>
    lab{end+1} = s2_mname(allm(i).mode); %#ok<AGROW>
end
yl = get(ax, 'YLim');  plot(ax, [2 2], yl, ':', 'Color', kd3_pal('ink'));
set(ax, 'XScale', 'log', 'Box', 'on');  grid(ax, 'on');
xlabel(ax, 'threshold s');  ylabel(ax, {'decay rate of P(S <= s) per cycle', '(slope of -ln P over cycles 10 to the end)'});
title(ax, 'Low stretch without the number 2: how fast the share below s disappears, for every s');
legend(ax, hh, lab, 'Location', 'northeast');
bandfig_save(f, folder, '2A_decay_rate_vs_threshold.png', dpi);
end

function s2_fig_2b(allm, P, folder, dpi)
f = s2_figure(1900, 680);
ls = {':', '-', '--'};
ax1 = s2_sub(1, 3, 1);  hold(ax1, 'on');  ax2 = s2_sub(1, 3, 2);  hold(ax2, 'on');  ax3 = s2_sub(1, 3, 3);  hold(ax3, 'on');
h1 = [];  l1 = {};  h2 = [];  l2 = {};  h3 = [];  l3 = {};
for i = 1:numel(allm)
    r = allm(i).res;  m = allm(i).mode;  col = s2_mcol(m);
    C = size(r{1}.p2b.sq, 1) - 1;
    for qi = 1:3
        Y = zeros(numel(r), C + 1);
        for k = 1:numel(r), Y(k, :) = log(r{k}.p2b.sq(:, qi)).'; end
        h1 = [h1, s2_seedband(ax1, 0:C, Y, col, ls{qi})]; %#ok<AGROW>
        l1{end+1} = sprintf('%s, q = %g%%', m, 100 * P.Q_LIST(qi)); %#ok<AGROW>
        Y = zeros(numel(r), C);
        for k = 1:numel(r), Y(k, :) = r{k}.p2b.branch_enrich(:, qi).'; end
        h3 = [h3, s2_seedband(ax3, 1:C, Y, col, ls{qi})]; %#ok<AGROW>
        l3{end+1} = sprintf('%s, q = %g%%', m, 100 * P.Q_LIST(qi)); %#ok<AGROW>
    end
    kl = [1 3 5];
    for ki = 1:3
        Y = zeros(numel(r), C + 1);
        for k = 1:numel(r), Y(k, :) = r{k}.p2b.pers(2, :, ki); end
        lsk = {'-', '--', ':'};
        h2 = [h2, s2_seedband(ax2, 0:C, Y, col, lsk{ki})]; %#ok<AGROW>
        l2{end+1} = sprintf('%s, %d cycle(s) later', m, kl(ki)); %#ok<AGROW>
    end
end
xlabel(ax1, 'cycle N');  ylabel(ax1, 'ln s_q(N)');  set(ax1, 'Box', 'on');
title(ax1, {'Relative threshold: the q-quantile of S', '(dotted 1%, solid 5%, dashed 10%)'});
legend(ax1, h1, l1, 'Location', 'northwest', 'FontSize', 8);
plot(ax2, get(ax2, 'XLim'), [0.05 0.05], ':', 'Color', kd3_pal('ink'));  set(ax2, 'YLim', [0 1], 'Box', 'on');
xlabel(ax2, 'cycle N');  ylabel(ax2, 'fraction still in the least-stretched 5%');
title(ax2, {'Persistence of the least-stretched 5%', '(dotted black line = chance)'});
legend(ax2, h2, l2, 'Location', 'northwest', 'FontSize', 8);
plot(ax3, get(ax3, 'XLim'), [1 1], ':', 'Color', kd3_pal('ink'));  set(ax3, 'Box', 'on');
xlabel(ax3, 'cycle N');  ylabel(ax3, 'enrichment = share / q');
title(ax3, {'Is branch material (amount >= 2) among the', 'least-stretched q% of the picture? (1 = by chance)'});
legend(ax3, h3, l3, 'Location', 'northwest', 'FontSize', 8);
bandfig_suptitle(f, 'Low stretch without the number 2: a threshold that moves with the run');
bandfig_save(f, folder, '2B_relative_threshold.png', dpi);
end

function s2_fig_3b(o, mode, folder, dpi)
if isempty(o.N), return; end
n = numel(o.N);
f = s2_figure(480 * n + 120, 760);
mag = kd3_brightmap(256);
for i = 1:n
    ax = s2_sub(1, n, i);
    image('Parent', ax, 'XData', [-82.5 82.5], 'YData', 0.5 * (o.eS([1 end-1]) + o.eS([2 end])), ...
          'CData', s2_rgb(reshape(o.heat(i, :, :), numel(o.eS) - 1, 12), mag, [-1 2.5]));
    set(ax, 'YDir', 'normal', 'YLim', [0 4.5], 'XLim', [-90 90], 'XTick', -90:30:90, 'Box', 'on');
    colormap(ax, mag);  caxis(ax, [-1 2.5]);
    xlabel(ax, {'orientation now (deg)', '0 = upright, + = leaning right'});
    if i == 1, ylabel(ax, 'log10 S'); end
    title(ax, {sprintf('cycle %d', o.N(i)), sprintf('explained: S %.0f%%, orientation %.0f%%', 100*o.r2(i, 1:2)), ...
               sprintf('S + orientation %.0f%%, + launch direction %.0f%%', 100*o.r2(i, 3:4))}, 'FontSize', 9);
    if i == n
        cb = colorbar(ax);
        try, set(get(cb, 'Label'), 'String', 'median log10 brightness (1/|a|)'); catch, ylabel(cb, 'median log10 brightness (1/|a|)'); end
    end
end
bandfig_suptitle(f, ['Brightness of band material, 1/|a|: what sets it? ' s2_mname(mode) '  (white: fewer than 20 points)']);
bandfig_save(f, folder, '3B_brightness_vs_stretch_and_orientation.png', dpi);
end

function s2_fig_3c(allm, P, folder, dpi)
f = s2_figure(1700, 680);
ax = s2_sub(1, 2, 1);  hold(ax, 'on');
cen = (0:5) * 15 + 7.5;
hh = plot(ax, cen, P.REENTRY_REF, 's--', 'Color', kd3_pal('ink'), 'MarkerSize', 8, 'MarkerFaceColor', 'w');  lab = {'random-matrix model (reference)'};
for i = 1:numel(allm)
    r = allm(i).res;  j = find(r{1}.p3c.N == 8, 1);
    if isempty(j), continue; end
    Pu = zeros(numel(r), 6);  nu = zeros(1, 6);
    for k = 1:numel(r), Pu(k, :) = r{k}.p3c.p_unsigned(j, :);  nu = nu + r{k}.p3c.n_unsigned(j, :); end
    m = mean(Pu, 1);  se = sqrt(m .* (1 - m) ./ max(nu, 1));
    col = s2_mcol(allm(i).mode);
    plot(ax, [cen; cen], [m - 2*se; m + 2*se], '-', 'Color', col);
    hh = [hh, plot(ax, cen, m, 'o-', 'Color', col, 'MarkerFaceColor', col)]; %#ok<AGROW>
    lab{end+1} = [allm(i).mode ', 2-D tracers']; %#ok<AGROW>
end
set(ax, 'XTick', 0:15:90, 'Box', 'on');  grid(ax, 'on');
xlabel(ax, 'orientation now, degrees from upright (either side)');
ylabel(ax, 'P(S <= 2 at N+1 | 2 < S <= 2.5 at N)');
title(ax, 'Cycle 8: re-entry vs orientation');
legend(ax, hh, lab, 'Location', 'northeast');
ax = s2_sub(1, 2, 2);  hold(ax, 'on');  hh = [];  lab = {};  lst = {'-', '--', ':', '-.'};
cs = -82.5:15:82.5;
for i = 1:numel(allm)
    r = allm(i).res;
    for j = 1:numel(r{1}.p3c.N)
        Pm = zeros(1, 12);
        for k = 1:numel(r), Pm = Pm + r{k}.p3c.p_signed(j, :) / numel(r); end
        hh = [hh, plot(ax, cs, Pm, lst{mod(j-1, 4)+1}, 'Color', s2_mcol(allm(i).mode))]; %#ok<AGROW>
        lab{end+1} = sprintf('%s, cycle %d', allm(i).mode, r{1}.p3c.N(j)); %#ok<AGROW>
    end
end
set(ax, 'XTick', -90:30:90, 'Box', 'on');  grid(ax, 'on');
xlabel(ax, 'orientation now (deg; + = leaning right)');  ylabel(ax, 'P(S <= 2 at N+1)');
title(ax, 'Signed orientation, every cycle tested');
legend(ax, hh, lab, 'Location', 'northeast', 'FontSize', 8);
bandfig_suptitle(f, 'Re-entry into S <= 2 depends on which way the stretched material points');
bandfig_save(f, folder, '3C_reentry_vs_orientation.png', dpi);
end

function m = s2_twilight(n)
A = [0.8858 0.8500 0.8880; 0.7675 0.8098 0.8325; 0.5830 0.7096 0.7793; 0.4480 0.5924 0.7557; ...
     0.3841 0.4614 0.7309; 0.3699 0.3164 0.6770; 0.3506 0.1660 0.5615; 0.2701 0.0755 0.3606; ...
     0.1849 0.0794 0.2131; 0.2913 0.0749 0.2576; 0.4538 0.1162 0.3097; 0.5966 0.2072 0.3126; ...
     0.6981 0.3383 0.3221; 0.7626 0.4872 0.3868; 0.8003 0.6410 0.5373; 0.8489 0.7799 0.7466; ...
     0.8857 0.8500 0.8857];
m = interp1(linspace(0, 1, size(A, 1)), A, linspace(0, 1, n));
end

function [pic, S, th] = s2_picture_and_M(img0, kk, N, Tau, row0, tLast, win)
% The exact picture at time (N-1) + tLast: every pixel traced back to where its
% material started (nearest pixel of img0), and the monodromy of that material.
[H, W, ~] = size(img0);
if nargin < 7 || isempty(win), win = [0 W 0 H]; end
[xs, ys] = meshgrid(win(1):win(2)-1, win(3):win(4)-1);
x = xs(:);  y = ys(:);
x = x - tLast * Tau * (y - row0);
dp = kk{N}(:);  xf = floor(x);  i0 = mod(xf, W);
y = y - (dp(i0+1) + (dp(mod(i0+1, W)+1) - dp(i0+1)) .* (x - xf));
for k = N-1:-1:1
    dp = kk{k}(:);
    x = x - Tau * (y - row0);  xf = floor(x);  i0 = mod(xf, W);
    y = y - (dp(i0+1) + (dp(mod(i0+1, W)+1) - dp(i0+1)) .* (x - xf));
end
iy = mod(round(y), H) + 1;  ix = mod(round(x), W) + 1;  li = iy + H * (ix - 1);
pic = zeros(numel(x), 3);
for c = 1:3, Pc = img0(:, :, c);  pic(:, c) = Pc(li); end
st = struct('x', x, 'y', y, 'a', ones(size(x)), 'b', zeros(size(x)), 'c', zeros(size(x)), 'd', ones(size(x)));
for k = 1:N-1, st = bandfig_map_step(st, kk{k}(:), W, Tau, row0); end
dp = kk{N}(:);  xx = st.x;  xf = floor(xx);  i0 = mod(xf, W);
fp = dp(mod(i0+1, W)+1) - dp(i0+1);
st.y = st.y + dp(i0+1) + fp .* (xx - xf);
st.c = st.c + fp .* st.a;  st.d = st.d + fp .* st.b;
st.a = st.a + tLast * Tau * st.c;  st.b = st.b + tLast * Tau * st.d;
S = reshape(an_sigma(st.a, st.b, st.c, st.d), size(xs));
th = reshape(s2_orient(st.a, st.b, st.c, st.d), size(xs));
pic = reshape(pic, [size(xs) 3]);
end

function im = s2_overlay_S(pic, S, cmapS)
nC = size(cmapS, 1);
ci = min(nC, floor(min(max(log(max(S, 1)) / log(15), 0), 1) * nC) + 1);
im = pic;
for c = 1:3, im(:, :, c) = 0.72 * pic(:, :, c) + 0.28 * reshape(cmapS(ci, c), size(S)); end
end

function im = s2_overlay_theta(pic, S, th)
tw = s2_twilight(256);
ci = min(256, floor((th + 90) / 180 * 256) + 1);
al = 0.75 * min(max(log(max(S, 1)) / log(15), 0), 1);
im = pic;
for c = 1:3, im(:, :, c) = (1 - al) .* pic(:, :, c) + al .* reshape(tw(ci, c), size(S)); end
end

function s2_fig_3d(R, img0, cmapS, mode, folder, dpi)
Ns = [3 8 13];  Ns = Ns(Ns <= R.N);
if isempty(Ns), return; end
[H, W, ~] = size(img0);
for kind = 1:2
    f = s2_figure(600 * numel(Ns) + 160, 720);
    for i = 1:numel(Ns)
        [pic, S, th] = s2_picture_and_M(img0, R.kicks, Ns(i), R.Tau_, R.row0_, 1);
        if kind == 1, im = s2_overlay_S(pic, S, cmapS); else, im = s2_overlay_theta(pic, S, th); end
        ax = axes('Parent', f, 'Units', 'pixels', 'Position', [20 + 600*(i-1), 40, 580, 580]);
        image('Parent', ax, 'XData', [0 W-1], 'YData', [0 H-1], 'CData', min(max(im, 0), 1));
        hold(ax, 'on');
        contour(ax, 0:W-1, 0:H-1, S, [2 2], '-', 'LineColor', kd3_pal('orange'), 'LineWidth', 1.5);
        set(ax, 'YDir', 'reverse', 'XLim', [-0.5 W-0.5], 'YLim', [-0.5 H-0.5], 'XTick', [], 'YTick', [], 'DataAspectRatio', [1 1 1]);
        title(ax, sprintf('cycle %d', Ns(i)));
        clear pic S th im
    end
    if kind == 2
        axc = axes('Parent', f, 'Units', 'pixels', 'Position', [600*numel(Ns) + 40, 120, 20, 420]);
        image('Parent', axc, 'XData', [0 1], 'YData', [-90 90], 'CData', reshape(s2_twilight(256), 256, 1, 3));
        set(axc, 'YDir', 'normal', 'XTick', [], 'YAxisLocation', 'right', 'YTick', -90:45:90);
        ylabel(axc, {'orientation of the stretch now (deg)', '0 = upright, +-90 = flat'});
        bandfig_suptitle(f, [s2_mname(mode) ': overlay colour = which way the material is stretched, strength = log S; white line S = 2']);
        bandfig_save(f, folder, '3D_picture_orientation.png', dpi);
    else
        bandfig_suptitle(f, [s2_mname(mode) ': the picture with the stretch overlay (S, log scale); white line S = 2']);
        bandfig_save(f, folder, '3D_picture_stretch.png', dpi);
    end
end
end

function s2_fig_4a(allm, folder, dpi)
f = s2_figure(2000, 700);
fcol = [0.173 0.627 0.173; 1.000 0.498 0.055; 0.5 0.5 0.5];
flab = {'never above S = 2', 'left S <= 2 and came back', 'left S <= 2 for good'};
pos = struct('annealed', 1, 'quenched', 3);
for i = 1:numel(allm)
    m = allm(i).mode;
    if ~isfield(pos, m), continue; end
    o = allm(i).res{1}.p4a;
    ax = s2_sub(1, 3, pos.(m));  hold(ax, 'on');
    Ns = 0:size(o.lnS_pick, 1) - 1;
    hb = patch('Parent', ax, 'XData', [Ns fliplr(Ns)], 'YData', [o.q(1, :) fliplr(o.q(3, :))], ...
               'FaceColor', [0.85 0.85 0.85], 'EdgeColor', 'none');
    hh = hb;  lab = {'10-90% of all parcels'};
    for fi = [3 2 1]
        sel = o.fate == fi - 1;
        if any(sel), plot(ax, Ns, o.lnS_pick(:, sel), '-', 'Color', fcol(fi, :), 'LineWidth', 0.4); end
        hh = [hh, plot(ax, NaN, NaN, '-', 'Color', fcol(fi, :), 'LineWidth', 1.5)]; %#ok<AGROW>
        lab{end+1} = sprintf('%s (%d)', flab{fi}, nnz(sel)); %#ok<AGROW>
    end
    C = kd3_palette();
    hh = [hh, plot(ax, Ns, o.q(2, :), '-', 'Color', C.ink, 'LineWidth', 2)];  lab{end+1} = 'median of all parcels';
    plot(ax, [Ns(1) Ns(end)], log([2 2]), ':', 'Color', C.orange);
    set(ax, 'Box', 'on');  xlabel(ax, 'kick number N');  ylabel(ax, 'ln S');
    title(ax, [s2_mname(m) ': 300 random pieces']);
    legend(ax, hh, lab, 'Location', 'northwest', 'FontSize', 8);
    if strcmp(m, 'annealed')
        ax = s2_sub(1, 3, 2);  hold(ax, 'on');
        dl = diff(o.lnS_pick, 1, 1);  Nk = 1:size(dl, 1);
        lj = sort(o.lnJ, 2);  j90 = lj(:, round(0.9 * size(lj, 2))).';
        h1 = patch('Parent', ax, 'XData', [Nk fliplr(Nk)], 'YData', [-j90 fliplr(j90)], 'FaceColor', C.orange, ...
                   'FaceAlpha', 0.12, 'EdgeColor', 'none');
        plot(ax, Nk, dl, '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.3);
        h2 = plot(ax, NaN, NaN, '-', 'Color', [0.5 0.5 0.5]);
        h3 = plot(ax, Nk, median(o.lnJ, 2).', '-', 'Color', C.orange, 'LineWidth', 1.5);
        h4 = plot(ax, Nk, median(dl, 2).', '-', 'Color', C.ink, 'LineWidth', 2);
        plot(ax, [Nk(1) Nk(end)], [0 0], '-', 'Color', C.ink);
        set(ax, 'Box', 'on');  xlabel(ax, 'kick number N');  ylabel(ax, 'change of ln S at this kick');
        title(ax, 'annealed: change per kick (below 0 = that kick un-stretched it)');
        legend(ax, [h2 h1 h3 h4], {'ln(S_N / S_{N-1}) of each piece', ...
               '+- ln sigma_{max}(J_N): the most one kick can stretch or un-stretch (90th pct)', ...
               'ln sigma_{max}(J_N), median', 'median change'}, 'Location', 'southeast', 'FontSize', 8);
    end
end
bandfig_suptitle(f, 'How the stretch of individual pieces of material grows, and sometimes shrinks, kick by kick');
bandfig_save(f, folder, '4A_stretch_kick_by_kick.png', dpi);
end

function s2_fig_4b(allm, Sst, folder, dpi)
P0 = allm(1).res{1};
ed = 0:0.05:12;  cc = 10.^(0.5 * (ed(1:end-1) + ed(2:end)));
nm = numel(allm);
% (i) where cusps are born
f = s2_figure(820 * nm, 650);
for i = 1:nm
    r = allm(i).res;  hc = 0;  hm = 0;
    for k = 1:numel(r), hc = hc + r{k}.p4b.hist_cusps;  hm = hm + r{k}.p4b.mat_at_cusps; end
    ax = s2_sub(1, nm, i);  hold(ax, 'on');
    h1 = stairs(ax, cc, hc / max(sum(hc), 1) / 0.05, '-', 'Color', s2_mcol(allm(i).mode), 'LineWidth', 2);
    C = kd3_palette();
    h2 = stairs(ax, cc, hm / max(sum(hm), 1e-300) / 0.05, '-', 'Color', C.ink, 'LineWidth', 1.2);
    yl = get(ax, 'YLim');  h3 = plot(ax, [2 2], yl, ':', 'Color', C.orange);
    set(ax, 'XScale', 'log', 'XLim', [1 1e4], 'Box', 'on');
    xlabel(ax, 'S');  ylabel(ax, 'density per decade');
    title(ax, sprintf('%s: %d cusps', allm(i).mode, round(sum(hc))));
    legend(ax, [h1 h2 h3], {'S of the material at each cusp', 'S of all centre-line material at the same moments', 'S = 2'}, ...
           'Location', 'northeast', 'FontSize', 8);
end
bandfig_suptitle(f, 'Are cusps born in low- or high-stretch material? (band centre lines, exact)');
bandfig_save(f, folder, '4B_i_stretch_at_cusps.png', dpi);
% (ii) cusp rate per unit material
f = s2_figure(1050, 700);  ax = axes('Parent', f);  hold(ax, 'on');  hh = [];  lab = {};
e2 = P0.p4b.rate_edges;  c2 = 10.^(0.5 * (e2(1:end-1) + e2(2:end)));
for i = 1:nm
    r = allm(i).res;  Y = zeros(numel(r), numel(c2));  s5 = zeros(1, numel(r));
    for k = 1:numel(r), Y(k, :) = r{k}.p4b.rate;  s5(k) = r{k}.p4b.s5; end
    Y(Y <= 0) = NaN;
    hh = [hh, s2_seedband(ax, c2, Y, s2_mcol(allm(i).mode))]; %#ok<AGROW>
    lab{end+1} = allm(i).mode; %#ok<AGROW>
    hh = [hh, plot(ax, median(s5)*[1 1], [1e-5 1], '--', 'Color', s2_mcol(allm(i).mode))]; %#ok<AGROW>
    lab{end+1} = sprintf('%s: 5%% quantile of S (median over cycles 10+)', allm(i).mode); %#ok<AGROW>
end
C = kd3_palette();
hh = [hh, plot(ax, [2 2], [1e-5 1], ':', 'Color', C.orange, 'LineWidth', 1.2)];  lab{end+1} = 'S = 2';
hh = [hh, plot(ax, Sst*[1 1], [1e-5 1], '-.', 'Color', C.purple, 'LineWidth', 1.2)];  lab{end+1} = sprintf('S* = xi / w = %.2f (hypothesis)', Sst);
set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', [1 1e4], 'Box', 'on');  grid(ax, 'on');
xlabel(ax, 'S of the material');  ylabel(ax, 'cusps per launch px of line per cycle');
title(ax, 'How often material of a given stretch gives birth to a cusp');
legend(ax, hh, lab, 'Location', 'southeast', 'FontSize', 8);
bandfig_save(f, folder, '4B_ii_cusp_rate_vs_stretch.png', dpi);
% (iii) branches vs S at their cusp
f = s2_figure(1500, 1100);
mm = {};  for i = 1:nm, if any(strcmp(allm(i).mode, {'annealed', 'quenched'})), mm{end+1} = i; end, end %#ok<AGROW>
for jj = 1:numel(mm)
    i = mm{jj};  r = allm(i).res;  br = zeros(0, 10);
    for k = 1:numel(r), br = [br; r{k}.p4b.branches]; end %#ok<AGROW>
    ok = isfinite(br(:, 8));
    for row = 1:2
        ax = s2_sub(2, 2, (row - 1)*2 + jj);  hold(ax, 'on');
        if row == 1, yv = br(ok, 3) - br(ok, 2); yl = 'lifetime (cycles)'; else, yv = br(ok, 6); yl = 'mean amount over the branch'; end
        plot(ax, br(ok, 8), yv, 'o', 'Color', s2_mcol(allm(i).mode), 'MarkerFaceColor', s2_mcol(allm(i).mode), 'MarkerSize', 5);
        if nnz(ok) >= 6
            q = an_quantile(log10(br(ok, 8)), linspace(0, 1, 6));
            bi = min(max(sum(log10(br(ok, 8)) >= q(2:end-1), 2) + 1, 1), 5);
            md = arrayfun(@(b) median(yv(bi == b)), 1:5);
            plot(ax, 10.^(0.5 * (q(1:end-1) + q(2:end))), md, 's-', 'Color', C.ink, 'LineWidth', 2);
        end
        yy = get(ax, 'YLim');  plot(ax, [2 2], yy, ':', 'Color', C.orange);  plot(ax, Sst*[1 1], yy, '-.', 'Color', C.purple);
        set(ax, 'XScale', 'log', 'Box', 'on');
        xlabel(ax, 'S of the material at the branch''s cusp');  ylabel(ax, yl);
        title(ax, sprintf('%s: %d of %d branches matched to a cusp', allm(i).mode, nnz(ok), size(br, 1)));
    end
end
bandfig_suptitle(f, 'Do branches born in low-stretch material live longer or shine brighter? (black: binned medians)');
bandfig_save(f, folder, '4B_iii_branches_vs_stretch_at_cusp.png', dpi);
% (iv) S profile around cusps
f = s2_figure(820 * nm, 650);
U = -40:40;  lagl = [0 1 2 4];
for i = 1:nm
    r = allm(i).res;  pr = zeros(0, 4, numel(U), 'single');
    for k = 1:numel(r), pr = cat(1, pr, r{k}.p4b.profiles); end
    ax = s2_sub(1, nm, i);  hold(ax, 'on');  hh = [];  lab = {};  cl = kd3_steps(4);
    for li = 1:4
        v = double(reshape(pr(:, li, :), size(pr, 1), numel(U)));
        ok = all(isfinite(v), 2);
        if nnz(ok) < 10, continue; end
        hh = [hh, plot(ax, U, median(v(ok, :), 1), '-', 'Color', cl(li, :), 'LineWidth', 2)]; %#ok<AGROW>
        lab{end+1} = sprintf('%d cycle(s) after the cusp (%d cusps)', lagl(li), nnz(ok)); %#ok<AGROW>
    end
    plot(ax, [U(1) U(end)], [2 2], ':', 'Color', C.orange);
    set(ax, 'YScale', 'log', 'Box', 'on');
    xlabel(ax, 'distance along the line from the cusp (launch px)');  ylabel(ax, 'median S');
    title(ax, allm(i).mode);
    if ~isempty(hh), legend(ax, hh, lab, 'Location', 'northwest', 'FontSize', 8); end
end
bandfig_suptitle(f, 'Stretch along the line around a cusp, at the cusp and later');
bandfig_save(f, folder, '4B_iv_stretch_profile_around_cusps.png', dpi);
end

function s2_fig_4b_example(R, b4, img0, cmapS, folder, dpi)
% worked example: the red-band cusp nearest (cycle 2.44, x 765)
cu = b4.cusps;  red = cu(cu(:, 8) == 1, :);
if isempty(red), return; end
cols = size(img0, 2);
[~, i] = min(((red(:, 1) - 2.44) / 0.1).^2 + (s2_circ_dx(red(:, 2), 765, cols) / 30).^2);
tc = red(i, 1);  xc = red(i, 2);  yc = red(i, 3);
N = ceil(tc);  t = tc - (N - 1);
Tau = R.Tau_;  row0 = R.row0_;
win = [round(xc) - 180, round(xc) + 180, round(yc) - 130, round(yc) + 130];
[pic, S] = s2_picture_and_M(img0, R.kicks, N, Tau, row0, t, win);
L = s2_line_new(R.L0_y(1), cols);
for k = 1:N-1, L = s2_line_step(L, R.kicks{k}, Tau, row0, cols); end
[~, D] = s2_line_step(L, R.kicks{N}, Tau, row0, cols);
[a, b, c, d] = s2_drift_M(D, t);
xl = D.xl + t * Tau * (D.yk - row0);  xr = xl + a .* D.L;  yl = D.yk;  yr = yl + c .* D.L;
Sl = an_sigma(a, b, c, d);
x0 = win(1) + mod(xl - win(1), cols);  x1 = x0 + (xr - xl);
sel = x0 < win(2) & yl > win(3) & yl < win(4);
f = s2_figure(1250, 1400);
ax = axes('Parent', f, 'Units', 'pixels', 'Position', [90 640 980 707]);
image('Parent', ax, 'XData', [win(1) win(2)-1], 'YData', [win(3) win(4)-1], 'CData', min(max(s2_overlay_S(pic, S, cmapS), 0), 1));
hold(ax, 'on');
C = kd3_palette();  oc = kd3_outline_color();
contour(ax, win(1):win(2)-1, win(3):win(4)-1, S, [2 2], '-', 'LineColor', C.orange, 'LineWidth', 1.5);
pl = plasma_(64);  lv = min(max(round((log10(Sl(sel)) - 0) / log10(50) * 63) + 1, 1), 64);
xs0 = x0(sel);  xs1 = x1(sel);  ys0 = yl(sel);  ys1 = yr(sel);
for lvl = unique(lv).'
    m = lv == lvl;
    X = [xs0(m) xs1(m) nan(nnz(m), 1)].';  Y = [ys0(m) ys1(m) nan(nnz(m), 1)].';
    plot(ax, X(:), Y(:), '-', 'Color', pl(lvl, :), 'LineWidth', 3);
end
plot(ax, xc, yc, 'p', 'MarkerSize', 24, 'MarkerFaceColor', oc, 'MarkerEdgeColor', C.ink, 'LineWidth', 1.5);
set(ax, 'YDir', 'reverse', 'XLim', [win(1) win(2)], 'YLim', [win(3) win(4)], 'DataAspectRatio', [1 1 1], 'Box', 'on');
xlabel(ax, 'x (px)');  ylabel(ax, 'y (px)');
title(ax, {sprintf('Cycle %.3f, red band: the cusp (star) where the centre line first stands exactly upright; S there = %.2f', tc, red(i, 5)), ...
           'the centre line is coloured by its own S (dark = low, yellow = 50+)'});
ax = axes('Parent', f, 'Units', 'pixels', 'Position', [90 80 980 470]);
fine = reshape(R.rec.fine(:, 1, :), size(R.rec.fine, 1), size(R.rec.fine, 3));
tt = (0:size(fine, 1)-1).' / (size(fine, 1) - 1) * R.N;
xcs = ((0:size(fine, 2)-1) + 0.5) * (cols / size(fine, 2));
imagesc(ax, xcs, tt, log10(max(fine, 0.05)));
set(ax, 'YDir', 'normal');  colormap(ax, kd3_brightmap(256));  caxis(ax, log10([0.05 50]));
hold(ax, 'on');
[~, lab] = bandfig_branches(fine, 2, 1, xcs, tt, cols);
if any(lab(:) > 0), contour(ax, xcs, tt, double(lab > 0), [0.5 0.5], '-', 'LineColor', oc, 'LineWidth', 1); end
plot(ax, xc, tc, 'p', 'MarkerSize', 22, 'MarkerFaceColor', oc, 'MarkerEdgeColor', C.ink, 'LineWidth', 1.5);
set(ax, 'XLim', [xc - 350, xc + 350], 'YLim', [max(0, tc - 1.5), min(tt(end), tc + 5)], 'Box', 'on');
xlabel(ax, 'x (px)');  ylabel(ax, 'time (cycles)');
cb = colorbar(ax);  [tk, tl] = bandfig_logticks([0.05 50]);
bandfig_cbar(cb, tk, tl, 'amount of the red band per 4-px strip');
[~, oWord] = kd3_outline_color();
title(ax, sprintf('The red band''s fine-time map near the cusp: branches outlined in %s', oWord));
bandfig_save(f, folder, '4B_worked_example_cusp.png', dpi);
end

function m = plasma_(n)
A = [0.0504 0.0298 0.5280; 0.4176 0.0006 0.6584; 0.6942 0.1651 0.5645; 0.8810 0.3925 0.3832; ...
     0.9883 0.6523 0.2114; 0.9400 0.9752 0.1313];
m = interp1(linspace(0, 1, size(A, 1)), A, linspace(0, 1, n));
end

function m = s2_nanmean(Y)
% means down each column, ignoring NaN (one row = one seed: returned as is)
ok = isfinite(Y);  Y(~ok) = 0;  k = sum(ok, 1);
m = sum(Y, 1) ./ max(k, 1);  m(k == 0) = NaN;
end

function s = s2_nanstd(Y)
ok = isfinite(Y);  k = sum(ok, 1);  m = s2_nanmean(Y);
D = Y - m;  D(~ok) = 0;
s = sqrt(sum(D.^2, 1) ./ max(k - 1, 1));  s(k < 2) = NaN;
end

function ax = s2_sub(nr, nc, k)
% subplot, moved down so multi-line panel titles clear the figure title
ax = subplot(nr, nc, k);
p = get(ax, 'Position');
set(ax, 'Position', [p(1), 0.05 + (p(2) - 0.05) * 0.88, p(3), p(4) * 0.88]);
end

function rgb = s2_rgb(V, cmap, clim)
% values -> colours of cmap over clim; NaN -> white (no image transparency needed)
nC = size(cmap, 1);
ci = min(max(floor((V - clim(1)) / (clim(2) - clim(1)) * nC) + 1, 1), nC);
ci(~isfinite(V)) = 1;
rgb = zeros([size(V) 3]);
for c = 1:3
    ch = reshape(cmap(ci, c), size(V));  ch(~isfinite(V)) = 1;  rgb(:, :, c) = ch;
end
end

% =========================================================================================
% ============== STAGE 3: the fixed analyses. Everything below is new (kd3_*) ==============
% =========================================================================================
% Data flow (one (mode, seed) in memory at a time):
%   kd3_simulate  tracers, thick-band amount maps + branch labels, single lines and thin
%                 bands, exact caustics of the centre lines, sampled lines, P8
%   kd3_save_run  S3.FOLDER/runs/<mode>_seed<k>.mat (single where possible)
%   kd3_per_seed  the per-seed numbers of every analysis
%   kd3_summarize the results struct R  -> S3.FOLDER/stage3_results.mat
%   kd3_checks    PASS / FAIL / SKIP table
%   kd3_figures   every figure, from R only
% Physics: the kicks are the main file's s2_kicks (randpot1d_four, the main loop's order of
% rand calls); one step of the map is the main file's bandfig_map_step. The split kick /
% partial drift of the amount maps and the exact piecewise-straight line use the same
% arithmetic (they are ports of the reviewed Python, which matches MATLAB to ~1e-14).

function R = kd3_main(S3)
% Stage 3 entry: the check run, the full run, A7-A9 from the saved runs, or a redraw from
% stage3_results.mat.
tAll = tic;
S3 = kd3_a7a9_defaults(S3);             % A7-A9 settings missing from an older settings block
S3 = kd3_p1_defaults(S3);
kd3_validate(S3);
if ~isfolder(S3.FOLDER), mkdir(S3.FOLDER); end
rfile = fullfile(S3.FOLDER, 'stage3_results.mat');
fprintf('\n==================== STAGE 3 ====================\n');
if S3.REPLOT_ONLY
    if ~isfile(rfile)
        error('Stage 3: %s not found. Run Stage 3 once with S3.REPLOT_ONLY = false.', rfile);
    end
    L = load(rfile, 'R');  R = L.R;
    fprintf('Redrawing from %s (results saved %s).\n', rfile, R.info.saved);
    kd3_print_checks(R.checks);
    kd3_figures(R, S3);
    return;
end
if S3.EXTRA_FROM_RUNS                   % A7-A9 from the saved run files, no new simulation
    R = kd3_extra_from_runs(S3);
    fprintf('Stage 3 A7-A9 from the saved runs finished in %.1f min.\n', toc(tAll) / 60);
    return;
end
if S3.PAPER1                            % the Paper 1 tests: A10, A11, A12, A13
    R = [];
    kd3_p1_all(S3);
    fprintf('Paper 1 tests finished in %.1f min.\n', toc(tAll) / 60);
    return;
end
if S3.A12_ONLY
    R = kd3_a12_only(S3);
    fprintf('Stage 3 A12 finished in %.1f min.\n', toc(tAll) / 60);
    return;
end
if S3.A13_ONLY
    R = kd3_a13_only(S3);
    fprintf('Stage 3 A13 finished in %.1f min.\n', toc(tAll) / 60);
    return;
end
if isfield(S3, 'A10_ONLY') && S3.A10_ONLY   % A10 alone (growth laws): ln S from runs/*.mat where possible
    R = kd3_a10_only(S3);
    fprintf('Stage 3 A10 finished in %.1f min.\n', toc(tAll) / 60);
    return;
end
if isfield(S3, 'A11_ONLY') && S3.A11_ONLY   % A11 alone (S* against birth time): from runs/*.mat only
    R = kd3_a11_only(S3);
    fprintf('Stage 3 A11 finished in %.1f min.\n', toc(tAll) / 60);
    return;
end
if S3.CHECK_RUN
    R = kd3_check_run(S3);
    fprintf('Stage 3 check run finished in %.1f min.\n', toc(tAll) / 60);
    return;
end
jobs = {};
for m = 1:numel(S3.MODES)
    for s = S3.SEEDS(:).'
        jobs{end + 1} = {S3.MODES{m}, s}; %#ok<AGROW>
    end
end
nj = numel(jobs);
PS = cell(1, nj);
usePar = S3.PARALLEL && license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
fprintf('%d runs (%s; seeds %s), %d cycles, exact caustics to cycle %d, %s.\n', nj, ...
        strjoin(S3.MODES, ', '), mat2str(S3.SEEDS), S3.CYCLES, min(S3.CAUSTIC_CYCLES, S3.CYCLES), ...
        kd3_ternary(usePar, 'in parallel (parfor)', 'one after another'));
if usePar
    try
        parfor j = 1:nj
            PS{j} = kd3_job(jobs{j}{1}, jobs{j}{2}, S3);
        end
    catch err
        fprintf('parfor failed (%s); running the jobs one after another instead.\n', err.message);
        usePar = false;
    end
end
if ~usePar
    for j = 1:nj
        PS{j} = kd3_job(jobs{j}{1}, jobs{j}{2}, S3);
    end
end
fprintf('\nSummarizing ...\n');
R = kd3_summarize(PS, S3);
R.checks = kd3_checks(R, S3);
R.checks = kd3_checks_a7a9(R.checks, R, S3, false);
R.info.saved = datestr(now, 'yyyy-mm-dd HH:MM'); %#ok<TNOW1,DATST>
save(rfile, 'R', '-v7.3');
d = dir(rfile);
fprintf('Results: %s (%.1f MB).\n', rfile, d.bytes / 2^20);
kd3_print_checks(R.checks);
kd3_write_checks(R.checks, fullfile(S3.FOLDER, 'checks_stage3.csv'));
kd3_figures(R, S3);
fprintf('Stage 3 finished in %.1f min.\n', toc(tAll) / 60);
end

function kd3_validate(S3)
% Settings that would make the analyses meaningless stop the run here.
need = {'CHECK_RUN', 'REPLOT_ONLY', 'MODES', 'SEEDS', 'CYCLES', 'CAUSTIC_CYCLES', 'MAX_PIECES', 'MINPX', ...
        'CAUSTIC_EVERY', 'NSUB', 'TRACER_DX', 'LINE_DENS', 'BAND_ROWS', 'WIDTHS', 'THRESHOLDS', 'LOW_CUTS', ...
        'ISOLATION', 'FIGS', 'DOCK', 'OVERVIEW', 'KEEP_OPEN', 'FIG_W', 'FIG_H', 'SAVE', 'SAVE_FIG', 'DPI', ...
        'FOLDER', 'PARALLEL', 'PHYS'};
for i = 1:numel(need)
    if ~isfield(S3, need{i}), error('Stage 3: S3.%s is missing from the settings block.', need{i}); end
end
if ~iscell(S3.MODES), error('Stage 3: S3.MODES must be a cell array, e.g. {''annealed''}.'); end
for i = 1:numel(S3.MODES)
    validatestring(S3.MODES{i}, {'annealed', 'quenched', 'cosine'});
end
if mod(S3.NSUB, S3.CAUSTIC_EVERY) ~= 0
    error('Stage 3: S3.NSUB must be a multiple of S3.CAUSTIC_EVERY.');
end
if any(mod(S3.PHYS.cols, S3.WIDTHS) ~= 0)
    error('Stage 3: every strip width must divide the frame width (%d px).', S3.PHYS.cols);
end
end

function P = kd3_job(mode, seed, S3)
% One (mode, seed): simulate, save the run file, reduce to the per-seed numbers.
tj = tic;
fprintf('\n--- %s, seed %d ---\n', mode, seed);
sim = kd3_simulate(mode, seed, S3, false);
kd3_save_run(sim, S3, sprintf('%s_seed%d', mode, seed), tj);
P = kd3_per_seed(sim, S3);
fprintf('    %s seed %d done: %.1f min.\n', mode, seed, toc(tj) / 60);
end

function kd3_save_run(sim, S3, stem, tj)
% S3.FOLDER/runs/<stem>.mat, doubles stored as single (labels as int32).
rd = fullfile(S3.FOLDER, 'runs');
if ~isfolder(rd), mkdir(rd); end
fn = fullfile(rd, [stem '.mat']);
if isfield(sim, 'tr') && isfield(sim.tr, 'dep_rs')
    sim.tr.dep_rs_state = sim.tr.dep_rs.State;       % the A6a stream, as data
    sim.tr = rmfield(sim.tr, 'dep_rs');
end
run = kd3_to_single(sim); %#ok<NASGU>
save(fn, '-struct', 'run', '-v7.3');
d = dir(fn);
fprintf('    saved %s: %.1f MB, %.1f min since the start of this run\n', fn, d.bytes / 2^20, toc(tj) / 60);
end

function v = kd3_to_single(v)
% doubles -> single, recursively through structs and cells
if isstruct(v)
    f = fieldnames(v);
    for i = 1:numel(v)
        for j = 1:numel(f), v(i).(f{j}) = kd3_to_single(v(i).(f{j})); end
    end
elseif iscell(v)
    for i = 1:numel(v), v{i} = kd3_to_single(v{i}); end
elseif isa(v, 'double')
    v = single(v);
end
end

% ------------------------------------------------------------------------- check run
function R = kd3_check_run(S3)
% Annealed, seed 0, 20 cycles: tracers plus the red centre line, and the four checks.
S3c = S3;
S3c.MODES = {'annealed'};  S3c.SEEDS = 0;  S3c.CYCLES = 20;  S3c.CAUSTIC_CYCLES = 20;
fprintf('Check run: annealed, seed 0, %d cycles (tracers every %d px, red centre line).\n', ...
        S3c.CYCLES, S3c.TRACER_DX);
tj = tic;
sim = kd3_simulate('annealed', 0, S3c, true);
kd3_save_run(sim, S3c, 'annealed_seed0_check', tj);
P = kd3_per_seed(sim, S3c);
R = kd3_summarize({P}, S3c);
R.checks = kd3_checks(R, S3c);
R.info.saved = datestr(now, 'yyyy-mm-dd HH:MM'); %#ok<TNOW1,DATST>
kd3_print_checks(R.checks);
kd3_write_checks(R.checks, fullfile(S3.FOLDER, 'checks_check_run.csv'));
fprintf(['(The check run writes no figures and leaves stage3_results.mat alone. Next: ' ...
         'S3.CHECK_RUN = false for the full Stage 3.)\n']);
end

% ------------------------------------------------------------------------- simulation
function sim = kd3_simulate(mode, seed, S3, isCheck)
% Step 1 of the data flow for one (mode, seed). isCheck: tracers and the red line only.
ph = S3.PHYS;  Rw = ph.cols;  Tau = ph.Tau;
C  = S3.CYCLES;
Ce = min(S3.CAUSTIC_CYCLES, C);
Cf = min(S3.FOLD_CYCLES, C);
Cm = max(Ce, Cf);                       % single lines, thin bands and exact lines run this long
Ck = max([C, S3.KAPPA_KICKS, S3.P8.CYCLE]);
rs0 = rng;                              % s2_kicks seeds the global stream; put it back after
kk = s2_kicks(mode, seed, Ck, ph.K, ph.cf_x, ph.K_STD, Tau, Rw, ph.nJit);
rng(rs0);
sim = struct('mode', mode, 'seed', seed, 'C', C, 'Ce', Ce, 'Cf', Cf, 'Cm', Cm, 'is_check', isCheck, ...
             'nsub', S3.NSUB, 'widths', S3.WIDTHS, 'thresholds', S3.THRESHOLDS, 'band_rows', S3.BAND_ROWS);
nk = min(S3.KAPPA_KICKS, numel(kk));
f = zeros(Rw, nk);
for i = 1:nk, f(:, i) = circshift(kk{i}, -1) - kk{i}; end
sim.kappa = Tau * sqrt(mean(f(:).^2));
sim.kappa_kicks = nk;
B = ph.bands;
t1 = tic;
sim.tr = kd3_tracers(kk, C, S3, ph, seed, ~isCheck);
fprintf('    tracers (%d rays, %d cycles): %.0f s\n', sim.tr.n, C, toc(t1));
if isCheck
    opt = struct('rec', false, 'cusps', 0, 'fine', min(S3.FINE_UNTIL, C), 'lag', 0);
    t1 = tic;
    sim.ex = kd3_exact_line(kk, B(1).yc, C, S3, ph, opt);
    fprintf('    exact red centre line, %d cycles: %.0f s\n', C, toc(t1));
    return;
end
% thick band (all its rows every DY px) and its branch labels
t1 = tic;
sim.tb = kd3_thick_band(kk, C, S3, ph);
fprintf('    thick bands (%d cycles x %d moments): %.0f s\n', C, S3.NSUB, toc(t1));
% single launched lines and thin bands
t1 = tic;
sim.tm = kd3_thin_maps(kk, Cm, S3, ph);
fprintf('    single lines and thin bands (%s rows, %d cycles): %.0f s\n', mat2str(S3.BAND_ROWS), Cm, toc(t1));
t1 = tic;
sim.br = kd3_all_branches(sim, S3);
fprintf('    branch labels: %.0f s\n', toc(t1));
if S3.A7_LINE                           % A7: the single launched line over all CYCLES (main width)
    t1 = tic;
    sim.a7line = kd3_a7_line_maps(kk, C, S3, ph);
    fprintf('    A7 single lines (main width, %d cycles): %.0f s\n', C, toc(t1));
end
% exact centre lines
for k = 1:3
    t1 = tic;
    opt = struct('rec', true, 'cusps', min(S3.CUSP_CYCLES, Cm), 'fine', min(S3.FINE_UNTIL, Cm), ...
                 'lag', min(S3.LAG_UNTIL, Cm));
    e = kd3_exact_line(kk, B(k).yc, Cm, S3, ph, opt);
    if k == 1, sim.ex = e; else, sim.ex(k) = e; end
    fprintf('    exact %s centre line: %d caustic records, %d cusp candidates%s: %.0f s\n', B(k).name, ...
            size(e.rec, 1), size(e.cus, 1), kd3_ternary(isfinite(e.break_at), ...
            sprintf(', piece budget reached in cycle %d', e.break_at), ''), toc(t1));
end
% sampled centre lines: the Fix 1 table (red) and the kick slope met (P3, every band)
t1 = tic;
Cs = min(S3.SAMPLED_CYCLES, C);
sim.sampled = zeros(numel(S3.SAMPLED_DENS), Cs + 1);
for i = 1:numel(S3.SAMPLED_DENS)
    sim.sampled(i, :) = kd3_sampled_line(kk, B(1).yc, Cs, S3.SAMPLED_DENS(i), ph, false);
end
nF = min([S3.LAG_UNTIL, C, Cm]);
sim.F = cell(1, 3);
for k = 1:3
    [~, sim.F{k}] = kd3_sampled_line(kk, B(k).yc, nF, S3.LINE_F_DENS, ph, true);
end
fprintf('    sampled centre lines: %.0f s\n', toc(t1));
% P8: one fold seen as a single line and as the band's rows
if strcmp(mode, 'annealed') && seed == S3.P8.SEED
    t1 = tic;
    sim.p8 = kd3_p8(kk, S3, ph);
    fprintf('    P8 fold: %.0f s\n', toc(t1));
end
end

function S = kd3_sigma(a, b, c, d)
% largest singular value of [a b; c d]
t = a.^2 + b.^2 + c.^2 + d.^2;
S = (sqrt(t + 2) + sqrt(max(t - 2, 0))) / 2;
end

function th = kd3_lean(a, b, c, d)
% lean of the long axis of M, degrees from the x axis, in (-90, 90]
th = (180 / pi) * 0.5 * atan2(2 * (a .* c + b .* d), (a.^2 + b.^2) - (c.^2 + d.^2));
end

function T = kd3_tracers(kk, C, S3, ph, seed, full)
% Tracer rays every TRACER_DX px over the frame (x fastest, as the reference), M = I at
% cycle 0, stepped with the main file's bandfig_map_step. Kept per cycle: the share with
% S <= every cut, mean and variance of ln S. full: also ln S of every ray (A6a), the lean and
% the place (A6b, P2), the A6a "shuffled past" and "reset" medians (stream mt19937ar,
% seed 100 + seed, continued by kd3_a6a) and the P1 random-matrix products.
Rw = ph.cols;  Tau = ph.Tau;  row0 = ph.row0;
g0 = 0:S3.TRACER_DX:ph.rows - 1;
[Xg, Yg] = meshgrid(g0, g0);
s = struct('x', reshape(Xg.', [], 1), 'y', reshape(Yg.', [], 1));
n = numel(s.x);
s.a = ones(n, 1);  s.b = zeros(n, 1);  s.c = zeros(n, 1);  s.d = ones(n, 1);
cuts = unique([S3.P1_CUTS(:); S3.LOW_CUTS(:); 2]).';
lc = log(cuts);
T = struct('n', n, 'cuts', cuts, 'C', C, 'full', full);
T.share = zeros(numel(cuts), C + 1);  T.share(:, 1) = 1;
T.mean_lnS = zeros(1, C + 1);  T.var_lnS = zeros(1, C + 1);
if full
    Ct = min(C, S3.A6B_CYCLES(2) + 1);
    T.Ct = Ct;
    T.lnS = zeros(n, C + 1);
    T.theta = zeros(n, Ct + 1, 'single');
    T.place = zeros(n, Ct + 1, 'int16');
    T.dep_rs = RandStream('mt19937ar', 'Seed', 100 + seed);
    T.med_shuf = ones(1, C + 1);  T.med_reset = ones(1, C + 1);
    Pm = Rw / Tau;                                     % the period of the map in y
end
for N = 1:C
    dp = kk{N};
    if full                                            % A6a, before M is updated
        i0 = mod(floor(s.x), Rw);
        fs = dp(mod(i0 + 1, Rw) + 1) - dp(i0 + 1);
        g = 1 + Tau * fs;
        p = randperm(T.dep_rs, n).';
        T.med_shuf(N + 1) = median(kd3_sigma(g .* s.a(p) + Tau * s.c(p), g .* s.b(p) + Tau * s.d(p), ...
                                             fs .* s.a(p) + s.c(p), fs .* s.b(p) + s.d(p)));
        T.med_reset(N + 1) = median(kd3_sigma(g, Tau + 0 * g, fs, 1 + 0 * g));
    end
    s = bandfig_map_step(s, dp, Rw, Tau, row0);
    lS = log(kd3_sigma(s.a, s.b, s.c, s.d));
    T.share(:, N + 1) = mean(lS <= lc, 1).';
    T.mean_lnS(N + 1) = mean(lS);
    T.var_lnS(N + 1) = mean((lS - mean(lS)).^2);
    if full
        T.lnS(:, N + 1) = lS;
        if N <= T.Ct
            T.theta(:, N + 1) = single(kd3_lean(s.a, s.b, s.c, s.d));
            T.place(:, N + 1) = int16(min(floor(mod(s.y, Pm) / (Pm / 8)), 7) * 8 + ...
                                      min(floor(mod(s.x, Rw) / (Rw / 8)), 7));
        end
    end
end
w = S3.LAMD_FIT;
T.lam = NaN;  T.D = NaN;
if C >= w(2)
    Ns = w(1):w(2);
    T.lam = kd3_slope(Ns, T.mean_lnS(Ns + 1));
    T.D = kd3_slope(Ns, T.var_lnS(Ns + 1));
end
if full                                                % P1: independent random Jacobians
    sl = zeros(Rw * C, 1);
    for i = 1:C, sl((i - 1) * Rw + (1:Rw)) = circshift(kk{i}, -1) - kk{i}; end
    rsm = RandStream('mt19937ar', 'Seed', S3.RM_SEED);
    M = S3.RM_SAMPLES;
    a = ones(M, 1);  b = zeros(M, 1);  c = zeros(M, 1);  d = ones(M, 1);
    T.rm_share = zeros(numel(cuts), C + 1);  T.rm_share(:, 1) = 1;
    for N = 1:C
        fs = sl(randi(rsm, numel(sl), M, 1));
        g = 1 + Tau * fs;
        a2 = g .* a + Tau * c;  b2 = g .* b + Tau * d;
        c = fs .* a + c;        d = fs .* b + d;
        a = a2;  b = b2;
        T.rm_share(:, N + 1) = mean(kd3_sigma(a, b, c, d) <= cuts, 1).';
    end
end
end

function TB = kd3_thick_band(kk, C, S3, ph)
% The thick band (bands.run_bands): points every DX px along x and every DY px across the
% band's rows (ceil..floor of its edges), M = I. Each cycle: the kick, then NSUB moments of
% the drift; at each moment the amount per strip (material per strip / material per strip
% at cycle 0, so an even spread is 1) at every width, and the share of the band's material
% with S <= every LOW_CUTS value. H{wi}{k}: moments x strips, single.
Rw = ph.cols;  Tau = ph.Tau;  row0 = ph.row0;  NS = S3.NSUB;
W = S3.WIDTHS;  nW = numel(W);
Tn = C * NS + 1;
lc = log(S3.LOW_CUTS(:).');
B = ph.bands;
TB = struct('H', {cell(1, nW)}, 'low', {cell(1, 3)}, 'n_mat', zeros(1, 3), 'rows', {cell(1, 3)}, ...
            'C', C, 'cuts', S3.LOW_CUTS);
xs0 = (0:ceil(Rw / S3.DX) - 1) * S3.DX;  xs0 = xs0(xs0 < Rw);
for wi = 1:nW, TB.H{wi} = cell(1, 3); end
for k = 1:3
    rk = ceil(B(k).a):S3.DY:floor(B(k).b);
    TB.rows{k} = rk;
    [X, Y] = meshgrid(xs0, rk);
    x = reshape(X.', [], 1);  y = reshape(Y.', [], 1);
    n = numel(x);  TB.n_mat(k) = n;
    a = ones(n, 1);  b = zeros(n, 1);  c = zeros(n, 1);  d = ones(n, 1);
    for wi = 1:nW
        nb = Rw / W(wi);
        TB.H{wi}{k} = zeros(Tn, nb, 'single');
        kb = min(floor(mod(x, Rw) / W(wi)), nb - 1);
        TB.H{wi}{k}(1, :) = accumarray(kb + 1, 1, [nb 1]).' / (n / nb);
    end
    TB.low{k} = zeros(Tn, numel(lc));  TB.low{k}(1, :) = 1;
    i = 1;
    for N = 1:C
        dp = kk{N};
        xf = floor(x);  i0 = mod(xf, Rw);
        d0 = dp(i0 + 1);  fp = dp(mod(i0 + 1, Rw) + 1) - d0;
        y = y + d0 + fp .* (x - xf);                     % the kick
        c = c + fp .* a;  d = d + fp .* b;
        ym = y - row0;
        for j = 1:NS
            i = i + 1;
            u = j / NS;
            xm = mod(x + u * Tau * ym, Rw);
            lS = log(kd3_sigma(a + u * Tau * c, b + u * Tau * d, c, d));
            for wi = 1:nW
                nb = Rw / W(wi);
                kb = min(floor(xm / W(wi)), nb - 1);
                TB.H{wi}{k}(i, :) = accumarray(kb + 1, 1, [nb 1]).' / (n / nb);
            end
            TB.low{k}(i, :) = mean(lS <= lc, 1);
        end
        x = x + Tau * ym;  a = a + Tau * c;  b = b + Tau * d;   % the drift
    end
end
end

function TM = kd3_thin_maps(kk, Cm, S3, ph)
% Amount maps of single launched lines and thin bands (sim3.py, bands.thickness_maps):
% n rows y = yc + (j - (n-1)/2), j = 0..n-1 (1 px apart, centred on the band's centre line),
% LINE_DENS points per px for n = 1, else max(ROWS_DENS_MIN, ceil(LINE_DENS / n)). Only the
% position is followed (the kick moves y by the interpolated dp; the drift moves x).
% Amount = points per strip / (points per px * w). H{ni}{wi}{k}: moments x strips, single.
Rw = ph.cols;  Tau = ph.Tau;  row0 = ph.row0;  NS = S3.NSUB;
W = S3.WIDTHS;  nW = numel(W);  BR = S3.BAND_ROWS;
Tn = Cm * NS + 1;
B = ph.bands;
TM = struct('H', {cell(1, numel(BR))}, 'dens', zeros(1, numel(BR)), 'rows', BR, 'C', Cm);
for ni = 1:numel(BR)
    nr = BR(ni);
    if nr == 1, dens = S3.LINE_DENS; else, dens = max(S3.ROWS_DENS_MIN, ceil(S3.LINE_DENS / nr)); end
    TM.dens(ni) = dens;
    off = (0:nr - 1) - (nr - 1) / 2;
    nper = nr * dens;
    TM.H{ni} = cell(1, nW);
    for wi = 1:nW, TM.H{ni}{wi} = cell(1, 3); end
    for k = 1:3
        x = repmat((0:Rw * dens - 1).' / dens, nr, 1);
        y = repelem(B(k).yc + off(:), Rw * dens, 1);
        for wi = 1:nW
            TM.H{ni}{wi}{k} = zeros(Tn, Rw / W(wi), 'single');
            TM.H{ni}{wi}{k}(1, :) = 1;
        end
        i = 1;
        for N = 1:Cm
            dp = kk{N};
            xf = floor(x);  i0 = mod(xf, Rw);
            y = y + dp(i0 + 1) + (dp(mod(i0 + 1, Rw) + 1) - dp(i0 + 1)) .* (x - xf);
            v = y - row0;
            for j = 1:NS
                i = i + 1;
                xm = mod(x + (j / NS) * Tau * v, Rw);
                for wi = 1:nW
                    nb = Rw / W(wi);
                    TM.H{ni}{wi}{k}(i, :) = accumarray(mod(floor(xm / W(wi)), nb) + 1, 1, [nb 1]).' / (nper * W(wi));
                end
            end
            x = mod(x + Tau * v, Rw);
        end
    end
end
end

function br = kd3_all_branches(sim, S3)
% Branch labels of every amount map an analysis uses (step 1 of the data flow):
%   band{ti, wi, k}  thick band, maps cut at FOLD_CYCLES (A3, P5-P7)
%   line{ti, wi, k}  single line, cut at FOLD_CYCLES
%   rows{ni, k}      n-row thin band (n in BAND_ROWS, n > 1), threshold 2, b = 4, cut at FOLD_CYCLES
%   full{ti, k}      thick band, all CYCLES, main width (A5)
% each a struct: lab (int32, 0 = none), t0, t1 (cycles).
NS = S3.NSUB;  W = S3.WIDTHS;  TH = S3.THRESHOLDS;
Tf = sim.Cf * NS + 1;
wm = kd3_main_width(S3);  wim = find(W == wm, 1);
i1 = find(S3.BAND_ROWS == 1, 1);
br = struct('band', {cell(numel(TH), numel(W), 3)}, 'line', {cell(numel(TH), numel(W), 3)}, ...
            'rows', {cell(numel(S3.BAND_ROWS), 3)}, 'full', {cell(numel(TH), 3)}, 'Tf', Tf);
for k = 1:3
    for ti = 1:numel(TH)
        for wi = 1:numel(W)
            br.band{ti, wi, k} = kd3_branch_struct(sim.tb.H{wi}{k}(1:Tf, :), TH(ti), S3.MINLIFE, NS);
            if ~isempty(i1)
                br.line{ti, wi, k} = kd3_branch_struct(sim.tm.H{i1}{wi}{k}(1:Tf, :), TH(ti), S3.MINLIFE, NS);
            end
        end
        br.full{ti, k} = kd3_branch_struct(sim.tb.H{wim}{k}, TH(ti), S3.MINLIFE, NS);
    end
    if any(W == 4)
        for ni = 1:numel(S3.BAND_ROWS)
            if S3.BAND_ROWS(ni) == 1, continue; end
            br.rows{ni, k} = kd3_branch_struct(sim.tm.H{ni}{W == 4}{k}(1:Tf, :), 2, S3.MINLIFE, NS);
        end
    end
end
end

function s = kd3_branch_struct(Hm, thr, minlife, nsub)
[lab, t0, t1] = kd3_find_branches(double(Hm), thr, minlife, nsub);
s = struct('lab', lab, 't0', t0, 't1', t1);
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
    E{t} = [reshape(ia(i), [], 1), reshape(ib(j), [], 1)];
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

function hit = kd3_in_branch(lab, t, x, w, nsub)
% drafts/common.in_branch: the moment and strip of each (t, x), or a neighbouring strip,
% lies in a branch of the label map lab (moment x strip).
[T, nb] = size(lab);
ti = min(max(round(t(:) * nsub), 0), T - 1) + 1;
xb = mod(floor(x(:) / w), nb);
hit = false(numel(ti), 1);
for dx = [0 -1 1]
    hit = hit | lab(sub2ind([T nb], ti, mod(xb + dx, nb) + 1)) > 0;
end
end

function A = kd3_amount_at(Hm, t, x, w, nsub)
% bands.amount_at: the largest amount in the strip of (t, x) or a neighbouring strip
[T, nb] = size(Hm);
ti = min(max(round(t(:) * nsub), 0), T - 1) + 1;
xb = mod(floor(x(:) / w), nb);
A = -Inf(numel(ti), 1);
for dx = [0 -1 1]
    A = max(A, double(Hm(sub2ind([T nb], ti, mod(xb + dx, nb) + 1))));
end
end

% ------------------------------------------------------------------------- exact line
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

function [caus, F] = kd3_sampled_line(kk, yrow, Cn, dens, ph, keepF)
% A launched line sampled at dens points per px, stepped with bandfig_map_step:
% caus(N+1) = sign changes of a between neighbouring points at the end of cycle N (the old
% sampled count, Fix 1 table); F(N, :) = the kick slope each point met at kick N.
Rw = ph.cols;
s = struct('x', (0:Rw * dens - 1).' / dens, 'y', yrow * ones(Rw * dens, 1));
np = numel(s.x);
s.a = ones(np, 1);  s.b = zeros(np, 1);  s.c = zeros(np, 1);  s.d = ones(np, 1);
caus = zeros(1, Cn + 1);
F = [];
if keepF, F = zeros(Cn, np, 'single'); end
for N = 1:Cn
    dp = kk{N};
    if keepF
        i0 = mod(floor(s.x), Rw);
        F(N, :) = single(dp(mod(i0 + 1, Rw) + 1) - dp(i0 + 1)).';
    end
    s = bandfig_map_step(s, dp, Rw, ph.Tau, ph.row0);
    sa = s.a > 0;
    caus(N + 1) = nnz(sa ~= circshift(sa, -1));
end
end

function o = kd3_p8(kk, S3, ph)
% drafts/p8_blur.py: one fold (seed P8.SEED, red band, end of cycle P8.CYCLE) as a single
% launched line (LINE_DENS per px) and as the band's rows 1 px apart (BAND_DENS per px);
% where each row's own fold edge sits (ROW_DENS per px).
Rw = ph.cols;  NC = S3.P8.CYCLE;  dens = S3.LINE_DENS;  W = S3.WIDTHS;
B = ph.bands;
rows = ceil(B(1).a):floor(B(1).b);
ly = round(B(1).yc * 10) / 10;                     % the draft's line: the centre row to 0.1 px
run = @(x0, y0) kd3_p8_run(x0, y0, kk, NC, ph);
amt = @(xx, nper, w) accumarray(mod(floor(mod(xx, Rw) / w), Rw / w) + 1, 1, [Rw / w 1]) / (nper * w);
ln = run((0:Rw * dens - 1).' / dens, ly * ones(Rw * dens, 1));
bd = S3.P8.BAND_DENS;
[X, Y] = meshgrid((0:Rw * bd - 1) / bd, rows);
bn = run(reshape(X.', [], 1), reshape(Y.', [], 1));
sa = ln.a > 0;
idx = find(sa ~= circshift(sa, -1));
xc = mod(ln.x(idx), Rw);
A2 = amt(ln.x, dens, 2);
score = A2(mod(floor(xc / 2), Rw / 2) + 1);
ok = xc > 100 & xc < Rw - 100;
xo = xc(ok);  so = score(ok);
[~, jm] = max(so);
xs = xo(jm);
rd = S3.P8.ROW_DENS;
pos = NaN(numel(rows), 1);
for i = 1:numel(rows)
    s = run((0:Rw * rd - 1).' / rd, rows(i) * ones(Rw * rd, 1));
    sg = s.a > 0;
    ii = find(sg ~= circshift(sg, -1));
    xx = mod(s.x(ii), Rw);
    near = xx(abs(xx - xs) < 60);
    if ~isempty(near)
        [~, jn] = min(abs(near - xs));
        pos(i) = near(jn);
    end
end
o = struct('x_star', xs, 'rows', rows(:), 'p0', rows(:) - ph.row0, 'pos', pos, 'cycle', NC, 'line_y', ly, ...
           'widths', W, 'lo', xs - 60, 'hi', xs + 60);
pv = pos(isfinite(pos));
if isempty(pv), o.spread = NaN; else, q = kd3_quantile(pv, [0.05 0.95]); o.spread = q(2) - q(1); end
o.peaks_line = NaN(1, numel(W));  o.peaks_band = NaN(1, numel(W));
o.line_x = cell(1, numel(W));  o.line_a = o.line_x;  o.band_x = o.line_x;  o.band_a = o.line_x;
for wi = 1:numel(W)
    w = W(wi);
    e = (0:w:Rw - w).';
    sel = e >= o.lo & e < o.hi;
    Al = amt(ln.x, dens, w);  Ab = amt(bn.x, bd * numel(rows), w);
    o.line_x{wi} = e(sel);  o.line_a{wi} = Al(sel);
    o.band_x{wi} = e(sel);  o.band_a{wi} = Ab(sel);
    if any(sel), o.peaks_line(wi) = max(Al(sel));  o.peaks_band(wi) = max(Ab(sel)); end
end
end

function s = kd3_p8_run(x0, y0, kk, NC, ph)
s = struct('x', x0(:), 'y', y0(:));
n = numel(s.x);
s.a = ones(n, 1);  s.b = zeros(n, 1);  s.c = zeros(n, 1);  s.d = ones(n, 1);
for N = 1:NC
    s = bandfig_map_step(s, kk{N}, ph.cols, ph.Tau, ph.row0);
end
end

% ------------------------------------------------------------------------- the bands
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
function c = kd3_pal(name)
% one named colour of kd3_palette (for one-line uses in the main part)
C = kd3_palette();
c = C.(name);
end

function v = kd3_ternary(cond, a, b)
if cond, v = a; else, v = b; end
end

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

function q = kd3_quantile(v, p)
% numpy.quantile (linear interpolation), NaN dropped
v = sort(v(~isnan(v(:))));
n = numel(v);
q = NaN(size(p));
if n == 0, return; end
for i = 1:numel(p)
    h = (n - 1) * p(i);
    lo = floor(h);
    hi = min(lo + 1, n - 1);
    q(i) = v(lo + 1) + (h - lo) * (v(hi + 1) - v(lo + 1));
end
end

function s = kd3_slope(t, y)
% least-squares slope of y against t over the finite points (at least 3)
t = t(:);  y = y(:);
ok = isfinite(t) & isfinite(y);
if nnz(ok) < 3, s = NaN; return; end
t = t(ok);  y = y(ok);
tm = t - mean(t);
den = sum(tm.^2);
if den == 0, s = NaN; return; end
s = sum(tm .* (y - mean(y))) / den;
end

function r = kd3_decay(t, y)
% -slope of ln y against t over the points with y > 0 (at least 3)
t = t(:);  y = y(:);
ok = isfinite(y) & y > 0 & isfinite(t);
if nnz(ok) < 3, r = NaN; return; end
r = -kd3_slope(t(ok), log(y(ok)));
end

function [s, c, r2, n] = kd3_linfit(x, y)
% y = s*x + c: slope, intercept, R^2, number of points
x = x(:);  y = y(:);
ok = isfinite(x) & isfinite(y);
x = x(ok);  y = y(ok);  n = numel(x);
s = NaN;  c = NaN;  r2 = NaN;
if n < 3 || max(x) == min(x), return; end
s = kd3_slope(x, y);
c = mean(y) - s * mean(x);
r = kd3_pearson(x, y);
r2 = r^2;
end

function [c0, beta, r2] = kd3_multifit(X, y)
% y = c0 + X * beta, least squares
y = y(:);
ok = isfinite(y) & all(isfinite(X), 2);
X = X(ok, :);  y = y(ok);
c0 = NaN;  beta = NaN(size(X, 2), 1);  r2 = NaN;
if numel(y) < size(X, 2) + 2, return; end
A = [ones(numel(y), 1), X];
coef = A \ y;
res = y - A * coef;
r2 = 1 - (res.' * res) / sum((y - mean(y)).^2);
c0 = coef(1);  beta = coef(2:end);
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

function [m, s] = kd3_mean_sd(v)
% mean and spread (sd, n - 1) over seeds, NaN ignored
v = v(isfinite(v(:)));
if isempty(v), m = NaN;  s = NaN; return; end
m = mean(v);
if numel(v) > 1, s = std(v); else, s = NaN; end
end

function y = kd3_pos(y)
% for log axes: zeros and negatives become NaN, so the line breaks
y(~(y > 0)) = NaN;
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
function P = kd3_per_seed(sim, S3)
% The numbers every analysis needs from one (mode, seed); the big arrays stay behind.
Rw = S3.PHYS.cols;  NS = S3.NSUB;
P = struct('mode', sim.mode, 'seed', sim.seed, 'C', sim.C, 'Ce', sim.Ce, 'Cf', sim.Cf, 'Cm', sim.Cm, ...
           'is_check', sim.is_check, 'kappa', sim.kappa);
T = sim.tr;
P.tr = struct('cuts', T.cuts, 'share', T.share, 'mean_lnS', T.mean_lnS, 'var_lnS', T.var_lnS, ...
              'lam', T.lam, 'D', T.D, 'n', T.n);
P.raw = vertcat(sim.ex.raw);  P.cln = vertcat(sim.ex.cln);  P.len = vertcat(sim.ex.len);
P.break_at = [sim.ex.break_at];
P.nearest = kd3_nearest(sim.ex(1).fine, 765, 2.435, 10, 0.02, Rw);
if sim.is_check, return; end
P.tr.rm_share = T.rm_share;
t1 = tic;
P.a6a = kd3_a6a(T, S3);
P.a6b = kd3_a6b(T, S3);
P.sampled = sim.sampled;
P.p3 = kd3_p3_seed(sim, S3);
P.cusp = kd3_cusp_seed(sim, S3);
cs = kd3_caustics(sim, sim.Ce);
srcs = kd3_sources(sim, S3);
Te = sim.Ce * NS + 1;
P.a1 = kd3_a1_seed(cs, srcs, S3, Te);
P.a2 = kd3_a2_seed(cs, srcs, S3, Te);
P.a3 = kd3_a3_seed(sim, S3);
P.a5 = kd3_a5_seed(sim, S3);
P.a7 = kd3_a7_seed(sim, S3);
P.a8 = kd3_a8_seed(sim, S3);
P.a9 = kd3_a9_seed(sim, S3);
P = kd3_a7a9_refs(P);                   % the A5 / A3 numbers the A7-A9 checks compare with
if isfield(sim, 'p8'), P.p8 = sim.p8; end
fprintf('    per-seed analyses: %.0f s\n', toc(t1));
end

function v = kd3_nearest(fine, x0, t0, dx, dt, Rw)
% how close the nearest raw caustic comes to (x0, t0), in units of the allowed distance:
% min over records of max(|x - x0| (circular) / dx, |t - t0| / dt); <= 1 means one exists
if isempty(fine), v = NaN; return; end
ddx = abs(mod(fine(:, 2) - x0 + Rw / 2, Rw) - Rw / 2);
v = min(max(ddx / dx, abs(fine(:, 1) - t0) / dt));
end

function cs = kd3_caustics(sim, C)
% caustic records of the three exact centre lines with t <= C: t, x, lnS, r, band
t = [];  x = [];  l = [];  r = [];  bd = [];
for k = 1:numel(sim.ex)
    rec = sim.ex(k).rec;
    m = rec(:, 1) <= C + 1e-9;
    t = [t; rec(m, 1)];  x = [x; rec(m, 2)];  l = [l; rec(m, 3)];  r = [r; rec(m, 4)]; %#ok<AGROW>
    bd = [bd; k * ones(nnz(m), 1)]; %#ok<AGROW>
end
cs = struct('t', t, 'x', x, 'lnS', l, 'r', r, 'band', bd);
end

function srcs = kd3_sources(sim, S3)
% brightness sources: 'line' (the single launched line, the main source), 'band' (the thick
% band, second series), 'rows<n>' (n rows 1 px apart, BAND_ROWS other than 1)
srcs = struct('name', {}, 'H', {});
i1 = find(S3.BAND_ROWS == 1, 1);
if ~isempty(i1), srcs(end + 1) = struct('name', 'line', 'H', {sim.tm.H{i1}}); end
srcs(end + 1) = struct('name', 'band', 'H', {sim.tb.H});
for ni = 1:numel(S3.BAND_ROWS)
    if S3.BAND_ROWS(ni) == 1, continue; end
    srcs(end + 1) = struct('name', sprintf('rows%d', S3.BAND_ROWS(ni)), 'H', {sim.tm.H{ni}}); %#ok<AGROW>
end
end

function A = kd3_amounts(Hw, cs, w, nsub, Tn)
% amount next to every caustic record; Hw{k}: moments x strips of band k, cut at Tn moments
A = zeros(numel(cs.t), 1);
for k = 1:3
    m = cs.band == k;
    if any(m), A(m) = kd3_amount_at(Hw{k}(1:Tn, :), cs.t(m), cs.x(m), w, nsub); end
end
end

function k = kd3_digitize(edges, v)
% numpy.digitize for increasing edges: the number of edges <= v
k = kd3_searchsorted(edges(:), v(:), 'right');
end

% ---- A1: brightness against stretch (every caustic; single line first)
function f = kd3_a1_fit(x, y, t)
[s, c, r2, n] = kd3_linfit(x, y);
f = struct('slope', s, 'icpt', c, 'r2', r2, 'n', n, 'spearman', NaN, 'slope_0_10', NaN, ...
           'slope_10_20', NaN, 'slope_20_30', NaN, 'slope_given_time', NaN, 'time_coef', NaN, 'r2_with_time', NaN);
ok = isfinite(x) & isfinite(y);
x = x(ok);  y = y(ok);  t = t(ok);
if n > 2, f.spearman = kd3_spearman(x, y); end
W = [0 10; 10 20; 20 30];
for i = 1:3
    m = t > W(i, 1) & t <= W(i, 2);
    f.(sprintf('slope_%d_%d', W(i, 1), W(i, 2))) = kd3_linfit(x(m), y(m));
end
[~, beta, r2b] = kd3_multifit([x, t], y);
f.slope_given_time = beta(1);  f.time_coef = beta(2);  f.r2_with_time = r2b;
end

function o = kd3_a1_seed(cs, srcs, S3, Te)
% Analysis 1 per seed: ln(amount) (main, every caustic with amount > 0) and ln(amount - 1)
% (secondary, amount > 1; the rest counted as dropped) against ln S and r at the caustic.
NS = S3.NSUB;  w = kd3_main_width(S3);  wi = find(S3.WIDTHS == w, 1);
bins = -4:1:14;  nbin = numel(bins) - 1;
o = struct('width', w, 'sources', {{srcs.name}}, 'n_caustics', numel(cs.t), 'bins', bins);
for i = 1:numel(srcs)
    nm = srcs(i).name;
    A = kd3_amounts(srcs(i).H{wi}, cs, w, NS, Te);
    pos = A > 0;  exc = A > 1;
    o.counts.(nm) = [numel(A), nnz(~pos), nnz(~exc)];           % total, zero amount, excess dropped
    for pr = {'lnS', 'r'}
        xv = cs.(pr{1});
        o.fit.(nm).(pr{1}).main = kd3_a1_fit(xv(pos), log(A(pos)), cs.t(pos));
        o.fit.(nm).(pr{1}).excess = kd3_a1_fit(xv(exc), log(A(exc) - 1), cs.t(exc));
        xp = xv(pos);  yp = log(A(pos));
        kb = kd3_digitize(bins, xp) - 1;
        ok = kb >= 0 & kb < nbin;
        cnt = accumarray(kb(ok) + 1, 1, [nbin 1]);
        sm = accumarray(kb(ok) + 1, yp(ok), [nbin 1]);
        bm = sm ./ max(cnt, 1);  bm(cnt < 20) = NaN;
        o.binned.(nm).(pr{1}) = bm.';
    end
    if strcmp(nm, 'line')
        ip = find(pos);
        ip = ip(1:max(1, floor(numel(ip) / 3000)):end);
        o.pts = [cs.lnS(ip), cs.r(ip), log(A(ip))];
    end
end
end

% ---- A2: strip width
function o = kd3_a2_seed(cs, srcs, S3, Te)
% Analysis 2 per seed: excess E = amount - 1 at b = 2, 4, 8; the median of E(w1)/E(w2) over
% the caustics with both excesses > 0 (the rest counted), also within t windows 0-10,
% 10-20, 20-30; the median plain amount ratio over every caustic.
NS = S3.NSUB;  W = S3.WIDTHS;
pairs = [2 8; 2 4; 4 8];  wins = [0 10; 10 20; 20 30];
o = struct('sources', {{srcs.name}}, 'widths', W, 'pairs', pairs, 'wins', wins);
for i = 1:numel(srcs)
    nm = srcs(i).name;
    A = cell(1, numel(W));
    for wi = 1:numel(W), A{wi} = kd3_amounts(srcs(i).H{wi}, cs, W(wi), NS, Te); end
    o.med_amount.(nm) = cellfun(@(v) kd3_median(v), A);
    for p = 1:size(pairs, 1)
        i1 = find(W == pairs(p, 1), 1);  i2 = find(W == pairs(p, 2), 1);
        if isempty(i1) || isempty(i2), continue; end
        key = sprintf('%s_%d_%d', nm, pairs(p, 1), pairs(p, 2));
        e1 = A{i1} - 1;  e2 = A{i2} - 1;
        ok = e1 > 0 & e2 > 0;
        o.exr.(key) = kd3_median(e1(ok) ./ e2(ok));
        o.exr_n.(key) = nnz(ok);  o.exr_drop.(key) = nnz(~ok);
        okA = A{i1} > 0 & A{i2} > 0;
        o.amr.(key) = kd3_median(A{i1}(okA) ./ A{i2}(okA));
        ew = NaN(1, size(wins, 1));
        for j = 1:size(wins, 1)
            m = ok & cs.t > wins(j, 1) & cs.t <= wins(j, 2);
            ew(j) = kd3_median(e1(m) ./ e2(m));
        end
        o.exr_win.(key) = ew;
    end
end
end

function m = kd3_median(v)
if isempty(v), m = NaN; else, m = median(v); end
end

% ---- A3: which folds become branches (P5-P7)
function k = kd3_tkey(thr)
% 1.5 -> 'thr15', 2 -> 'thr20'
k = sprintf('thr%02d', round(10 * thr));
end

function D = kd3_a3_defs(S3)
% every branch definition: key, source, kind ('region' or 'peak'), threshold, width
D = struct('key', {}, 'src', {}, 'kind', {}, 'thr', {}, 'w', {});
for src = {'band', 'line'}
    for w = S3.WIDTHS
        for thr = S3.THRESHOLDS
            D(end + 1) = struct('key', sprintf('%s_%s_w%d', src{1}, kd3_tkey(thr), w), 'src', src{1}, ...
                                'kind', 'region', 'thr', thr, 'w', w); %#ok<AGROW>
            D(end + 1) = struct('key', sprintf('peak%s_%s_w%d', src{1}, kd3_tkey(thr), w), 'src', src{1}, ...
                                'kind', 'peak', 'thr', thr, 'w', w); %#ok<AGROW>
        end
    end
end
if any(S3.WIDTHS == 4)
    for nr = S3.BAND_ROWS
        if nr == 1, continue; end
        D(end + 1) = struct('key', sprintf('rows%d_thr20_w4', nr), 'src', sprintf('rows%d', nr), ...
                            'kind', 'region', 'thr', 2, 'w', 4); %#ok<AGROW>
        D(end + 1) = struct('key', sprintf('peakrows%d_thr20_w4', nr), 'src', sprintf('rows%d', nr), ...
                            'kind', 'peak', 'thr', 2, 'w', 4); %#ok<AGROW>
    end
end
end

function o = kd3_a3_seed(sim, S3)
% Analysis 3 per seed (bands 1-3 = red, green, blue). Unit = every caustic of the exact
% centre lines with t <= FOLD_CYCLES; "inside a branch" = drafts/common.in_branch on the
% label map of the definition (maps cut at FOLD_CYCLES), or for 'peak' definitions the
% amount next to the caustic >= thr at that moment.
%   births (band x cycle), share inside per cycle n < t <= n + 1 (band x cycle),
%   P7 counts / hits per ln S bin (0..10 by 0.5) and window, P6 quarters (band_thr20_w4,
%   line_thr20_w4; by ln S and by r; P6_WIDTH-cycle windows with >= P6_MIN caustics).
C = sim.Cf;
cs = kd3_caustics(sim, C);
ci = ceil(cs.t - 1e-9) - 1;
okc = ci >= 0 & ci < C;
idc = (cs.band(okc) - 1) * C + ci(okc) + 1;
n_c = reshape(accumarray(idc, 1, [3 * C 1]), C, 3).';
edges = 0:0.5:10;  nbin = numel(edges) - 1;
i7 = kd3_digitize(edges, cs.lnS) - 1;
ok7 = i7 >= 0 & i7 < nbin;
W7 = S3.P7_WINDOWS;  nw7 = size(W7, 1);
pw = S3.P6_WIDTH;
W6 = [(0:pw:C - pw).', (pw:pw:C).'];
defs = kd3_a3_defs(S3);
o = struct('C', C, 'edges', edges, 'W7', W7, 'W6', W6, 'n_c', n_c, 'n_caustics', accumarray(cs.band, 1, [3 1]).');
o.keys = {defs.key};
for di = 1:numel(defs)
    df = defs(di);
    [hit, bir] = kd3_a3_hit(sim, S3, df, cs);          % factored out unchanged; A8 and A9 call it too
    d = struct('births', bir, 'inside', accumarray(cs.band, double(hit), [3 1]).');
    h_c = reshape(accumarray(idc, double(hit(okc)), [3 * C 1]), C, 3).';
    sh = h_c ./ n_c;  sh(n_c == 0) = NaN;
    d.share = sh;
    Nn = zeros(3, nw7, nbin);  Hh = zeros(3, nw7, nbin);
    for k = 1:3
        for j = 1:nw7
            sel = ok7 & cs.band == k & cs.t > W7(j, 1) & cs.t <= W7(j, 2);
            Nn(k, j, :) = accumarray(i7(sel) + 1, 1, [nbin 1]);
            Hh(k, j, :) = accumarray(i7(sel) + 1, double(hit(sel)), [nbin 1]);
        end
    end
    d.p7n = Nn;  d.p7h = Hh;
    if any(strcmp(df.key, {'band_thr20_w4', 'line_thr20_w4'}))
        for pr = {'lnS', 'r'}
            Q = NaN(3, size(W6, 1), 4);
            for k = 1:3
                for j = 1:size(W6, 1)
                    m = cs.band == k & cs.t > W6(j, 1) & cs.t <= W6(j, 2);
                    if nnz(m) < S3.P6_MIN, continue; end
                    v = cs.(pr{1})(m);  hh = hit(m);
                    qi = kd3_digitize(kd3_quantile(v, [0.25 0.5 0.75]), v);
                    for q = 0:3
                        if any(qi == q), Q(k, j, q + 1) = mean(hh(qi == q)); end
                    end
                end
            end
            d.(['Q_' pr{1}]) = Q;
        end
    end
    o.d.(df.key) = d;
end
end

function [hit, bir] = kd3_a3_hit(sim, S3, df, cs)
% A3's "inside a branch" for every caustic record cs (kd3_caustics, t <= FOLD_CYCLES) under
% the branch definition df; the code kd3_a3_seed had inline, unchanged, so A3, A8 and A9 use
% one rule. 'region': drafts/common.in_branch on the definition's label map (maps cut at
% FOLD_CYCLES); 'peak': the amount next to the caustic >= thr at that moment.
% bir: branch births per band and cycle (region definitions only).
NS = S3.NSUB;  C = sim.Cf;  Tn = C * NS + 1;  W = S3.WIDTHS;  TH = S3.THRESHOLDS;
i1 = find(S3.BAND_ROWS == 1, 1);
nc = numel(cs.t);
wi = find(W == df.w, 1);  ti = find(abs(TH - df.thr) < 1e-9, 1);
hit = false(nc, 1);  bir = zeros(3, C);
for k = 1:3
    m = cs.band == k;
    if ~any(m), continue; end
    if strcmp(df.kind, 'region')
        switch df.src
            case 'band', b = sim.br.band{ti, wi, k};
            case 'line', b = sim.br.line{ti, wi, k};
            otherwise,   b = sim.br.rows{S3.BAND_ROWS == sscanf(df.src, 'rows%d'), k};
        end
        hit(m) = kd3_in_branch(b.lab, cs.t(m), cs.x(m), df.w, NS);
        if ~isempty(b.t0)
            bir(k, :) = accumarray(min(floor(b.t0), C - 1) + 1, 1, [C 1]).';
        end
    else
        switch df.src
            case 'band', Hk = sim.tb.H{wi}{k};
            case 'line', Hk = sim.tm.H{i1}{wi}{k};
            otherwise,   Hk = sim.tm.H{S3.BAND_ROWS == sscanf(df.src, 'rows%d')}{wi}{k};
        end
        hit(m) = kd3_amount_at(Hk(1:Tn, :), cs.t(m), cs.x(m), df.w, NS) >= df.thr;
    end
end
end

% ---- A4 / P3 / P4: exact caustics, kicks before folds, cusp births
function o = kd3_p3_seed(sim, S3)
% P3 per seed (drafts/p3_kicks.py panel C, every band): the kick slope met at kick N by the
% points that fold during cycle N (newly folded on the Lagrangian fold map), the mean of
% the last two kicks for the same points, and all points.
Rw = S3.PHYS.cols;  LD = S3.LAG_DENS;  LF = S3.LINE_F_DENS;
nk = size(sim.F{1}, 1);
grid = (0:Rw * LD - 1) / LD;
gi = mod(round(grid * LF), Rw * LF) + 1;
o = struct('nk', nk, 'new_last', NaN(3, nk), 'new_last2', NaN(3, nk), 'all', NaN(3, nk));
for k = 1:3
    lt = sim.ex(k).lag_t;
    keep = lt <= nk + 1e-9;
    lt = lt(keep);  lf = sim.ex(k).lag_fold(keep, :);
    for N = 1:nk
        ii = find(lt > N - 1 & lt <= N);
        newly = false(1, size(lf, 2));
        for i = ii(:).'
            if i > 1, pf = lf(i - 1, :); else, pf = false(1, size(lf, 2)); end
            newly = newly | (lf(i, :) & ~pf);
        end
        fN = double(sim.F{k}(N, :));
        fk = fN(gi);
        f2 = 0.5 * (fN + double(sim.F{k}(max(N - 1, 1), :)));
        fk2 = f2(gi);
        if any(newly)
            o.new_last(k, N) = mean(fk(newly));
            o.new_last2(k, N) = mean(fk2(newly));
        end
        o.all(k, N) = mean(fk);
    end
end
o.F_red = sim.F{1};
keep = sim.ex(1).lag_t <= nk + 1e-9;
o.lag_t = sim.ex(1).lag_t(keep);
o.lag_fold = sim.ex(1).lag_fold(keep, :);
end

function o = kd3_cusp_seed(sim, S3)
% Cusp births (secondary): births per cycle (N - 1 < t <= N) at every isolation (a birth
% counts at isolation iso when its distance to the nearest caustic of the moment before is
% >= iso), the first birth of each band, births per 1000 px of line length.
iso = S3.ISOLATION;  Cc = min(S3.CUSP_CYCLES, sim.Cm);
o = struct('iso', iso, 'Cc', Cc, 'births', zeros(numel(iso), 3, Cc + 1), 'first_t', NaN(numel(iso), 3), ...
           'first_x', NaN(numel(iso), 3), 'rate', NaN(numel(iso), Cc));
for k = 1:3
    cu = sim.ex(k).cus;
    if isempty(cu), continue; end
    t = cu(:, 1);  Nc = ceil(t - 1e-9);
    ok = Nc >= 1 & Nc <= Cc;
    for ii = 1:numel(iso)
        m = ok & cu(:, 6) >= iso(ii);
        o.births(ii, k, :) = reshape(accumarray(Nc(m) + 1, 1, [Cc + 1 1]), 1, 1, []);
        mm = find(cu(:, 6) >= iso(ii));
        if ~isempty(mm)
            [~, j] = min(t(mm));
            o.first_t(ii, k) = t(mm(j));  o.first_x(ii, k) = cu(mm(j), 2);
        end
    end
end
len = vertcat(sim.ex.len);
for ii = 1:numel(iso)
    bt = squeeze(sum(o.births(ii, :, 2:Cc + 1), 2)).';
    o.rate(ii, :) = 1000 * bt ./ sum(len(:, 1:Cc), 1);
end
end

% ---- A5: branch decay
function o = kd3_a5_seed(sim, S3)
% Analysis 5 per seed: thick band, main width, every threshold, all CYCLES: branches alive at
% each mid-cycle (t0 <= N + 0.5 <= t1), summed over the bands; the share of band material
% inside branches and the total excess above the threshold (sum over branch strips of the
% amount, or of amount - thr, / number of strips; mean over the bands) at every moment; the
% band share with S <= each LOW_CUTS value; tracer-lattice numbers; mean exact caustic count.
NS = S3.NSUB;  C = sim.C;  Tn = C * NS + 1;  TH = S3.THRESHOLDS;
wim = find(S3.WIDTHS == kd3_main_width(S3), 1);
o = struct('C', C, 'nsub', NS, 'thr', TH, 'cuts', S3.LOW_CUTS, 'alive', zeros(numel(TH), C), ...
           'nbr', zeros(1, numel(TH)), 'matshare', zeros(numel(TH), Tn), 'excess', zeros(numel(TH), Tn));
for ti = 1:numel(TH)
    sh = zeros(Tn, 1);  ex = zeros(Tn, 1);  t0 = [];  t1 = [];
    for k = 1:3
        Hk = double(sim.tb.H{wim}{k});
        b = sim.br.full{ti, k};
        inb = b.lab > 0;
        nb = size(Hk, 2);
        sh = sh + sum(Hk .* inb, 2) / nb;
        ex = ex + sum((Hk - TH(ti)) .* inb, 2) / nb;
        t0 = [t0; b.t0]; %#ok<AGROW>
        t1 = [t1; b.t1]; %#ok<AGROW>
    end
    o.alive(ti, :) = arrayfun(@(c) nnz(t0 <= c + 0.5 & t1 >= c + 0.5), 0:C - 1);
    o.nbr(ti) = numel(t0);
    o.matshare(ti, :) = (sh / 3).';
    o.excess(ti, :) = (ex / 3).';
end
o.low = (sim.tb.low{1} + sim.tb.low{2} + sim.tb.low{3}) / 3;         % moments x LOW_CUTS
o.lattice_S2 = sim.tr.share(abs(sim.tr.cuts - 2) < 1e-12, :);
o.mean_lnS = sim.tr.mean_lnS;  o.var_lnS = sim.tr.var_lnS;
raw = vertcat(sim.ex.raw);
o.caustics = mean(raw(:, 1:sim.Ce + 1), 1);
end

% ---- A6a / A6b
function o = kd3_a6a(T, S3)
% Analysis 6A per seed (kdpy_parts/a6_dependence.py). Random draws: the tracer stream
% (mt19937ar, seed 100 + seed), continued: the shuffled past during the run, then the
% independent-steps copy, then the next-step shuffle.
C = T.C;  n = T.n;  rs = T.dep_rs;  NB = S3.A6A_BINS;
lnS = T.lnS;
Dm = diff(lnS, 1, 2);                              % column N: change of ln S during cycle N
L = zeros(n, C + 1);
for N = 1:C
    L(:, N + 1) = L(:, N) + Dm(randperm(rs, n), N);
end
o = struct('C', C, 'med_real', exp(median(lnS, 1)), 'med_shuf', T.med_shuf, 'med_reset', T.med_reset);
o.lag_real = NaN(1, max(C - 1, 0));  o.lag_copy = o.lag_real;
for N = 1:C - 1
    o.lag_real(N) = kd3_pearson(lnS(:, N + 1), lnS(:, N + 2));
    o.lag_copy(N) = kd3_pearson(L(:, N + 1), L(:, N + 2));
end
o.frac_real = mean(lnS <= log(2), 1);
o.frac_copy = mean(L <= log(2), 1);
clear L
if C > 11
    Ns = 10:C - 1;
    pres = reshape(Dm(:, Ns), [], 1);
    nxt = reshape(Dm(:, Ns + 1), [], 1);
    nxc = zeros(n * numel(Ns), 1);
    for i = 1:numel(Ns)
        nxc((i - 1) * n + (1:n)) = Dm(randperm(rs, n), Ns(i) + 1);
    end
    ed = kd3_quantile(pres, linspace(0, 1, NB + 1));
    ed(1) = ed(1) - 1;  ed(end) = ed(end) + 1;
    k = min(max(kd3_digitize(ed, pres) - 1, 0), NB - 1);
    cnt = max(accumarray(k + 1, 1, [NB 1]), 1);
    o.binx_real = (accumarray(k + 1, pres, [NB 1]) ./ cnt).';
    o.biny_real = (accumarray(k + 1, nxt, [NB 1]) ./ cnt).';
    o.biny_copy = (accumarray(k + 1, nxc, [NB 1]) ./ cnt).';
    o.r_real = kd3_pearson(pres, nxt);
    o.r_copy = kd3_pearson(pres, nxc);
end
end

function [p, q] = kd3_mh_parts(strata, g, y)
% Mantel-Haenszel numerator / denominator parts over strata (reentry_history_ratios.py)
p = 0;  q = 0;
if isempty(strata), return; end
m = max(strata) + 1;
n1 = accumarray(strata(g) + 1, 1, [m 1]);   n0 = accumarray(strata(~g) + 1, 1, [m 1]);
a = accumarray(strata(g) + 1, y(g), [m 1]);  c = accumarray(strata(~g) + 1, y(~g), [m 1]);
Tt = n1 + n0;
ok = n1 > 0 & n0 > 0;
p = sum(a(ok) .* n0(ok) ./ Tt(ok));
q = sum(c(ok) .* n1(ok) ./ Tt(ok));
end

function o = kd3_a6b(T, S3)
% Analysis 6B per seed (kdpy_parts/a6_reentry.py, with part D at every low cut; P2 counts).
% Parcels above the cut at cycle N (N = A6B_CYCLES(1)..(2)); outcome: below it at N + 1.
RB_A = [2 2.1 2.2 2.3 2.4 2.5 2.65 2.8 3 3.5 4 5];
TB = -90:15:90;
RB_D = [2 2.1 2.2 2.3 2.4 2.5 2.65 2.8 3 3.5 4 5 7 10 20 100 Inf];
RB_P2 = [2 2.1 2.2 2.35 2.5 2.75 3 3.5 4 5];
first = S3.A6B_CYCLES(1);  last = S3.A6B_CYCLES(2);
C = last + 1;
o = struct('RB', RB_A, 'TB', TB, 'RB_P2', RB_P2, 'first', first, 'last', last, 'ok', false);
if T.Ct < C, return; end
o.ok = true;
S = exp(T.lnS(:, 1:C + 1));  TH = double(T.theta(:, 1:C + 1));  PX = double(T.place(:, 1:C + 1));
n = size(S, 1);
cuts = unique([S3.LOW_CUTS(:); 2]).';  i2 = find(abs(cuts - 2) < 1e-12, 1);  nc = numel(cuts);
nbA = numel(RB_A) - 1;  nt = numel(TB) - 1;  np2 = numel(RB_P2) - 1;
cnt = zeros(2, nbA);  hit = zeros(2, nbA);  up = zeros(2, 2);  ct = zeros(2, nt);  ht = zeros(2, nt);
num = zeros(nc, 3, 4);  den = zeros(nc, 3, 4);  raw = zeros(nc, 3, 4);
since = zeros(n, nc);  tlow = zeros(n, nc);  came = false(n, nc);
p2n = zeros(np2, nt);  p2k = zeros(np2, nt);
for N = 1:C - 1                                   % columns: N -> cycle N - 1, N + 1 -> cycle N
    for ci = 1:nc
        l0 = S(:, N) <= cuts(ci);  l1 = S(:, N + 1) <= cuts(ci);
        since(:, ci) = (since(:, ci) + 1) .* ~l1;
        tlow(:, ci) = tlow(:, ci) + l1;
        came(:, ci) = came(:, ci) | (l1 & ~l0);
    end
    if N < first, continue; end
    Sn = S(:, N + 1);  Tn = TH(:, N + 1);
    low1 = double(S(:, N + 2) <= 2);
    gs = {since(:, i2) == 1, since(:, i2) >= 3};
    for gi = 1:2                                   % A, B, C (just left / out >= 3 cycles)
        g = gs{gi};
        sel = g & Sn > 2 & Sn <= 5;
        k = kd3_digitize(RB_A, Sn(sel)) - 1;  y = low1(sel);
        ok = k >= 0 & k < nbA;
        cnt(gi, :) = cnt(gi, :) + accumarray(k(ok) + 1, 1, [nbA 1]).';
        hit(gi, :) = hit(gi, :) + accumarray(k(ok) + 1, y(ok), [nbA 1]).';
        s2 = g & Sn > 2 & Sn <= 2.5;
        up(gi, :) = up(gi, :) + [nnz(s2), nnz(abs(Tn(s2)) >= 75)];
        kt = min(max(kd3_digitize(TB, Tn(s2)) - 1, 0), nt - 1);
        ct(gi, :) = ct(gi, :) + accumarray(kt + 1, 1, [nt 1]).';
        ht(gi, :) = ht(gi, :) + accumarray(kt + 1, low1(s2), [nt 1]).';
    end
    sel = Sn > 2 & Sn <= 5;                        % P2: every parcel at 2 < S <= 5
    i = min(max(kd3_digitize(RB_P2, Sn(sel)) - 1, 0), np2 - 1);
    j = min(max(kd3_digitize(TB, Tn(sel)) - 1, 0), nt - 1);
    p2n = p2n + accumarray([i, j] + 1, 1, [np2 nt]);
    p2k = p2k + accumarray([i, j] + 1, low1(sel), [np2 nt]);
    for ci = 1:nc                                  % D, at every low cut
        c = cuts(ci);
        out = ~(Sn <= c);
        if ~any(out), continue; end
        y = double(S(out, N + 2) <= c);
        sb = kd3_digitize(RB_D * (c / 2), Sn(out)) - 1;
        tb = min(floor((Tn(out) + 90) / 10), 17);
        pb = PX(out, N + 1);
        strata = {zeros(numel(sb), 1), sb, sb * 18 + tb, (sb * 18 + tb) * 64 + pb};
        sn = since(out, ci);  tl = tlow(out, ci);
        groups = {sn == 1, (sn == 1) | (sn >= 3); tl > median(tl), true(numel(sn), 1); ...
                  came(out, ci), true(numel(sn), 1)};
        for gi = 1:3
            g = groups{gi, 1};  use = groups{gi, 2};
            for si = 1:4
                [p, q] = kd3_mh_parts(strata{si}(use), g(use), y(use));
                num(ci, gi, si) = num(ci, gi, si) + p;
                den(ci, gi, si) = den(ci, gi, si) + q;
            end
            raw(ci, gi, :) = squeeze(raw(ci, gi, :)).' + [nnz(g & use), sum(y(g & use)), nnz(~g & use), sum(y(~g & use))];
        end
    end
end
ratio = num ./ den;
o.n = cnt;  o.k = hit;  o.up = up;  o.nt = ct;  o.kt = ht;
o.cuts = cuts;  o.ratio_cuts = ratio;  o.raw_cuts = raw;
o.ratio = squeeze(ratio(i2, :, :));  o.raw = squeeze(raw(i2, :, :));
o.p2n = p2n;  o.p2k = p2k;
end

% ------------------------------------------------------------------------- summary
function R = kd3_summarize(PS, S3)
% The results struct R (step 3): per mode, every number a figure or a check needs.
R = struct();
s3 = S3;  s3.PHYS = rmfield(s3.PHYS, 'cf_x');
R.info = struct('S3', s3, 'saved', '', 'modes', {{}});
order = {'annealed', 'quenched', 'cosine'};
for i = 1:numel(order)
    sel = cellfun(@(p) strcmp(p.mode, order{i}), PS);
    if ~any(sel), continue; end
    Pm = PS(sel);
    [~, o] = sort(cellfun(@(p) p.seed, Pm));
    Pm = Pm(o);
    R.info.modes{end + 1} = order{i};
    R.m.(order{i}) = kd3_summarize_mode(Pm, S3);
end
R.primary = R.info.modes{1};
end

function Pm = kd3_seed_subset(Pm, want)
% the per-seed results of exactly the seeds in want, or {} when one is missing
s = cellfun(@(p) p.seed, Pm);
if ~all(ismember(want, s)), Pm = {}; return; end
Pm = Pm(ismember(s, want));
end

function M = kd3_summarize_mode(Pm, S3)
p1 = Pm{1};
ns = numel(Pm);
M = struct('mode', p1.mode, 'seeds', cellfun(@(p) p.seed, Pm), 'C', p1.C, 'Ce', p1.Ce, 'Cf', p1.Cf, ...
           'Cm', p1.Cm, 'is_check', p1.is_check);
M.kappa = cellfun(@(p) p.kappa, Pm);
M.tr.cuts = p1.tr.cuts;  M.tr.n = p1.tr.n;
M.tr.share = zeros(ns, numel(p1.tr.cuts), p1.C + 1);
for i = 1:ns, M.tr.share(i, :, :) = reshape(Pm{i}.tr.share, 1, numel(p1.tr.cuts), []); end
M.tr.lam = cellfun(@(p) p.tr.lam, Pm);
M.tr.D = cellfun(@(p) p.tr.D, Pm);
M.tr.mean_lnS = cell2mat(cellfun(@(p) p.tr.mean_lnS, Pm(:), 'UniformOutput', false));
M.tr.var_lnS = cell2mat(cellfun(@(p) p.tr.var_lnS, Pm(:), 'UniformOutput', false));
nbd = size(p1.raw, 1);
M.raw = zeros(ns, nbd, size(p1.raw, 2));  M.cln = M.raw;  M.len = M.raw;
for i = 1:ns
    M.raw(i, :, :) = reshape(Pm{i}.raw, 1, nbd, []);
    M.cln(i, :, :) = reshape(Pm{i}.cln, 1, nbd, []);
    M.len(i, :, :) = reshape(Pm{i}.len, 1, nbd, []);
end
M.break_at = cell2mat(cellfun(@(p) p.break_at, Pm(:), 'UniformOutput', false));
M.nearest = cellfun(@(p) p.nearest, Pm);
if p1.is_check, return; end
M.sampled = zeros(ns, size(p1.sampled, 1), size(p1.sampled, 2));
for i = 1:ns, M.sampled(i, :, :) = reshape(Pm{i}.sampled, 1, size(p1.sampled, 1), []); end
M.p1 = kd3_sum_p1(Pm, S3);
M.p2 = kd3_sum_p2(Pm, S3);
M.p3 = kd3_sum_p3(Pm);
M.p4 = kd3_sum_p4(Pm, S3, mean(M.tr.lam, 'omitnan'), mean(M.tr.D, 'omitnan'));
M.cusp = kd3_sum_cusp(Pm);
M.a1 = kd3_sum_a1(Pm);
M.a2 = kd3_sum_a2(Pm);
M.a3 = kd3_sum_a3(Pm, S3);
M.a5 = kd3_sum_a5(Pm, S3);
M.a6a = kd3_sum_a6a(Pm, S3);
M.a6b = kd3_sum_a6b(Pm, S3);
M.a7 = kd3_sum_a7(Pm, S3);
M.a8 = kd3_sum_a8(Pm, S3);
M.a9 = kd3_sum_a9(Pm, S3);
i8 = find(cellfun(@(p) isfield(p, 'p8'), Pm), 1);
if ~isempty(i8), M.p8 = Pm{i8}.p8; M.p8.seed = Pm{i8}.seed; end
% the reference subsets of the drafts (the check numbers were made on these seeds)
P5 = kd3_seed_subset(Pm, 0:4);  P3s = kd3_seed_subset(Pm, 0:2);
M.ref = struct('p1', [], 'p2', [], 'p4', [], 'a3', []);
if ~isempty(P5)
    M.ref.p1 = kd3_sum_p1(P5, S3);
    M.ref.p2 = kd3_sum_p2(P5, S3);
end
if ~isempty(P3s) && ~isempty(P5)
    lam5 = mean(cellfun(@(p) p.tr.lam, P5));  D5 = mean(cellfun(@(p) p.tr.D, P5));
    M.ref.p4 = kd3_sum_p4(P3s, S3, lam5, D5);
end
if ~isempty(P3s), M.ref.a3 = kd3_sum_a3(P3s, S3); end
end

function r = kd3_rate(Ns, y)
% drafts/p1_decay.rate: -slope of ln y over the cycles Ns; NaN unless every y > 0
y = y(:).';
if Ns(end) + 1 > numel(y) || any(~isfinite(y(Ns + 1))) || any(y(Ns + 1) <= 0), r = NaN; return; end
r = -kd3_slope(Ns, log(y(Ns + 1)));
end

function g = kd3_growth(y, a, b)
Ns = a:b;
y = y(:).';
if numel(y) <= b || any(~isfinite(y(Ns + 1))) || any(y(Ns + 1) <= 0), g = NaN; return; end
g = kd3_slope(Ns, log(y(Ns + 1)));
end

function o = kd3_sum_p1(Pm, S3)
% P1: decay of the weak-stretch share and its comparisons (drafts/p1_decay.py)
a = S3.LAMD_FIT(1);  b = S3.LAMD_FIT(2);
C = Pm{1}.C;  o = [];
if C < b, return; end
allc = Pm{1}.tr.cuts;
cuts = S3.P1_CUTS;
ic = arrayfun(@(c) find(abs(allc - c) < 1e-12, 1), cuts);
ns = numel(Pm);
sh = zeros(ns, numel(cuts), C + 1);  rm = sh;
for i = 1:ns
    sh(i, :, :) = reshape(Pm{i}.tr.share(ic, :), 1, numel(cuts), []);
    rm(i, :, :) = reshape(Pm{i}.tr.rm_share(ic, :), 1, numel(cuts), []);
end
Ns = a:b;  N = 0:C;
o = struct('cuts', cuts, 'N', N, 'share', sh, 'rm', rm, 'window', [a b], 'seeds', cellfun(@(p) p.seed, Pm));
o.lam = mean(cellfun(@(p) p.tr.lam, Pm));
o.D = mean(cellfun(@(p) p.tr.D, Pm));
o.rates = NaN(ns, numel(cuts));  o.rm_rates = o.rates;
for i = 1:ns
    for j = 1:numel(cuts)
        o.rates(i, j) = kd3_rate(Ns, squeeze(sh(i, j, :)));
        o.rm_rates(i, j) = kd3_rate(Ns, squeeze(rm(i, j, :)));
    end
end
o.logn = zeros(numel(cuts), C + 1);  o.logn_rate = NaN(1, numel(cuts));
for j = 1:numel(cuts)
    z = (log(cuts(j)) - o.lam * N(2:end)) ./ sqrt(o.D * N(2:end));
    o.logn(j, :) = [1, 0.5 * erfc(-z / sqrt(2))];
    o.logn_rate(j) = kd3_rate(Ns, o.logn(j, :));
end
o.longtime = o.lam^2 / (2 * o.D);
j2 = find(abs(cuts - 2) < 1e-12, 1);
o.j2 = j2;
if ~isempty(j2)
    [m, s] = kd3_mean_sd(o.rates(:, j2));  o.meas = [m s];
    o.x_curve = m / o.logn_rate(j2);
    o.x_long = m / o.longtime;
    [m, s] = kd3_mean_sd(o.rm_rates(:, j2));  o.rm_rate = [m s];
    i0 = find(o.seeds == 0, 1);
    if isempty(i0), o.rm_rate_seed0 = NaN; else, o.rm_rate_seed0 = o.rm_rates(i0, j2); end
end
end

function o = kd3_sum_p2(Pm, S3)
% P2 (drafts/p2_reentry.py): seeds pooled, % back at S <= 2 next cycle; < P2_MIN blank
ok = cellfun(@(p) p.a6b.ok, Pm);
o = [];
if ~all(ok), return; end
n = 0;  k = 0;
for i = 1:numel(Pm), n = n + Pm{i}.a6b.p2n;  k = k + Pm{i}.a6b.p2k; end
P = 100 * k ./ max(n, 1);  P(n < S3.P2_MIN) = NaN;
o = struct('P', P, 'n', n, 'k', k, 'all', 100 * sum(k, 2).' ./ sum(n, 2).', 'RB', Pm{1}.a6b.RB_P2, ...
           'TB', Pm{1}.a6b.TB, 'seeds', cellfun(@(p) p.seed, Pm), 'cycles', [Pm{1}.a6b.first Pm{1}.a6b.last]);
end

function o = kd3_sum_p3(Pm)
nl = cellfun(@(p) p.p3.new_last, Pm(:), 'UniformOutput', false);
o = struct('new_last', vertcat(nl{:}));
nl = cellfun(@(p) p.p3.new_last2, Pm(:), 'UniformOutput', false);  o.new_last2 = vertcat(nl{:});
nl = cellfun(@(p) p.p3.all, Pm(:), 'UniformOutput', false);  o.all = vertcat(nl{:});
o.seeds = cellfun(@(p) p.seed, Pm);
i0 = find(o.seeds == 0, 1);
if isempty(i0), i0 = 1; end
o.example = struct('seed', Pm{i0}.seed, 'F', Pm{i0}.p3.F_red, 'lag_t', Pm{i0}.p3.lag_t, ...
                   'lag_fold', Pm{i0}.p3.lag_fold, 'new_last', Pm{i0}.p3.new_last(1, :), 'all', Pm{i0}.p3.all(1, :));
end

function o = kd3_sum_p4(Pm, S3, lam, D)
% P4: exact caustic growth per (band, seed), drafts/p4_p5.py first half
raw = cellfun(@(p) p.raw, Pm(:), 'UniformOutput', false);  raw = vertcat(raw{:});
cln = cellfun(@(p) p.cln, Pm(:), 'UniformOutput', false);  cln = vertcat(cln{:});
o = struct('raw', raw, 'cln', cln, 'lam', lam, 'D', D, 'kaplan', lam + D / 2, 'units', size(raw, 1), ...
           'seeds', cellfun(@(p) p.seed, Pm), 'win_short', S3.CAUSTIC_FIT, 'win_long', S3.CAUSTIC_FIT_LONG);
nu = size(raw, 1);
o.g_raw_short = NaN(nu, 1);  o.g_cln_short = o.g_raw_short;  o.g_raw_long = o.g_raw_short;  o.g_cln_long = o.g_raw_short;
for u = 1:nu
    o.g_raw_short(u) = kd3_growth(raw(u, :), S3.CAUSTIC_FIT(1), S3.CAUSTIC_FIT(2));
    o.g_cln_short(u) = kd3_growth(cln(u, :), S3.CAUSTIC_FIT(1), S3.CAUSTIC_FIT(2));
    o.g_raw_long(u) = kd3_growth(raw(u, :), S3.CAUSTIC_FIT_LONG(1), S3.CAUSTIC_FIT_LONG(2));
    o.g_cln_long(u) = kd3_growth(cln(u, :), S3.CAUSTIC_FIT_LONG(1), S3.CAUSTIC_FIT_LONG(2));
end
o.geo_raw = exp(mean(log(max(raw, 1)), 1));
o.geo_cln = exp(mean(log(max(cln, 1)), 1));
end

function o = kd3_sum_cusp(Pm)
ns = numel(Pm);  c1 = Pm{1}.cusp;
o = struct('iso', c1.iso, 'Cc', c1.Cc, 'births', zeros([ns size(c1.births)]), ...
           'first_t', zeros([ns size(c1.first_t)]), 'rate', zeros([ns size(c1.rate)]), 'seeds', cellfun(@(p) p.seed, Pm));
for i = 1:ns
    o.births(i, :, :, :) = reshape(Pm{i}.cusp.births, [1 size(c1.births)]);
    o.first_t(i, :, :) = reshape(Pm{i}.cusp.first_t, [1 size(c1.first_t)]);
    o.rate(i, :, :) = reshape(Pm{i}.cusp.rate, [1 size(c1.rate)]);
end
end

function o = kd3_sum_a1(Pm)
a = Pm{1}.a1;
o = struct('sources', {a.sources}, 'width', a.width, 'bins', a.bins, 'seeds', cellfun(@(p) p.seed, Pm));
keys = {'slope', 'r2', 'spearman', 'slope_0_10', 'slope_10_20', 'slope_20_30', 'slope_given_time', 'time_coef'};
for si = 1:numel(a.sources)
    nm = a.sources{si};
    o.counts.(nm) = sum(cell2mat(cellfun(@(p) p.a1.counts.(nm), Pm(:), 'UniformOutput', false)), 1);
    for pr = {'lnS', 'r'}
        for kind = {'main', 'excess'}
            f = kd3_cat(Pm, @(p) p.a1.fit.(nm).(pr{1}).(kind{1}));
            s = struct('n', sum([f.n]));
            for q = 1:numel(keys)
                [m, sd] = kd3_mean_sd([f.(keys{q})]);
                s.(keys{q}) = [m sd];
                s.([keys{q} '_seed']) = [f.(keys{q})];
            end
            o.fit.(nm).(pr{1}).(kind{1}) = s;
        end
        o.binned.(nm).(pr{1}) = cell2mat(cellfun(@(p) p.a1.binned.(nm).(pr{1}), Pm(:), 'UniformOutput', false));
    end
end
pts = cellfun(@(p) p.a1.pts, Pm(:), 'UniformOutput', false);
o.pts = vertcat(pts{:});
end

function o = kd3_sum_a2(Pm)
a = Pm{1}.a2;
o = struct('sources', {a.sources}, 'widths', a.widths, 'pairs', a.pairs, 'wins', a.wins, ...
           'seeds', cellfun(@(p) p.seed, Pm));
ks = fieldnames(a.exr);
for i = 1:numel(ks)
    o.exr.(ks{i}) = cellfun(@(p) p.a2.exr.(ks{i}), Pm);
    o.amr.(ks{i}) = cellfun(@(p) p.a2.amr.(ks{i}), Pm);
    o.exr_n.(ks{i}) = sum(cellfun(@(p) p.a2.exr_n.(ks{i}), Pm));
    o.exr_drop.(ks{i}) = sum(cellfun(@(p) p.a2.exr_drop.(ks{i}), Pm));
    o.exr_win.(ks{i}) = cell2mat(cellfun(@(p) p.a2.exr_win.(ks{i}), Pm(:), 'UniformOutput', false));
end
end

function [hs, P0, Pf] = kd3_halfway(p, cen)
% drafts/p6_p7.halfway: S where the chance has fallen halfway from its value at S < e
% (ln S < 1) to its floor (ln S between 6 and 9); linear interpolation in ln S
P0 = mean(p(cen < 1), 'omitnan');  Pf = mean(p(cen > 6 & cen < 9), 'omitnan');
half = 0.5 * (P0 + Pf);  hs = NaN;
for j = 2:numel(p)
    if isfinite(p(j)) && p(j) <= half && isfinite(p(j - 1))
        x0 = cen(j - 1);  x1 = cen(j);  y0 = p(j - 1);  y1 = p(j);
        if y1 ~= y0, hs = exp(x0 + (half - y0) * (x1 - x0) / (y1 - y0)); else, hs = exp(x1); end
        return;
    end
end
end

function o = kd3_sum_a3(Pm, S3)
% P5-P7 over the seeds given (units = band x seed)
a = Pm{1}.a3;
cen = 0.5 * (a.edges(1:end - 1) + a.edges(2:end));
o = struct('keys', {a.keys}, 'C', a.C, 'W7', a.W7, 'W6', a.W6, 'cen', cen, 'seeds', cellfun(@(p) p.seed, Pm));
for i = 1:numel(a.keys)
    key = a.keys{i};
    d = struct();
    b = cellfun(@(p) p.a3.d.(key).births, Pm(:), 'UniformOutput', false);  d.births = vertcat(b{:});
    s = cellfun(@(p) p.a3.d.(key).share, Pm(:), 'UniformOutput', false);  d.share = vertcat(s{:});
    Nn = 0;  Hh = 0;
    for j = 1:numel(Pm)
        Nn = Nn + squeeze(sum(Pm{j}.a3.d.(key).p7n, 1));
        Hh = Hh + squeeze(sum(Pm{j}.a3.d.(key).p7h, 1));
    end
    if size(a.W7, 1) == 1, Nn = Nn(:).';  Hh = Hh(:).'; end
    cur = Hh ./ max(Nn, 1);  cur(Nn < S3.P7_MIN) = NaN;
    d.p7 = cur;  d.p7n = Nn;
    d.halfway = NaN(1, size(a.W7, 1));
    for j = 1:size(a.W7, 1), d.halfway(j) = kd3_halfway(cur(j, :), cen); end
    if isfield(Pm{1}.a3.d.(key), 'Q_lnS')
        for pr = {'lnS', 'r'}
            Q = cellfun(@(p) p.a3.d.(key).(['Q_' pr{1}]), Pm(:), 'UniformOutput', false);
            Q = cat(1, Q{:});                                   % unit x window x quarter
            q0 = Q(:, :, 1);  q3 = Q(:, :, 4);
            rt = q0 ./ q3;  rt(~(q3 > 0)) = NaN;
            d.(['Q_' pr{1}]) = Q;
            d.(['diff_' pr{1}]) = 100 * (q0 - q3);
            d.(['ratio_' pr{1}]) = rt;
        end
    end
    o.d.(key) = d;
end
end

function r = kd3_fa(A, a, b)
% branch_decay_check.fa: decay of A(cycle) over cycles a..b-1 (A(1) is cycle 0)
r = NaN;
if b > numel(A), return; end
N = a:b - 1;  y = A(a + 1:b);
ok = y > 0;
if nnz(ok) < 3, return; end
r = -kd3_slope(N(ok), log(y(ok)));
end

function r = kd3_fl(L, tt, a, b)
% branch_decay_check.fl: decay of L(t) over a <= t < b at the moment resolution
r = NaN;
sel = tt >= a & tt < b & L > 0;
if tt(end) < b - 1 || nnz(sel) < 3, return; end
r = -kd3_slope(tt(sel), log(L(sel)));
end

function o = kd3_sum_a5(Pm, S3)
% A5: decay rates over every window with 95% bootstrap intervals over seeds (stream
% mt19937ar, seed 1, one resample shared by every quantity); per-seed lattice numbers.
a5 = kd3_cat(Pm, @(p) p.a5);
TH = a5(1).thr;  cuts = a5(1).cuts;  NS = a5(1).nsub;  C = a5(1).C;
n = numel(a5);
alive = zeros(n, numel(TH), C);  mats = zeros(n, numel(TH), C * NS + 1);  excs = mats;
low = zeros(n, C * NS + 1, numel(cuts));
for i = 1:n
    alive(i, :, :) = reshape(a5(i).alive, 1, numel(TH), []);
    mats(i, :, :) = reshape(a5(i).matshare, 1, numel(TH), []);
    excs(i, :, :) = reshape(a5(i).excess, 1, numel(TH), []);
    low(i, :, :) = reshape(a5(i).low, 1, [], numel(cuts));
end
tt = (0:C * NS) / NS;
o = struct('thr', TH, 'cuts', cuts, 'C', C, 'nsub', NS, 'alive', alive, 'matshare', mats, 'excess', excs, ...
           'low', low, 'tt', tt, 'seeds', cellfun(@(p) p.seed, Pm), 'windows', S3.A5_WINDOWS, 'n_boot', S3.N_BOOT);
names = {'branches', 'material share', 'excess', 'low share'};
nq = 3 * numel(TH) + numel(cuts);
qn = cell(1, nq);  ql = zeros(1, nq);
for ti = 1:numel(TH)
    qn{ti} = names{1};  qn{numel(TH) + ti} = names{2};  qn{2 * numel(TH) + ti} = names{3};
    ql([ti, numel(TH) + ti, 2 * numel(TH) + ti]) = TH(ti);
end
for ci = 1:numel(cuts), qn{3 * numel(TH) + ci} = names{4};  ql(3 * numel(TH) + ci) = cuts(ci); end
qv = @(q, j, a, b) kd3_a5_q(q, j, a, b, alive, mats, excs, low, tt);
W = S3.A5_WINDOWS;
rs = RandStream('mt19937ar', 'Seed', 1);
o.q_name = qn;  o.q_level = ql;
o.rate = NaN(nq, size(W, 1));  o.lo = o.rate;  o.hi = o.rate;
for wi = 1:size(W, 1)
    dr = NaN(S3.N_BOOT, nq);
    for bb = 1:S3.N_BOOT
        j = randi(rs, n, n, 1);
        for q = 1:nq, dr(bb, q) = qv(q, j, W(wi, 1), W(wi, 2)); end
    end
    for q = 1:nq
        o.rate(q, wi) = qv(q, (1:n).', W(wi, 1), W(wi, 2));
        ci = kd3_quantile(dr(:, q), [0.025 0.975]);
        o.lo(q, wi) = ci(1);  o.hi(q, wi) = ci(2);
    end
end
a0 = S3.LAMD_FIT(1);  Ns = a0:C;
o.lattice = arrayfun(@(p) kd3_decay(Ns, p.lattice_S2(Ns + 1)), a5);
o.lam = arrayfun(@(p) kd3_slope(Ns, p.mean_lnS(Ns + 1)), a5);
o.D = arrayfun(@(p) kd3_slope(Ns, p.var_lnS(Ns + 1)), a5);
o.lognormal = o.lam.^2 ./ (2 * o.D);
o.lattice_S2 = cell2mat(arrayfun(@(p) p.lattice_S2, a5(:), 'UniformOutput', false));
cw = S3.CAUSTIC_FIT_LONG;
o.caustic_growth = NaN(1, n);
for i = 1:n
    cc = a5(i).caustics;
    N2 = cw(1):cw(2);  N2 = N2(N2 < numel(cc));
    if numel(N2) >= 3, o.caustic_growth(i) = -kd3_decay(N2, cc(N2 + 1)); end
end
end

function v = kd3_a5_q(q, j, a, b, alive, mats, excs, low, tt)
% one A5 decay rate: quantity q (count / material share / excess at each threshold, then
% low share at each cut), mean over the seeds j (repeats allowed: bootstrap), window a..b
nT = size(alive, 2);
if q <= nT
    v = kd3_fa(reshape(mean(alive(j, q, :), 1), 1, []), a, b);
elseif q <= 2 * nT
    v = kd3_fl(reshape(mean(mats(j, q - nT, :), 1), 1, []), tt, a, b);
elseif q <= 3 * nT
    v = kd3_fl(reshape(mean(excs(j, q - 2 * nT, :), 1), 1, []), tt, a, b);
else
    v = kd3_fl(reshape(mean(low(j, :, q - 3 * nT), 1), 1, []), tt, a, b);
end
end

function s = kd3_cat(Pm, f)
% f applied to every per-seed result, the outputs (structs with the same fields) joined
c = cellfun(f, Pm, 'UniformOutput', false);
s = [c{:}];
end

function o = kd3_sum_a6a(Pm, S3)
a = kd3_cat(Pm, @(p) p.a6a);
C = a(1).C;
o = struct('C', C, 'seeds', cellfun(@(p) p.seed, Pm), 'fit', S3.A6A_FIT);
for f = {'med_real', 'med_shuf', 'med_reset', 'lag_real', 'lag_copy', 'frac_real', 'frac_copy'}
    o.(f{1}) = cell2mat(arrayfun(@(p) p.(f{1}), a(:), 'UniformOutput', false));
end
if isfield(a, 'r_real')
    for f = {'binx_real', 'biny_real', 'biny_copy'}
        o.(f{1}) = cell2mat(arrayfun(@(p) p.(f{1}), a(:), 'UniformOutput', false));
    end
    o.r_real = [a.r_real];  o.r_copy = [a.r_copy];
end
fa = S3.A6A_FIT(1);  fb = S3.A6A_FIT(2);
o.rate_real = NaN(1, numel(a));  o.rate_copy = o.rate_real;
if C > fb
    Ns = fa:fb;
    for i = 1:numel(a)
        if all(o.frac_real(i, Ns + 1) > 0), o.rate_real(i) = -kd3_slope(Ns, log(o.frac_real(i, Ns + 1))); end
        if all(o.frac_copy(i, Ns + 1) > 0), o.rate_copy(i) = -kd3_slope(Ns, log(o.frac_copy(i, Ns + 1))); end
    end
end
end

function o = kd3_sum_a6b(Pm, S3)
a = kd3_cat(Pm, @(p) p.a6b);
o = [];
if ~all([a.ok]), return; end
ns = numel(a);
n = cat(3, a.n);  k = cat(3, a.k);                          % group x bin x seed
o = struct('RB', a(1).RB, 'TB', a(1).TB, 'cuts', a(1).cuts, 'seeds', cellfun(@(p) p.seed, Pm), ...
           'first', a(1).first, 'last', a(1).last);
o.P = permute(k ./ n, [3 1 2]);                              % seed x group x bin
o.n = permute(n, [3 1 2]);
raw = cat(3, a.raw);                                         % group x 4 x seed
o.near_rec = squeeze(sum(n(1, 1:5, :), 2)).' ./ squeeze(raw(1, 1, :)).';
o.near_lng = squeeze(sum(n(2, 1:5, :), 2)).' ./ squeeze(raw(1, 3, :)).';
ct = sum(cat(3, a.nt), 3);  kt = sum(cat(3, a.kt), 3);
c = 0.5 * (o.TB(1:end - 1) + o.TB(2:end));
o.ct = ct;  o.kt = kt;
o.lean_share = sum(ct(1, c > 15 & c < 60)) / max(sum(ct(1, :)), 1);
o.ratio = permute(cat(3, a.ratio), [3 1 2]);                 % seed x group x control
rc = zeros(ns, numel(o.cuts), 3, 4);
for i = 1:ns, rc(i, :, :, :) = reshape(a(i).ratio_cuts, [1 numel(o.cuts) 3 4]); end
o.ratio_cuts = rc;
end

% ------------------------------------------------------------------------- checks
% Every number of the fix spec (CLAUDE_CODE_FIX_PROMPT.md) Fix 1, Fix 2, Fix 4 and section 3,
% with its source. Tolerance = half a unit of the last digit the spec prints, unless a row's
% note says otherwise. Nothing here is tuned to pass: a FAIL is reported as it is.
%   PASS / FAIL   judged
%   SKIP          the run lacks what the check needs (the reason is printed)
%   INFO          the spec gives a number without saying how it was measured: shown, not judged
function K = kd3_checks(R, S3)
K = struct('id', {}, 'what', {}, 'kind', {}, 'expected', {}, 'tol', {}, 'got', {}, 'status', {}, ...
           'source', {}, 'note', {});
if ~isfield(R, 'm') || ~isfield(R.m, 'annealed')
    K = kd3_ck(K, 'all', 'every check', NaN, NaN, NaN, 'abs', 'fix spec', ...
               'needs ''annealed'' in S3.MODES', '');
    return;
end
M = R.m.annealed;
i0 = find(M.seeds == 0, 1);
nS0 = kd3_ternary(isempty(i0), 'needs seed 0', '');
nDX = kd3_ternary(S3.TRACER_DX ~= 4, 'needs S3.TRACER_DX = 4 (rays every 4 px)', '');
lamOK = isequal(S3.LAMD_FIT(:).', [20 60]);
src4 = 'fix spec Fix 4 / MATLAB spec section 5';
% ---- check-run items (also checked in the full run)
j2 = find(abs(M.tr.cuts - 2) < 1e-12, 1);
ce = [10 0.08816; 20 0.01819];
for i = 1:2
    c = ce(i, 1);
    [g, nd] = kd3_get(@() M.tr.share(i0, j2, c + 1), kd3_join(nS0, nDX), c > M.C, sprintf('needs CYCLES >= %d', c));
    K = kd3_ck(K, sprintf('CR-share%d', c), sprintf('share of tracer rays with S <= 2, cycle %d, seed 0', c), ...
               ce(i, 2), g, 1e-5, 'abs', src4, nd, '');
end
[g, nd] = kd3_get(@() M.tr.lam(i0), kd3_join(nS0, nDX), ~lamOK || M.C < 60, ...
                  'needs a 60-cycle run with S3.LAMD_FIT = [20 60] (skipped in the check run)');
K = kd3_ck(K, 'F4-lambda', 'lambda = slope of mean ln S over cycles 20-60, seed 0', 0.1525, g, 0.0005, 'abs', src4, nd, '');
[g, nd] = kd3_get(@() M.tr.D(i0), kd3_join(nS0, nDX), ~lamOK || M.C < 60, ...
                  'needs a 60-cycle run with S3.LAMD_FIT = [20 60] (skipped in the check run)');
K = kd3_ck(K, 'F4-D', 'D = slope of the variance of ln S over cycles 20-60, seed 0', 0.1621, g, 0.0005, 'abs', src4, nd, '');
cexp = [2 4; 4 34; 10 88; 20 1120];
for i = 1:size(cexp, 1)
    c = cexp(i, 1);
    [g, nd] = kd3_get(@() M.raw(i0, 1, c + 1), nS0, c + 1 > size(M.raw, 3), sprintf('needs exact caustics to cycle %d', c));
    K = kd3_ck(K, sprintf('CR-caustics%d', c), sprintf('red centre line: exact raw caustic count, end of cycle %d', c), ...
               cexp(i, 2), g, 0, 'abs', src4, nd, '');
end
[g, nd] = kd3_get(@() M.nearest(i0), nS0, false, '');
K = kd3_ck(K, 'CR-caustic-765', ['a raw caustic of the red centre line within 10 px and 0.02 cycles of (x 765, t 2.435); ' ...
           'got = max(|dx|/10, |dt|/0.02) of the nearest'], 1, g, NaN, 'le', src4, nd, '');
[g, nd] = kd3_get(@() M.kappa(i0), nS0, S3.KAPPA_KICKS ~= 60, 'needs S3.KAPPA_KICKS = 60');
K = kd3_ck(K, 'CR-kappa', 'kappa = Tau x rms(kick slope) over the first 60 kicks, seed 0', 0.3704, g, 0.0005, 'abs', ...
           src4, nd, 'the spec does not say over how many kicks; 60 (= CYCLES) chosen here');
if M.is_check, return; end
% ---- Fix 1: the exact count at cycle 30 and the sampled finder (old method)
[g, nd] = kd3_get(@() M.raw(i0, 1, 31), nS0, 31 > size(M.raw, 3), ...
                  'needs exact caustics to cycle 30 (S3.CAUSTIC_CYCLES >= 30 and CYCLES >= 30)');
K = kd3_ck(K, 'F1-exact30', 'red centre line: exact raw caustic count, end of cycle 30', 14512, g, 0, 'abs', ...
           'fix spec Fix 1 table', nd, '');
sd = [4 62 474 1706; 32 78 676 4210];
for i = 1:2
    di = find(S3.SAMPLED_DENS == sd(i, 1), 1);
    for ci = 1:3
        c = 10 * ci;
        [g, nd] = kd3_get(@() M.sampled(i0, di, c + 1), nS0, isempty(di) || c + 1 > size(M.sampled, 3), ...
                          sprintf('needs %d in S3.SAMPLED_DENS and S3.SAMPLED_CYCLES >= %d', sd(i, 1), c));
        K = kd3_ck(K, sprintf('F1-sampled%d-c%d', sd(i, 1), c), sprintf(['red centre line sampled at %d points per ' ...
                   'px: caustics found at the end of cycle %d'], sd(i, 1), c), sd(i, 1 + ci), g, 0, 'abs', ...
                   'fix spec Fix 1 table', nd, '');
    end
end
% ---- Fix 1: cusp births at cycle 15 by isolation (secondary output)
bexp = [0 429; 2 212; 5 79; 10 27];
nt0 = ['the spec does not say whether "cycle 15" means births during cycle 15 or in cycles 1-15: ' ...
       'got = [during cycle 15, cycles 1-15]; PASS if either matches'];
ntI = [nt0 '. Range [spec - 3, spec]: the isolation distance here is the true circular distance ' ...
       'to the nearest caustic; the draft''s min(d, R - d) taken after the min over the two neighbours ' ...
       'is never smaller, so the draft never counts fewer isolated births'];
for i = 1:size(bexp, 1)
    ii = find(S3.ISOLATION == bexp(i, 1), 1);
    [g, nd] = kd3_get(@() [M.cusp.births(i0, ii, 1, 16), sum(M.cusp.births(i0, ii, 1, 2:16))], nS0, ...
                      isempty(ii) || M.cusp.Cc < 15, sprintf('needs %g in S3.ISOLATION and CUSP_CYCLES >= 15', bexp(i, 1)));
    w = sprintf('cusp births on the red centre line, isolation %g px, cycle 15, seed 0', bexp(i, 1));
    if bexp(i, 1) == 0
        K = kd3_ck(K, 'F1-births-iso0', w, bexp(i, 2), g, 0, 'either', 'fix spec Fix 1', nd, nt0);
    else
        K = kd3_ck(K, sprintf('F1-births-iso%g', bexp(i, 1)), w, [bexp(i, 2) - 3, bexp(i, 2)], g, NaN, ...
                   'either-range', 'fix spec Fix 1', nd, ntI);
    end
end
% ---- Fix 2: brightness ratio 2 px / 8 px (the spec states ranges without their definition)
ntF2 = ['shown, not judged: the spec gives a range without saying over what; got = seed-mean median ' ...
        'E(2)/E(8) in the time windows 0-10, 10-20, 20-30'];
F2 = {'line', [1.65 2.4], 'single launched line'; 'rows47', [1.01 1.03], '47 rows 1 px apart'; ...
      'band', [1.01 1.03], sprintf('thick band (rows every %g px)', S3.DY)};
for i = 1:size(F2, 1)
    key = [F2{i, 1} '_2_8'];
    [g, nd] = kd3_get(@() mean(M.a2.exr_win.(key), 1, 'omitnan'), '', ~isfield(M.a2.exr_win, key), ...
                      sprintf('needs source %s and widths 2 and 8', F2{i, 1}));
    K = kd3_ck(K, ['F2-ratio-' F2{i, 1}], ['excess brightness ratio, 2-px over 8-px strips: ' F2{i, 3}], F2{i, 2}, g, ...
               NaN, 'info', 'fix spec Fix 2', nd, ntF2);
end
% ---- P1 (seeds 0-4, 60 cycles)
p = M.ref.p1;
nd = kd3_join(nDX, kd3_ternary(isempty(p), 'needs seeds 0-4 and CYCLES >= 60', ''));
nd = kd3_join(nd, kd3_ternary(lamOK, '', 'needs S3.LAMD_FIT = [20 60]'));
srcP = 'fix spec section 3 P1 (drafts/p1_decay.py)';
K = kd3_ck(K, 'P1-measured', 'decay per cycle of the S <= 2 share, cycles 20-60, mean of seeds 0-4', 0.109, ...
           kd3_gf(p, 'meas', 1), 0.0005, 'abs', srcP, nd, '');
K = kd3_ck(K, 'P1-measured-sd', '... its spread (sd) over seeds 0-4', 0.005, kd3_gf(p, 'meas', 2), 0.0005, 'abs', srcP, nd, '');
g = NaN;
if ~isempty(p), g = p.logn_rate(p.j2); end
K = kd3_ck(K, 'P1-lognormal', 'decay of the log-normal curve Phi((ln 2 - lambda N) / sqrt(D N)) over cycles 20-60', ...
           0.083, g, 0.0005, 'abs', srcP, nd, '');
K = kd3_ck(K, 'P1-longtime', 'long-time log-normal rate lambda^2 / 2D', 0.071, kd3_gf(p, 'longtime', 1), 0.0005, 'abs', ...
           srcP, nd, '');
K = kd3_ck(K, 'P1-random-matrices', 'independent random Jacobians (slopes of seed 0''s kicks): decay of the S <= 2 share', ...
           0.111, kd3_gf(p, 'rm_rate_seed0', 1), 0.005, 'abs', srcP, nd, ['tolerance 0.005 chosen here: MATLAB''s ' ...
           'RandStream cannot repeat numpy''s draws, so only statistical agreement is possible']);
K = kd3_ck(K, 'P1-x-curve', 'measured rate / log-normal curve rate', 1.3, kd3_gf(p, 'x_curve', 1), 0.05, 'abs', srcP, nd, '');
K = kd3_ck(K, 'P1-x-long', 'measured rate / long-time log-normal rate', 1.5, kd3_gf(p, 'x_long', 1), 0.05, 'abs', srcP, nd, '');
cutsP = [1.25 1.5 2 3 5 10];  rP = [0.110 0.109 0.109 0.107 0.104 0.099];
for i = 1:6
    g = NaN;
    if ~isempty(p)
        j = find(abs(p.cuts - cutsP(i)) < 1e-12, 1);
        if ~isempty(j), g = mean(p.rates(:, j)); end
    end
    K = kd3_ck(K, sprintf('P1-cut%g', cutsP(i)), sprintf('decay per cycle of the S <= %g share, cycles 20-60, mean of seeds 0-4', ...
               cutsP(i)), rP(i), g, 0.0005, 'abs', srcP, nd, '');
end
% ---- P2
p = M.ref.p2;
nd = kd3_join(nDX, kd3_ternary(isempty(p), 'needs seeds 0-4 and CYCLES >= 31', ''));
if ~isempty(p), nd = kd3_join(nd, kd3_ternary(isequal(p.cycles, [3 30]), '', 'needs S3.A6B_CYCLES = [3 30]')); end
K = kd3_ck(K, 'P2-bottom-row', '% back at S <= 2 next cycle for S now 2-2.1, lean -90..90 in 15-degree bins', ...
           [14 55 63 59 46 35 30 29 28 26 18 3], kd3_gf(p, 'P', 4), 0.5, 'abs', ...
           'fix spec section 3 P2 (drafts/p2_reentry.py)', nd, '');
% ---- P3 (seed 0, red)
p = M.p3;
nd = kd3_ternary(p.example.seed ~= 0, 'needs seed 0', '');
srcP = 'fix spec section 3 P3 (drafts/p3_kicks.py)';
g = NaN(1, 2);
if numel(p.example.new_last) >= 3, g = p.example.new_last(2:3); end
K = kd3_ck(K, 'P3-newly-folded', 'mean kick slope at the last kick of points that fold during cycles 2 and 3 (seed 0, red)', ...
           [-0.84 -0.74], g, 0.005, 'abs', srcP, nd, '');
K = kd3_ck(K, 'P3-all-points', 'largest |mean kick slope| of all points of the line, kicks 1-8', 0.05, ...
           max(abs(p.example.all)), NaN, 'le', srcP, nd, 'bound 0.05 chosen here: the spec says "about 0"');
% ---- P4 (seeds 0-2 x 3 bands, cycles 10-24)
p = M.ref.p4;
nd = kd3_ternary(isempty(p), 'needs seeds 0-4 (lambda, D) and 0-2 (caustics)', '');
nd = kd3_join(nd, kd3_ternary(isequal(S3.CAUSTIC_FIT(:).', [10 24]), '', 'needs S3.CAUSTIC_FIT = [10 24]'));
nd = kd3_join(nd, kd3_ternary(S3.MINPX == 1 && S3.CAUSTIC_CYCLES >= 24, '', 'needs S3.MINPX = 1, CAUSTIC_CYCLES >= 24'));
ndL = kd3_join(kd3_join(nDX, kd3_ternary(isempty(p), 'needs seeds 0-4', '')), kd3_ternary(lamOK, '', 'needs S3.LAMD_FIT = [20 60]'));
srcP = 'fix spec section 3 P4 (drafts/p4_p5.py)';
K = kd3_ck(K, 'P4-raw', 'growth per cycle of the exact caustic count, cycles 10-24, mean of 9 (seeds 0-2 x 3 bands)', ...
           0.256, kd3_msd_pick(p, 'g_raw_short', 1), 0.0005, 'abs', srcP, nd, '');
K = kd3_ck(K, 'P4-raw-sd', '... its spread (sd) over the 9', 0.009, kd3_msd_pick(p, 'g_raw_short', 2), 0.0005, 'abs', srcP, nd, '');
K = kd3_ck(K, 'P4-clean', 'growth per cycle of the count of folds wider than 1 px, cycles 10-24, mean of 9', 0.255, ...
           kd3_msd_pick(p, 'g_cln_short', 1), 0.0005, 'abs', srcP, nd, '');
K = kd3_ck(K, 'P4-clean-sd', '... its spread (sd) over the 9', 0.009, kd3_msd_pick(p, 'g_cln_short', 2), 0.0005, 'abs', srcP, nd, '');
K = kd3_ck(K, 'P4-kaplan', 'Kaplan lambda + D/2 (lambda, D: mean of seeds 0-4)', 0.235, kd3_gf(p, 'kaplan', 1), 0.0005, ...
           'abs', srcP, ndL, '');
K = kd3_ck(K, 'P4-lambda', 'lambda alone (mean of seeds 0-4)', 0.153, kd3_gf(p, 'lam', 1), 0.0005, 'abs', srcP, ndL, '');
% ---- P5-P7 (seeds 0-2 x 3 bands)
A = M.ref.a3;
nd = kd3_ternary(isempty(A), 'needs seeds 0-2', '');
if ~isempty(A), nd = kd3_join(nd, kd3_ternary(A.C == 24, '', 'needs S3.FOLD_CYCLES = 24 (and CYCLES >= 24)')); end
nd = kd3_join(nd, kd3_ternary(S3.DY == 2 && S3.NSUB == 20 && S3.CAUSTIC_EVERY == 5 && S3.MINLIFE == 1 && S3.MINPX == 1, ...
              '', 'needs S3.DY = 2, NSUB = 20, CAUSTIC_EVERY = 5, MINLIFE = 1, MINPX = 1 (the drafts'')'));
srcP = 'fix spec section 3 P5 (drafts/p4_p5.py)';
d = kd3_a3_key(A, 'band_thr20_w4');
g = NaN(1, 6);
if ~isempty(d) && size(d.births, 2) >= 6, g = mean(d.births(:, 1:6), 1); end
K = kd3_ck(K, 'P5-births', 'new branches per band born in cycles 0-5 (thick band, brightness >= 2, 4-px strips), mean of 9', ...
           [1.89 2.33 0.44 0.44 0.67 1.00], g, 0.005, 'abs', srcP, nd, '');
pexp = [100 99 82 67 57 50 51 39 37 31 30 22 20 22 17 14 16 13 12 8.5 7.2 5.8 5.6 3.4];
tol = [0.5 * ones(1, 19), 0.05 * ones(1, 5)];
g = NaN(1, 24);
if ~isempty(d) && size(d.share, 2) >= 24, g = 100 * mean(d.share(:, 1:24), 1, 'omitnan'); end
K = kd3_ck(K, 'P5-share', '% of caustics inside a branch in cycles 1-24 (n < t <= n + 1), mean of 9', pexp, g, tol, 'abs', ...
           srcP, nd, '');
g = NaN(1, 11);
if ~isempty(d) && isfield(d, 'diff_lnS') && size(d.diff_lnS, 2) >= 12, g = mean(d.diff_lnS(:, 2:12), 1, 'omitnan'); end
K = kd3_ck(K, 'P6-diff', ['least- minus most-stretched quarter (ln S) inside a branch, points, windows 2-4 ... 22-24, ' ...
           'mean of 9'], [42 31 1 7 14 12 5 8 7 4 2], g, 0.5, 'abs', 'fix spec section 3 P6 (drafts/p6_p7.py)', ...
           kd3_join(nd, kd3_ternary(S3.P6_WIDTH == 2 && S3.P6_MIN == 40, '', 'needs S3.P6_WIDTH = 2, P6_MIN = 40')), '');
okW = isequal(S3.P7_WINDOWS, [6 24; 6 12; 12 18; 18 24]) && S3.P7_MIN == 100;
ndP7 = kd3_join(nd, kd3_ternary(okW, '', 'needs S3.P7_WINDOWS = [6 24; 6 12; 12 18; 18 24] and P7_MIN = 100'));
rows = {'band_thr15_w4', 15, [26 41]; 'band_thr20_w4', 11, [14 16]; 'band_thr30_w4', 9, [32 81]; ...
        'line_thr20_w2', 9, [12 13]; 'line_thr20_w4', 9, [11 15]; 'line_thr20_w8', 9, [11 15]};
for i = 1:size(rows, 1)
    d = kd3_a3_key(A, rows{i, 1});
    g = NaN(1, 3);
    if ~isempty(d) && numel(d.halfway) >= 4, g = d.halfway([1 3 4]); end
    K = kd3_ck(K, ['P7-' strrep(rows{i, 1}, '_', '-')], ['halfway S, ' kd3_keytext(rows{i, 1}) ...
               ': cycles 6-24 pooled, 12-18, 18-24'], [rows{i, 2} rows{i, 3}], g, 0.5, 'abs', ...
               'fix spec section 3 P7 (drafts/p6_p7.py)', kd3_join(ndP7, kd3_ternary(isempty(d), ...
               'needs this branch definition (WIDTHS / THRESHOLDS)', '')), '');
end
% ---- P8
p = [];
if isfield(M, 'p8'), p = M.p8; end
nd = kd3_ternary(isempty(p), 'needs annealed seed S3.P8.SEED in the run', '');
if ~isempty(p)
    nd = kd3_join(nd, kd3_ternary(p.seed == 0 && p.cycle == 5 && S3.P8.BAND_DENS == 4 && S3.P8.ROW_DENS == 16 && ...
                  S3.LINE_DENS == 64 && isequal(S3.WIDTHS(:).', [2 4 8]), '', ...
                  'needs S3.P8 = seed 0, cycle 5, BAND_DENS 4, ROW_DENS 16, LINE_DENS 64, WIDTHS [2 4 8]'));
end
srcP = 'fix spec section 3 P8 (drafts/p8_blur.py)';
K = kd3_ck(K, 'P8-line-peaks', 'peak brightness of the fold on the single line, 2 / 4 / 8-px strips', [13.2 9.6 9.0], ...
           kd3_gf(p, 'peaks_line', 3), 0.05, 'abs', srcP, nd, '');
K = kd3_ck(K, 'P8-band-peaks', 'peak brightness of the same fold in the 47-row band, 2 / 4 / 8-px strips', [6.0 6.0 6.0], ...
           kd3_gf(p, 'peaks_band', 3), 0.05, 'abs', srcP, nd, '');
K = kd3_ck(K, 'P8-edge-spread', 'spread of the rows'' fold edges, 95th minus 5th percentile (px)', 43, kd3_gf(p, 'spread', 1), ...
           0.5, 'abs', srcP, nd, '');
end

function [g, nd] = kd3_get(f, nd, cond, condWhy)
% f() unless a requirement fails (then NaN, and nd says why)
g = NaN;
if cond, nd = kd3_join(nd, condWhy); end
if ~isempty(nd), return; end
try
    g = f();
catch err
    nd = ['could not be read: ' err.message];
end
end

function g = kd3_gf(p, f, k)
% field f of p: k = 1 its first element, 2 its second, 3 all of it (row), 4 its first row
g = NaN;
if isempty(p) || ~isfield(p, f), return; end
v = p.(f);
if isempty(v), return; end
switch k
    case 1, g = v(1);
    case 2, g = v(2);
    case 3, g = v(:).';
    case 4, g = v(1, :);
end
end

function g = kd3_msd_pick(p, f, k)
% mean (k = 1) or sd (k = 2) over the units of the vector field f of p
g = NaN;
if isempty(p) || ~isfield(p, f), return; end
[m, s] = kd3_mean_sd(p.(f));
if k == 1, g = m; else, g = s; end
end

function d = kd3_a3_key(A, key)
d = [];
if ~isempty(A) && isfield(A, 'd') && isfield(A.d, key), d = A.d.(key); end
end

function s = kd3_keytext(key)
% 'band_thr15_w4' -> 'thick band, brightness >= 1.5, 4-px strips' (plain text, no TeX)
t = regexp(key, '^(peak)?(band|line|rows\d+)_thr(\d+)_w(\d+)$', 'tokens', 'once');
if isempty(t), s = key; return; end
switch t{2}
    case 'band', src = 'thick band';
    case 'line', src = 'single line';
    otherwise,   src = sprintf('%s rows', t{2}(5:end));
end
s = sprintf('%s, %s >= %g, %s-px strips', src, kd3_ternary(isempty(t{1}), 'brightness', 'peak brightness'), ...
            str2double(t{3}) / 10, t{4});
end

function s = kd3_join(a, b)
if isempty(a), s = b; elseif isempty(b), s = a; else, s = [a '; ' b]; end
end

function K = kd3_ck(K, id, what, expected, got, tol, kind, source, need, note)
% one row. kind: 'abs' |got - expected| <= tol elementwise; 'le' got <= expected; 'either' some
% element of got equals expected within tol; 'either-range' some element of got lies in
% [expected(1), expected(2)]; 'info' shown only. need: why the run cannot check it (-> SKIP).
k = numel(K) + 1;
K(k).id = id;  K(k).what = what;  K(k).kind = kind;  K(k).expected = expected;  K(k).tol = tol;
K(k).got = got;  K(k).source = source;  K(k).note = kd3_join(need, note);
e = 1e-9;
if ~isempty(need)
    K(k).status = 'SKIP';
elseif strcmp(kind, 'info')
    K(k).status = 'INFO';
elseif isempty(got) || any(isnan(got(:)))
    K(k).status = 'FAIL';
    K(k).note = kd3_join(K(k).note, 'not computed (NaN)');
else
    switch kind
        case 'abs',          ok = numel(got) == numel(expected) && all(abs(got(:) - expected(:)) <= tol(:) + e);
        case 'le',           ok = all(got(:) <= expected + e);
        case 'either',       ok = any(abs(got(:) - expected) <= tol + e);
        case 'either-range', ok = any(got(:) >= expected(1) - e & got(:) <= expected(2) + e);
        otherwise,           ok = false;
    end
    K(k).status = kd3_ternary(ok, 'PASS', 'FAIL');
end
end

function s = kd3_num(v)
% numbers for the table: compact, up to 5 significant digits
if isempty(v), s = ''; return; end
if ischar(v), s = v; return; end
c = arrayfun(@(x) sprintf('%.5g', x), double(v(:).'), 'UniformOutput', false);
s = strjoin(c, ' ');
if numel(v) > 1, s = ['[' s ']']; end
end

function s = kd3_expected_text(k)
% "expected" column: the value with its tolerance, a bound or a range
switch k.kind
    case 'le',                    s = ['<= ' kd3_num(k.expected)];
    case {'either-range', 'info'}, s = ['range ' kd3_num(k.expected)];
    otherwise
        t = unique(k.tol(:));
        if all(t == 0), s = [kd3_num(k.expected) ' exact'];
        elseif numel(t) == 1, s = sprintf('%s +- %g', kd3_num(k.expected), t);
        else, s = sprintf('%s +- %s', kd3_num(k.expected), kd3_num(k.tol));
        end
end
end

function kd3_print_checks(K)
fprintf('\n------------------------------- Stage 3 checks -------------------------------\n');
for k = 1:numel(K)
    fprintf('%-5s %-22s got %s | expected %s\n', K(k).status, K(k).id, kd3_num(K(k).got), kd3_expected_text(K(k)));
    fprintf('      %s  [%s]\n', K(k).what, K(k).source);
    if ~isempty(K(k).note), fprintf('      note: %s\n', K(k).note); end
end
st = {K.status};
fprintf('PASS %d   FAIL %d   SKIP %d   INFO %d\n', nnz(strcmp(st, 'PASS')), nnz(strcmp(st, 'FAIL')), ...
        nnz(strcmp(st, 'SKIP')), nnz(strcmp(st, 'INFO')));
if any(strcmp(st, 'FAIL'))
    fprintf(['A FAIL by a lot: suspect the random stream first (the order and number of rand calls per cycle, ' ...
             'S3.PHYS.nJit). Report it; do not tune anything to pass.\n']);
end
fprintf('-------------------------------------------------------------------------------\n');
end

function kd3_write_checks(K, fn)
rows = cell(numel(K), 7);
for k = 1:numel(K)
    rows(k, :) = {K(k).id, K(k).status, kd3_num(K(k).got), kd3_expected_text(K(k)), K(k).what, K(k).source, K(k).note};
end
kd3_write_csv(fn, {'check', 'status', 'got', 'expected', 'what', 'source', 'note'}, rows);
fprintf('Checks written to %s\n', fn);
end

% ------------------------------------------------------------------------- figures
% Step 5 of the data flow: every figure from R only. One panel = one figure. Each panel
% function kd3_panel_<name>(ax, R, S3) draws into the axes it is given and returns T:
%   T.ttl, T.sub   the figure's bold title (the finding, with its numbers) and grey note
%   T.head, T.rows the numbers it shows (written as <name>.csv next to the PNG)
% Called with ax = [] it only returns T.ttl and T.sub (kd3_fig needs them before drawing).
function kd3_figures(R, S3)
L = kd3_fig_list();
names = L(:, 1);
if ischar(S3.FIGS) && strcmpi(S3.FIGS, 'all')
    want = true(numel(names), 1);
else
    pre = cellstr(S3.FIGS);
    want = cellfun(@(n) any(cellfun(@(p) strncmp(n, p, numel(p)), pre)), names);
end
if ~any(want), fprintf('S3.FIGS selects no figure.\n'); return; end
if S3.SAVE && ~isfolder(S3.FOLDER), mkdir(S3.FOLDER); end
fprintf('Drawing %d Stage 3 figures (primary mode: %s) ...\n', nnz(want), R.primary);
nbad = 0;
for i = find(want).'
    name = names{i};  fn = L{i, 3};
    try
        T0 = fn([], R, S3);
        [f, ax] = kd3_fig(S3, name, T0.ttl, T0.sub);
        T = fn(ax, R, S3);
        if S3.SAVE && ~isempty(T.head)
            kd3_write_csv(fullfile(S3.FOLDER, [name '.csv']), T.head, T.rows);
        end
        kd3_save(f, S3, name);
    catch err
        nbad = nbad + 1;
        fprintf('  figure %s failed: %s (%s, line %d)\n', name, err.message, err.stack(1).name, err.stack(1).line);
    end
end
if S3.OVERVIEW
    groups = unique(L(want, 2), 'stable');
    for g = 1:numel(groups)
        idx = find(want & strcmp(L(:, 2), groups{g}));
        try
            kd3_overview(R, S3, groups{g}, L(idx, :));
        catch err
            fprintf('  overview %s failed: %s\n', groups{g}, err.message);
        end
    end
end
fprintf('Figures done (%d failed); PNG, .fig and CSV in %s\n', nbad, S3.FOLDER);
end

function kd3_overview(R, S3, group, L)
% one compact tiled overview of an analysis, drawn by the same panel functions
C = kd3_palette();
name = ['OV_' group];
f = figure(kd3_fig_number(name));
clf(f);
set(f, 'Name', name, 'NumberTitle', 'off', 'Color', [1 1 1]);
if S3.DOCK, set(f, 'WindowStyle', 'docked'); end
tl = tiledlayout(f, 'flow', 'TileSpacing', 'compact');
for i = 1:size(L, 1)
    ax = nexttile(tl);
    hold(ax, 'on');  grid(ax, 'on');  box(ax, 'off');
    L{i, 3}(ax, R, S3);
    title(ax, strrep(L{i, 1}, '_', ' '), 'Color', C.ink, 'FontWeight', 'bold', 'Interpreter', 'none');
end
So = S3;                                      % the overview is saved at twice the panel size
So.FIG_W = 2 * S3.FIG_W;  So.FIG_H = 2 * S3.FIG_H;
kd3_save(f, So, name);
end

function L = kd3_fig_list()
% name, analysis (for S3.OVERVIEW), panel function
L = {'P1a_weak_stretch_decay', 'P1', @kd3_panel_P1a_weak_stretch_decay
     'P1b_decay_by_cutoff', 'P1', @kd3_panel_P1b_decay_by_cutoff
     'P2a_comeback_heatmap', 'P2', @kd3_panel_P2a_comeback_heatmap
     'P2b_comeback_by_lean', 'P2', @kd3_panel_P2b_comeback_by_lean
     'P3a_kick_slope_and_folds', 'P3', @kd3_panel_P3a_kick_slope_and_folds
     'P3b_zoom', 'P3', @kd3_panel_P3b_zoom
     'P3c_slope_before_folding', 'P3', @kd3_panel_P3c_slope_before_folding
     'P4a_caustic_count', 'P4', @kd3_panel_P4a_caustic_count
     'P4b_growth_by_band_seed', 'P4', @kd3_panel_P4b_growth_by_band_seed
     'P5a_branch_births', 'P5', @kd3_panel_P5a_branch_births
     'P5b_caustics_in_branch', 'P5', @kd3_panel_P5b_caustics_in_branch
     'P6a_quarters_lnS', 'P6', @kd3_panel_P6a_quarters_lnS
     'P6b_least_minus_most_lnS', 'P6', @kd3_panel_P6b_least_minus_most_lnS
     'P6c_quarters_r', 'P6', @kd3_panel_P6c_quarters_r
     'P6d_least_minus_most_r', 'P6', @kd3_panel_P6d_least_minus_most_r
     'P6e_least_over_most', 'P6', @kd3_panel_P6e_least_over_most
     'P7a_band_thresholds', 'P7', @kd3_panel_P7a_band_thresholds
     'P7b_line_widths', 'P7', @kd3_panel_P7b_line_widths
     'P7c_halfway_table', 'P7', @kd3_panel_P7c_halfway_table
     'P7d_band_rows', 'P7', @kd3_panel_P7d_band_rows
     'P7e_peak_definition', 'P7', @kd3_panel_P7e_peak_definition
     'P8a_single_line', 'P8', @kd3_panel_P8a_single_line
     'P8b_band', 'P8', @kd3_panel_P8b_band
     'P8c_edge_positions', 'P8', @kd3_panel_P8c_edge_positions
     'A1a_brightness_vs_lnS', 'A1', @kd3_panel_A1a_brightness_vs_lnS
     'A1b_brightness_vs_r', 'A1', @kd3_panel_A1b_brightness_vs_r
     'A1c_slopes_by_source', 'A1', @kd3_panel_A1c_slopes_by_source
     'A2a_width_ratios', 'A2', @kd3_panel_A2a_width_ratios
     'A2b_ratio_by_time', 'A2', @kd3_panel_A2b_ratio_by_time
     'A4a_births_by_isolation', 'A4', @kd3_panel_A4a_births_by_isolation
     'A4b_births_per_length', 'A4', @kd3_panel_A4b_births_per_length
     'A4c_first_birth', 'A4', @kd3_panel_A4c_first_birth
     'A4d_exact_vs_sampled', 'A4', @kd3_panel_A4d_exact_vs_sampled
     'A5a_count', 'A5', @kd3_panel_A5a_count
     'A5b_material_share', 'A5', @kd3_panel_A5b_material_share
     'A5c_excess', 'A5', @kd3_panel_A5c_excess
     'A5d_low_share', 'A5', @kd3_panel_A5d_low_share
     'A5e_lattice_and_lognormal', 'A5', @kd3_panel_A5e_lattice_and_lognormal
     'A5f_rates_by_window', 'A5', @kd3_panel_A5f_rates_by_window
     'A6a1_median_S', 'A6a', @kd3_panel_A6a1_median_S
     'A6a2_lag_correlation', 'A6a', @kd3_panel_A6a2_lag_correlation
     'A6a3_next_step', 'A6a', @kd3_panel_A6a3_next_step
     'A6a4_share_real_vs_copy', 'A6a', @kd3_panel_A6a4_share_real_vs_copy
     'A6b1_comeback_by_S', 'A6b', @kd3_panel_A6b1_comeback_by_S
     'A6b2_lean_by_group', 'A6b', @kd3_panel_A6b2_lean_by_group
     'A6b3_comeback_by_lean', 'A6b', @kd3_panel_A6b3_comeback_by_lean
     'A6b4_history_ratios', 'A6b', @kd3_panel_A6b4_history_ratios
     'A6b5_cuts_just_left', 'A6b', @kd3_panel_A6b5_cuts_just_left
     'A6b6_cuts_many_cycles', 'A6b', @kd3_panel_A6b6_cuts_many_cycles
     'A6b7_cuts_came_back', 'A6b', @kd3_panel_A6b7_cuts_came_back
     'A7a_life_vs_birth', 'A7', @kd3_panel_A7a_life_vs_birth
     'A7b_survival_by_cohort', 'A7', @kd3_panel_A7b_survival_by_cohort
     'A7c_long_chance_by_cohort', 'A7', @kd3_panel_A7c_long_chance_by_cohort
     'A7d_long_share_by_cohort', 'A7', @kd3_panel_A7d_long_share_by_cohort
     'A7e_life_vs_birth_stretch', 'A7', @kd3_panel_A7e_life_vs_birth_stretch
     'A7f_by_threshold', 'A7', @kd3_panel_A7f_by_threshold
     'A7g_merging_check', 'A7', @kd3_panel_A7g_merging_check
     'A7h_life_vs_peak', 'A7', @kd3_panel_A7h_life_vs_peak
     'A8a_branch_caustics_by_S', 'A8', @kd3_panel_A8a_branch_caustics_by_S
     'A8b_all_caustics_by_S', 'A8', @kd3_panel_A8b_all_caustics_by_S
     'A8c_enrichment', 'A8', @kd3_panel_A8c_enrichment
     'A8d_by_definition', 'A8', @kd3_panel_A8d_by_definition
     'A9a_halfway_by_window', 'A9', @kd3_panel_A9a_halfway_by_window
     'A9b_rank_by_window', 'A9', @kd3_panel_A9b_rank_by_window};
end

% ---- small drawing helpers (explicit colours everywhere)
function M = kd3_prim(R)
M = R.m.(R.primary);
end

function T = kd3_T(ttl, sub)
T = struct('ttl', ttl, 'sub', sub, 'head', {{}}, 'rows', []);
end

function T = kd3_missing(ax, what, why)
% a figure whose data this run does not have: says why instead of failing
C = kd3_palette();
T = kd3_T([what ': not computed in this run'], strrep(why, '_', '\_'));     % subtitle is TeX
if isempty(ax), return; end
text(ax, 0.5, 0.5, why, 'Units', 'normalized', 'HorizontalAlignment', 'center', 'Color', C.ink2, 'Interpreter', 'none');
set(ax, 'XTick', [], 'YTick', []);
end

function c = kd3_mcol(mode)
C = kd3_palette();
c = C.mode.(mode);
end

function s = kd3_mode_text(M)
s = [upper(M.mode(1)) M.mode(2:end)];
end

function s = kd3_seeds_text(sd)
sd = sd(:).';
if numel(sd) == 1, s = sprintf('seed %d', sd);
elseif all(diff(sd) == 1), s = sprintf('seeds %d-%d', sd(1), sd(end));
else, s = ['seeds ' strjoin(arrayfun(@(v) sprintf('%d', v), sd, 'UniformOutput', false), ', ')];
end
end

function s = kd3_units_text(M)
s = sprintf('%d seeds %s 3 bands', numel(M.seeds), '\times');
end

function s = kd3_big(n)
% 230400 -> '230,400'
s = sprintf('%d', round(n));
k = numel(s) - 3;
while k > 0, s = [s(1:k) ',' s(k + 1:end)];  k = k - 3; end
end

function h = kd3_plot(ax, x, y, spec, col, name, lw, varargin)
% plot with an explicit colour; name '' keeps it out of the legend
if nargin < 7 || isempty(lw), lw = 1.8; end
args = {'Color', col, 'LineWidth', lw};
if any(ismember(spec, 'osd^v<>ph')), args = [args, {'MarkerFaceColor', col}]; end
h = plot(ax, x, y, spec, args{:}, varargin{:});
if isempty(name), set(h, 'HandleVisibility', 'off'); else, set(h, 'DisplayName', name); end
end

function h = kd3_hline(ax, xr, v, spec, col, lw, name)
% horizontal reference line over xr (a plot, so it can carry a legend entry)
h = kd3_plot(ax, xr([1 end]), [v v], spec, col, name, lw);
end

function h = kd3_ebar(ax, x, m, s, spec, col, name, varargin)
% error bars = spread over seeds (or band x seed); inputs as rows of equal length
x = x(:).';  m = m(:).';  s = s(:).';
h = errorbar(ax, x, m, s, spec, 'Color', col, 'MarkerFaceColor', col, 'LineWidth', 1.2, varargin{:});
if isempty(name), set(h, 'HandleVisibility', 'off'); else, set(h, 'DisplayName', name); end
end

function kd3_note(ax, x, y, s, varargin)
C = kd3_palette();
text(ax, x, y, s, 'Units', 'normalized', 'Color', C.ink2, 'FontSize', 9.5, varargin{:});
end

function [m, s] = kd3_msd(A, dim)
% mean and sd (n - 1) along dim, NaN ignored: the spread over seeds or band x seed
m = mean(A, dim, 'omitnan');
s = std(A, 0, dim, 'omitnan');
end

function [lo, hi] = kd3_range(A, dim)
lo = min(A, [], dim, 'omitnan');  hi = max(A, [], dim, 'omitnan');
end

function kd3_thin_lines(ax, x, Y, col)
% one thin tinted line per seed (or band x seed) behind the mean; not in the legend
for i = 1:size(Y, 1)
    kd3_plot(ax, x, Y(i, :), '-', kd3_tint(col, 0.35), '', 1);
end
end

function kd3_cbar(ax, lab)
C = kd3_palette();
cb = colorbar(ax);
cb.Color = C.ink2;
cb.Label.String = lab;
cb.Label.Color = C.ink;
end

% ===================================================================== P1
function T = kd3_panel_P1a_weak_stretch_decay(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  p = M.p1;
if isempty(p) || isempty(p.j2)
    T = kd3_missing(ax, 'P1a', sprintf('needs CYCLES >= %d and 2 in S3.P1_CUTS', S3.LAMD_FIT(2)));  return;
end
j = p.j2;  N = p.N;  ns = numel(p.seeds);  a = p.window(1);  b = p.window(2);
T = kd3_T(sprintf('Rays with S %s 2 vanish at %.3f per cycle: %.1fx the log-normal curve, %.1fx its long-time rate', ...
          '\leq', p.meas(1), p.x_curve, p.x_long), ...
          sprintf('%s, rays every %d px (%s rays), %s, cycles 0-%d. Band = range over seeds; rates fitted over cycles %d-%d.', ...
          kd3_mode_text(M), S3.TRACER_DX, kd3_big(M.tr.n), kd3_seeds_text(p.seeds), N(end), a, b));
if isempty(ax), return; end
sh = reshape(p.share(:, j, :), ns, []);
i0 = find(p.seeds == 0, 1);  if isempty(i0), i0 = 1; end
rm = reshape(p.rm(i0, j, :), 1, []);
col = kd3_mcol(M.mode);
set(ax, 'YScale', 'log');
[lo, hi] = kd3_range(sh, 1);
kd3_spread(ax, N, kd3_pos(lo), kd3_pos(hi), col);
kd3_plot(ax, N, kd3_pos(mean(sh, 1)), '-', col, sprintf('our map (mean of %d seeds): falls %.3f per cycle', ns, p.meas(1)), 2.2);
kd3_plot(ax, N, kd3_pos(p.logn(j, :)), '--', C.ink, sprintf('log-normal theory (Kaplan Eq. 4), same %s and D: %.3f', ...
         '\lambda', p.logn_rate(j)), 1.8);
kd3_plot(ax, N, kd3_pos(rm), ':', C.orange, sprintf('independent random matrices, same slopes (seed %d): %.3f', ...
         p.seeds(i0), p.rm_rates(i0, j)), 2.2);
for mm = R.info.modes
    if strcmp(mm{1}, M.mode) || isempty(R.m.(mm{1}).p1) || isempty(R.m.(mm{1}).p1.j2), continue; end
    q = R.m.(mm{1}).p1;
    kd3_plot(ax, q.N, kd3_pos(mean(reshape(q.share(:, q.j2, :), numel(q.seeds), []), 1)), '-', kd3_mcol(mm{1}), ...
             sprintf('%s (mean of %d seeds): %.3f per cycle', mm{1}, numel(q.seeds), q.meas(1)), 1.8);
end
xlim(ax, [0 N(end)]);  ylim(ax, [1e-4 1.2]);
xlabel(ax, 'cycle N');  ylabel(ax, ['share of rays with S ' '\leq' ' 2']);
kd3_legend(ax, 'southwest');
kd3_note(ax, 0.98, 0.97, {sprintf('%s = %.3f, D = %.3f per cycle (measured)', '\lambda', p.lam, p.D), ...
         sprintf('log-normal long-time rate %s^2/2D = %.3f', '\lambda', p.longtime), ...
         sprintf('%.1fx the curve over cycles %d-%d, %.1fx its long-time rate', p.x_curve, a, b, p.x_long)}, ...
         'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
T.head = [{'cycle', 'mean share', 'min over seeds', 'max over seeds', 'log-normal curve', 'random matrices'}, ...
          arrayfun(@(s) sprintf('seed %d', s), p.seeds, 'UniformOutput', false)];
T.rows = [N(:), mean(sh, 1).', lo(:), hi(:), p.logn(j, :).', rm(:), sh.'];
end

function T = kd3_panel_P1b_decay_by_cutoff(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  p = M.p1;
if isempty(p) || isempty(p.j2)
    T = kd3_missing(ax, 'P1b', sprintf('needs CYCLES >= %d and 2 in S3.P1_CUTS', S3.LAMD_FIT(2)));  return;
end
[m, s] = kd3_msd(p.rates, 1);
T = kd3_T(sprintf('Decay per cycle at every cutoff: %.3f (S %s %g) to %.3f (S %s %g)', m(1), '\leq', p.cuts(1), ...
          m(end), '\leq', p.cuts(end)), sprintf('%s, rays every %d px, %s; rates fitted over cycles %d-%d; bars = spread (sd) over seeds.', ...
          kd3_mode_text(M), S3.TRACER_DX, kd3_seeds_text(p.seeds), p.window(1), p.window(2)));
if isempty(ax), return; end
x = 1:numel(p.cuts);  xr = [0.5, numel(p.cuts) + 0.5];
kd3_ebar(ax, x, m, s, 'o', kd3_mcol(M.mode), 'our map, spread over seeds', 'MarkerSize', 7);
kd3_hline(ax, xr, p.logn_rate(p.j2), '--', C.ink, 1.5, ['log-normal theory (S ' '\leq' ' 2)']);
kd3_hline(ax, xr, mean(p.rm_rates(:, p.j2), 'omitnan'), ':', C.orange, 2, ['random matrices (S ' '\leq' ' 2)']);
set(ax, 'XTick', x, 'XTickLabel', arrayfun(@(c) sprintf('S %s %g', '\leq', c), p.cuts, 'UniformOutput', false));
xlim(ax, xr);  ylim(ax, [0, max([0.13, 1.15 * max(m + s)])]);
ylabel(ax, sprintf('decay per cycle (cycles %d-%d)', p.window(1), p.window(2)));
kd3_legend(ax, 'southeast');
T.head = [{'cutoff S', 'mean rate', 'sd over seeds', 'random matrices (mean over seeds)'}, ...
          arrayfun(@(s) sprintf('seed %d', s), p.seeds, 'UniformOutput', false)];
T.rows = [p.cuts(:), m(:), s(:), mean(p.rm_rates, 1, 'omitnan').', p.rates.'];
end

% ===================================================================== P2
function T = kd3_panel_P2a_comeback_heatmap(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  p = M.p2;
if isempty(p), T = kd3_missing(ax, 'P2a', 'needs CYCLES >= S3.A6B_CYCLES(2) + 1');  return; end
T = kd3_T(['Chance of coming back to S ' '\leq' ' 2: nearness (rows) and lean (columns)'], ...
          sprintf('%s, rays every %d px, %s, cycles %d-%d, rays now at 2 < S %s 5. Cells with fewer than %d rays left blank.', ...
          kd3_mode_text(M), S3.TRACER_DX, kd3_seeds_text(p.seeds), p.cycles(1), p.cycles(2), '\leq', S3.P2_MIN));
if isempty(ax), return; end
nr = numel(p.RB) - 1;  nt = numel(p.TB) - 1;
xc = p.TB(1:end - 1) + diff(p.TB) / 2;  yc = (1:nr) - 0.5;
imagesc(ax, xc, yc, p.P, 'AlphaData', double(isfinite(p.P)));
colormap(ax, kd3_blues(256));  caxis(ax, [0 60]);
set(ax, 'YDir', 'normal', 'YTick', 0:nr, 'YTickLabel', arrayfun(@(r) sprintf('%g', r), p.RB, 'UniformOutput', false), ...
    'XTick', p.TB, 'Layer', 'top');
grid(ax, 'off');  xlim(ax, p.TB([1 end]));  ylim(ax, [0 nr]);
for i = 1:nr
    for j = 1:nt
        if isfinite(p.P(i, j))
            text(ax, xc(j), yc(i), sprintf('%.0f', p.P(i, j)), 'HorizontalAlignment', 'center', 'FontSize', 8.5, ...
                 'Color', kd3_ternary(p.P(i, j) > 35, [1 1 1], C.ink));
        end
    end
end
kd3_cbar(ax, ['% back at S ' '\leq' ' 2 next cycle']);
xlabel(ax, ['lean of the stretch axis ' '\theta' ' (degrees from the x axis)']);  ylabel(ax, 'S now (bin edges)');
[I, J] = ndgrid(1:nr, 1:nt);
T.head = {'S from', 'S to', 'lean from', 'lean to', 'rays', 'back next cycle', 'percent'};
T.rows = [p.RB(I(:)).', p.RB(I(:) + 1).', p.TB(J(:)).', p.TB(J(:) + 1).', p.n(:), p.k(:), p.P(:)];
end

function T = kd3_panel_P2b_comeback_by_lean(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  p = M.p2;
if isempty(p), T = kd3_missing(ax, 'P2b', 'needs CYCLES >= S3.A6B_CYCLES(2) + 1');  return; end
jb = arrayfun(@(t) find(p.TB(1:end - 1) == t, 1), [-45 30 75]);
v = p.P(1, jb);
T = kd3_T(sprintf('Same S, different lean: %.0f%% to %.0f%% back next cycle at S just above 2', min(v), max(v)), ...
          sprintf('%s, rays every %d px, %s, cycles %d-%d; three 15-degree lean bins and all leans together.', ...
          kd3_mode_text(M), S3.TRACER_DX, kd3_seeds_text(p.seeds), p.cycles(1), p.cycles(2)));
if isempty(ax), return; end
mid = sqrt(p.RB(1:end - 1) .* p.RB(2:end));
labs = {'lean -45^\circ to -30^\circ', 'lean +30^\circ to +45^\circ', 'lean +75^\circ to +90^\circ (axis near p)'};
cols = [C.blue; C.orange; C.gray];
set(ax, 'XScale', 'log');
for i = 1:3, kd3_plot(ax, mid, p.P(:, jb(i)), '-o', cols(i, :), labs{i}, 2, 'MarkerSize', 4); end
kd3_plot(ax, mid, p.all, '--', C.ink, 'all leans together', 1.6);
set(ax, 'XTick', [2 2.5 3 4 5]);  xlim(ax, [2 5]);
xlabel(ax, 'S now');  ylabel(ax, ['% back at S ' '\leq' ' 2 next cycle']);
kd3_legend(ax, 'northeast');
T.head = {'S bin from', 'S bin to', 'S (geometric middle)', 'lean -45..-30', 'lean 30..45', 'lean 75..90', 'all leans'};
T.rows = [p.RB(1:end - 1).', p.RB(2:end).', mid(:), p.P(:, jb), p.all(:)];
end

% ===================================================================== P3
function [z0, z1] = kd3_p3_zoom(e, S3)
% drafts/p3_kicks.py: the 480-px launch window with the most folded line in cycles 2-6
LD = S3.LAG_DENS;  Rw = S3.PHYS.cols;  win = 480 * LD;
sel = e.lag_t > 2 & e.lag_t <= 6;
fa = sum(double(e.lag_fold(sel, :)), 1);
cs = cumsum([0, fa, fa(1:win)]);
tot = cs(win + (1:numel(fa))) - cs(1:numel(fa));
[~, j] = max(tot);
z0 = min((j - 1) / LD, Rw - 480);  z1 = z0 + 480;
end

function kd3_p3_draw(ax, e, S3, lo, hi, step)
% kick slope (rdbu, blue = focusing) with the folded parts: outline + dots (MATLAB has no hatch)
C = kd3_palette();
F = double(e.F);  nk = size(F, 1);
x4 = (0:size(F, 2) - 1) / S3.LINE_F_DENS;  x2 = (0:size(e.lag_fold, 2) - 1) / S3.LAG_DENS;
i4 = x4 >= lo & x4 < hi;  i2 = find(x2 >= lo & x2 < hi);
imagesc(ax, x4(i4), (1:nk) - 0.5, F(:, i4));
colormap(ax, kd3_rdbu(256));  caxis(ax, [-1.2 1.2]);
set(ax, 'YDir', 'normal', 'Layer', 'top');  grid(ax, 'off');
Lf = double(e.lag_fold(:, i2));
if size(Lf, 1) >= 2 && any(Lf(:))
    contour(ax, x2(i2), e.lag_t, Lf, [0.5 0.5], 'LineColor', C.ink, 'LineWidth', 0.9);
    [ii, jj] = find(Lf > 0.5);
    k = mod(jj - 1, step) == 0;
    plot(ax, x2(i2(jj(k))), e.lag_t(ii(k)), '.', 'Color', C.ink, 'MarkerSize', 3, 'HandleVisibility', 'off');
end
xlim(ax, [lo hi]);  ylim(ax, [0 nk]);
xlabel(ax, 'launch position x_0 along the red band''s centre line (px)');  ylabel(ax, 'cycle');
kd3_cbar(ax, 'kick slope f = -V'''' (blue: focusing)');
end

function T = kd3_panel_P3a_kick_slope_and_folds(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  e = M.p3.example;
[z0, z1] = kd3_p3_zoom(e, S3);
nk = size(e.F, 1);
T = kd3_T('Kick slope met by each point of the red centre line, and where the line is folded', ...
          sprintf('%s, seed %d, red band, kicks 1-%d. Blue = focusing kick. Black outline and dots = folded (a < 0). Dashed box: the zoom.', ...
          kd3_mode_text(M), e.seed, nk));
if isempty(ax), return; end
kd3_p3_draw(ax, e, S3, 0, S3.PHYS.cols, 16);
rectangle(ax, 'Position', [z0 0 z1 - z0 nk], 'EdgeColor', C.ink, 'LineStyle', '--', 'LineWidth', 1.2);
F = double(e.F);  LF = S3.LINE_F_DENS;  Rw = S3.PHYS.cols;
Fp = reshape(mean(reshape(F, nk, LF, Rw), 2), nk, Rw);
[N, X] = ndgrid(1:nk, 0:Rw - 1);
T.head = {'kick N', 'launch x0 (px, 1-px bin)', 'mean kick slope met'};
T.rows = [N(:), X(:), Fp(:)];
end

function T = kd3_panel_P3b_zoom(ax, R, S3)
M = kd3_prim(R);  e = M.p3.example;
[z0, z1] = kd3_p3_zoom(e, S3);
T = kd3_T(sprintf('Zoom on launch x_0 = %.0f-%.0f px: the 480 px with the most folded line in cycles 2-6', z0, z1), ...
          sprintf('%s, seed %d, red band. Colour: kick slope (blue = focusing). Black outline and dots: folded parts.', ...
          kd3_mode_text(M), e.seed));
if isempty(ax), return; end
kd3_p3_draw(ax, e, S3, z0, z1, 4);
x2 = (0:size(e.lag_fold, 2) - 1) / S3.LAG_DENS;
i2 = find(x2 >= z0 & x2 < z1);
[I, J] = ndgrid(1:numel(e.lag_t), i2);
F = double(e.F);  x4 = (0:size(F, 2) - 1) / S3.LINE_F_DENS;  i4 = find(x4 >= z0 & x4 < z1);
[N, J4] = ndgrid(1:size(F, 1), i4);
T.head = {'quantity', 'cycle (kick N, or moment t)', 'launch x0 (px)', 'value'};
T.rows = [repmat({'kick slope'}, numel(N), 1), num2cell([N(:), x4(J4(:)).', reshape(F(:, i4), [], 1)]); ...
          repmat({'folded (1 = a < 0)'}, numel(I), 1), num2cell([e.lag_t(I(:)), x2(J(:)).', ...
          reshape(double(e.lag_fold(:, i2)), [], 1)])];
end

function T = kd3_panel_P3c_slope_before_folding(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  p = M.p3;
nk = size(p.new_last, 2);  cyc = 1:nk;
m1 = mean(p.new_last, 1, 'omitnan');  m2 = mean(p.new_last2, 1, 'omitnan');  ma = mean(p.all, 1, 'omitnan');
T = kd3_T(sprintf('Points that fold met a mean kick slope of %.2f (cycle 2) and %.2f (cycle 3) just before; all points %.2f', ...
          m1(min(2, nk)), m1(min(3, nk)), mean(ma)), ...
          sprintf('%s, %s (thin lines: each band and seed), kicks 1-%d. Negative slope = focusing.', ...
          kd3_mode_text(M), kd3_units_text(M), nk));
if isempty(ax), return; end
col = kd3_mcol(M.mode);
kd3_thin_lines(ax, cyc, p.new_last, col);
kd3_hline(ax, [0.5 nk + 0.5], 0, '-', C.ink2, 0.8, '');
kd3_plot(ax, cyc, m1, '-o', col, 'points that fold during this cycle: last kick', 2);
kd3_plot(ax, cyc, m2, '-s', kd3_tint(col, 0.6), 'same points: mean of the last 2 kicks', 1.4);
kd3_plot(ax, cyc, ma, '--', C.gray, 'all points on the line', 1.6);
xlim(ax, [0.5 nk + 0.5]);
xlabel(ax, 'cycle');  ylabel(ax, 'mean kick slope f (negative = focusing)');
kd3_legend(ax, 'southeast');
T.head = [{'cycle', 'folding points, last kick (mean)', 'folding points, last 2 kicks (mean)', 'all points (mean)'}, ...
          arrayfun(@(u) sprintf('unit %d (seed %d, band %d)', u, p.seeds(ceil(u / 3)), mod(u - 1, 3) + 1), ...
          1:size(p.new_last, 1), 'UniformOutput', false)];
T.rows = [cyc(:), m1(:), m2(:), ma(:), p.new_last.'];
end

% ===================================================================== P4
function T = kd3_panel_P4a_caustic_count(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  p = M.p4;
[gr, sr] = kd3_mean_sd(p.g_raw_short);  [gc, sc] = kd3_mean_sd(p.g_cln_short);
w = p.win_short;
T = kd3_T(sprintf('Caustics multiply at %.3f per cycle: Kaplan''s %s + D/2 = %.3f, %s alone = %.3f', gc, '\lambda', ...
          p.kaplan, '\lambda', p.lam), ...
          sprintf('%s, %s (centre lines), exact piecewise count; geometric mean, band = range over band and seed; %s and D from the tracers, cycles %d-%d.', ...
          kd3_mode_text(M), kd3_units_text(M), '\lambda', S3.LAMD_FIT(1), S3.LAMD_FIT(2)));
if isempty(ax), return; end
N = 0:size(p.raw, 2) - 1;  col = kd3_mcol(M.mode);
set(ax, 'YScale', 'log');
[lo, hi] = kd3_range(p.cln, 1);
kd3_spread(ax, N, kd3_pos(lo), kd3_pos(hi), col);
kd3_plot(ax, N, kd3_pos(p.geo_raw), '-', C.gray, sprintf('all caustics, exact count: grows %.3f %s %.3f per cycle', ...
         gr, '\pm', sr), 1.8);
kd3_plot(ax, N, kd3_pos(p.geo_cln), '-', col, sprintf('folds wider than 1 px only: grows %.3f %s %.3f', gc, '\pm', sc), 2.4);
i10 = find(N == w(1), 1);
if ~isempty(i10) && isfinite(p.geo_cln(i10)) && p.geo_cln(i10) > 0
    Nr = N(N >= 6);
    kd3_plot(ax, Nr, p.geo_cln(i10) * exp((p.lam + p.D / 2) * (Nr - w(1))), '--', C.ink, ...
             sprintf('Kaplan (Eq. 6): %s + D/2 = %.3f', '\lambda', p.kaplan), 1.8);
    kd3_plot(ax, Nr, p.geo_cln(i10) * exp(p.lam * (Nr - w(1))), ':', C.orange, ...
             sprintf('typical stretching only: %s = %.3f', '\lambda', p.lam), 2);
end
for mm = R.info.modes
    if strcmp(mm{1}, M.mode) || ~isfield(R.m.(mm{1}), 'p4'), continue; end
    q = R.m.(mm{1}).p4;
    kd3_plot(ax, 0:numel(q.geo_cln) - 1, kd3_pos(q.geo_cln), '-', kd3_mcol(mm{1}), sprintf('%s, folds > 1 px: grows %.3f', ...
             mm{1}, mean(q.g_cln_short, 'omitnan')), 1.8);
end
xlim(ax, [0 N(end)]);
xlabel(ax, 'cycle N');  ylabel(ax, 'caustics on one launched line');
kd3_legend(ax, 'northwest');
T.head = [{'cycle', 'geometric mean, all caustics', 'geometric mean, folds > 1 px'}, ...
          arrayfun(@(u) sprintf('raw unit %d', u), 1:size(p.raw, 1), 'UniformOutput', false), ...
          arrayfun(@(u) sprintf('clean unit %d', u), 1:size(p.cln, 1), 'UniformOutput', false)];
T.rows = [N(:), p.geo_raw(:), p.geo_cln(:), p.raw.', p.cln.'];
end

function T = kd3_panel_P4b_growth_by_band_seed(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  p = M.p4;  w = p.win_short;  wl = p.win_long;
T = kd3_T(sprintf('Growth of each band and seed: %.3f (all caustics), %.3f (folds > 1 px) per cycle', ...
          mean(p.g_raw_short, 'omitnan'), mean(p.g_cln_short, 'omitnan')), ...
          sprintf('%s, %s, growth fitted over cycles %d-%d; black: mean %s sd. Units: seeds %s, bands red, green, blue.', ...
          kd3_mode_text(M), kd3_units_text(M), w(1), w(2), '\pm', mat2str(p.seeds)));
if isempty(ax), return; end
vals = {p.g_raw_short, p.g_cln_short};  cols = [C.gray; kd3_mcol(M.mode)];
nu = numel(p.g_raw_short);  jit = linspace(-0.12, 0.12, nu).';
for k = 1:2
    h = kd3_cloud(ax, (k - 1) + jit, vals{k}, cols(k, :), 26);
    set(h, 'MarkerFaceAlpha', 1, 'HandleVisibility', 'off');
    [m, s] = kd3_mean_sd(vals{k});
    kd3_ebar(ax, k - 1 + 0.25, m, s, 'o', C.ink, kd3_ternary(k == 1, sprintf('mean %s sd', '\pm'), ''));
end
if any(isfinite(p.g_cln_long))
    for k = 1:2
        v = kd3_ternary(k == 1, p.g_raw_long, p.g_cln_long);
        [m, s] = kd3_mean_sd(v);
        h = kd3_ebar(ax, k - 1 + 0.4, m, s, 'd', C.ink, kd3_ternary(k == 1, sprintf('cycles %d-%d', wl(1), wl(2)), ''));
        set(h, 'MarkerFaceColor', 'none');
    end
end
xr = [-0.5 1.6];
kd3_hline(ax, xr, p.kaplan, '--', C.ink, 1.6, ['Kaplan ' '\lambda' ' + D/2']);
kd3_hline(ax, xr, p.lam, ':', C.orange, 2, ['\lambda' ' alone']);
set(ax, 'XTick', [0 1], 'XTickLabel', {'all caustics', 'folds > 1 px'});
allv = [p.g_raw_short(:); p.g_cln_short(:); p.kaplan; p.lam];
xlim(ax, xr);  ylim(ax, [min(0.1, min(allv) - 0.02), max(0.3, max(allv) + 0.02)]);
ylabel(ax, sprintf('growth per cycle (cycles %d-%d)', w(1), w(2)));
kd3_legend(ax, 'southeast');
T.head = {'unit', 'seed', 'band', 'growth all caustics', 'growth folds > 1 px', 'all, long window', 'folds > 1 px, long window'};
u = (1:nu).';
T.rows = [u, p.seeds(ceil(u / 3)).', mod(u - 1, 3) + 1, p.g_raw_short, p.g_cln_short, p.g_raw_long, p.g_cln_long];
end

% ===================================================================== P5 - P7 (A3)
function d = kd3_key(M, key)
d = [];
if isfield(M, 'a3') && isfield(M.a3.d, key), d = M.a3.d.(key); end
end

function T = kd3_panel_P5a_branch_births(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
d2 = kd3_key(M, 'band_thr20_w4');
if isempty(d2), T = kd3_missing(ax, 'P5a', 'needs WIDTHS with 4 and THRESHOLDS with 2');  return; end
Cf = size(d2.births, 2);
b2 = mean(d2.births, 1);
T = kd3_T(sprintf('New branches per cycle: %.2f per band in cycles 0-5, %.2f in cycles 6-%d', mean(b2(1:min(6, Cf))), ...
          mean(b2(min(7, Cf):Cf)), Cf - 1), ...
          sprintf('%s, %s, thick band, 4-px strips; branch = connected region at or above the brightness lasting %s %g cycle.', ...
          kd3_mode_text(M), kd3_units_text(M), '\geq', S3.MINLIFE));
if isempty(ax), return; end
cyc = (0:Cf - 1) + 0.5;  off = [-0.3 0 0.3];
TH = S3.THRESHOLDS;
head = {'cycle born (from)'};  rows = (0:Cf - 1).';
for ti = 1:numel(TH)
    d = kd3_key(M, sprintf('band_%s_w4', kd3_tkey(TH(ti))));
    if isempty(d), continue; end
    bb = mean(d.births, 1);
    bar(ax, cyc + off(min(ti, 3)), bb, 0.28, 'FaceColor', C.thr(min(ti, 3), :), 'EdgeColor', 'none', ...
        'DisplayName', sprintf('brightness %s %g', '\geq', TH(ti)));
    head{end + 1} = sprintf('brightness >= %g (mean per band)', TH(ti)); %#ok<AGROW>
    rows = [rows, bb(:)]; %#ok<AGROW>
end
xlim(ax, [0 Cf]);
xlabel(ax, 'cycle the branch was born');  ylabel(ax, 'new branches per cycle (per band)');
kd3_legend(ax, 'northeast');
kd3_note(ax, 0.98, 0.62, {'the last cycle is low only because a branch', sprintf('must last %g cycle to count', S3.MINLIFE)}, ...
         'HorizontalAlignment', 'right');
T.head = head;  T.rows = rows;
end

function T = kd3_panel_P5b_caustics_in_branch(ax, R, S3)
M = kd3_prim(R);
d = kd3_key(M, 'band_thr20_w4');
if isempty(d), T = kd3_missing(ax, 'P5b', 'needs WIDTHS with 4 and THRESHOLDS with 2');  return; end
sh = 100 * d.share;  Cf = size(sh, 2);  m = mean(sh, 1, 'omitnan');
T = kd3_T(sprintf('Caustics keep multiplying, but the share inside a branch falls from %.0f%% (cycle 1) to %.0f%% (cycle %d)', ...
          m(1), m(end), Cf), ...
          sprintf('%s, %s, thick band, brightness %s 2, 4-px strips. Band = range over band and seed.', ...
          kd3_mode_text(M), kd3_units_text(M), '\geq'));
if isempty(ax), return; end
cyc = (0:Cf - 1) + 0.5;  col = kd3_mcol(M.mode);
[lo, hi] = kd3_range(sh, 1);
kd3_spread(ax, cyc, lo, hi, col);
kd3_plot(ax, cyc, m, '-o', col, '', 2, 'MarkerSize', 4);
xlim(ax, [0 Cf]);  ylim(ax, [0 100]);
xlabel(ax, 'cycle');  ylabel(ax, ['% of caustics inside a branch (brightness ' '\geq' ' 2)']);
T.head = [{'cycle (n < t <= n + 1), n', 'mean %', 'min', 'max'}, arrayfun(@(u) sprintf('unit %d', u), 1:size(sh, 1), ...
          'UniformOutput', false)];
T.rows = [(0:Cf - 1).', m(:), lo(:), hi(:), sh.'];
end

function T = kd3_p6_quarters(ax, M, pred, name)
C = kd3_palette();
d = kd3_key(M, 'band_thr20_w4');
if isempty(d) || ~isfield(d, ['Q_' pred]), T = kd3_missing(ax, name, 'needs WIDTHS with 4 and THRESHOLDS with 2');  return; end
Q = d.(['Q_' pred]);  W6 = M.a3.W6;  xc = mean(W6, 2).';
mu = 100 * reshape(mean(Q, 1, 'omitnan'), size(Q, 2), 4).';
pl = kd3_ternary(strcmp(pred, 'lnS'), 'ln S', 'r (stretching along the line)');
T = kd3_T(sprintf('Inside a branch by stretch quarter (%s): least stretched %.0f%%, most stretched %.0f%% over all windows', ...
          pl, mean(mu(1, :), 'omitnan'), mean(mu(4, :), 'omitnan')), ...
          sprintf('%s, %s; caustics ranked by %s within each %d-cycle window; thick band, brightness %s 2, 4-px strips.', ...
          kd3_mode_text(M), kd3_units_text(M), pl, W6(1, 2) - W6(1, 1), '\geq'));
if isempty(ax), return; end
names = {'least-stretched quarter', '2nd quarter', '3rd quarter', 'most-stretched quarter'};
for q = 1:4, kd3_plot(ax, xc, mu(q, :), '-o', C.quart(q, :), names{q}, 2.2, 'MarkerSize', 5); end
xlim(ax, [0 W6(end, 2)]);  ylim(ax, [0 100]);
xlabel(ax, sprintf('cycle (%d-cycle windows)', W6(1, 2) - W6(1, 1)));  ylabel(ax, '% of caustics inside a branch');
kd3_legend(ax, 'northeast');
T.head = {'window from', 'window to', 'least stretched %', '2nd %', '3rd %', 'most stretched %'};
T.rows = [W6, mu.'];
end

function T = kd3_p6_diff(ax, M, pred, name)
C = kd3_palette();
d = kd3_key(M, 'band_thr20_w4');
if isempty(d) || ~isfield(d, ['diff_' pred]), T = kd3_missing(ax, name, 'needs WIDTHS with 4 and THRESHOLDS with 2');  return; end
D = d.(['diff_' pred]);  W6 = M.a3.W6;  xc = mean(W6, 2).';  m = mean(D, 1, 'omitnan');
pl = kd3_ternary(strcmp(pred, 'lnS'), 'ln S', 'r');
j1 = find(isfinite(m), 1);  j2 = find(isfinite(m), 1, 'last');
if isempty(j1), j1 = 1;  j2 = 1; end
T = kd3_T(sprintf('Least- minus most-stretched quarter (%s): %+.0f points in cycles %d-%d, %+.0f in cycles %d-%d', pl, ...
          m(j1), W6(j1, 1), W6(j1, 2), m(j2), W6(j2, 1), W6(j2, 2)), ...
          sprintf('%s; thin lines: each band and seed; thick band, brightness %s 2, 4-px strips.', kd3_mode_text(M), '\geq'));
if isempty(ax), return; end
col = kd3_mcol(M.mode);
kd3_hline(ax, [0 W6(end, 2)], 0, '-', C.ink2, 0.8, '');
kd3_thin_lines(ax, xc, D, col);
kd3_plot(ax, xc, m, '-o', col, sprintf('mean of %d (%s)', size(D, 1), kd3_units_text(M)), 2.4, 'MarkerSize', 5);
xlim(ax, [0 W6(end, 2)]);
xlabel(ax, sprintf('cycle (%d-cycle windows)', W6(1, 2) - W6(1, 1)));
ylabel(ax, 'least-stretched minus most-stretched (points)');
kd3_legend(ax, 'northeast');
T.head = [{'window from', 'window to', 'mean (points)'}, arrayfun(@(u) sprintf('unit %d', u), 1:size(D, 1), 'UniformOutput', false)];
T.rows = [W6, m(:), D.'];
end

function T = kd3_panel_P6a_quarters_lnS(ax, R, ~)
T = kd3_p6_quarters(ax, kd3_prim(R), 'lnS', 'P6a');
end

function T = kd3_panel_P6b_least_minus_most_lnS(ax, R, ~)
T = kd3_p6_diff(ax, kd3_prim(R), 'lnS', 'P6b');
end

function T = kd3_panel_P6c_quarters_r(ax, R, ~)
T = kd3_p6_quarters(ax, kd3_prim(R), 'r', 'P6c');
end

function T = kd3_panel_P6d_least_minus_most_r(ax, R, ~)
T = kd3_p6_diff(ax, kd3_prim(R), 'r', 'P6d');
end

function T = kd3_panel_P6e_least_over_most(ax, R, ~)
C = kd3_palette();  M = kd3_prim(R);
d = kd3_key(M, 'band_thr20_w4');
if isempty(d) || ~isfield(d, 'ratio_lnS'), T = kd3_missing(ax, 'P6e', 'needs WIDTHS with 4 and THRESHOLDS with 2');  return; end
W6 = M.a3.W6;  xc = mean(W6, 2).';
ml = mean(d.ratio_lnS, 1, 'omitnan');  mr = mean(d.ratio_r, 1, 'omitnan');
T = kd3_T(sprintf('Least- over most-stretched quarter: %.1fx by ln S and %.1fx by r (mean over windows)', ...
          mean(ml, 'omitnan'), mean(mr, 'omitnan')), ...
          sprintf('%s; thin lines: each band and seed (ln S); windows where the most-stretched share is 0 left out.', ...
          kd3_mode_text(M)));
if isempty(ax), return; end
kd3_hline(ax, [0 W6(end, 2)], 1, '-', C.ink2, 0.8, '');
kd3_thin_lines(ax, xc, d.ratio_lnS, C.blue);
kd3_plot(ax, xc, ml, '-o', C.blue, 'ranked by ln S', 2.2, 'MarkerSize', 5);
kd3_plot(ax, xc, mr, '-s', C.orange, 'ranked by r (stretching along the line)', 2.2, 'MarkerSize', 5);
xlim(ax, [0 W6(end, 2)]);
xlabel(ax, sprintf('cycle (%d-cycle windows)', W6(1, 2) - W6(1, 1)));
ylabel(ax, 'least-stretched / most-stretched share');
kd3_legend(ax, 'northeast');
T.head = {'window from', 'window to', 'ratio by ln S (mean)', 'ratio by r (mean)'};
T.rows = [W6, ml(:), mr(:)];
end

function T = kd3_p7_curves(ax, M, keys, cols, labs, name, ttlfmt, sub, ylab)
% P7 chance curves (first P7 window, pooled) with the halfway S of each in its label
C = kd3_palette();
ok = cellfun(@(k) ~isempty(kd3_key(M, k)), keys);
if ~any(ok), T = kd3_missing(ax, name, 'needs the branch definitions of this figure (WIDTHS / THRESHOLDS / BAND_ROWS)');  return; end
keys = keys(ok);  cols = cols(ok, :);  labs = labs(ok);
hs = cellfun(@(k) M.a3.d.(k).halfway(1), keys);
W7 = M.a3.W7;
T = kd3_T(sprintf(ttlfmt, strjoin(arrayfun(@(v) sprintf('%.0f', v), hs, 'UniformOutput', false), ', ')), ...
          sprintf('%s, %s, cycles %d-%d pooled. %s', kd3_mode_text(M), kd3_units_text(M), W7(1, 1), W7(1, 2), sub));
if isempty(ax), return; end
cen = M.a3.cen;
set(ax, 'XScale', 'log');
rows = exp(cen(:));
for i = 1:numel(keys)
    p = 100 * M.a3.d.(keys{i}).p7(1, :);
    kd3_plot(ax, exp(cen), p, '-o', cols(i, :), sprintf('%s: halfway at S %s %.0f', labs{i}, '\approx', hs(i)), 2, ...
             'MarkerSize', 3.5);
    rows = [rows, p(:)]; %#ok<AGROW>
end
xlim(ax, [1 2e4]);
xlabel(ax, 'S at the caustic');  ylabel(ax, ylab);
kd3_legend(ax, 'northeast');
kd3_note(ax, 0.02, 0.04, {'halfway = S where the chance has fallen halfway from its value at S < e', ...
         'to its floor (S between e^6 and e^9); no fitted curve'}, 'Color', C.ink2, 'FontSize', 8.5);
T.head = [{'S (bin middle)'}, cellfun(@kd3_keytext, keys, 'UniformOutput', false)];
T.rows = rows;
end

function T = kd3_panel_P7a_band_thresholds(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
TH = S3.THRESHOLDS;
keys = arrayfun(@(t) sprintf('band_%s_w4', kd3_tkey(t)), TH, 'UniformOutput', false);
labs = arrayfun(@(t) sprintf('brightness %s %g', '\geq', t), TH, 'UniformOutput', false);
T = kd3_p7_curves(ax, M, keys, C.thr(1:min(3, numel(TH)), :), labs, 'P7a', ...
                  'Thick band: the chance falls gradually to a floor; halfway S = %s (brightness 1.5, 2, 3)', ...
                  'Thick band, 4-px strips.', '% inside a branch');
end

function T = kd3_panel_P7b_line_widths(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
W = S3.WIDTHS;
keys = arrayfun(@(w) sprintf('line_thr20_w%d', w), W, 'UniformOutput', false);
labs = arrayfun(@(w) sprintf('%d-px strips', w), W, 'UniformOutput', false);
T = kd3_p7_curves(ax, M, keys, C.width(1:min(3, numel(W)), :), labs, 'P7b', ...
                  'Single line: halfway S = %s with 2, 4, 8-px strips', ...
                  'Single launched line, brightness >= 2.', ['% inside a single-line branch (' '\geq' ' 2)']);
end

function T = kd3_panel_P7d_band_rows(ax, R, S3)
M = kd3_prim(R);
BR = S3.BAND_ROWS;
keys = {};  labs = {};
for nr = BR
    if nr == 1, keys{end + 1} = 'line_thr20_w4';  labs{end + 1} = 'single line (1 row)'; %#ok<AGROW>
    else, keys{end + 1} = sprintf('rows%d_thr20_w4', nr);  labs{end + 1} = sprintf('%d rows, 1 px apart', nr); %#ok<AGROW>
    end
end
keys{end + 1} = 'band_thr20_w4';  labs{end + 1} = sprintf('thick band (rows every %g px)', S3.DY);
T = kd3_p7_curves(ax, M, keys, kd3_steps(numel(keys)), labs, 'P7d', ...
                  'Band thickness and the halfway S: %s (thinnest to thickest)', ...
                  'Brightness >= 2, 4-px strips.', '% inside a branch');
end

function T = kd3_panel_P7e_peak_definition(ax, R, ~)
C = kd3_palette();  M = kd3_prim(R);
keys = {'band_thr20_w4', 'peakband_thr20_w4', 'line_thr20_w4', 'peakline_thr20_w4'};
labs = {'thick band, connected region', 'thick band, peak brightness', 'single line, connected region', ...
        'single line, peak brightness'};
cols = [C.blue; kd3_tint(C.blue, 0.55); C.orange; kd3_tint(C.orange, 0.6)];
T = kd3_p7_curves(ax, M, keys, cols, labs, 'P7e', ...
                  'Branch by connected region or by the fold''s peak brightness: halfway S = %s', ...
                  'Brightness >= 2, 4-px strips; peak: the brightness next to the caustic at that moment.', '% inside a branch');
end

function T = kd3_panel_P7c_halfway_table(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
TH = S3.THRESHOLDS;  W = S3.WIDTHS;
keys = [arrayfun(@(t) sprintf('band_%s_w4', kd3_tkey(t)), TH, 'UniformOutput', false), ...
        arrayfun(@(w) sprintf('line_thr20_w%d', w), W, 'UniformOutput', false)];
labs = [arrayfun(@(t) sprintf('band, %s %g', '\geq', t), TH, 'UniformOutput', false), ...
        arrayfun(@(w) sprintf('line, %d px', w), W, 'UniformOutput', false)];
ok = cellfun(@(k) ~isempty(kd3_key(M, k)), keys);
if ~any(ok) || size(M.a3.W7, 1) < 2, T = kd3_missing(ax, 'P7c', 'needs the branch definitions and >= 2 P7 windows');  return; end
keys = keys(ok);  labs = labs(ok);
W7 = M.a3.W7(2:end, :);
tab = cell2mat(cellfun(@(k) M.a3.d.(k).halfway(2:end), keys(:), 'UniformOutput', false));
T = kd3_T('Halfway S by threshold, strip width and time window', ...
          sprintf('%s, %s. Colour: log10 of the halfway S. Blank: no halfway point in that window.', ...
          kd3_mode_text(M), kd3_units_text(M)));
if isempty(ax), return; end
imagesc(ax, 1:size(tab, 2), 1:size(tab, 1), log10(tab), 'AlphaData', double(isfinite(tab)));
colormap(ax, kd3_blues(256));  caxis(ax, [0 2]);
set(ax, 'YDir', 'reverse', 'XTick', 1:size(tab, 2), 'YTick', 1:size(tab, 1), 'YTickLabel', labs, 'Layer', 'top', ...
    'XTickLabel', arrayfun(@(i) sprintf('cycles %d-%d', W7(i, 1), W7(i, 2)), 1:size(W7, 1), 'UniformOutput', false));
grid(ax, 'off');  xlim(ax, [0.5 size(tab, 2) + 0.5]);  ylim(ax, [0.5 size(tab, 1) + 0.5]);
for i = 1:size(tab, 1)
    for j = 1:size(tab, 2)
        s = kd3_ternary(isfinite(tab(i, j)), sprintf('%.0f', tab(i, j)), '-');
        text(ax, j, i, s, 'HorizontalAlignment', 'center', 'FontSize', 11, ...
             'Color', kd3_ternary(isfinite(tab(i, j)) && tab(i, j) > 30, [1 1 1], C.ink));
    end
end
kd3_cbar(ax, 'log10 of the halfway S');
T.head = [{'definition'}, arrayfun(@(i) sprintf('cycles %d-%d', W7(i, 1), W7(i, 2)), 1:size(W7, 1), 'UniformOutput', false)];
T.rows = [cellfun(@kd3_keytext, keys(:), 'UniformOutput', false), num2cell(tab)];
end

% ===================================================================== P8
function T = kd3_p8_amounts(ax, M, S3, which, name)
C = kd3_palette();
if ~isfield(M, 'p8')
    T = kd3_missing(ax, name, sprintf('needs annealed seed %d (S3.P8.SEED) in the run', S3.P8.SEED));  return;
end
p = M.p8;
if strcmp(which, 'line')
    X = p.line_x;  A = p.line_a;  pk = p.peaks_line;
    ttl = sprintf('One launched line (one angle): peak brightness %s with 2, 4, 8-px strips', ...
                  strjoin(arrayfun(@(v) sprintf('%.1f', v), pk, 'UniformOutput', false), ', '));
else
    X = p.band_x;  A = p.band_a;  pk = p.peaks_band;
    ttl = sprintf('The %d-row band (%d angles): the same fold peaks at only %s', numel(p.rows), numel(p.rows), ...
                  strjoin(arrayfun(@(v) sprintf('%.1f', v), pk, 'UniformOutput', false), ', '));
end
T = kd3_T(ttl, sprintf(['Annealed, seed %d, red band, end of cycle %d. Same fold seen as one line (row %.1f) and as the band''s ' ...
          'rows 1 px apart. Dotted: the fold edge of the line.'], p.seed, p.cycle, p.line_y));
if isempty(ax), return; end
ymax = 1.05 * max([cellfun(@(v) max([v(:); 0]), p.line_a), cellfun(@(v) max([v(:); 0]), p.band_a)]);
rows = [];
for wi = 1:numel(p.widths)
    stairs(ax, X{wi}, A{wi}, 'Color', C.width(min(wi, 3), :), 'LineWidth', 1.8, ...
           'DisplayName', sprintf('%d-px strips: peak %.1f', p.widths(wi), pk(wi)));
    rows = [rows; repmat(p.widths(wi), numel(X{wi}), 1), X{wi}(:), A{wi}(:)]; %#ok<AGROW>
end
xline(ax, p.x_star, ':', 'Color', C.ink2, 'LineWidth', 0.8, 'HandleVisibility', 'off');
xlim(ax, [p.lo p.hi]);  ylim(ax, [0 max(ymax, 1)]);
xlabel(ax, 'x (px)');  ylabel(ax, 'brightness (1 = even spread)');
kd3_legend(ax, 'northeast');
T.head = {'strip width (px)', 'strip left edge x (px)', 'brightness'};
T.rows = rows;
end

function T = kd3_panel_P8a_single_line(ax, R, S3)
T = kd3_p8_amounts(ax, kd3_prim(R), S3, 'line', 'P8a');
end

function T = kd3_panel_P8b_band(ax, R, S3)
T = kd3_p8_amounts(ax, kd3_prim(R), S3, 'band', 'P8b');
end

function T = kd3_panel_P8c_edge_positions(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
if ~isfield(M, 'p8')
    T = kd3_missing(ax, 'P8c', sprintf('needs annealed seed %d (S3.P8.SEED) in the run', S3.P8.SEED));  return;
end
p = M.p8;
T = kd3_T(sprintf('Each row folds at a different place: the edge spreads over %.0f px', p.spread), ...
          sprintf('Annealed, seed %d, red band, end of cycle %d; each row launched alone (%d points per px). Dotted: the line''s fold edge.', ...
          p.seed, p.cycle, S3.P8.ROW_DENS));
if isempty(ax), return; end
kd3_plot(ax, p.pos, p.p0, 'o', C.blue, '', 1, 'MarkerSize', 4, 'LineStyle', 'none');
xline(ax, p.x_star, ':', 'Color', C.ink2, 'LineWidth', 0.8, 'HandleVisibility', 'off');
xlim(ax, [p.lo p.hi]);
xlabel(ax, 'x where this row''s fold edge sits (px)');  ylabel(ax, 'launch momentum p_0 of the row (px)');
kd3_note(ax, 0.03, 0.96, sprintf('spread of the edge: %.0f px (5th-95th percentile)', p.spread), ...
         'Color', C.ink, 'FontSize', 10, 'VerticalAlignment', 'top');
T.head = {'row', 'launch momentum p0 (px)', 'fold edge x (px)'};
T.rows = [p.rows(:), p.p0(:), p.pos(:)];
end

% ===================================================================== A1, A2
function c = kd3_srccol(nm)
% fixed identity colours of the brightness sources (single line first)
C = kd3_palette();
switch nm
    case 'line',   c = C.blue;
    case 'band',   c = C.orange;
    case 'rows5',  c = C.green;
    case 'rows15', c = C.purple;
    otherwise,     c = C.ink2;
end
end

function s = kd3_srctext(nm, S3)
switch nm
    case 'line', s = 'single line';
    case 'band', s = sprintf('thick band (rows every %g px)', S3.DY);
    otherwise,   s = sprintf('%s rows, 1 px apart', nm(5:end));
end
end

function T = kd3_a1_curves(ax, M, S3, pred, name)
C = kd3_palette();
a = M.a1;
if ~isfield(a, 'fit'), T = kd3_missing(ax, name, 'no caustics');  return; end
fl = a.fit.(a.sources{1}).(pred).main.slope;           % the single line when BAND_ROWS has 1
fb = [NaN NaN];
if isfield(a.fit, 'band'), fb = a.fit.band.(pred).main.slope; end
pl = kd3_ternary(strcmp(pred, 'lnS'), 'ln S', 'r');
T = kd3_T(sprintf('ln(brightness) next to a caustic against %s: slope %.2f on the single line, %.2f in the thick band', ...
          pl, fl(1), fb(1)), ...
          sprintf('%s, %s, every caustic of the exact centre lines to cycle %d; %d-px strips; points: single line, subsample; band = range over seeds.', ...
          kd3_mode_text(M), kd3_seeds_text(a.seeds), M.Ce, a.width));
if isempty(ax), return; end
cen = a.bins(1:end - 1) + diff(a.bins) / 2;
xi = kd3_ternary(strcmp(pred, 'lnS'), 1, 2);
if ~isempty(a.pts)
    h = kd3_cloud(ax, a.pts(:, xi), a.pts(:, 3), kd3_tint(C.blue, 0.6), 5);
    set(h, 'DisplayName', 'single line: caustics (subsample)');
end
rows = [a.bins(1:end - 1).', a.bins(2:end).'];
head = {'bin from', 'bin to'};
for i = 1:numel(a.sources)
    nm = a.sources{i};  B = a.binned.(nm).(pred);  f = a.fit.(nm).(pred).main;
    col = kd3_srccol(nm);
    if strcmp(nm, 'line')
        [lo, hi] = kd3_range(B, 1);
        kd3_spread(ax, cen, lo, hi, col);
    end
    kd3_plot(ax, cen, mean(B, 1, 'omitnan'), '-o', col, sprintf('%s: slope %.2f %s %.2f', kd3_srctext(nm, S3), ...
             f.slope(1), '\pm', f.slope(2)), kd3_ternary(strcmp(nm, 'line'), 2.4, 1.6), 'MarkerSize', 4);
    head{end + 1} = sprintf('%s: mean ln(amount)', kd3_srctext(nm, S3)); %#ok<AGROW>
    rows = [rows, mean(B, 1, 'omitnan').']; %#ok<AGROW>
end
xlabel(ax, kd3_ternary(strcmp(pred, 'lnS'), 'ln S at the caustic', 'r = stretching along the line at the caustic (ln)'));
ylabel(ax, 'ln(brightness next to the caustic)');
kd3_legend(ax, 'northeast');
kd3_note(ax, 0.02, 0.04, sprintf('slopes: mean %s sd over seeds of the per-seed fits; bins with < 20 caustics left out', '\pm'));
T.head = head;  T.rows = rows;
end

function T = kd3_panel_A1a_brightness_vs_lnS(ax, R, S3)
T = kd3_a1_curves(ax, kd3_prim(R), S3, 'lnS', 'A1a');
end

function T = kd3_panel_A1b_brightness_vs_r(ax, R, S3)
T = kd3_a1_curves(ax, kd3_prim(R), S3, 'r', 'A1b');
end

function T = kd3_panel_A1c_slopes_by_source(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a1;
if ~isfield(a, 'fit'), T = kd3_missing(ax, 'A1c', 'no caustics');  return; end
src = a.sources;  ns = numel(src);
fget = @(nm, kind, key) a.fit.(nm).lnS.(kind).(key);
m1 = cellfun(@(nm) fget(nm, 'main', 'slope'), src, 'UniformOutput', false);  m1 = vertcat(m1{:});
m2 = cellfun(@(nm) fget(nm, 'main', 'slope_given_time'), src, 'UniformOutput', false);  m2 = vertcat(m2{:});
m3 = cellfun(@(nm) fget(nm, 'excess', 'slope'), src, 'UniformOutput', false);  m3 = vertcat(m3{:});
drop = cellfun(@(nm) a.counts.(nm)(3) / max(a.counts.(nm)(1), 1), src);
T = kd3_T(sprintf('Slope of ln(brightness) against ln S by source: %.2f on the single line', m1(1, 1)), ...
          sprintf('%s, %s, %d-px strips; mean %s sd over seeds. Excess fit ln(amount - 1) drops the caustics with amount %s 1 (share below each source).', ...
          kd3_mode_text(M), kd3_seeds_text(a.seeds), a.width, '\pm', '\leq'));
if isempty(ax), return; end
x = 1:ns;
kd3_hline(ax, [0.5 ns + 0.5], 0, '-', C.ink2, 0.8, '');
kd3_ebar(ax, x - 0.15, m1(:, 1), m1(:, 2), 'o', C.blue, 'ln(amount), main fit', 'MarkerSize', 7);
kd3_ebar(ax, x, m2(:, 1), m2(:, 2), 'd', C.green, 'ln(amount), with time as a second variable', 'MarkerSize', 6);
kd3_ebar(ax, x + 0.15, m3(:, 1), m3(:, 2), 's', C.orange, 'ln(amount - 1), excess fit (secondary)', 'MarkerSize', 6);
set(ax, 'XTick', x, 'XTickLabel', cellfun(@(nm) kd3_srctext(nm, S3), src, 'UniformOutput', false), 'XTickLabelRotation', 15);
xlim(ax, [0.5 ns + 0.5]);
yl = ylim(ax);
for i = 1:ns
    text(ax, x(i), yl(1), sprintf('%.0f%% dropped', 100 * drop(i)), 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'bottom', 'FontSize', 8.5, 'Color', C.ink2);
end
ylabel(ax, 'slope against ln S');
kd3_legend(ax, 'northeast');
T.head = {'source', 'main slope', 'sd', 'slope given time', 'sd', 'excess slope', 'sd', 'caustics', 'dropped by excess fit'};
T.rows = [cellfun(@(nm) kd3_srctext(nm, S3), src(:), 'UniformOutput', false), num2cell([m1, m2, m3, ...
          cellfun(@(nm) a.counts.(nm)(1), src(:)), cellfun(@(nm) a.counts.(nm)(3), src(:))])];
end

function T = kd3_panel_A2a_width_ratios(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a2;
P = a.pairs;  ok = ismember(P(:, 1), a.widths) & ismember(P(:, 2), a.widths);  P = P(ok, :);
if isempty(P), T = kd3_missing(ax, 'A2a', 'needs at least two of the widths 2, 4, 8');  return; end
v = @(nm, p) a.exr.(sprintf('%s_%d_%d', nm, p(1), p(2)));
gl = NaN;  gb = NaN;
if any(P(:, 1) == 2 & P(:, 2) == 8)
    gl = mean(v('line', [2 8]), 'omitnan');
    if any(strcmp(a.sources, 'band')), gb = mean(v('band', [2 8]), 'omitnan'); end
end
T = kd3_T(sprintf('Excess brightness, 2-px over 8-px strips: %.2f on the single line, %.2f in the thick band (Kaplan: 2)', gl, gb), ...
          sprintf('%s, %s; median over caustics with both excesses > 0, mean %s sd over seeds; dashed: Kaplan''s b^{-1/2}.', ...
          kd3_mode_text(M), kd3_seeds_text(a.seeds), '\pm'));
if isempty(ax), return; end
ns = numel(a.sources);  off = linspace(-0.25, 0.25, ns);
rows = {};
for p = 1:size(P, 1)
    th = sqrt(P(p, 2) / P(p, 1));
    kd3_plot(ax, p + [-0.35 0.35], [th th], '--', C.ink, kd3_ternary(p == 1, ['Kaplan: brightness ' '\propto' ' b^{-1/2}'], ''), 1.6);
    for i = 1:ns
        nm = a.sources{i};  y = v(nm, P(p, :));
        [m, s] = kd3_mean_sd(y);
        kd3_ebar(ax, p + off(i), m, s, 'o', kd3_srccol(nm), kd3_ternary(p == 1, kd3_srctext(nm, S3), ''), 'MarkerSize', 6);
        rows(end + 1, :) = {sprintf('%d/%d', P(p, 1), P(p, 2)), kd3_srctext(nm, S3), m, s, th}; %#ok<AGROW>
    end
end
set(ax, 'XTick', 1:size(P, 1), 'XTickLabel', arrayfun(@(p) sprintf('%d px / %d px', P(p, 1), P(p, 2)), 1:size(P, 1), ...
    'UniformOutput', false));
xlim(ax, [0.5 size(P, 1) + 0.5]);
ylabel(ax, 'excess brightness ratio E(b_1) / E(b_2)');
kd3_legend(ax, 'northeast');
T.head = {'strip widths', 'source', 'mean ratio', 'sd over seeds', 'Kaplan'};
T.rows = rows;
end

function T = kd3_panel_A2b_ratio_by_time(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a2;
if ~isfield(a.exr_win, 'line_2_8'), T = kd3_missing(ax, 'A2b', 'needs widths 2 and 8');  return; end
xc = mean(a.wins, 2).';
ml = mean(a.exr_win.line_2_8, 1, 'omitnan');
T = kd3_T(sprintf('Width ratio E(2)/E(8) on the single line by time: %s (Kaplan: 2)', ...
          strjoin(arrayfun(@(v) sprintf('%.2f', v), ml, 'UniformOutput', false), ', ')), ...
          sprintf('%s, %s; caustics in each 10-cycle window (to cycle %d); mean %s sd over seeds.', ...
          kd3_mode_text(M), kd3_seeds_text(a.seeds), M.Ce, '\pm'));
if isempty(ax), return; end
kd3_hline(ax, [0 a.wins(end, 2)], 2, '--', C.ink, 1.6, ['Kaplan: ' '\surd' '(8/2) = 2']);
rows = a.wins;  head = {'window from', 'window to'};
ns = numel(a.sources);  off = linspace(-0.8, 0.8, ns);
for i = 1:ns
    nm = a.sources{i};
    [m, s] = kd3_msd(a.exr_win.([nm '_2_8']), 1);
    kd3_ebar(ax, xc + off(i), m, s, '-o', kd3_srccol(nm), kd3_srctext(nm, S3), 'MarkerSize', 5);
    head = [head, {[kd3_srctext(nm, S3) ' mean'], 'sd'}]; %#ok<AGROW>
    rows = [rows, m(:), s(:)]; %#ok<AGROW>
end
xlim(ax, [0 a.wins(end, 2)]);
xlabel(ax, 'cycle (window middle)');  ylabel(ax, 'excess brightness ratio E(2) / E(8)');
kd3_legend(ax, 'northeast');
T.head = head;  T.rows = rows;
end

% ===================================================================== A4
function T = kd3_panel_A4a_births_by_isolation(ax, R, ~)
C = kd3_palette();  M = kd3_prim(R);  p = M.cusp;
iso = p.iso;  ni = numel(iso);  Cc = p.Cc;  ns = numel(p.seeds);
U = cell(1, ni);
for ii = 1:ni, U{ii} = reshape(permute(p.births(:, ii, :, 2:end), [1 3 4 2]), ns * 3, Cc); end
mc = cellfun(@(u) mean(u(:, end)), U);
T = kd3_T(sprintf('Cusp births per band in cycle %d: %s at isolation %s px', Cc, ...
          strjoin(arrayfun(@(v) sprintf('%.0f', v), mc, 'UniformOutput', false), ', '), ...
          strjoin(arrayfun(@(v) sprintf('%g', v), iso, 'UniformOutput', false), ', ')), ...
          sprintf('%s, %s; exact line, folds > 1 px; a birth counts at isolation d if it is >= d px from the nearest caustic. Secondary output.', ...
          kd3_mode_text(M), kd3_units_text(M)));
if isempty(ax), return; end
cols = kd3_steps(ni);  x = 1:Cc;
set(ax, 'YScale', 'log');
rows = x(:);  head = {'cycle'};
for ii = 1:ni
    [lo, hi] = kd3_range(U{ii}, 1);
    kd3_spread(ax, x, kd3_pos(lo), kd3_pos(hi), cols(ii, :));
    m = mean(U{ii}, 1);
    kd3_plot(ax, x, kd3_pos(m), '-o', cols(ii, :), sprintf('isolation %g px', iso(ii)), 2, 'MarkerSize', 4);
    head{end + 1} = sprintf('isolation %g px: births per band', iso(ii)); %#ok<AGROW>
    rows = [rows, m(:)]; %#ok<AGROW>
end
xlim(ax, [0.5 Cc + 0.5]);
xlabel(ax, 'cycle');  ylabel(ax, 'cusp births per band in the cycle');
kd3_legend(ax, 'northwest');
T.head = head;  T.rows = rows;
end

function T = kd3_panel_A4b_births_per_length(ax, R, ~)
M = kd3_prim(R);  p = M.cusp;
iso = p.iso;  ni = numel(iso);  Cc = p.Cc;
T = kd3_T('Cusp births per 1000 px of line, by the isolation required', ...
          sprintf('%s, %s; births in the cycle over the length of the three lines at its start; band = range over seeds.', ...
          kd3_mode_text(M), kd3_seeds_text(p.seeds)));
if isempty(ax), return; end
cols = kd3_steps(ni);  x = 1:Cc;
rows = x(:);  head = {'cycle'};
for ii = 1:ni
    Y = reshape(p.rate(:, ii, :), numel(p.seeds), Cc);
    [lo, hi] = kd3_range(Y, 1);
    kd3_spread(ax, x, lo, hi, cols(ii, :));
    m = mean(Y, 1, 'omitnan');
    kd3_plot(ax, x, m, '-o', cols(ii, :), sprintf('isolation %g px', iso(ii)), 2, 'MarkerSize', 4);
    head{end + 1} = sprintf('isolation %g px', iso(ii)); %#ok<AGROW>
    rows = [rows, m(:)]; %#ok<AGROW>
end
xlim(ax, [0.5 Cc + 0.5]);
xlabel(ax, 'cycle');  ylabel(ax, 'births per 1000 px of line');
kd3_legend(ax, 'northeast');
T.head = head;  T.rows = rows;
end

function T = kd3_panel_A4c_first_birth(ax, R, ~)
C = kd3_palette();  M = kd3_prim(R);  p = M.cusp;
iso = p.iso;  ni = numel(iso);  ns = numel(p.seeds);
F = reshape(p.first_t, ns, ni, 3);
U = reshape(permute(F, [1 3 2]), ns * 3, ni);
T = kd3_T(sprintf('First cusp birth: cycle %.2f on average at isolation %g px, %.2f at %g px', mean(U(:, 1), 'omitnan'), ...
          iso(1), mean(U(:, end), 'omitnan'), iso(end)), ...
          sprintf('%s, %s; each dot one band of one seed; black: mean %s sd.', kd3_mode_text(M), kd3_units_text(M), '\pm'));
if isempty(ax), return; end
cols = kd3_steps(ni);  jit = linspace(-0.15, 0.15, ns * 3).';
for ii = 1:ni
    h = kd3_cloud(ax, ii + jit, U(:, ii), cols(ii, :), 22);
    set(h, 'HandleVisibility', 'off');
    [m, s] = kd3_mean_sd(U(:, ii));
    kd3_ebar(ax, ii + 0.3, m, s, 'o', C.ink, kd3_ternary(ii == 1, sprintf('mean %s sd', '\pm'), ''));
end
set(ax, 'XTick', 1:ni, 'XTickLabel', arrayfun(@(v) sprintf('%g px', v), iso, 'UniformOutput', false));
xlim(ax, [0.5 ni + 0.5]);
xlabel(ax, 'isolation required');  ylabel(ax, 'cycle of the first cusp birth');
kd3_legend(ax, 'northwest');
T.head = [{'unit', 'seed', 'band'}, arrayfun(@(v) sprintf('isolation %g px', v), iso, 'UniformOutput', false)];
u = (1:ns * 3).';
T.rows = [u, p.seeds(mod(u - 1, ns) + 1).', ceil(u / ns), U];
end

function T = kd3_panel_A4d_exact_vs_sampled(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
raw = reshape(M.raw(:, 1, :), numel(M.seeds), []);  cln = reshape(M.cln(:, 1, :), numel(M.seeds), []);
smp = M.sampled;  nd = size(smp, 2);  Cs = size(smp, 3) - 1;
i0 = find(M.seeds == 0, 1);  if isempty(i0), i0 = 1; end
c = min([20, Cs, size(raw, 2) - 1]);
parts = arrayfun(@(k) sprintf('%d/px finds %d', S3.SAMPLED_DENS(k), smp(i0, k, c + 1)), 1:nd, 'UniformOutput', false);
T = kd3_T(sprintf('Sampled lines miss folds: cycle %d, exact count %d; %s (seed %d)', c, raw(i0, c + 1), ...
          strjoin(parts, ', '), M.seeds(i0)), ...
          sprintf('%s, %s, red centre line; exact piecewise count against the old finder on a line sampled at fixed points per px.', ...
          kd3_mode_text(M), kd3_seeds_text(M.seeds)));
if isempty(ax), return; end
set(ax, 'YScale', 'log');
N = 0:size(raw, 2) - 1;
kd3_plot(ax, N, kd3_pos(mean(raw, 1)), '-', C.gray, 'exact, every sign change', 1.8);
kd3_plot(ax, N, kd3_pos(mean(cln, 1)), '-', C.blue, 'exact, folds wider than 1 px', 2.4);
sc = [C.orange; C.green; C.purple];
rows = [N(:), mean(raw, 1).', mean(cln, 1).'];
head = {'cycle', 'exact raw (mean over seeds)', 'exact clean'};
Ns = 0:Cs;
for k = 1:nd
    y = mean(reshape(smp(:, k, :), numel(M.seeds), []), 1);
    kd3_plot(ax, Ns, kd3_pos(y), '-o', sc(min(k, 3), :), sprintf('sampled at %d points per px (old finder)', ...
             S3.SAMPLED_DENS(k)), 1.6, 'MarkerSize', 3);
    yy = NaN(numel(N), 1);  m = min(numel(N), numel(y));  yy(1:m) = y(1:m);
    rows = [rows, yy]; %#ok<AGROW>
    head{end + 1} = sprintf('sampled %d/px', S3.SAMPLED_DENS(k)); %#ok<AGROW>
end
xlabel(ax, 'cycle N');  ylabel(ax, 'caustics on the red centre line');
kd3_legend(ax, 'northwest');
T.head = head;  T.rows = rows;
end

% ===================================================================== A5
function q = kd3_a5_qi(a, name, level)
q = find(strcmp(a.q_name, name) & abs(a.q_level - level) < 1e-9, 1);
end

function T = kd3_a5_series(ax, M, S3, what, name)
% A5a-c: count, material share, excess against time, one line per threshold
C = kd3_palette();  a = M.a5;  TH = a.thr;  ns = numel(a.seeds);
switch what
    case 'alive',    Y = a.alive;    x = (0:a.C - 1) + 0.5;  qn = 'branches';
        ttl = 'Branch regions alive at mid-cycle: decay %.3f per cycle at brightness 2';  yl = 'branch regions alive (sum over the 3 bands)';
    case 'matshare', Y = a.matshare; x = a.tt;  qn = 'material share';
        ttl = 'Share of band material inside branches: decay %.3f per cycle at brightness 2';  yl = 'share of the band''s material inside branches';
    otherwise,       Y = a.excess;   x = a.tt;  qn = 'excess';
        ttl = 'Excess brightness above the threshold inside branches: decay %.3f per cycle at brightness 2';
        yl = 'excess brightness per strip, inside branches';
end
q = kd3_a5_qi(a, qn, 2);  w = a.windows(1, :);
r2 = NaN;  if ~isempty(q), r2 = a.rate(q, 1); end
T = kd3_T(sprintf(ttl, r2), sprintf('%s, %s, thick band, %d-px strips, %d cycles; decay fitted over cycles %d-%d; band = range over seeds; zeros left out (log axis).', ...
          kd3_mode_text(M), kd3_seeds_text(a.seeds), kd3_main_width(S3), a.C, w(1), w(2) - 1));
if isempty(ax), return; end
set(ax, 'YScale', 'log');
rows = x(:);  head = {kd3_ternary(strcmp(what, 'alive'), 'cycle (middle)', 'cycle')};
for ti = 1:numel(TH)
    Z = reshape(Y(:, ti, :), ns, []);
    [lo, hi] = kd3_range(Z, 1);
    kd3_spread(ax, x, kd3_pos(lo), kd3_pos(hi), C.thr(min(ti, 3), :));
    m = mean(Z, 1);
    qi = kd3_a5_qi(a, qn, TH(ti));
    kd3_plot(ax, x, kd3_pos(m), '-', C.thr(min(ti, 3), :), sprintf('brightness %s %g: decay %.3f', '\geq', TH(ti), ...
             a.rate(qi, 1)), 2);
    head{end + 1} = sprintf('brightness >= %g (mean over seeds)', TH(ti)); %#ok<AGROW>
    rows = [rows, m(:)]; %#ok<AGROW>
end
xlim(ax, [0 a.C]);
xlabel(ax, 'cycle');  ylabel(ax, yl);
kd3_legend(ax, 'southwest');
T.head = head;  T.rows = rows;
end

function T = kd3_panel_A5a_count(ax, R, S3)
T = kd3_a5_series(ax, kd3_prim(R), S3, 'alive', 'A5a');
end

function T = kd3_panel_A5b_material_share(ax, R, S3)
T = kd3_a5_series(ax, kd3_prim(R), S3, 'matshare', 'A5b');
end

function T = kd3_panel_A5c_excess(ax, R, S3)
T = kd3_a5_series(ax, kd3_prim(R), S3, 'excess', 'A5c');
end

function T = kd3_panel_A5d_low_share(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a5;  ns = numel(a.seeds);
q = kd3_a5_qi(a, 'low share', 2);
r2 = NaN;  if ~isempty(q), r2 = a.rate(q, 1); end
T = kd3_T(sprintf('Share of the band''s material with S %s 2: decay %.3f per cycle', '\leq', r2), ...
          sprintf('%s, %s, thick band (rows every %g px), every moment; grey: the tracer lattice (every %d px) at S %s 2.', ...
          kd3_mode_text(M), kd3_seeds_text(a.seeds), S3.DY, S3.TRACER_DX, '\leq'));
if isempty(ax), return; end
set(ax, 'YScale', 'log');
cols = kd3_steps(numel(a.cuts));
rows = a.tt(:);  head = {'cycle'};
for ci = 1:numel(a.cuts)
    Z = reshape(a.low(:, :, ci), ns, []);
    [lo, hi] = kd3_range(Z, 1);
    kd3_spread(ax, a.tt, kd3_pos(lo), kd3_pos(hi), cols(ci, :));
    m = mean(Z, 1);
    qi = kd3_a5_qi(a, 'low share', a.cuts(ci));
    kd3_plot(ax, a.tt, kd3_pos(m), '-', cols(ci, :), sprintf('band, S %s %g: decay %.3f', '\leq', a.cuts(ci), a.rate(qi, 1)), 2);
    head{end + 1} = sprintf('band, S <= %g', a.cuts(ci)); %#ok<AGROW>
    rows = [rows, m(:)]; %#ok<AGROW>
end
kd3_plot(ax, 0:size(a.lattice_S2, 2) - 1, kd3_pos(mean(a.lattice_S2, 1)), '-o', C.gray, ...
         ['tracer lattice, S ' '\leq' ' 2'], 1.4, 'MarkerSize', 3);
xlim(ax, [0 a.C]);
xlabel(ax, 'cycle');  ylabel(ax, 'share with S at or below the cut');
kd3_legend(ax, 'southwest');
T.head = head;  T.rows = rows;
end

function T = kd3_panel_A5e_lattice_and_lognormal(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a5;  ns = numel(a.seeds);
w = a.windows(1, :);  ti = find(abs(a.thr - 2) < 1e-9, 1);
br = NaN(1, ns);  mt = NaN(1, ns);
if ~isempty(ti)
    for i = 1:ns
        br(i) = kd3_fa(reshape(a.alive(i, ti, :), 1, []), w(1), w(2));
        mt(i) = kd3_fl(reshape(a.matshare(i, ti, :), 1, []), a.tt, w(1), w(2));
    end
end
V = {a.lattice, a.lognormal, br, mt};
labs = {['lattice, S ' '\leq' ' 2'], ['log-normal ' '\lambda' '^2/2D'], ['branch regions (' '\geq' ' 2)'], ...
        ['material in branches (' '\geq' ' 2)']};
cols = [C.blue; C.ink; C.orange; C.green];
mm = cellfun(@(v) mean(v, 'omitnan'), V);
T = kd3_T(sprintf('Decay per cycle: lattice %.3f, log-normal %.3f, branch regions %.3f, branch material %.3f', mm), ...
          sprintf('%s, %s; lattice and %s, D over cycles %d-%d; branches over cycles %d-%d (thick band, %d-px strips); dots: seeds.', ...
          kd3_mode_text(M), kd3_seeds_text(a.seeds), '\lambda', S3.LAMD_FIT(1), a.C, w(1), w(2) - 1, kd3_main_width(S3)));
if isempty(ax), return; end
jit = linspace(-0.12, 0.12, ns);
for k = 1:4
    h = kd3_cloud(ax, k + jit, V{k}, cols(k, :), 30);
    set(h, 'MarkerFaceAlpha', 0.8, 'HandleVisibility', 'off');
    [m, s] = kd3_mean_sd(V{k});
    kd3_ebar(ax, k + 0.25, m, s, 'o', C.ink, kd3_ternary(k == 1, sprintf('mean %s sd', '\pm'), ''));
end
set(ax, 'XTick', 1:4, 'XTickLabel', labs);
xlim(ax, [0.5 4.5]);  ylabel(ax, 'decay per cycle');
kd3_legend(ax, 'northeast');
T.head = [{'quantity', 'mean', 'sd'}, arrayfun(@(s) sprintf('seed %d', s), a.seeds, 'UniformOutput', false)];
T.rows = [{'lattice S <= 2'; 'log-normal lambda^2/2D'; 'branch regions >= 2'; 'material in branches >= 2'}, ...
          num2cell([mm(:), cellfun(@(v) std(v, 'omitnan'), V(:)), vertcat(V{:})])];
end

function T = kd3_panel_A5f_rates_by_window(ax, R, ~)
C = kd3_palette();  M = kd3_prim(R);  a = M.a5;
W = a.windows;  nW = size(W, 1);  nq = numel(a.q_name);
lab = arrayfun(@(q) sprintf('%s %s %g', a.q_name{q}, kd3_ternary(strcmp(a.q_name{q}, 'low share'), '\leq', '\geq'), ...
               a.q_level(q)), 1:nq, 'UniformOutput', false);
T = kd3_T('Decay per cycle of every branch measure, by fit window, with 95% intervals', ...
          sprintf('%s, %s; bootstrap over seeds (%d resamples, one resample shared by all measures); windows: cycles a to b - 1.', ...
          kd3_mode_text(M), kd3_seeds_text(a.seeds), a.n_boot));
if isempty(ax), return; end
cols = kd3_steps(nW);  off = linspace(-0.25, 0.25, nW);
kd3_hline(ax, [0.5 nq + 0.5], 0, '-', C.ink2, 0.8, '');
rows = {};
for wi = 1:nW
    y = a.rate(:, wi);
    h = errorbar(ax, (1:nq).' + off(wi), y, y - a.lo(:, wi), a.hi(:, wi) - y, 'o', 'Color', cols(wi, :), ...
                 'MarkerFaceColor', cols(wi, :), 'LineWidth', 1.2, 'MarkerSize', 5);
    set(h, 'DisplayName', sprintf('cycles %d-%d', W(wi, 1), W(wi, 2) - 1));
    for q = 1:nq
        rows(end + 1, :) = {lab{q}, W(wi, 1), W(wi, 2) - 1, y(q), a.lo(q, wi), a.hi(q, wi)}; %#ok<AGROW>
    end
end
set(ax, 'XTick', 1:nq, 'XTickLabel', lab, 'XTickLabelRotation', 35);
xlim(ax, [0.5 nq + 0.5]);  ylabel(ax, 'decay per cycle');
kd3_legend(ax, 'northeast');
T.head = {'measure', 'window from', 'window to', 'decay per cycle', '2.5%', '97.5%'};
T.rows = rows;
end

% ===================================================================== A6a
function T = kd3_panel_A6a1_median_S(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a6a;  N = 0:a.C;
mr = mean(a.med_real, 1);  ms = mean(a.med_shuf, 1);  mz = mean(a.med_reset, 1);
T = kd3_T(sprintf('Median S after %d cycles: %.3g on the map, %.3g with a shuffled past, %.2f when reset each cycle', ...
          a.C, mr(end), ms(end), mz(end)), ...
          sprintf('%s, rays every %d px, %s. Shuffled past: this cycle''s step applied to another ray''s M; reset: M = I before the step.', ...
          kd3_mode_text(M), S3.TRACER_DX, kd3_seeds_text(a.seeds)));
if isempty(ax), return; end
set(ax, 'YScale', 'log');
col = kd3_mcol(M.mode);
kd3_thin_lines(ax, N, a.med_real, col);
kd3_plot(ax, N, mr, '-', col, 'our map', 2.2);
kd3_plot(ax, N, kd3_pos(ms), ':', C.orange, 'shuffled past (independent steps)', 2.2);
kd3_plot(ax, N, kd3_pos(mz), '-', C.gray, 'reset each cycle (one step)', 1.6);
xlim(ax, [0 a.C]);  xlabel(ax, 'cycle N');  ylabel(ax, 'median S');
kd3_legend(ax, 'northwest');
T.head = {'cycle', 'median S, map', 'shuffled past', 'reset each cycle'};
T.rows = [N(:), mr(:), ms(:), mz(:)];
end

function T = kd3_panel_A6a2_lag_correlation(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a6a;
N = 1:a.C - 1;  mr = mean(a.lag_real, 1);  mc = mean(a.lag_copy, 1);
T = kd3_T(sprintf('Correlation of ln S between cycles N and N + 1: %.3f on the map, %.3f with independent steps (N = %d)', ...
          mr(end), mc(end), N(end)), ...
          sprintf('%s, rays every %d px, %s; independent steps: each cycle''s change of ln S given to a random other ray.', ...
          kd3_mode_text(M), S3.TRACER_DX, kd3_seeds_text(a.seeds)));
if isempty(ax), return; end
col = kd3_mcol(M.mode);
kd3_thin_lines(ax, N, a.lag_real, col);
kd3_plot(ax, N, mr, '-', col, 'our map', 2.2);
kd3_plot(ax, N, mc, ':', C.orange, 'independent-steps copy', 2.2);
xlim(ax, [1 N(end)]);  xlabel(ax, 'cycle N');  ylabel(ax, 'correlation of ln S at N and N + 1');
kd3_legend(ax, 'southeast');
T.head = {'cycle N', 'map', 'independent steps'};
T.rows = [N(:), mr(:), mc(:)];
end

function T = kd3_panel_A6a3_next_step(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a6a;
if ~isfield(a, 'r_real'), T = kd3_missing(ax, 'A6a3', 'needs CYCLES > 11');  return; end
T = kd3_T(sprintf('Next change of ln S against this one: r = %.3f on the map, %.3f with independent steps', ...
          mean(a.r_real), mean(a.r_copy)), ...
          sprintf('%s, rays every %d px, %s, cycles 10-%d; %d quantile bins of this cycle''s change; mean over seeds.', ...
          kd3_mode_text(M), S3.TRACER_DX, kd3_seeds_text(a.seeds), a.C, S3.A6A_BINS));
if isempty(ax), return; end
x = mean(a.binx_real, 1);  y1 = mean(a.biny_real, 1);  y2 = mean(a.biny_copy, 1);
kd3_hline(ax, x([1 end]), 0, '-', C.ink2, 0.8, '');
kd3_plot(ax, x, y1, '-o', kd3_mcol(M.mode), 'our map', 2.2, 'MarkerSize', 4);
kd3_plot(ax, x, y2, ':s', C.orange, 'independent-steps copy', 2.2, 'MarkerSize', 4);
xlabel(ax, 'change of ln S this cycle (bin mean)');  ylabel(ax, 'mean change of ln S next cycle');
kd3_legend(ax, 'northwest');
T.head = {'this change (bin mean)', 'next change, map', 'next change, independent steps'};
T.rows = [x(:), y1(:), y2(:)];
end

function T = kd3_panel_A6a4_share_real_vs_copy(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a6a;  N = 0:a.C;
fr = mean(a.frac_real, 1);  fc = mean(a.frac_copy, 1);
T = kd3_T(sprintf('Share with S %s 2: decays %.3f per cycle on the map, %.3f with independent steps', '\leq', ...
          mean(a.rate_real, 'omitnan'), mean(a.rate_copy, 'omitnan')), ...
          sprintf('%s, rays every %d px, %s; decay fitted over cycles %d-%d; zeros left out (log axis).', ...
          kd3_mode_text(M), S3.TRACER_DX, kd3_seeds_text(a.seeds), a.fit(1), a.fit(2)));
if isempty(ax), return; end
set(ax, 'YScale', 'log');
col = kd3_mcol(M.mode);
kd3_thin_lines(ax, N, kd3_pos(a.frac_real), col);
kd3_plot(ax, N, kd3_pos(fr), '-', col, 'our map', 2.2);
kd3_plot(ax, N, kd3_pos(fc), ':', C.orange, 'independent-steps copy', 2.2);
xlim(ax, [0 a.C]);  xlabel(ax, 'cycle N');  ylabel(ax, ['share of rays with S ' '\leq' ' 2']);
kd3_legend(ax, 'southwest');
T.head = {'cycle', 'map', 'independent steps'};
T.rows = [N(:), fr(:), fc(:)];
end

% ===================================================================== A6b
function s = kd3_a6b_sub(M, S3, a)
s = sprintf('%s, rays every %d px, %s, cycles %d-%d; outcome: S %s cut next cycle; mean %s sd over seeds.', ...
            kd3_mode_text(M), S3.TRACER_DX, kd3_seeds_text(a.seeds), a.first, a.last, '\leq', '\pm');
end

function T = kd3_panel_A6b1_comeback_by_S(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a6b;
if isempty(a), T = kd3_missing(ax, 'A6b1', 'needs CYCLES >= S3.A6B_CYCLES(2) + 1');  return; end
P = 100 * a.P;  mid = sqrt(a.RB(1:end - 1) .* a.RB(2:end));
[mA, sA] = kd3_msd(reshape(P(:, 1, :), size(P, 1), []), 1);
[mB, sB] = kd3_msd(reshape(P(:, 2, :), size(P, 1), []), 1);
T = kd3_T(sprintf('Back at S %s 2 next cycle from S 2-2.1: %.0f%% of rays that just left, %.0f%% of rays out for 3+ cycles', ...
          '\leq', mA(1), mB(1)), strrep(kd3_a6b_sub(M, S3, a), 'S \leq cut', 'S \leq 2'));
if isempty(ax), return; end
set(ax, 'XScale', 'log');
kd3_ebar(ax, mid, mA, sA, '-o', C.blue, 'just left (low last cycle)', 'MarkerSize', 5);
kd3_ebar(ax, mid, mB, sB, '-s', C.orange, 'out for 3 cycles or more', 'MarkerSize', 5);
set(ax, 'XTick', [2 2.5 3 4 5]);  xlim(ax, [2 5]);
xlabel(ax, 'S now');  ylabel(ax, ['% back at S ' '\leq' ' 2 next cycle']);
kd3_legend(ax, 'northeast');
T.head = {'S from', 'S to', 'just left %', 'sd', 'out 3+ cycles %', 'sd'};
T.rows = [a.RB(1:end - 1).', a.RB(2:end).', mA(:), sA(:), mB(:), sB(:)];
end

function T = kd3_panel_A6b2_lean_by_group(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a6b;
if isempty(a), T = kd3_missing(ax, 'A6b2', 'needs CYCLES >= S3.A6B_CYCLES(2) + 1');  return; end
xc = a.TB(1:end - 1) + diff(a.TB) / 2;
sh = 100 * a.ct ./ max(sum(a.ct, 2), 1);
T = kd3_T(sprintf('Lean of rays at 2 < S %s 2.5: %.0f%% of the rays that just left lean +15 to +60 degrees', '\leq', ...
          100 * a.lean_share), strrep(kd3_a6b_sub(M, S3, a), sprintf('; mean %s sd over seeds', '\pm'), '; seeds pooled'));
if isempty(ax), return; end
kd3_plot(ax, xc, sh(1, :), '-o', C.blue, 'just left (low last cycle)', 2, 'MarkerSize', 5);
kd3_plot(ax, xc, sh(2, :), '-s', C.orange, 'out for 3 cycles or more', 2, 'MarkerSize', 5);
set(ax, 'XTick', a.TB);  xlim(ax, a.TB([1 end]));
xlabel(ax, ['lean of the stretch axis ' '\theta' ' (degrees)']);  ylabel(ax, '% of the group''s rays');
kd3_legend(ax, 'northeast');
T.head = {'lean from', 'lean to', 'just left: rays', 'out 3+: rays', 'just left %', 'out 3+ %'};
T.rows = [a.TB(1:end - 1).', a.TB(2:end).', a.ct.', sh.'];
end

function T = kd3_panel_A6b3_comeback_by_lean(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a6b;
if isempty(a), T = kd3_missing(ax, 'A6b3', 'needs CYCLES >= S3.A6B_CYCLES(2) + 1');  return; end
xc = a.TB(1:end - 1) + diff(a.TB) / 2;
P = 100 * a.kt ./ a.ct;  P(a.ct < S3.P2_MIN) = NaN;
T = kd3_T(sprintf('Back at S %s 2 from 2 < S %s 2.5, by lean: %.0f%% to %.0f%%', '\leq', '\leq', min(P(:)), max(P(:))), ...
          strrep(kd3_a6b_sub(M, S3, a), sprintf('; mean %s sd over seeds', '\pm'), ...
          sprintf('; seeds pooled; lean bins with fewer than %d rays left out', S3.P2_MIN)));
if isempty(ax), return; end
kd3_plot(ax, xc, P(1, :), '-o', C.blue, 'just left (low last cycle)', 2, 'MarkerSize', 5);
kd3_plot(ax, xc, P(2, :), '-s', C.orange, 'out for 3 cycles or more', 2, 'MarkerSize', 5);
set(ax, 'XTick', a.TB);  xlim(ax, a.TB([1 end]));
xlabel(ax, ['lean of the stretch axis ' '\theta' ' (degrees)']);  ylabel(ax, ['% back at S ' '\leq' ' 2 next cycle']);
kd3_legend(ax, 'northeast');
T.head = {'lean from', 'lean to', 'just left %', 'out 3+ %', 'just left rays', 'out 3+ rays'};
T.rows = [a.TB(1:end - 1).', a.TB(2:end).', P.', a.ct.'];
end

function [gn, cn] = kd3_a6b_names()
gn = {'just left vs out 3+ cycles', 'many cycles low before vs the rest', 'came back before vs never'};
cn = {'no control', 'same S', 'same S and lean', 'same S, lean and place'};
end

function T = kd3_panel_A6b4_history_ratios(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);  a = M.a6b;
if isempty(a), T = kd3_missing(ax, 'A6b4', 'needs CYCLES >= S3.A6B_CYCLES(2) + 1');  return; end
[gn, cn] = kd3_a6b_names();
[m, s] = kd3_msd(a.ratio, 1);  m = reshape(m, 3, 4);  s = reshape(s, 3, 4);
T = kd3_T(sprintf('History ratios at S %s 2 with S, lean and place held equal: %.2f, %.2f, %.2f', '\leq', m(:, 4)), ...
          strrep(kd3_a6b_sub(M, S3, a), 'S \leq cut', 'S \leq 2'));
if isempty(ax), return; end
cols = kd3_steps(4);  off = linspace(-0.24, 0.24, 4);
kd3_hline(ax, [0.5 3.5], 1, '-', C.ink2, 0.8, '');
for k = 1:4
    kd3_ebar(ax, (1:3) + off(k), m(:, k), s(:, k), 'o', cols(k, :), cn{k}, 'MarkerSize', 6);
end
set(ax, 'XTick', 1:3, 'XTickLabel', gn, 'XTickLabelRotation', 10);
xlim(ax, [0.5 3.5]);  ylabel(ax, 'chance ratio (Mantel-Haenszel)');
kd3_legend(ax, 'northeast');
rows = {};
for g = 1:3
    for k = 1:4, rows(end + 1, :) = {gn{g}, cn{k}, m(g, k), s(g, k)}; end %#ok<AGROW>
end
T.head = {'groups compared', 'control', 'ratio (mean over seeds)', 'sd'};
T.rows = rows;
end

function T = kd3_a6b_cuts(ax, M, S3, gi, name)
C = kd3_palette();  a = M.a6b;
if isempty(a), T = kd3_missing(ax, name, 'needs CYCLES >= S3.A6B_CYCLES(2) + 1');  return; end
[gn, cn] = kd3_a6b_names();
nc = numel(a.cuts);
Y = reshape(a.ratio_cuts(:, :, gi, :), size(a.ratio_cuts, 1), nc, 4);
[m, s] = kd3_msd(Y, 1);  m = reshape(m, nc, 4);  s = reshape(s, nc, 4);
T = kd3_T(sprintf('History ratio (%s) at every low cut, with S, lean and place held equal: %s', gn{gi}, ...
          strjoin(arrayfun(@(v) sprintf('%.2f', v), m(:, 4).', 'UniformOutput', false), ', ')), kd3_a6b_sub(M, S3, a));
if isempty(ax), return; end
cols = kd3_steps(4);  off = linspace(-0.15, 0.15, 4);
kd3_hline(ax, [0.5 nc + 0.5], 1, '-', C.ink2, 0.8, '');
for k = 1:4
    kd3_ebar(ax, (1:nc) + off(k), m(:, k), s(:, k), '-o', cols(k, :), cn{k}, 'MarkerSize', 5);
end
set(ax, 'XTick', 1:nc, 'XTickLabel', arrayfun(@(c) sprintf('S %s %g', '\leq', c), a.cuts, 'UniformOutput', false));
xlim(ax, [0.5 nc + 0.5]);  xlabel(ax, 'low cut');  ylabel(ax, 'chance ratio (Mantel-Haenszel)');
kd3_legend(ax, 'northeast');
T.head = [{'low cut'}, reshape([cn; repmat({'sd'}, 1, 4)], 1, [])];
T.rows = [a.cuts(:), reshape(permute(cat(3, m, s), [1 3 2]), nc, [])];
end

function T = kd3_panel_A6b5_cuts_just_left(ax, R, S3)
T = kd3_a6b_cuts(ax, kd3_prim(R), S3, 1, 'A6b5');
end

function T = kd3_panel_A6b6_cuts_many_cycles(ax, R, S3)
T = kd3_a6b_cuts(ax, kd3_prim(R), S3, 2, 'A6b6');
end

function T = kd3_panel_A6b7_cuts_came_back(ax, R, S3)
T = kd3_a6b_cuts(ax, kd3_prim(R), S3, 3, 'A6b7');
end

% ===================================================================== A7-A9 (CLAUDE_CODE_A7_PROMPT.md)
% A7  do long-lived branches form early, and does low stretch at birth predict a long life once
%     birth time is accounted for (thick band, main width, all CYCLES; the single launched
%     line over all CYCLES as a second source)
% A8  of the caustics inside branches, the share from S <= 2, 2-10, 10-100, > 100, against the
%     share among all caustics (the A3 unit and A3's own "inside", kd3_a3_hit)
% A9  the halfway S of P7 as a rank: the share of all caustics of a window with S <= halfway S
% Two paths, one code: the full run (kd3_per_seed and kd3_summarize_mode call the functions
% below) and S3.EXTRA_FROM_RUNS = true (kd3_extra_from_runs: the saved run files; only the
% single line's maps are made again, from kicks that are checked against the file first).

function S3 = kd3_a7a9_defaults(S3)
% the A7-A9 settings, with these defaults when the settings block predates them
d = struct('EXTRA_FROM_RUNS', false, 'A7_COHORTS', [0 2; 2 6; 6 12; 12 24; 24 40], 'A7_LONG', [5 10 20], ...
           'A7_BIRTH_WINDOW', 0.25, 'A7_LINE', true, 'A7_PEAK_BINS', [1.5 2 2.5 3 4 6 10 20 Inf], ...
           'A8_CUTS', [2 10 100], 'A8_WINDOWS', [0 4; 4 8; 8 12; 12 16; 16 20; 20 24], ...
           'A9_WINDOWS', [6 24; 12 15; 15 18; 18 21; 21 24]);
f = fieldnames(d);
for i = 1:numel(f)
    if ~isfield(S3, f{i}), S3.(f{i}) = d.(f{i}); end
end
end

% ------------------------------------------------------------------------- the from-runs path
function R = kd3_extra_from_runs(S3)
% A7-A9 from S3.FOLDER/runs/<mode>_seed<k>.mat, no new simulation: load what they need,
% compute, add to stage3_results.mat (or write a minimal one), append the consistency checks,
% draw only the A7, A8 and A9 figures.
rd = fullfile(S3.FOLDER, 'runs');
rfile = fullfile(S3.FOLDER, 'stage3_results.mat');
minimal = ~isfile(rfile);
if ~minimal
    L = load(rfile, 'R');  R = L.R;  clear L
    fprintf('A7-A9 from the saved runs, added to %s (results saved %s).\n', rfile, R.info.saved);
    kd3_a7a9_same_settings(R.info.S3, S3, rfile);
else
    s3 = S3;  s3.PHYS = rmfield(s3.PHYS, 'cf_x');
    R = struct('info', struct('S3', s3, 'saved', '', 'modes', {{}}), 'primary', '', 'm', struct());
    fprintf('A7-A9 from the saved runs: %s not found, so a minimal one holding only A7-A9 is written.\n', rfile);
end
if ~isfield(R, 'm'), R.m = struct(); end
nAdd = 0;
for mi = 1:numel(S3.MODES)
    mode = S3.MODES{mi};
    Mo = [];
    if isfield(R.m, mode), Mo = R.m.(mode); end
    PS = {};
    for s = S3.SEEDS(:).'
        fn = fullfile(rd, sprintf('%s_seed%d.mat', mode, s));
        if ~isfile(fn)
            fprintf('    %s not found: skipped.\n', fn);
            continue;
        end
        t1 = tic;
        fprintf('\n--- %s, seed %d (from %s) ---\n', mode, s, fn);
        sim = kd3_load_run(fn, S3);
        P = struct('mode', mode, 'seed', sim.seed, 'C', sim.C, 'Ce', sim.Ce, 'Cf', sim.Cf, 'Cm', sim.Cm);
        P.a7 = kd3_a7_seed(sim, S3);
        P.a8 = kd3_a8_seed(sim, S3);
        P.a9 = kd3_a9_seed(sim, S3);
        P = kd3_a7a9_refs_saved(P, Mo, sim, S3);
        PS{end + 1} = P; %#ok<AGROW>
        fprintf('    A7-A9 for %s seed %d: %.0f s\n', mode, s, toc(t1));
        clear sim
    end
    if isempty(PS)
        fprintf('    no run file of %s: nothing added for it.\n', mode);
        continue;
    end
    [~, o] = sort(cellfun(@(p) p.seed, PS));
    PS = PS(o);
    if isempty(Mo)
        R.m.(mode) = struct('mode', mode, 'seeds', cellfun(@(p) p.seed, PS), 'C', PS{1}.C);
        R.info.modes{end + 1} = mode;
    end
    fprintf('\nSummarizing A7-A9 for %s ...\n', mode);
    R.m.(mode).a7 = kd3_sum_a7(PS, S3);
    R.m.(mode).a8 = kd3_sum_a8(PS, S3);
    R.m.(mode).a9 = kd3_sum_a9(PS, S3);
    nAdd = nAdd + 1;
end
if nAdd == 0, error('Stage 3: no run file in %s for S3.MODES x S3.SEEDS; A7-A9 need a finished full run.', rd); end
if isempty(R.primary), R.primary = R.info.modes{1}; end
K = kd3_checks_empty();
if isfield(R, 'checks') && ~isempty(R.checks)
    K = R.checks(~strcmp({R.checks.source}, 'A7-A9 consistency'));    % earlier A7-A9 rows are replaced
end
R.checks = kd3_checks_a7a9(K, R, S3, true);
R.info.saved_a7a9 = datestr(now, 'yyyy-mm-dd HH:MM'); %#ok<TNOW1,DATST>
if minimal, R.info.saved = R.info.saved_a7a9; end
save(rfile, 'R', '-v7.3');
d = dir(rfile);
fprintf('Results: %s (%.1f MB).\n', rfile, d.bytes / 2^20);
kd3_print_checks(R.checks);
kd3_write_checks(R.checks, fullfile(S3.FOLDER, 'checks_stage3.csv'));
S3f = S3;
pre = {'A7', 'A8', 'A9'};
if iscell(S3.FIGS) || ~strcmpi(S3.FIGS, 'all')
    u = cellstr(S3.FIGS);
    u = u(cellfun(@(p) any(strncmp(p, pre, 2)), u));
    if ~isempty(u), pre = u; end
end
S3f.FIGS = pre;
kd3_figures(R, S3f);
if minimal
    fprintf(['stage3_results.mat holds only A7-A9: redraw it with S3.REPLOT_ONLY = true and ' ...
             'S3.FIGS = {''A7'', ''A8'', ''A9''}.\n']);
end
end

function K = kd3_checks_empty()
K = struct('id', {}, 'what', {}, 'kind', {}, 'expected', {}, 'tol', {}, 'got', {}, 'status', {}, ...
           'source', {}, 'note', {});
end

function kd3_a7a9_same_settings(old, S3, rfile)
% the settings that shaped the saved runs must be the ones the settings block has now
f = {'NSUB', 'WIDTHS', 'THRESHOLDS', 'MINLIFE', 'FOLD_CYCLES', 'CAUSTIC_EVERY', 'MINPX', 'DX', 'DY', ...
     'CYCLES', 'CAUSTIC_CYCLES', 'BAND_ROWS'};
bad = {};
for i = 1:numel(f)
    if isfield(old, f{i}) && isfield(S3, f{i}) && ~isequal(old.(f{i}), S3.(f{i}))
        bad{end + 1} = f{i}; %#ok<AGROW>
    end
end
if ~isempty(bad)
    error('Stage 3: S3.%s differ from the full run saved in %s; set them back before S3.EXTRA_FROM_RUNS.', ...
          strjoin(bad, ', S3.'), rfile);
end
end

function sim = kd3_load_run(fn, S3)
% The variables A7-A9 need from one run file (saved with save(fn, '-struct', 'run')); singles
% back to double where arithmetic needs it. With S3.A7_LINE the kicks are made again exactly
% as kd3_simulate makes them, checked against the file (the kick check), and the single
% line's maps over all CYCLES are built from them.
v = {'mode', 'seed', 'C', 'Ce', 'Cf', 'Cm', 'nsub', 'br', 'ex', 'tb'};
L = load(fn, v{:});
miss = v(~isfield(L, v));
if ~isempty(miss), error('Stage 3: %s has no %s (not a full-run file?).', fn, strjoin(miss, ', ')); end
sim = struct('mode', char(L.mode), 'seed', double(L.seed), 'C', double(L.C), 'Ce', double(L.Ce), ...
             'Cf', double(L.Cf), 'Cm', double(L.Cm), 'nsub', double(L.nsub), 'is_check', false);
TH = S3.THRESHOLDS;  W = S3.WIDTHS;
if sim.nsub ~= S3.NSUB || ~isequal(size(L.br.full), [numel(TH) 3]) || ~isequal(size(L.br.band), [numel(TH) numel(W) 3]) ...
        || numel(L.tb.H) ~= numel(W)
    error('Stage 3: %s was made with other S3.NSUB / THRESHOLDS / WIDTHS than the settings block has now.', fn);
end
sim.br = kd3_br_double(L.br, sim.nsub);
sim.ex = L.ex;
for k = 1:numel(sim.ex)
    for f = {'rec', 'raw', 'cln', 'len', 'break_at'}
        sim.ex(k).(f{1}) = double(sim.ex(k).(f{1}));
    end
end
sim.tb = L.tb;
clear L
if ~S3.A7_LINE, return; end
ph = S3.PHYS;
Ck = max([sim.C, S3.KAPPA_KICKS, S3.P8.CYCLE]);              % the same call as kd3_simulate
rs0 = rng;
kk = s2_kicks(sim.mode, sim.seed, Ck, ph.K, ph.cf_x, ph.K_STD, ph.Tau, ph.cols, ph.nJit);
rng(rs0);
e = kd3_exact_line(kk, ph.bands(1).yc, 4, S3, ph, struct('rec', false, 'cusps', 0, 'fine', 0, 'lag', 0));
if ~isequaln(e.raw(1:5), sim.ex(1).raw(1:5))
    error(['Stage 3: the kicks made now are not the kicks of %s: red centre line, raw caustic counts at the ' ...
           'end of cycles 0-4 are %s now and %s in the file. Compare S3.PHYS (K, K_STD, nJit), ' ...
           'S3.KAPPA_KICKS and S3.P8.CYCLE with the full run.'], fn, mat2str(e.raw(1:5)), mat2str(sim.ex(1).raw(1:5)));
end
fprintf('    kick check passed (red centre line, raw caustic counts at cycles 0-4: %s)\n', mat2str(e.raw(1:5)));
t1 = tic;
sim.a7line = kd3_a7_line_maps(kk, sim.C, S3, ph);
fprintf('    A7 single lines (main width, %d cycles): %.0f s\n', sim.C, toc(t1));
end

function br = kd3_br_double(br, NS)
% branch structs from a run file: t0 / t1 back to the exact doubles (moment / NSUB)
for f = {'band', 'line', 'rows', 'full'}
    if ~isfield(br, f{1}), continue; end
    c = br.(f{1});
    for i = 1:numel(c)
        if isstruct(c{i}) && isfield(c{i}, 't0')
            c{i}.t0 = round(double(c{i}.t0) * NS) / NS;
            c{i}.t1 = round(double(c{i}.t1) * NS) / NS;
        end
    end
    br.(f{1}) = c;
end
end

function P = kd3_a7a9_refs(P)
% full run: A5's branch count and A3's inside totals, kept for the A7-A9 consistency checks
P.a7.ref_nbr = P.a5.nbr;
P.a8.ref_inside = NaN(1, numel(P.a8.keys));
for j = 1:numel(P.a8.keys)
    if isfield(P.a3.d, P.a8.keys{j}), P.a8.ref_inside(j) = sum(P.a3.d.(P.a8.keys{j}).inside); end
end
end

function P = kd3_a7a9_refs_saved(P, Mo, sim, S3)
% from-runs path: the numbers checks 1 and 4 compare with, read from the loaded results
% (NaN when they are not there). A5's branch count only if a run of this version kept it
% (a7.ref_nbr); A3's inside totals = A3's share inside per band and cycle times the caustic
% counts per band and cycle of the run file (the same records A3 counted).
P.a7.ref_nbr = NaN(1, numel(S3.THRESHOLDS));
P.a8.ref_inside = NaN(1, numel(P.a8.keys));
if isempty(Mo), return; end
if isfield(Mo, 'a7') && isfield(Mo.a7, 'ref_nbr')
    i = find(Mo.a7.seeds == P.seed, 1);
    if ~isempty(i) && size(Mo.a7.ref_nbr, 2) == numel(S3.THRESHOLDS), P.a7.ref_nbr = Mo.a7.ref_nbr(i, :); end
end
if ~isfield(Mo, 'a3') || isempty(Mo.a3) || ~isfield(Mo.a3, 'd'), return; end
i = find(Mo.a3.seeds == P.seed, 1);
if isempty(i), return; end
C = sim.Cf;
cs = kd3_caustics(sim, C);
ci = ceil(cs.t - 1e-9) - 1;
ok = ci >= 0 & ci < C;
n_c = reshape(accumarray((cs.band(ok) - 1) * C + ci(ok) + 1, 1, [3 * C 1]), C, 3).';
for j = 1:numel(P.a8.keys)
    if ~isfield(Mo.a3.d, P.a8.keys{j}), continue; end
    sh = Mo.a3.d.(P.a8.keys{j}).share;
    if size(sh, 1) < 3 * i || size(sh, 2) ~= C, continue; end
    sh = sh(3 * (i - 1) + (1:3), :);
    sh(n_c == 0) = 0;
    P.a8.ref_inside(j) = sum(round(sh(:) .* n_c(:)));
end
end

% ------------------------------------------------------------------------- A7 per seed
function L = kd3_a7_line_maps(kk, C, S3, ph)
% A7 second source: the single launched line of each band (LINE_DENS points per px, main
% width) over all CYCLES (kd3_thin_maps with BAND_ROWS = 1, Cm = C) and its branch labels at
% every threshold (kd3_find_branches, MINLIFE as the thick band).
S3l = S3;  S3l.BAND_ROWS = 1;  S3l.WIDTHS = kd3_main_width(S3);
TM = kd3_thin_maps(kk, C, S3l, ph);
L = struct('H', {TM.H{1}{1}}, 'br', {cell(numel(S3.THRESHOLDS), 3)}, 'C', C, 'w', S3l.WIDTHS, 'dens', TM.dens(1));
for k = 1:3
    for ti = 1:numel(S3.THRESHOLDS)
        L.br{ti, k} = kd3_branch_struct(L.H{k}, S3.THRESHOLDS(ti), S3.MINLIFE, S3.NSUB);
    end
end
end

function o = kd3_a7_seed(sim, S3)
% A7 per seed: one row per kept branch of the thick band (sim.br.full: main width, every
% threshold, all CYCLES) and, when the single line's maps are there, of the single line
o = struct('band', kd3_a7_table(sim, S3, 'band'), 'line', []);
if isfield(sim, 'a7line') && ~isempty(sim.a7line)
    o.line = kd3_a7_table(sim, S3, 'line');
end
end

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
function [D, keys, miss] = kd3_defs_by_key(S3, want)
% the A3 definitions named in want that this run has (line definitions need BAND_ROWS with 1)
AD = kd3_a3_defs(S3);  ak = {AD.key};
hasLine = any(S3.BAND_ROWS == 1);
D = AD([]);  keys = {};  miss = {};
for i = 1:numel(want)
    j = find(strcmp(ak, want{i}), 1);
    if isempty(j) || (strcmp(AD(j).src, 'line') && ~hasLine)
        miss{end + 1} = want{i}; %#ok<AGROW>
    else
        D(end + 1) = AD(j); %#ok<AGROW>
        keys{end + 1} = want{i}; %#ok<AGROW>
    end
end
end

function o = kd3_a8_seed(sim, S3)
% A8 per seed: the A3 unit (every caustic record of the exact centre lines with
% t <= FOLD_CYCLES) and A3's own "inside" (kd3_a3_hit) for four definitions. Per band,
% window (a < t <= b) and S group (S3.A8_CUTS: S <= c1, c1 < S <= c2, ..., S > c_end):
% n_all = caustic records, n_hit = those inside a branch.
[D, keys, miss] = kd3_defs_by_key(S3, {'band_thr20_w4', 'line_thr20_w4', 'band_thr15_w4', 'band_thr30_w4'});
cs = kd3_caustics(sim, sim.Cf);
cuts = S3.A8_CUTS;  nG = numel(cuts) + 1;
g = kd3_searchsorted(log(cuts(:)), cs.lnS, 'left') + 1;      % S <= cuts(1) -> 1, ..., S > cuts(end) -> nG
W = S3.A8_WINDOWS;  nW = size(W, 1);
o = struct('keys', {keys}, 'missing', {miss}, 'cuts', cuts, 'W', W, 'n_all', zeros(3, nW, nG), ...
           'n_hit', zeros(numel(D), 3, nW, nG));
sel = cell(3, nW);
for k = 1:3
    for j = 1:nW
        sel{k, j} = cs.band == k & cs.t > W(j, 1) & cs.t <= W(j, 2);
        o.n_all(k, j, :) = reshape(accumarray(g(sel{k, j}), 1, [nG 1]), 1, 1, nG);
    end
end
for di = 1:numel(D)
    hit = double(kd3_a3_hit(sim, S3, D(di), cs));
    for k = 1:3
        for j = 1:nW
            o.n_hit(di, k, j, :) = reshape(accumarray(g(sel{k, j}), hit(sel{k, j}), [nG 1]), 1, 1, 1, nG);
        end
    end
end
end

function o = kd3_a9_seed(sim, S3)
% A9 per seed, for six definitions and every window of S3.A9_WINDOWS (a < t <= b): counts
% and hits per ln S bin (edges 0:0.5:10, as P7; bands pooled) and a fine histogram of every
% caustic's ln S (edges 0:0.05:14; above 14 counted in 'over').
[D, keys, miss] = kd3_defs_by_key(S3, {'band_thr15_w4', 'band_thr20_w4', 'band_thr30_w4', ...
                                       'line_thr20_w2', 'line_thr20_w4', 'line_thr20_w8'});
cs = kd3_caustics(sim, sim.Cf);
edges = 0:0.5:10;  nb = numel(edges) - 1;
i7 = kd3_digitize(edges, cs.lnS) - 1;
ok7 = i7 >= 0 & i7 < nb;
fe = 0:0.05:14;  nf = numel(fe) - 1;
fi = max(kd3_digitize(fe, cs.lnS) - 1, 0);
W = S3.A9_WINDOWS;  nW = size(W, 1);
o = struct('keys', {keys}, 'missing', {miss}, 'W', W, 'edges', edges, 'fedges', fe, 'n', zeros(nW, nb), ...
           'h', zeros(numel(D), nW, nb), 'fine', zeros(nW, nf), 'n_all', zeros(nW, 1), 'over', zeros(nW, 1));
sw = cell(1, nW);
for j = 1:nW
    sw{j} = cs.t > W(j, 1) & cs.t <= W(j, 2);
    s = sw{j} & ok7;
    o.n(j, :) = accumarray(i7(s) + 1, 1, [nb 1]).';
    s = sw{j} & fi < nf;
    o.fine(j, :) = accumarray(fi(s) + 1, 1, [nf 1]).';
    o.n_all(j) = nnz(sw{j});
    o.over(j) = nnz(sw{j} & fi >= nf);
end
for di = 1:numel(D)
    hit = double(kd3_a3_hit(sim, S3, D(di), cs));
    for j = 1:nW
        s = sw{j} & ok7;
        o.h(di, j, :) = reshape(accumarray(i7(s) + 1, hit(s), [nb 1]), 1, 1, nb);
    end
end
end

% ------------------------------------------------------------------------- A7 summary
function o = kd3_sum_a7(Pm, S3)
% A7 over the seeds: tables pooled; per source, threshold and set (all / single-origin):
% Kaplan-Meier medians and survival, long-lived chances and shares, stretch at birth, life
% against peak brightness. Spread: bootstrap over seeds (S3.N_BOOT resamples on stream
% mt19937ar seed 2, one resample shared by every quantity), or mean +- sd of per-seed values
% for the Spearman correlations.
ns = numel(Pm);  TH = S3.THRESHOLDS;  NS = S3.NSUB;  p1 = Pm{1};
o = struct('seeds', cellfun(@(p) p.seed, Pm), 'thr', TH, 'C', p1.C, 'Ce', p1.Ce, 'nsub', NS, ...
           'minlife', S3.MINLIFE, 'cohorts', S3.A7_COHORTS, 'long', S3.A7_LONG, ...
           'birth_window', S3.A7_BIRTH_WINDOW, 'peak_bins', S3.A7_PEAK_BINS, 'ages', (0:40 * NS) / NS, ...
           'n_boot', S3.N_BOOT);
rs = RandStream('mt19937ar', 'Seed', 2);
J = randi(rs, ns, ns, S3.N_BOOT);                   % one resample of the seeds per column
tb = cellfun(@(p) p.a7.band, Pm, 'UniformOutput', false);
o.tab_band = kd3_a7_pool(tb);
o.band = kd3_a7_stats(tb, o, J);
o.tab_line = [];  o.line = [];
if all(cellfun(@(p) ~isempty(p.a7.line), Pm))
    tl = cellfun(@(p) p.a7.line, Pm, 'UniformOutput', false);
    o.tab_line = kd3_a7_pool(tl);
    o.line = kd3_a7_stats(tl, o, J);
end
% for the consistency checks: rows per seed and threshold, alive at every mid-cycle
o.count = zeros(ns, numel(TH));  o.alive = zeros(ns, numel(TH), o.C);
for i = 1:ns
    t = tb{i};
    for ti = 1:numel(TH)
        m = abs(t.thr - TH(ti)) < 1e-9;
        a0 = t.t0(m);  a1 = t.t1(m);
        o.count(i, ti) = nnz(m);
        o.alive(i, ti, :) = reshape(arrayfun(@(c) nnz(a0 <= c + 0.5 & a1 >= c + 0.5), 0:o.C - 1), 1, 1, []);
    end
end
o.ref_nbr = cell2mat(cellfun(@(p) p.a7.ref_nbr(:).', Pm(:), 'UniformOutput', false));
lf = o.tab_band.life;
if ~isempty(o.tab_line), lf = [lf; o.tab_line.life]; end
o.n_rows = numel(lf);
o.n_short = nnz(lf < S3.MINLIFE - 1e-9);
end

function r = kd3_a7_pool(tabs)
% per-seed tables (cell) -> one table
f = kd3_a7_fields();
r = struct();
for i = 1:numel(f)
    c = cellfun(@(t) t.(f{i})(:), tabs(:), 'UniformOutput', false);
    r.(f{i}) = vertcat(c{:});
end
end

function r = kd3_a7_rows(t, m)
f = kd3_a7_fields();
r = struct();
for i = 1:numel(f), r.(f{i}) = t.(f{i})(m); end
end

function s = kd3_a7_stats(tabs, o, J)
% every A7 number of one source, per threshold, for all branches and single-origin ones
TH = o.thr;
s = struct('all', {cell(1, numel(TH))}, 'single', {cell(1, numel(TH))});
for ti = 1:numel(TH)
    for sub = {'all', 'single'}
        T = cell(size(tabs));
        for i = 1:numel(tabs)
            m = abs(tabs{i}.thr - TH(ti)) < 1e-9;
            if strcmp(sub{1}, 'single'), m = m & tabs{i}.n_origins == 1; end
            T{i} = kd3_a7_rows(tabs{i}, m);
        end
        s.(sub{1}){ti} = kd3_a7_set(T, o, J);
    end
end
end

function q = kd3_a7_set(T, o, J)
% (a)-(e) and (g) of one set of branches (T: per-seed tables), with 95% bootstrap intervals
% over seeds (J: one resample of the seeds per column; NaN replicates are left out)
ns = numel(T);  CO = o.cohorts;  nco = size(CO, 1);  Ls = o.long;  nL = numel(Ls);
nb = size(J, 2);  na = numel(o.ages);  npk = numel(o.peak_bins) - 1;
P = kd3_a7_pool(T);
q = struct('n', numel(P.life), 'n_seed', cellfun(@(t) numel(t.life), T));
q.n_coh = kd3_a7_counts(P, CO);
q.med = kd3_a7_medians(P, CO);                                 % (a) pooled
q.med_seed = NaN(ns, nco);
for i = 1:ns, q.med_seed(i, :) = kd3_a7_medians(T{i}, CO); end
q.surv = kd3_a7_surv(P, CO, o.ages);                           % (b)
[q.plong, q.sh_long, q.sh_elig, q.n_elig, q.n_long] = kd3_a7_long(P, CO, Ls, o.C);   % (c), (d)
q.plong_seed = NaN(ns, nL, nco);
for i = 1:ns, q.plong_seed(i, :, :) = reshape(kd3_a7_long(T{i}, CO, Ls, o.C), 1, nL, nco); end
[r, rin, nr] = kd3_a7_rho(P, CO, o.Ce);                        % (e)
q.rho = r;  q.rho_in = rin;  q.n_rho = nr;
q.rho_seed = NaN(1, ns);  q.rho_in_seed = q.rho_seed;  q.n_rho_seed = q.rho_seed;
for i = 1:ns
    [r, rin, nr] = kd3_a7_rho(T{i}, CO, o.Ce);
    q.rho_seed(i) = r;  q.rho_in_seed(i) = rin;  q.n_rho_seed(i) = nr;
end
[q.peak_med, q.peak_n] = kd3_a7_peak(P, o.peak_bins);         % (g)
bm = NaN(nb, nco);  bs = NaN(nb, nco, na);  bp = NaN(nb, nL, nco);  bl = bp;  bk = NaN(nb, npk);
for b = 1:nb
    Pb = kd3_a7_pool(T(J(:, b)));
    bm(b, :) = kd3_a7_medians(Pb, CO);
    bs(b, :, :) = reshape(kd3_a7_surv(Pb, CO, o.ages), 1, nco, na);
    [pl, shl] = kd3_a7_long(Pb, CO, Ls, o.C);
    bp(b, :, :) = reshape(pl, 1, nL, nco);
    bl(b, :, :) = reshape(shl, 1, nL, nco);
    bk(b, :) = kd3_a7_peak(Pb, o.peak_bins);
end
[q.med_lo, q.med_hi] = kd3_ci(bm);
q.surv_lo = NaN(nco, na);  q.surv_hi = q.surv_lo;
for c = 1:nco
    [lo, hi] = kd3_ci(reshape(bs(:, c, :), nb, na));
    q.surv_lo(c, :) = lo;  q.surv_hi(c, :) = hi;
end
[lo, hi] = kd3_ci(reshape(bp, nb, []));
q.plong_lo = reshape(lo, nL, nco);  q.plong_hi = reshape(hi, nL, nco);
[lo, hi] = kd3_ci(reshape(bl, nb, []));
q.sh_long_lo = reshape(lo, nL, nco);  q.sh_long_hi = reshape(hi, nL, nco);
[q.peak_lo, q.peak_hi] = kd3_ci(bk);
end

function [lo, hi] = kd3_ci(X)
% 2.5% and 97.5% of each column of X (bootstrap replicates in rows), NaN left out
nc = size(X, 2);  lo = NaN(1, nc);  hi = lo;
for j = 1:nc
    q = kd3_quantile(X(:, j), [0.025 0.975]);
    lo(j) = q(1);  hi(j) = q(2);
end
end

function coh = kd3_a7_cohort(born, CO)
% birth cohort of each branch: c when CO(c, 1) <= born < CO(c, 2), else 0
coh = zeros(size(born));
for c = 1:size(CO, 1), coh(born >= CO(c, 1) & born < CO(c, 2)) = c; end
end

function n = kd3_a7_counts(P, CO)
coh = kd3_a7_cohort(P.born, CO);
n = arrayfun(@(c) nnz(coh == c), 1:size(CO, 1));
end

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

function S = kd3_km(life, cens, ages)
% Kaplan-Meier survival on the age grid; NaN beyond the longest life seen and without data
S = NaN(1, numel(ages));
if isempty(life), return; end
[u, f] = kd3_km_core(life, cens);
k = kd3_searchsorted(u, ages, 'right');
S = ones(1, numel(ages));
S(k > 0) = f(k(k > 0));
S(ages > u(end) + 1e-9) = NaN;
end

function m = kd3_km_median(life, cens)
% Kaplan-Meier median: the first life at which survival is <= 1/2 (NaN if it never is)
m = NaN;
if isempty(life), return; end
[u, f] = kd3_km_core(life, cens);
j = find(f <= 0.5, 1);
if ~isempty(j), m = u(j); end
end

function m = kd3_a7_medians(P, CO)
coh = kd3_a7_cohort(P.born, CO);
m = NaN(1, size(CO, 1));
for c = 1:size(CO, 1)
    k = coh == c;
    m(c) = kd3_km_median(P.life(k), P.censored(k));
end
end

function S = kd3_a7_surv(P, CO, ages)
coh = kd3_a7_cohort(P.born, CO);
S = NaN(size(CO, 1), numel(ages));
for c = 1:size(CO, 1)
    k = coh == c;
    S(c, :) = kd3_km(P.life(k), P.censored(k), ages);
end
end

function [pl, shL, shE, nE, nLg] = kd3_a7_long(P, CO, Ls, C)
% For each cutoff L: eligible = born at t0 <= C - L (a life of L fits in the run); long =
% life >= L (a censored branch with life >= L counts). pl = P(long | cohort) among eligible;
% shL = share of the long-lived eligible branches born in each cohort; shE = share of all
% eligible branches born in each cohort (both over the branches that fall in a cohort).
nL = numel(Ls);  nco = size(CO, 1);
coh = kd3_a7_cohort(P.born, CO);
pl = NaN(nL, nco);  shL = pl;  shE = pl;  nE = zeros(nL, nco);  nLg = nE;
for li = 1:nL
    el = P.t0 <= C - Ls(li) + 1e-9;
    lg = el & P.life >= Ls(li) - 1e-9;
    for c = 1:nco
        nE(li, c) = nnz(el & coh == c);
        nLg(li, c) = nnz(lg & coh == c);
    end
    ok = nE(li, :) > 0;
    pl(li, ok) = nLg(li, ok) ./ nE(li, ok);
    if sum(nLg(li, :)) > 0, shL(li, :) = nLg(li, :) / sum(nLg(li, :)); end
    if sum(nE(li, :)) > 0, shE(li, :) = nE(li, :) / sum(nE(li, :)); end
end
end

function [r, rin, n] = kd3_a7_rho(P, CO, Ce)
% (e) Spearman of ln S at birth (median) against life: branches born at t0 <= Ce with a
% finite ln S at birth, not censored. rin: inside each cohort (3+ branches), then averaged
% over the cohorts weighted by their counts.
m = P.t0 <= Ce + 1e-9 & isfinite(P.lnS_birth_med) & ~P.censored;
x = P.lnS_birth_med(m);  y = P.life(m);  n = numel(x);
r = kd3_spearman(x, y);
coh = kd3_a7_cohort(P.born(m), CO);
num = 0;  den = 0;
for c = 1:size(CO, 1)
    k = coh == c;
    if nnz(k) < 3, continue; end
    rc = kd3_spearman(x(k), y(k));
    if isfinite(rc), num = num + nnz(k) * rc;  den = den + nnz(k); end
end
rin = NaN;
if den > 0, rin = num / den; end
end

function [med, n] = kd3_a7_peak(P, bins)
% (g) Kaplan-Meier median life per peak-brightness bin [bins(j), bins(j + 1))
nb = numel(bins) - 1;
med = NaN(1, nb);  n = zeros(1, nb);
for j = 1:nb
    k = P.peak >= bins(j) & P.peak < bins(j + 1);
    n(j) = nnz(k);
    med(j) = kd3_km_median(P.life(k), P.censored(k));
end
end

% ------------------------------------------------------------------------- A8, A9 summaries
function o = kd3_sum_a8(Pm, ~)
% A8 pooled over band x seed (the units); spread = sd over the units of each unit's own share
a = kd3_cat(Pm, @(p) p.a8);
ns = numel(a);  nd = numel(a(1).keys);  W = a(1).W;  nW = size(W, 1);  nG = numel(a(1).cuts) + 1;  nu = 3 * ns;
o = struct('keys', {a(1).keys}, 'missing', {a(1).missing}, 'cuts', a(1).cuts, 'W', W, 'Cf', Pm{1}.Cf, ...
           'seeds', cellfun(@(p) p.seed, Pm), 'units', nu);
NA = zeros(nu, nW, nG);  NH = zeros(nd, nu, nW, nG);
for i = 1:ns
    u = 3 * (i - 1) + (1:3);
    NA(u, :, :) = a(i).n_all;
    if nd > 0, NH(:, u, :, :) = a(i).n_hit; end
end
o.n_all = NA;  o.n_hit = NH;
ta = sum(NA, 1);
o.share_all = reshape(ta ./ sum(ta, 3), nW, nG);
o.share_all_u = NA ./ sum(NA, 3);
o.share_hit = NaN(nd, nW, nG);  o.share_hit_sd = o.share_hit;  o.enrich = o.share_hit;  o.enrich_sd = o.share_hit;
o.share_hit_u = NaN(nd, nu, nW, nG);
for d = 1:nd
    H = reshape(NH(d, :, :, :), nu, nW, nG);
    th = sum(H, 1);
    sh = reshape(th ./ sum(th, 3), nW, nG);
    su = H ./ sum(H, 3);
    o.share_hit(d, :, :) = reshape(sh, 1, nW, nG);
    o.enrich(d, :, :) = reshape(sh ./ o.share_all, 1, nW, nG);
    o.share_hit_u(d, :, :, :) = reshape(su, 1, nu, nW, nG);
    o.share_hit_sd(d, :, :) = reshape(std(su, 0, 1, 'omitnan'), 1, nW, nG);
    o.enrich_sd(d, :, :) = reshape(std(su ./ o.share_all_u, 0, 1, 'omitnan'), 1, nW, nG);
end
o.hit_total = zeros(ns, nd);
for i = 1:ns
    for d = 1:nd, o.hit_total(i, d) = sum(reshape(a(i).n_hit(d, :, :, :), [], 1)); end
end
o.ref_inside = cell2mat(cellfun(@(p) p.a8.ref_inside(:).', Pm(:), 'UniformOutput', false));
end

function o = kd3_sum_a9(Pm, S3)
% A9: seeds pooled; per definition and window the chance curve, kd3_halfway (P7_MIN applies)
% and its rank; the same on each seed's own curve (P7_MIN applied per seed too)
a = kd3_cat(Pm, @(p) p.a9);
ns = numel(a);  keys = a(1).keys;  nd = numel(keys);  W = a(1).W;  nW = size(W, 1);
edges = a(1).edges;  cen = 0.5 * (edges(1:end - 1) + edges(2:end));  nb = numel(cen);
o = struct('keys', {keys}, 'missing', {a(1).missing}, 'W', W, 'edges', edges, 'cen', cen, ...
           'fedges', a(1).fedges, 'seeds', cellfun(@(p) p.seed, Pm), 'p7_min', S3.P7_MIN);
N = cat(3, a.n);                                    % window x bin x seed
F = cat(3, a.fine);                                 % window x fine bin x seed
NA = cat(2, a.n_all);                               % window x seed
o.n = sum(N, 3);  o.n_all = sum(NA, 2).';  o.over = sum(cat(2, a.over), 2).';
o.p = NaN(nd, nW, nb);  o.halfway = NaN(nd, nW);  o.rank = o.halfway;
o.halfway_seed = NaN(nd, nW, ns);  o.rank_seed = o.halfway_seed;
for d = 1:nd
    for j = 1:nW
        Hh = zeros(1, nb);
        for i = 1:ns, Hh = Hh + reshape(a(i).h(d, j, :), 1, []); end
        cur = Hh ./ max(o.n(j, :), 1);
        cur(o.n(j, :) < S3.P7_MIN) = NaN;
        o.p(d, j, :) = reshape(cur, 1, 1, nb);
        why = kd3_a9_why(cur, cen);
        if ~isempty(why)
            fprintf('    A9 %s, cycles %g-%g: halfway S = NaN (%s)\n', keys{d}, W(j, 1), W(j, 2), why);
        end
        hs = kd3_halfway(cur, cen);
        o.halfway(d, j) = hs;
        o.rank(d, j) = kd3_a9_rank(sum(F(j, :, :), 3), o.fedges, o.n_all(j), hs);
        for i = 1:ns
            c1 = reshape(a(i).h(d, j, :), 1, []) ./ max(N(j, :, i), 1);
            c1(N(j, :, i) < S3.P7_MIN) = NaN;
            h1 = kd3_halfway(c1, cen);
            o.halfway_seed(d, j, i) = h1;
            o.rank_seed(d, j, i) = kd3_a9_rank(F(j, :, i), o.fedges, NA(j, i), h1);
        end
    end
end
end

function why = kd3_a9_why(cur, cen)
% why kd3_halfway gives NaN for this chance curve ('' when it has what it needs)
why = '';
if ~any(isfinite(cur(cen < 1))), why = 'no ln S bin below 1 with enough caustics'; end
if ~any(isfinite(cur(cen > 6 & cen < 9)))
    why = kd3_join(why, 'no floor data: no ln S bin between 6 and 9 with enough caustics');
end
end

function r = kd3_a9_rank(fine, fe, nall, hs)
% share of all caustics of the window with S <= hs, read from the cumulative fine histogram
% of ln S (edges fe) with linear interpolation inside the bin
r = NaN;
if ~isfinite(hs) || nall <= 0, return; end
x = log(hs);  fine = fine(:).';  dw = fe(2) - fe(1);
if x <= fe(1), r = 0; return; end
if x >= fe(end), r = sum(fine) / nall; return; end
b = min(max(floor((x - fe(1)) / dw) + 1, 1), numel(fine));
r = (sum(fine(1:b - 1)) + fine(b) * (x - fe(b)) / dw) / nall;
end

% ------------------------------------------------------------------------- A7-A9 checks
function K = kd3_checks_a7a9(K, R, S3, fromRuns)
% A7-A9 consistency rows (source 'A7-A9 consistency'). No physics numbers are known yet, so
% each row compares a new result with an existing one: 1 the A7 count with A5's, 2 alive at
% mid-cycle with A5's, 3 every life >= MINLIFE, 4 A8's hits with A3's inside totals, 5 A9's
% pooled window with A3's (P7) halfway S. fromRuns: the references come from the loaded
% stage3_results.mat and the run files hold the caustic records as single.
src = 'A7-A9 consistency';
if ~isfield(R, 'm'), return; end
sgl = '';
if fromRuns
    sgl = ['computed from the run files, which hold the caustic records as single: a record within ' ...
           'about 1e-4 px of a strip edge, or of a ln S bin edge, can move'];
end
md = fieldnames(R.m);
for mi = 1:numel(md)
    M = R.m.(md{mi});  tag = md{mi};
    if ~isfield(M, 'a7') || isempty(M.a7), continue; end
    a = M.a7;  TH = a.thr;  ns = numel(a.seeds);
    % 1: one A7 row per branch of br.full
    nd = '';  got = NaN;
    if isempty(a.ref_nbr) || any(isnan(a.ref_nbr(:))) || ~isequal(size(a.ref_nbr), size(a.count))
        nd = 'needs A5''s branch count per seed (kept by a full run of this version of the file)';
    else
        got = nnz(a.count ~= a.ref_nbr);
    end
    K = kd3_ck(K, ['A7-count-' tag], sprintf(['A7 thick-band branch count = A5''s a5.nbr, every seed and threshold; ' ...
               'got = (seed, threshold) pairs that differ, of %d'], numel(a.count)), 0, got, 0, 'abs', src, nd, '');
    % 2: alive at mid-cycle
    nd = '';  got = NaN;
    if ~isfield(M, 'a5') || isempty(M.a5) || ~isfield(M.a5, 'alive')
        nd = 'needs A5 results (stage3_results.mat of a full run)';
    else
        [ok5, i5] = ismember(a.seeds, M.a5.seeds);
        if ~all(ok5) || size(M.a5.alive, 2) ~= numel(TH) || size(M.a5.alive, 3) ~= size(a.alive, 3)
            nd = 'needs A5 results for the same seeds, thresholds and cycles';
        else
            got = nnz(any(M.a5.alive(i5, :, :) ~= a.alive, 3));
        end
    end
    K = kd3_ck(K, ['A7-alive-' tag], sprintf(['branches alive at mid-cycle from the A7 table (t0 <= N + 0.5 <= t1) = ' ...
               'A5''s a5.alive; got = (seed, threshold) pairs with any difference, of %d'], ns * numel(TH)), 0, got, 0, ...
               'abs', src, nd, '');
    % 3: lives
    K = kd3_ck(K, ['A7-minlife-' tag], sprintf('every A7 branch lives >= MINLIFE = %g cycles; got = rows shorter, of %d', ...
               S3.MINLIFE, a.n_rows), 0, a.n_short, 0, 'abs', src, '', '');
    % 4: A8 hits against A3's inside totals
    if isfield(M, 'a8') && ~isempty(M.a8)
        b = M.a8;  Wb = b.W;
        cover = ~isempty(Wb) && Wb(1, 1) <= 0 && Wb(end, 2) >= b.Cf - 1e-9 && ...
                all(abs(Wb(2:end, 1) - Wb(1:end - 1, 2)) < 1e-9);
        for d = 1:numel(b.keys)
            nd = '';
            if ~cover, nd = sprintf('needs S3.A8_WINDOWS to cover cycles 0-%g without gaps', b.Cf); end
            ex = NaN;
            if size(b.ref_inside, 2) >= d, ex = b.ref_inside(:, d); end
            if any(isnan(ex))
                nd = kd3_join(nd, 'needs A3''s inside total of every seed (A3 results for the same seeds)');
            end
            K = kd3_ck(K, sprintf('A8-hits-%s-%s', strrep(b.keys{d}, '_', '-'), tag), ...
                       sprintf(['A8 caustics inside a branch, summed over windows and S groups = A3''s inside total ' ...
                       '(%s, all seeds)'], kd3_keytext(b.keys{d})), sum(ex), sum(b.hit_total(:, d)), 0, 'abs', src, nd, sgl);
        end
    end
    % 5: A9 pooled window against A3's halfway S
    if isfield(M, 'a9') && ~isempty(M.a9)
        c = M.a9;
        A3 = [];
        if isfield(M, 'a3'), A3 = M.a3; end
        for d = 1:numel(c.keys)
            nd = '';  ex = NaN;
            dd = kd3_a3_key(A3, c.keys{d});
            if isempty(dd)
                nd = 'needs A3 results for this definition';
            elseif ~isequal(c.W(1, :), A3.W7(1, :))
                nd = 'needs S3.A9_WINDOWS(1, :) = S3.P7_WINDOWS(1, :)';
            elseif ~isequal(c.seeds(:), A3.seeds(:))
                nd = 'needs the same seeds as A3';
            else
                ex = dd.halfway(1);
                if isnan(ex), nd = 'A3''s halfway S is NaN here: nothing to compare'; end
            end
            K = kd3_ck(K, sprintf('A9-halfway-%s-%s', strrep(c.keys{d}, '_', '-'), tag), ...
                       sprintf('A9 halfway S, cycles %g-%g = A3''s (P7) halfway S (%s)', c.W(1, 1), c.W(1, 2), ...
                       kd3_keytext(c.keys{d})), ex, c.halfway(d, 1), 1e-9, 'abs', src, nd, sgl);
        end
    end
end
end

% ------------------------------------------------------------------------- A7-A9 figures
function [a, ti, why] = kd3_a7_get(M, thr)
% the A7 results and the index of threshold thr ([] = any), or why the figure cannot be drawn
a = [];  ti = [];  why = '';
if ~isfield(M, 'a7') || isempty(M.a7)
    why = 'no A7 results: a full run of this version of the file, or S3.EXTRA_FROM_RUNS = true';
    return;
end
a = M.a7;
if isempty(thr), return; end
ti = find(abs(a.thr - thr) < 1e-9, 1);
if isempty(ti), why = sprintf('needs %g in S3.THRESHOLDS', thr); end
end

function s = kd3_a7_sub(M, a, srcText, thr, extra)
s = sprintf('%s, %s, %s, brightness %s %g, %d cycles; censored = still alive at cycle %d. %s', kd3_mode_text(M), ...
            kd3_seeds_text(a.seeds), srcText, '\geq', thr, a.C, a.C, extra);
end

function s = kd3_a7_list(v, fmt)
s = strjoin(arrayfun(@(x) sprintf(fmt, x), v(:).', 'UniformOutput', false), ', ');
end

function lab = kd3_a7_coh_labels(CO)
lab = arrayfun(@(c) sprintf('%g-%g', CO(c, 1), CO(c, 2)), 1:size(CO, 1), 'UniformOutput', false);
end

function cols = kd3_a7_cols(n)
% birth cohorts are ordered: kd3_steps reversed, the earliest cohort darkest
cols = flipud(kd3_steps(n));
end

function L = kd3_a7_Lref(a)
% the long-lived cutoff of A7b-A7d: 10 cycles when S3.A7_LONG has it
L = a.long(ceil(numel(a.long) / 2));
if any(abs(a.long - 10) < 1e-9), L = 10; end
end

function h = kd3_a7_medbars(ax, x, q, col, spec, name, varargin)
% Kaplan-Meier medians per cohort with their 95% bootstrap interval
y = q.med(:).';  lo = q.med_lo(:).';  hi = q.med_hi(:).';
h = errorbar(ax, x(:).', y, y - lo, hi - y, spec, 'Color', col, 'MarkerFaceColor', col, 'LineWidth', 2.2, ...
             'MarkerSize', 6, varargin{:});
set(h, 'DisplayName', name);
end

function h = kd3_rect(ax, x0, x1, y0, y1, face, edge, lw)
% one bar (or bar segment) as a patch with explicit colours, not in the legend
h = patch('Parent', ax, 'XData', [x0 x1 x1 x0], 'YData', [y0 y0 y1 y1], 'FaceColor', face, 'EdgeColor', edge, ...
          'LineWidth', lw, 'HandleVisibility', 'off');
end

function h = kd3_proxy(ax, face, edge, lw, name)
% legend entry for patches drawn with kd3_rect
h = patch('Parent', ax, 'XData', NaN, 'YData', NaN, 'FaceColor', face, 'EdgeColor', edge, 'LineWidth', lw, ...
          'DisplayName', name);
end

function T = kd3_panel_A7a_life_vs_birth(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
[a, ti, why] = kd3_a7_get(M, 2);
if ~isempty(why), T = kd3_missing(ax, 'A7a', why);  return; end
q = a.band.all{ti};  CO = a.cohorts;  nco = size(CO, 1);  xm = mean(CO, 2).';
T = kd3_T(sprintf('Median life by birth cohort, thick band at brightness %s 2: %s cycles (cohorts %s)', '\geq', ...
          kd3_a7_list(q.med, '%.1f'), strjoin(kd3_a7_coh_labels(CO), ', ')), ...
          kd3_a7_sub(M, a, sprintf('thick band and single launched line, %d-px strips', kd3_main_width(S3)), 2, ...
          sprintf('Dots: branches (open = censored); lines: Kaplan-Meier median per cohort, bars: 95%% bootstrap over seeds.')));
if isempty(ax), return; end
t = a.tab_band;  m = abs(t.thr - 2) < 1e-9;
cb = kd3_srccol('band');
set(ax, 'YScale', 'log');
k = m & ~t.censored;
h = kd3_cloud(ax, t.t0(k), t.life(k), cb, 10);
set(h, 'DisplayName', sprintf('a branch of the thick band (%d), ended in the run', nnz(k)));
k = m & t.censored;
h = scatter(ax, t.t0(k), t.life(k), 16, 'MarkerEdgeColor', cb, 'MarkerFaceColor', 'none', 'LineWidth', 0.6);
set(h, 'DisplayName', sprintf('still alive at cycle %d (censored, %d)', a.C, nnz(k)));
kd3_a7_medbars(ax, xm, q, cb, '-o', 'median life, thick band');
nbr = nnz(m);
rows = [repmat({'branch', 'thick band'}, nbr, 1), num2cell([t.seed(m), t.band(m), t.t0(m), t.life(m), ...
        double(t.censored(m)), NaN(nbr, 5)])];
rows = [rows; [repmat({'cohort median', 'thick band'}, nco, 1), num2cell([NaN(nco, 5), CO, q.med(:), q.med_lo(:), q.med_hi(:)])]];
if ~isempty(a.line)
    ql = a.line.all{ti};
    kd3_a7_medbars(ax, xm + 0.4, ql, kd3_srccol('line'), '-s', 'median life, single launched line');
    rows = [rows; [repmat({'cohort median', 'single line'}, nco, 1), ...
            num2cell([NaN(nco, 5), CO, ql.med(:), ql.med_lo(:), ql.med_hi(:)])]];
end
xlim(ax, [0 a.C]);
xlabel(ax, 'birth: first moment t_0 (cycles)');  ylabel(ax, 'life t_1 - t_0 (cycles)');
kd3_legend(ax, 'northeast');
T.head = {'row', 'source', 'seed', 'band', 'birth t0', 'life', 'censored', 'cohort from', 'cohort to', ...
          'median life', '2.5%', '97.5%'};
T.rows = rows;
end

function T = kd3_panel_A7b_survival_by_cohort(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
[a, ti, why] = kd3_a7_get(M, 2);
if ~isempty(why), T = kd3_missing(ax, 'A7b', why);  return; end
q = a.band.all{ti};  qs = a.band.single{ti};  CO = a.cohorts;  nco = size(CO, 1);
lab = kd3_a7_coh_labels(CO);
L = kd3_a7_Lref(a);  j = find(abs(a.ages - L) < 1e-9, 1);
v = NaN(1, nco);
if ~isempty(j), v = 100 * q.surv(:, j).'; end
T = kd3_T(sprintf('Still alive %g cycles after birth: %s%% (birth cohorts %s)', L, kd3_a7_list(v, '%.0f'), ...
          strjoin(lab, ', ')), kd3_a7_sub(M, a, sprintf('thick band, %d-px strips', kd3_main_width(S3)), 2, ...
          sprintf(['Kaplan-Meier, given life %s %g (MINLIFE); bands: 95%% bootstrap over seeds; ' ...
          'a curve ends at the longest life seen in its cohort.'], '\geq', a.minlife)));
if isempty(ax), return; end
cols = kd3_a7_cols(nco);
rows = a.ages(:);  head = {'age (cycles)'};
for c = 1:nco
    kd3_spread(ax, a.ages, q.surv_lo(c, :), q.surv_hi(c, :), cols(c, :));
    kd3_plot(ax, a.ages, q.surv(c, :), '-', cols(c, :), sprintf('born %s (%d branches)', lab{c}, q.n_coh(c)), 2);
    kd3_plot(ax, a.ages, qs.surv(c, :), '--', cols(c, :), '', 1.4);
    rows = [rows, q.surv(c, :).', q.surv_lo(c, :).', q.surv_hi(c, :).', qs.surv(c, :).']; %#ok<AGROW>
    head = [head, {sprintf('born %s: survival', lab{c}), '2.5%', '97.5%', 'single-origin only'}]; %#ok<AGROW>
end
kd3_plot(ax, NaN, NaN, '--', C.ink2, 'dashed: single-origin branches only', 1.4);
xlim(ax, [0 a.ages(end)]);  ylim(ax, [0 1.02]);
xlabel(ax, 'age (cycles since birth)');  ylabel(ax, 'fraction still alive');
kd3_legend(ax, 'northeast');
T.head = head;  T.rows = rows;
end

function T = kd3_panel_A7c_long_chance_by_cohort(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
[a, ti, why] = kd3_a7_get(M, 2);
if ~isempty(why), T = kd3_missing(ax, 'A7c', why);  return; end
q = a.band.all{ti};  CO = a.cohorts;  nco = size(CO, 1);  Ls = a.long;  nL = numel(Ls);
L = kd3_a7_Lref(a);  il = find(abs(Ls - L) < 1e-9, 1);
lab = kd3_a7_coh_labels(CO);
T = kd3_T(sprintf('Chance to live %g+ cycles by birth cohort (%s): %s%%', L, strjoin(lab, ', '), ...
          kd3_a7_list(100 * q.plong(il, :), '%.0f')), kd3_a7_sub(M, a, sprintf('thick band, %d-px strips', ...
          kd3_main_width(S3)), 2, sprintf(['Eligible: born at t_0 %s %d - L, so a life of L fits in the run; ' ...
          'bars: 95%% bootstrap over seeds; dashed, open: single launched line.'], '\leq', a.C)));
if isempty(ax), return; end
cols = kd3_steps(nL);  x = 1:nco;
head = {'cohort from', 'cohort to'};  rows = CO;
for li = 1:nL
    y = 100 * q.plong(li, :);  lo = 100 * q.plong_lo(li, :);  hi = 100 * q.plong_hi(li, :);
    h = errorbar(ax, x, y, y - lo, hi - y, '-o', 'Color', cols(li, :), 'MarkerFaceColor', cols(li, :), ...
                 'LineWidth', 2, 'MarkerSize', 6);
    set(h, 'DisplayName', sprintf('life %s %g cycles', '\geq', Ls(li)));
    head = [head, {sprintf('P(life >= %g) %%', Ls(li)), '2.5%', '97.5%', 'eligible branches'}]; %#ok<AGROW>
    rows = [rows, y(:), lo(:), hi(:), q.n_elig(li, :).']; %#ok<AGROW>
    if ~isempty(a.line)
        yl = 100 * a.line.all{ti}.plong(li, :);
        kd3_plot(ax, x + 0.08, yl, '--s', cols(li, :), '', 1.4, 'MarkerSize', 5, 'MarkerFaceColor', [1 1 1]);
        head = [head, {sprintf('single line: P(life >= %g) %%', Ls(li))}]; %#ok<AGROW>
        rows = [rows, yl(:)]; %#ok<AGROW>
    end
end
if ~isempty(a.line)
    kd3_plot(ax, NaN, NaN, '--s', C.ink2, 'dashed, open: single launched line', 1.4, 'MarkerFaceColor', [1 1 1]);
end
set(ax, 'XTick', x, 'XTickLabel', cellfun(@(s) ['born ' s], lab, 'UniformOutput', false));
xlim(ax, [0.5 nco + 0.5]);  ylim(ax, [0 100]);
xlabel(ax, 'birth cohort (a \leq floor(t_0) < b)');  ylabel(ax, '% of eligible branches living that long');
kd3_legend(ax, 'northeast');
T.head = head;  T.rows = rows;
end

function T = kd3_panel_A7d_long_share_by_cohort(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
[a, ti, why] = kd3_a7_get(M, 2);
if ~isempty(why), T = kd3_missing(ax, 'A7d', why);  return; end
q = a.band.all{ti};  CO = a.cohorts;  nco = size(CO, 1);
L = kd3_a7_Lref(a);  il = find(abs(a.long - L) < 1e-9, 1);
lab = kd3_a7_coh_labels(CO);
sl = 100 * q.sh_long(il, :);  se = 100 * q.sh_elig(il, :);
lo = 100 * q.sh_long_lo(il, :);  hi = 100 * q.sh_long_hi(il, :);
T = kd3_T(sprintf('Of the branches living %g+ cycles, %.0f%% were born in cycles %s, where %.0f%% of all eligible branches were born', ...
          L, sl(1), lab{1}, se(1)), kd3_a7_sub(M, a, sprintf('thick band, %d-px strips', kd3_main_width(S3)), 2, ...
          sprintf(['Eligible: born at t_0 %s %g; filled: share of the long-lived, open: share of all eligible ' ...
          '(both over the cohorts shown); bars: 95%% bootstrap over seeds.'], '\leq', a.C - L)));
if isempty(ax), return; end
cols = kd3_a7_cols(nco);  w = 0.34;
for c = 1:nco
    if isfinite(sl(c)), kd3_rect(ax, c - w - 0.02, c - 0.02, 0, sl(c), cols(c, :), cols(c, :), 0.5); end
    if isfinite(se(c)), kd3_rect(ax, c + 0.02, c + w + 0.02, 0, se(c), [1 1 1], cols(c, :), 1.5); end
end
errorbar(ax, (1:nco) - w / 2 - 0.02, sl, sl - lo, hi - sl, 'LineStyle', 'none', 'Color', C.ink, 'LineWidth', 1.1, ...
         'HandleVisibility', 'off');
kd3_proxy(ax, C.ink2, C.ink2, 0.5, sprintf('filled: share of the branches living %s %g cycles', '\geq', L));
kd3_proxy(ax, [1 1 1], C.ink2, 1.5, 'open: share of all eligible branches');
set(ax, 'XTick', 1:nco, 'XTickLabel', cellfun(@(s) ['born ' s], lab, 'UniformOutput', false));
xlim(ax, [0.4 nco + 0.6]);
top = max([sl, se, hi, 1], [], 'omitnan');
ylim(ax, [0 1.15 * top]);
xlabel(ax, 'birth cohort (a \leq floor(t_0) < b)');  ylabel(ax, '% of the branches');
kd3_legend(ax, 'northeast');
T.head = {'cohort from', 'cohort to', 'share of long-lived %', '2.5%', '97.5%', 'share of eligible %', ...
          'long-lived branches', 'eligible branches'};
T.rows = [CO, sl(:), lo(:), hi(:), se(:), q.n_long(il, :).', q.n_elig(il, :).'];
end

function T = kd3_panel_A7e_life_vs_birth_stretch(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
[a, ti, why] = kd3_a7_get(M, 2);
if ~isempty(why), T = kd3_missing(ax, 'A7e', why);  return; end
q = a.band.all{ti};  CO = a.cohorts;  nco = size(CO, 1);
[m1, s1] = kd3_mean_sd(q.rho_seed);  [m2, s2] = kd3_mean_sd(q.rho_in_seed);
T = kd3_T(sprintf('Stretch at birth and life: Spearman %.2f %s %.2f overall, %.2f %s %.2f within birth cohorts', ...
          m1, '\pm', s1, m2, '\pm', s2), kd3_a7_sub(M, a, sprintf('thick band, %d-px strips', kd3_main_width(S3)), 2, ...
          sprintf(['Branches born by cycle %d that ended in the run; ln S at birth = median over the centre line''s ' ...
          'caustics in the branch within %g cycles of t_0; mean %s sd over seeds.'], a.Ce, a.birth_window, '\pm')));
if isempty(ax), return; end
t = a.tab_band;
m = abs(t.thr - 2) < 1e-9 & t.t0 <= a.Ce + 1e-9 & isfinite(t.lnS_birth_med) & ~t.censored;
coh = kd3_a7_cohort(t.born, CO);
cols = kd3_a7_cols(nco);  lab = kd3_a7_coh_labels(CO);
set(ax, 'YScale', 'log');
for c = 1:nco
    k = m & coh == c;
    if ~any(k), continue; end
    h = kd3_cloud(ax, t.lnS_birth_med(k), t.life(k), cols(c, :), 14);
    set(h, 'DisplayName', sprintf('born %s (%d branches)', lab{c}, nnz(k)));
end
x = t.lnS_birth_med(m);  y = t.life(m);
rows = zeros(0, 4);
if ~isempty(x)
    e = floor(2 * min(x)) / 2:0.5:(floor(2 * max(x)) / 2 + 0.5);
    for j = 1:numel(e) - 1
        k = x >= e(j) & x < e(j + 1);
        if nnz(k) >= 5, rows(end + 1, :) = [e(j), e(j + 1), nnz(k), median(y(k))]; end %#ok<AGROW>
    end
end
if ~isempty(rows)
    kd3_plot(ax, (rows(:, 1) + rows(:, 2)) / 2, rows(:, 4), '-o', C.ink, ...
             'median life in 0.5-wide ln S bins (5 branches or more)', 2.2, 'MarkerSize', 5);
end
xlabel(ax, 'ln S at birth');  ylabel(ax, 'life (cycles)');
kd3_legend(ax, 'northeast');
T.head = {'ln S from', 'ln S to', 'branches', 'median life'};
T.rows = rows;
end

function T = kd3_panel_A7f_by_threshold(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
[a, ~, why] = kd3_a7_get(M, []);
if ~isempty(why), T = kd3_missing(ax, 'A7f', why);  return; end
TH = a.thr;  CO = a.cohorts;  nco = size(CO, 1);  lab = kd3_a7_coh_labels(CO);
v = cellfun(@(q) q.med(1), a.band.all);
T = kd3_T(sprintf('Median life of branches born in cycles %s: %s cycles at brightness %s', lab{1}, ...
          kd3_a7_list(v, '%.1f'), kd3_a7_list(TH, '%g')), ...
          sprintf(['%s, %s, thick band, %d-px strips, %d cycles; Kaplan-Meier median per birth cohort; ' ...
          'bars: 95%% bootstrap over seeds; censored = still alive at cycle %d.'], kd3_mode_text(M), ...
          kd3_seeds_text(a.seeds), kd3_main_width(S3), a.C, a.C));
if isempty(ax), return; end
set(ax, 'YScale', 'log');
off = linspace(-0.15, 0.15, numel(TH));
head = {'cohort from', 'cohort to'};  rows = CO;
for ti = 1:numel(TH)
    q = a.band.all{ti};
    kd3_a7_medbars(ax, (1:nco) + off(ti), q, C.thr(min(ti, 3), :), '-o', sprintf('brightness %s %g', '\geq', TH(ti)));
    head = [head, {sprintf('median life, brightness >= %g', TH(ti)), '2.5%', '97.5%'}]; %#ok<AGROW>
    rows = [rows, q.med(:), q.med_lo(:), q.med_hi(:)]; %#ok<AGROW>
end
set(ax, 'XTick', 1:nco, 'XTickLabel', cellfun(@(s) ['born ' s], lab, 'UniformOutput', false));
xlim(ax, [0.5 nco + 0.5]);
xlabel(ax, 'birth cohort (a \leq floor(t_0) < b)');  ylabel(ax, 'median life (cycles)');
kd3_legend(ax, 'northeast');
T.head = head;  T.rows = rows;
end

function T = kd3_panel_A7g_merging_check(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
[a, ti, why] = kd3_a7_get(M, 2);
if ~isempty(why), T = kd3_missing(ax, 'A7g', why);  return; end
q = a.band.all{ti};  qs = a.band.single{ti};  CO = a.cohorts;  nco = size(CO, 1);
lab = kd3_a7_coh_labels(CO);
t = a.tab_band;  m = abs(t.thr - 2) < 1e-9;
coh = kd3_a7_cohort(t.born, CO);
multi = NaN(1, nco);  nb = zeros(1, nco);
for c = 1:nco
    k = m & coh == c;  nb(c) = nnz(k);
    if nb(c) > 0, multi(c) = 100 * nnz(k & t.n_origins > 1) / nb(c); end
end
T = kd3_T(sprintf(['Born in cycles %s: %.0f%% of branches have more than one origin; median life %.1f (all) ' ...
          'vs %.1f (single-origin) cycles'], lab{1}, multi(1), q.med(1), qs.med(1)), ...
          kd3_a7_sub(M, a, sprintf('thick band, %d-px strips', kd3_main_width(S3)), 2, ...
          sprintf(['Origin: a run of strips at one moment touching no strip of the same branch the moment before; ' ...
          'label above a cohort: %% with more than one; bars: 95%% bootstrap over seeds.'])));
if isempty(ax), return; end
cb = kd3_srccol('band');
set(ax, 'YScale', 'log');
kd3_a7_medbars(ax, 1:nco, q, cb, '-o', 'median life, all branches');
kd3_a7_medbars(ax, (1:nco) + 0.1, qs, cb, '--s', 'median life, single-origin branches', 'MarkerFaceColor', [1 1 1]);
for c = 1:nco
    yt = max([q.med(c), q.med_hi(c), qs.med(c), qs.med_hi(c)], [], 'omitnan');
    if isfinite(yt) && isfinite(multi(c))
        text(ax, c, 1.3 * yt, sprintf('%.0f%% merged', multi(c)), 'HorizontalAlignment', 'center', ...
             'Color', C.ink2, 'FontSize', 9);
    end
end
set(ax, 'XTick', 1:nco, 'XTickLabel', cellfun(@(s) ['born ' s], lab, 'UniformOutput', false));
xlim(ax, [0.5 nco + 0.5]);
xlabel(ax, 'birth cohort (a \leq floor(t_0) < b)');  ylabel(ax, 'median life (cycles)');
kd3_legend(ax, 'southwest');
T.head = {'cohort from', 'cohort to', 'branches', 'more than one origin %', 'median life (all)', '2.5%', '97.5%', ...
          'single-origin branches', 'median life (single-origin)', '2.5%', '97.5%'};
T.rows = [CO, nb(:), multi(:), q.med(:), q.med_lo(:), q.med_hi(:), qs.n_coh(:), qs.med(:), qs.med_lo(:), qs.med_hi(:)];
end

function s = kd3_a7_binlab(lo, hi, tex)
if isinf(hi)
    if tex, s = sprintf('%s %g', '\geq', lo); else, s = sprintf('>= %g', lo); end
else
    s = sprintf('%g-%g', lo, hi);
end
end

function T = kd3_panel_A7h_life_vs_peak(ax, R, S3)
M = kd3_prim(R);
[a, ti, why] = kd3_a7_get(M, 1.5);
if ~isempty(why), T = kd3_missing(ax, 'A7h', why);  return; end
q = a.band.all{ti};  bins = a.peak_bins;  nb = numel(bins) - 1;
lab = arrayfun(@(j) kd3_a7_binlab(bins(j), bins(j + 1), true), 1:nb, 'UniformOutput', false);
txt = arrayfun(@(j) kd3_a7_binlab(bins(j), bins(j + 1), false), 1:nb, 'UniformOutput', false);
ok = find(isfinite(q.peak_med));
if isempty(ok)
    ttl = 'Median life by peak brightness: no bin with a median';
else
    ttl = sprintf('Median life by peak brightness: %.1f cycles (peak %s) to %.1f cycles (peak %s)', ...
                  q.peak_med(ok(1)), lab{ok(1)}, q.peak_med(ok(end)), lab{ok(end)});
end
T = kd3_T(ttl, kd3_a7_sub(M, a, sprintf('thick band, %d-px strips', kd3_main_width(S3)), 1.5, ...
          sprintf(['Peak = the largest brightness over the branch; Kaplan-Meier median per peak bin; ' ...
          'band: 95%% bootstrap over seeds.'])));
if isempty(ax), return; end
cb = kd3_srccol('band');  x = 1:nb;
kd3_spread(ax, x, q.peak_lo, q.peak_hi, cb);
kd3_plot(ax, x, q.peak_med, '-o', cb, 'median life, thick band (brightness \geq 1.5 branches)', 2.2, 'MarkerSize', 6);
set(ax, 'XTick', x, 'XTickLabel', lab);
xlim(ax, [0.5 nb + 0.5]);
xlabel(ax, 'peak brightness of the branch');  ylabel(ax, 'median life (cycles)');
kd3_legend(ax, 'northwest');
T.head = {'peak bin', 'branches', 'median life', '2.5%', '97.5%'};
T.rows = [txt(:), num2cell([q.peak_n(:), q.peak_med(:), q.peak_lo(:), q.peak_hi(:)])];
end

function [lab, txt] = kd3_a8_groups(cuts)
% S group names: TeX (figures) and plain (CSV)
n = numel(cuts) + 1;  lab = cell(1, n);  txt = lab;
for g = 1:n
    if g == 1
        lab{g} = sprintf('S %s %g', '\leq', cuts(1));  txt{g} = sprintf('S <= %g', cuts(1));
    elseif g == n
        lab{g} = sprintf('S > %g', cuts(end));  txt{g} = lab{g};
    else
        lab{g} = sprintf('%g < S %s %g', cuts(g - 1), '\leq', cuts(g));  txt{g} = sprintf('%g < S <= %g', cuts(g - 1), cuts(g));
    end
end
end

function cols = kd3_a8_cols(nG)
% S groups: S <= first cut #e6550d, then blues #9ecae1, #4292c6, #08519c (for 4 groups)
cols = [kd3_hex('#e6550d'); kd3_ramp({'#9ecae1', '#4292c6', '#08519c'}, nG - 1)];
end

function [col, spec, lab] = kd3_def_style(key, S3)
% colour, line style and name of a branch definition: thick band by threshold (C.thr,
% solid, circles), single line by strip width (C.width, dashed, squares; as P7b)
C = kd3_palette();
t = regexp(key, '^(band|line)_thr(\d+)_w(\d+)$', 'tokens', 'once');
thr = str2double(t{2}) / 10;  w = str2double(t{3});
if strcmp(t{1}, 'band')
    i = find(abs(S3.THRESHOLDS - thr) < 1e-9, 1);
    if isempty(i), i = 1; end
    col = C.thr(min(i, 3), :);  spec = '-o';
    lab = sprintf('thick band, brightness %s %g, %d-px strips', '\geq', thr, w);
else
    i = find(S3.WIDTHS == w, 1);
    if isempty(i), i = 1; end
    col = C.width(min(i, 3), :);  spec = '--s';
    lab = sprintf('single line, brightness %s %g, %d-px strips', '\geq', thr, w);
end
end

function [a, d, why] = kd3_a8_get(M, key)
a = [];  d = [];  why = '';
if ~isfield(M, 'a8') || isempty(M.a8)
    why = 'no A8 results: a full run of this version of the file, or S3.EXTRA_FROM_RUNS = true';
    return;
end
a = M.a8;
d = find(strcmp(a.keys, key), 1);
if isempty(d), why = sprintf('needs the branch definition %s (WIDTHS, THRESHOLDS, BAND_ROWS)', key); end
end

function s = kd3_a8_sub(M, a)
s = sprintf(['%s, %s (%d units: band %s seed); caustics of the three exact centre lines in window a < t %s b, ' ...
             'pooled over the units.'], kd3_mode_text(M), kd3_seeds_text(a.seeds), a.units, '\times', '\leq');
end

function T = kd3_a8_stack(ax, M, which, name)
% A8a / A8b: stacked shares of the S groups per window
C = kd3_palette();
[a, d, why] = kd3_a8_get(M, 'band_thr20_w4');
if ~isempty(why), T = kd3_missing(ax, name, why);  return; end
W = a.W;  nW = size(W, 1);  nG = numel(a.cuts) + 1;
[lab, txt] = kd3_a8_groups(a.cuts);
if strcmp(which, 'hit')
    sh = reshape(a.share_hit(d, :, :), nW, nG);
    nn = reshape(sum(sum(a.n_hit(d, :, :, :), 2), 4), 1, nW);
    what = sprintf('Caustics inside branches (thick band, brightness %s 2, 4-px strips)', '\geq');
else
    sh = a.share_all;
    nn = reshape(sum(sum(a.n_all, 1), 3), 1, nW);
    what = 'All caustics';
end
j1 = find(nn > 0, 1);  j2 = find(nn > 0, 1, 'last');
if isempty(j1)
    ttl = [what ': none in these windows'];
else
    ttl = sprintf('%s: %.0f%% have %s in cycles %g-%g, %.0f%% in cycles %g-%g', what, 100 * sh(j1, 1), lab{1}, ...
                  W(j1, 1), W(j1, 2), 100 * sh(j2, 1), W(j2, 1), W(j2, 2));
end
T = kd3_T(ttl, [kd3_a8_sub(M, a) ' Number above a bar: its caustics.']);
if isempty(ax), return; end
cols = kd3_a8_cols(nG);  w = 0.7;
for j = 1:nW
    y0 = 0;
    for g = 1:nG
        v = 100 * sh(j, g);
        if ~(v > 0), continue; end
        kd3_rect(ax, j - w / 2, j + w / 2, y0, y0 + v, cols(g, :), [1 1 1], 1);
        y0 = y0 + v;
    end
    text(ax, j, 101, kd3_big(nn(j)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
         'Color', C.ink2, 'FontSize', 8.5);
end
for g = 1:nG, kd3_proxy(ax, cols(g, :), [1 1 1], 1, lab{g}); end
set(ax, 'XTick', 1:nW, 'XTickLabel', arrayfun(@(j) sprintf('%g-%g', W(j, 1), W(j, 2)), 1:nW, 'UniformOutput', false));
xlim(ax, [0.4 nW + 0.6]);  ylim(ax, [0 112]);
xlabel(ax, 'cycle window');  ylabel(ax, '% of the caustics');
kd3_legend(ax, 'eastoutside');
T.head = [{'window from', 'window to', 'caustics'}, cellfun(@(s) [s ' %'], txt, 'UniformOutput', false)];
T.rows = [W, nn(:), 100 * sh];
end

function T = kd3_panel_A8a_branch_caustics_by_S(ax, R, ~)
T = kd3_a8_stack(ax, kd3_prim(R), 'hit', 'A8a');
end

function T = kd3_panel_A8b_all_caustics_by_S(ax, R, ~)
T = kd3_a8_stack(ax, kd3_prim(R), 'all', 'A8b');
end

function T = kd3_panel_A8c_enrichment(ax, R, ~)
C = kd3_palette();  M = kd3_prim(R);
[a, d, why] = kd3_a8_get(M, 'band_thr20_w4');
if ~isempty(why), T = kd3_missing(ax, 'A8c', why);  return; end
W = a.W;  nW = size(W, 1);  nG = numel(a.cuts) + 1;
[lab, txt] = kd3_a8_groups(a.cuts);
E = reshape(a.enrich(d, :, :), nW, nG);  Es = reshape(a.enrich_sd(d, :, :), nW, nG);
ok = find(isfinite(E(:, 1)));
if isempty(ok)
    ttl = sprintf('Enrichment of %s among branch caustics: no window with both', lab{1});
else
    ttl = sprintf('Enrichment of %s among branch caustics: %.2f in cycles %g-%g, %.2f in cycles %g-%g', lab{1}, ...
                  E(ok(1), 1), W(ok(1), 1), W(ok(1), 2), E(ok(end), 1), W(ok(end), 1), W(ok(end), 2));
end
T = kd3_T(ttl, [kd3_a8_sub(M, a) sprintf([' Thick band, brightness %s 2, 4-px strips; enrichment = share among ' ...
          'branch caustics / share among all; bars: sd over the units.'], '\geq')]);
if isempty(ax), return; end
cols = kd3_a8_cols(nG);  xm = mean(W, 2).';
off = linspace(-0.3, 0.3, nG);
kd3_hline(ax, [W(1, 1) W(end, 2)], 1, '--', C.ink, 1.2, 'no enrichment (1)');
for g = 1:nG
    kd3_ebar(ax, xm + off(g), E(:, g), Es(:, g), '-o', cols(g, :), lab{g}, 'MarkerSize', 5);
end
xlim(ax, [W(1, 1) W(end, 2)]);
xlabel(ax, 'cycle (window middle)');  ylabel(ax, 'enrichment among branch caustics');
kd3_legend(ax, 'northeast');
T.head = [{'window from', 'window to'}, reshape([cellfun(@(s) ['enrichment ' s], txt, 'UniformOutput', false); ...
          repmat({'sd over units'}, 1, nG)], 1, [])];
T.rows = [W, reshape(permute(cat(3, E, Es), [1 3 2]), nW, [])];
end

function T = kd3_panel_A8d_by_definition(ax, R, S3)
M = kd3_prim(R);
[a, ~, why] = kd3_a8_get(M, 'band_thr20_w4');
if isempty(a), T = kd3_missing(ax, 'A8d', why);  return; end
W = a.W;  nW = size(W, 1);  nd = numel(a.keys);
g10 = find(abs(a.cuts - 10) < 1e-9, 1);
if isempty(g10) || nd == 0, T = kd3_missing(ax, 'A8d', 'needs 10 in S3.A8_CUTS and at least one definition');  return; end
Y = NaN(nd, nW);  Ysd = Y;
for d = 1:nd
    Y(d, :) = 100 * sum(reshape(a.share_hit(d, :, 1:g10), nW, g10), 2).';
    su = reshape(sum(a.share_hit_u(d, :, :, 1:g10), 4), a.units, nW);
    Ysd(d, :) = 100 * std(su, 0, 1, 'omitnan');
end
j1 = find(any(isfinite(Y), 1), 1);
if isempty(j1), j1 = 1; end
T = kd3_T(sprintf('Branch caustics with S %s 10, cycles %g-%g: %s%% (%s)', '\leq', W(j1, 1), W(j1, 2), ...
          kd3_a7_list(Y(:, j1), '%.0f'), strjoin(cellfun(@kd3_keytext, a.keys, 'UniformOutput', false), '; ')), ...
          [kd3_a8_sub(M, a) ' Bars: sd over the units.']);
if isempty(ax), return; end
xm = mean(W, 2).';  off = linspace(-0.25, 0.25, nd);
for d = 1:nd
    [col, spec, lab] = kd3_def_style(a.keys{d}, S3);
    kd3_ebar(ax, xm + off(d), Y(d, :), Ysd(d, :), spec, col, lab, 'MarkerSize', 5);
end
xlim(ax, [W(1, 1) W(end, 2)]);  ylim(ax, [0 100]);
xlabel(ax, 'cycle (window middle)');  ylabel(ax, '% of branch caustics with S \leq 10');
kd3_legend(ax, 'southwest');
T.head = [{'window from', 'window to'}, reshape([cellfun(@kd3_keytext, a.keys, 'UniformOutput', false); ...
          repmat({'sd over units'}, 1, nd)], 1, [])];
T.rows = [W, reshape(permute(cat(3, Y.', Ysd.'), [1 3 2]), nW, [])];
end

function [a, why] = kd3_a9_get(M)
a = [];  why = '';
if ~isfield(M, 'a9') || isempty(M.a9) || isempty(M.a9.keys)
    why = 'no A9 results: a full run of this version of the file, or S3.EXTRA_FROM_RUNS = true';
    return;
end
a = M.a9;
end

function s = kd3_a9_sub(M, a)
s = sprintf(['%s, %s, the three exact centre lines; halfway S as in P7 (ln S bins of 0.5 with %d caustics or more, ' ...
             'pooled); open marker with dotted span: the pooled window %g-%g (= P7).'], kd3_mode_text(M), ...
             kd3_seeds_text(a.seeds), a.p7_min, a.W(1, 1), a.W(1, 2));
end

function T = kd3_panel_A9a_halfway_by_window(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
[a, why] = kd3_a9_get(M);
if ~isempty(why), T = kd3_missing(ax, 'A9a', why);  return; end
W = a.W;  nW = size(W, 1);  nd = numel(a.keys);  xm = mean(W, 2).';
jn = 2:nW;
d2 = find(strcmp(a.keys, 'band_thr20_w4'), 1);
if isempty(d2), d2 = 1; end
if isempty(jn)
    ttl = sprintf('Halfway S, %s: %.1f (cycles %g-%g)', kd3_keytext(a.keys{d2}), a.halfway(d2, 1), W(1, 1), W(1, 2));
else
    ttl = sprintf('Halfway S, %s: %.1f (cycles %g-%g) to %.1f (cycles %g-%g); %.1f pooled', kd3_keytext(a.keys{d2}), ...
                  a.halfway(d2, jn(1)), W(jn(1), 1), W(jn(1), 2), a.halfway(d2, jn(end)), W(jn(end), 1), ...
                  W(jn(end), 2), a.halfway(d2, 1));
end
T = kd3_T(ttl, kd3_a9_sub(M, a));
if isempty(ax), return; end
rows = {};
for d = 1:nd
    [col, spec, lab] = kd3_def_style(a.keys{d}, S3);
    if ~isempty(jn), kd3_plot(ax, xm(jn), a.halfway(d, jn), spec, col, lab, 2, 'MarkerSize', 5); end
    kd3_plot(ax, xm(1), a.halfway(d, 1), spec(end), col, '', 1.2, 'MarkerSize', 7, 'MarkerFaceColor', [1 1 1]);
    kd3_plot(ax, W(1, :), a.halfway(d, 1) * [1 1], ':', col, '', 1);
    for j = 1:nW
        rows(end + 1, :) = {kd3_keytext(a.keys{d}), W(j, 1), W(j, 2), a.halfway(d, j), 100 * a.rank(d, j), ...
                            nnz(isnan(a.halfway_seed(d, j, :)))}; %#ok<AGROW>
    end
end
kd3_plot(ax, NaN, NaN, 'o', C.ink2, sprintf('open marker, dotted span: cycles %g-%g pooled', W(1, 1), W(1, 2)), 1.2, ...
         'MarkerFaceColor', [1 1 1]);
xlim(ax, [min(W(:)) max(W(:))]);
xlabel(ax, 'cycle (window middle)');  ylabel(ax, 'halfway S');
kd3_legend(ax, 'northwest');
T.head = {'definition', 'window from', 'window to', 'halfway S', 'rank %', 'seeds without a halfway S'};
T.rows = rows;
end

function T = kd3_panel_A9b_rank_by_window(ax, R, S3)
C = kd3_palette();  M = kd3_prim(R);
[a, why] = kd3_a9_get(M);
if ~isempty(why), T = kd3_missing(ax, 'A9b', why);  return; end
W = a.W;  nW = size(W, 1);  nd = numel(a.keys);  ns = numel(a.seeds);  xm = mean(W, 2).';
jn = 2:nW;
if isempty(jn), jn = 1; end
v = 100 * a.rank(:, jn);
T = kd3_T(sprintf('Rank of the halfway S among all caustics of its window: %.0f%% to %.0f%% over windows and definitions', ...
          min(v(:)), max(v(:))), [kd3_a9_sub(M, a) ' Small dots: each seed''s own curve.']);
if isempty(ax), return; end
jit = linspace(-0.3, 0.3, max(ns, 1));
rows = {};
for d = 1:nd
    [col, spec, lab] = kd3_def_style(a.keys{d}, S3);
    for i = 1:ns
        kd3_plot(ax, xm(jn) + jit(i), 100 * reshape(a.rank_seed(d, jn, i), 1, []), spec(end), kd3_tint(col, 0.4), '', 1, ...
                 'MarkerSize', 3.5);
    end
    kd3_plot(ax, xm(jn), 100 * a.rank(d, jn), spec, col, lab, 2, 'MarkerSize', 5);
    if nW > 1
        kd3_plot(ax, xm(1), 100 * a.rank(d, 1), spec(end), col, '', 1.2, 'MarkerSize', 7, 'MarkerFaceColor', [1 1 1]);
        kd3_plot(ax, W(1, :), 100 * a.rank(d, 1) * [1 1], ':', col, '', 1);
    end
    for j = 1:nW
        rows(end + 1, :) = [{kd3_keytext(a.keys{d}), W(j, 1), W(j, 2), 100 * a.rank(d, j)}, ...
                            num2cell(100 * reshape(a.rank_seed(d, j, :), 1, []))]; %#ok<AGROW>
    end
end
kd3_plot(ax, NaN, NaN, 'o', C.ink2, sprintf('open marker, dotted span: cycles %g-%g pooled', W(1, 1), W(1, 2)), 1.2, ...
         'MarkerFaceColor', [1 1 1]);
xlim(ax, [min(W(:)) max(W(:))]);  ylim(ax, [0 100]);
xlabel(ax, 'cycle (window middle)');  ylabel(ax, '% of the window''s caustics with S \leq halfway S');
kd3_legend(ax, 'southwest');
T.head = [{'definition', 'window from', 'window to', 'rank % (pooled)'}, ...
          arrayfun(@(s) sprintf('rank %% seed %d', s), a.seeds, 'UniformOutput', false)];
T.rows = rows;
end

% ===================================================================== A10 (CLAUDE_CODE_A10_PROMPT.md)
% A10  algebraic or exponential stretching. Free flight alone has the stability matrix
%      [1 N*Tau; 0 1], whose stretch S_drift(N) = (sqrt(4 + (N*Tau)^2) + N*Tau) / 2 grows like N
%      (shear); a chaotic ray grows like e^(lambda N). Per ray and per medium: percentiles of
%      ln S, shares below m * S_drift, finite-time exponents, a per-ray class from the fitted slope
%      p of ln S against ln N (free flight: p ~ 1; exponential: p grows with N), fixed points of
%      the frozen kick (quenched, cosine), and P7's branch chance against u = ln S - ln S_drift(t)
%      (annealed, from the run files).
% Runs only with S3.A10_ONLY = true (kd3_main): ln S of the tracer rays from runs/<mode>_seed<k>.mat
% where a full run saved it (tr.lnS), otherwise from kd3_a10_tracers on the kicks kd3_simulate makes.

function S3 = kd3_a10_defaults(S3)
% the A10 settings, with these defaults when the settings block predates them
d = struct('A10_ONLY', false, 'A10_MODES', {{'annealed', 'quenched', 'cosine'}}, 'A10_SEEDS', 0:4, ...
           'A10_CYCLES', 60, 'A10_PCT', [1 5 10 25 50 75 90], 'A10_DRIFT_MULT', [1 2], ...
           'A10_HIST_N', [5 10 20 40 60], 'A10_FIT', [20 60], 'A10_RATE_WIN', [20 60], ...
           'A10_P_MAX', 2, 'A10_P_FLAT', 0.3, 'A10_BOUNDED_S', 4, 'A10_LAM_MIN', 0.02);
f = fieldnames(d);
for i = 1:numel(f)
    if ~isfield(S3, f{i}), S3.(f{i}) = d.(f{i}); end
end
end

function kd3_a10_validate(S3)
% A10 settings that would make the analysis meaningless stop the run here.
if ~iscell(S3.A10_MODES) || isempty(S3.A10_MODES)
    error('Stage 3: S3.A10_MODES must be a non-empty cell array, e.g. {''annealed'', ''quenched''}.');
end
for i = 1:numel(S3.A10_MODES)
    validatestring(S3.A10_MODES{i}, {'annealed', 'quenched', 'cosine'});
end
if isempty(S3.A10_SEEDS), error('Stage 3: S3.A10_SEEDS is empty.'); end
C = S3.A10_CYCLES;
for f = {'A10_FIT', 'A10_RATE_WIN'}
    w = S3.(f{1});
    if numel(w) ~= 2 || w(1) < 1 || w(2) > C || w(2) - w(1) < 2
        error('Stage 3: S3.%s must be [a b] with 1 <= a, b <= S3.A10_CYCLES (%d) and at least 3 cycles.', f{1}, C);
    end
end
if any(S3.A10_HIST_N < 1 | S3.A10_HIST_N > C)
    error('Stage 3: every S3.A10_HIST_N must lie in 1..S3.A10_CYCLES (%d).', C);
end
if any(S3.A10_DRIFT_MULT <= 0), error('Stage 3: S3.A10_DRIFT_MULT must be positive.'); end
if any(S3.A10_PCT <= 0 | S3.A10_PCT >= 100), error('Stage 3: S3.A10_PCT must lie between 0 and 100.'); end
if ~(S3.A10_P_MAX > S3.A10_P_FLAT), error('Stage 3: S3.A10_P_MAX must be larger than S3.A10_P_FLAT.'); end
end

function s = kd3_a10_sdrift(N, Tau)
% stretch of free flight over time N (cycles; any real N >= 0): largest singular value of [1 N*Tau; 0 1]
s = (sqrt(4 + (N * Tau).^2) + N * Tau) / 2;
end

% ------------------------------------------------------------------------- the A10-only path
function R = kd3_a10_only(S3)
% S3.A10_ONLY = true: for every mode in A10_MODES and seed in A10_SEEDS (cosine: the first seed),
% ln S of every tracer ray (loaded or simulated), A10 per seed, then per mode; add R.m.<mode>.a10
% to stage3_results.mat (or a minimal one), append the A10 checks, draw only the A10 figures.
% One (mode, seed) is in memory at a time.
S3 = kd3_a10_defaults(S3);
kd3_a10_validate(S3);
if ~isfolder(S3.FOLDER), mkdir(S3.FOLDER); end
ph = S3.PHYS;  C = S3.A10_CYCLES;
rd = fullfile(S3.FOLDER, 'runs');
rfile = fullfile(S3.FOLDER, 'stage3_results.mat');
fprintf('A10 (algebraic or exponential stretching): %s; seeds %s (cosine: seed %d only); %d cycles.\n', ...
        strjoin(S3.A10_MODES, ', '), mat2str(S3.A10_SEEDS), S3.A10_SEEDS(1), C);
% checks that need no run: zero kick and the classifier on made-up rays (exact and noisy)
Z = struct();
[Z.zero, Z.zero_n] = kd3_a10_zero_kick(S3, ph);
Z.sd3 = kd3_a10_sdrift(3, ph.Tau);
Nc = 20:60;
Z.cls = kd3_a10_classify([0.15 * Nc; log(kd3_a10_sdrift(Nc, ph.Tau)); 0.1 * sin(Nc)], Nc, S3);
Z.noise = kd3_a10_noise_check(S3);
Z.share = NaN(1, 2);  Z.share_how = '';
Z.share_why = 'needs annealed seed 0 in S3.A10_MODES and S3.A10_SEEDS';
Z.loader = NaN;  Z.loader_why = Z.share_why;
A = struct();
for mi = 1:numel(S3.A10_MODES)
    mode = S3.A10_MODES{mi};
    sd = S3.A10_SEEDS(:).';
    if strcmp(mode, 'cosine'), sd = sd(1); end          % the cosine kick does not depend on the seed
    PS = cell(1, numel(sd));
    for si = 1:numel(sd)
        seed = sd(si);
        t1 = tic;
        fn = fullfile(rd, sprintf('%s_seed%d.mat', mode, seed));
        fprintf('\n--- A10 %s, seed %d ---\n', mode, seed);
        [lnS, how, loaded] = kd3_a10_lnS(fn, mode, seed, S3, ph);
        fprintf('    ln S of %s rays, cycles 0-%d: %s\n', kd3_big(size(lnS, 1)), C, how);
        if strcmp(mode, 'annealed') && seed == 0
            if loaded
                Z.loader = kd3_a10_loader_check(lnS, S3, ph);
                Z.loader_why = '';
            else
                Z.loader_why = 'annealed seed 0 was simulated, not loaded from a run file';
            end
        end
        P = kd3_a10_seed(lnS, mode, seed, S3, ph);
        clear lnS
        P.how = how;  P.loaded = loaded;
        if strcmp(mode, 'annealed') && seed == 0
            Z.share_how = kd3_ternary(loaded, 'loaded tr.lnS', 'simulated');
            Z.share_why = '';
            if S3.TRACER_DX ~= 4, Z.share_why = 'needs S3.TRACER_DX = 4 (rays every 4 px)'; end
            ic = [11 21];  ok = ic <= numel(P.share2);       % cycles 10 and 20, when A10 ran that long
            Z.share(ok) = P.share2(ic(ok));
        end
        if strcmp(mode, 'annealed')
            P.f = kd3_a10_branch_seed(fn, S3, ph);
            if isempty(P.f.why)
                fprintf('    branch chance against u: %d caustic records (t <= %g)\n', P.f.n_caustics, P.f.Cf);
            else
                fprintf('    branch chance against u: not available (%s)\n', P.f.why);
            end
        end
        PS{si} = P;
        fprintf('    A10 %s seed %d: %.1f s\n', mode, seed, toc(t1));
    end
    A.(mode) = kd3_sum_a10(PS, S3);
end
% results file: the loaded one, or a minimal one
minimal = ~isfile(rfile);
if ~minimal
    L = load(rfile, 'R');  R = L.R;  clear L
    fprintf('\nA10 added to %s (results saved %s).\n', rfile, R.info.saved);
else
    s3 = S3;  s3.PHYS = rmfield(s3.PHYS, 'cf_x');
    R = struct('info', struct('S3', s3, 'saved', '', 'modes', {{}}), 'primary', '', 'm', struct());
    fprintf('\nA10: %s not found, so a minimal one holding only A10 is written.\n', rfile);
end
if ~isfield(R, 'm'), R.m = struct(); end
if ~isfield(R.info, 'modes'), R.info.modes = {}; end
for mi = 1:numel(S3.A10_MODES)
    mode = S3.A10_MODES{mi};
    if ~isfield(R.m, mode)
        R.m.(mode) = struct('mode', mode, 'seeds', A.(mode).seeds, 'C', A.(mode).C);
        R.info.modes{end + 1} = mode;
    end
    R.m.(mode).a10 = A.(mode);
end
if isempty(R.primary), R.primary = R.info.modes{1}; end
R.info.a10_checks_input = Z;
K = kd3_checks_empty();
if isfield(R, 'checks') && ~isempty(R.checks)
    K = R.checks(~strcmp({R.checks.source}, 'A10'));     % earlier A10 rows are replaced
end
R.checks = kd3_a10_checks(K, R, S3, Z);
R.info.saved_a10 = datestr(now, 'yyyy-mm-dd HH:MM'); %#ok<TNOW1,DATST>
if minimal, R.info.saved = R.info.saved_a10; end
save(rfile, 'R', '-v7.3');
d = dir(rfile);
fprintf('Results: %s (%.1f MB).\n', rfile, d.bytes / 2^20);
kd3_print_checks(R.checks);
kd3_write_checks(R.checks, fullfile(S3.FOLDER, 'checks_stage3.csv'));
kd3_a10_figures(R, S3);
if minimal
    fprintf('stage3_results.mat holds only A10; the A10 figures are drawn only by S3.A10_ONLY.\n');
end
end

function kk = kd3_a10_kicks(mode, seed, C, S3)
% the kicks of (mode, seed) exactly as kd3_simulate makes them (same s2_kicks call, same Ck with
% CYCLES = C, global stream saved and put back)
ph = S3.PHYS;
Ck = max([C, S3.KAPPA_KICKS, S3.P8.CYCLE]);
rs0 = rng;
kk = s2_kicks(mode, seed, Ck, ph.K, ph.cf_x, ph.K_STD, ph.Tau, ph.cols, ph.nJit);
rng(rs0);
end

function [lnS, how, loaded] = kd3_a10_lnS(fn, mode, seed, S3, ph)
% ln S of every tracer ray, cycles 0..A10_CYCLES (double, rays x cycles): tr.lnS of the run file
% when it has at least A10_CYCLES + 1 columns and the rays of this TRACER_DX, else simulated
C = S3.A10_CYCLES;
n = numel(0:S3.TRACER_DX:ph.rows - 1)^2;
loaded = false;
why = 'no run file';
if isfile(fn)
    v = whos('-file', fn);
    if any(strcmp({v.name}, 'tr'))
        L = load(fn, 'tr');
        if ~isfield(L.tr, 'lnS')
            why = 'the run file has no tr.lnS';
        elseif size(L.tr.lnS, 2) < C + 1
            why = sprintf('tr.lnS holds %d cycles, A10 needs %d', size(L.tr.lnS, 2) - 1, C);
        elseif size(L.tr.lnS, 1) ~= n
            why = sprintf('tr.lnS has %d rays, S3.TRACER_DX = %d gives %d', size(L.tr.lnS, 1), S3.TRACER_DX, n);
        else
            lnS = double(L.tr.lnS(:, 1:C + 1));
            how = sprintf('loaded tr.lnS from %s', fn);
            loaded = true;
            return;
        end
        clear L
    else
        why = 'the run file holds no tr';
    end
end
kk = kd3_a10_kicks(mode, seed, C, S3);
lnS = double(kd3_a10_tracers(kk, C, S3, ph));
how = sprintf('simulated (%s)', why);
end

function lnS = kd3_a10_tracers(kk, C, S3, ph, cls)
% Light tracer loop: the rays of kd3_tracers (every TRACER_DX px over the frame, x fastest),
% stability matrix = I at cycle 0, stepped with bandfig_map_step, S from kd3_sigma. Kept: ln S of
% every ray per cycle (column N + 1 = cycle N), class cls (default 'single'). Nothing else.
if nargin < 5 || isempty(cls), cls = 'single'; end
Rw = ph.cols;  Tau = ph.Tau;  row0 = ph.row0;
g0 = 0:S3.TRACER_DX:ph.rows - 1;
[Xg, Yg] = meshgrid(g0, g0);
s = struct('x', reshape(Xg.', [], 1), 'y', reshape(Yg.', [], 1));
n = numel(s.x);
s.a = ones(n, 1);  s.b = zeros(n, 1);  s.c = zeros(n, 1);  s.d = ones(n, 1);
lnS = zeros(n, C + 1, cls);
for N = 1:C
    s = bandfig_map_step(s, kk{N}, Rw, Tau, row0);
    lnS(:, N + 1) = log(kd3_sigma(s.a, s.b, s.c, s.d));
end
end

function [dmax, n] = kd3_a10_zero_kick(S3, ph)
% check 1: every kick zero for 10 cycles; max over rays and cycles of |S_N - S_drift(N)|
kk = repmat({zeros(ph.cols, 1)}, 1, 10);
lnS = kd3_a10_tracers(kk, 10, S3, ph, 'double');
n = size(lnS, 1);
dmax = max(max(abs(exp(lnS) - kd3_a10_sdrift(0:10, ph.Tau))));
end

function d = kd3_a10_loader_check(lnS, S3, ph)
% check 3: 20 cycles of annealed seed 0 simulated now against the loaded tr.lnS
C = min(20, size(lnS, 2) - 1);
kk = kd3_a10_kicks('annealed', 0, C, S3);
l2 = kd3_a10_tracers(kk, C, S3, ph);
d = max(max(abs(double(l2) - lnS(:, 1:C + 1))));
end

% ------------------------------------------------------------------------- A10 per seed
function P = kd3_a10_seed(lnS, mode, seed, S3, ph)
% A10 per (mode, seed). lnS: rays x (C + 1), column N + 1 = cycle N.
%   (a) percentiles of ln S per cycle (A10_PCT; numpy's linear rule, kd3_quantile) and the mean
%   (b) share with S_N <= m * S_drift(N) for every m in A10_DRIFT_MULT, and share with S_N <= 2
%   (c) finite-time exponents ln S_N / N at A10_HIST_N: counts on edges -0.05:0.005:0.40 (values
%       outside counted apart), and the median
%   (d) per-ray fits over A10_FIT: ln S = c1 + lambda N (rssE) and ln S = c2 + p ln N (rssA);
%       classes from p and lambda (kd3_a10_rule; rssE / rssA are kept, not used); class shares for
%       p_max = 1.5, 2, 3 and A10_P_MAX; for the first seed of A10_SEEDS (seed 0 by default) the
%       class and lambda, p, rssE, rssA of every ray
%   (e) quenched and cosine: fixed points of the frozen kick (kd3_a10_fixed_points)
lnS = double(lnS);
[n, C1] = size(lnS);  C = C1 - 1;  N = 0:C;
ld = log(kd3_a10_sdrift(N, ph.Tau));
P = struct('mode', mode, 'seed', seed, 'C', C, 'n', n, 'N', N, 'ld', ld, 'g0', 0:S3.TRACER_DX:ph.rows - 1);
% (a)
pc = S3.A10_PCT(:).' / 100;
P.pct = zeros(numel(pc), C1);
for j = 1:C1
    q = kd3_quantile(lnS(:, j), pc);
    P.pct(:, j) = q(:);
end
P.mean = mean(lnS, 1);
% (b)
mu = S3.A10_DRIFT_MULT(:).';
P.mult = mu;
P.share_drift = zeros(numel(mu), C1);
for i = 1:numel(mu)
    P.share_drift(i, :) = mean(lnS <= log(mu(i)) + ld, 1);
end
P.share2 = mean(lnS <= log(2), 1);
P.share_rm = kd3_a10_chance(kd3_a10_kicks(mode, seed, C, S3), log(mu(:)) + ld, S3, ph);   % the same by chance
% (c)
HN = S3.A10_HIST_N(:).';
edges = (-10:80) * 0.005;  nb = numel(edges) - 1;
P.hist_N = HN;  P.edges = edges;
P.hist = zeros(numel(HN), nb);  P.hist_out = zeros(numel(HN), 2);  P.med_ftle = NaN(1, numel(HN));
for i = 1:numel(HN)
    v = lnS(:, HN(i) + 1) / HN(i);
    k = kd3_digitize(edges, v) - 1;                    % bin k: edges(k + 1) <= v < edges(k + 2)
    ok = k >= 0 & k < nb;
    P.hist(i, :) = accumarray(k(ok) + 1, 1, [nb 1]).';
    P.hist_out(i, :) = [nnz(k < 0), nnz(k >= nb)];
    P.med_ftle(i) = median(v);
end
% (d)
Nf = S3.A10_FIT(1):S3.A10_FIT(2);
P.fit_win = S3.A10_FIT;
pm = unique([1.5 2 3 S3.A10_P_MAX]);
P.pmax = pm;
P.pmax_main = find(abs(pm - S3.A10_P_MAX) < 1e-12, 1);
[lam, pp, rE, rA, ym] = kd3_a10_fits(lnS(:, Nf + 1), Nf);
P.class_n = zeros(4, numel(pm));
for j = 1:numel(pm)
    c = kd3_a10_rule(lam, pp, ym, S3, pm(j));
    P.class_n(:, j) = accumarray(double(c), 1, [4 1]);
    if j == P.pmax_main, cm = c; end
end
P.class_share = P.class_n / n;
% at A10_P_MAX, per class: median fitted lambda, p, rssE, rssA and the share with rssE < rssA
P.class_lam_med = NaN(1, 4);  P.class_p_med = NaN(1, 4);
P.class_rssE_med = NaN(1, 4);  P.class_rssA_med = NaN(1, 4);  P.class_E_better = NaN(1, 4);
for k = 1:4
    m = cm == k;
    if any(m)
        P.class_lam_med(k) = median(lam(m));  P.class_p_med(k) = median(pp(m));
        P.class_rssE_med(k) = median(rE(m));  P.class_rssA_med(k) = median(rA(m));
        P.class_E_better(k) = mean(rE(m) < rA(m));
    end
end
P.E_better = mean(rE < rA);                     % all rays: the exponential fit has the smaller residual
P.map = [];  P.map_fit = [];
if seed == S3.A10_SEEDS(1)
    P.map = cm;
    P.map_fit = single([lam, pp, rE, rA]);      % per ray: lambda, p, rssE, rssA over A10_FIT
end
% (e)
P.fp = [];
if any(strcmp(mode, {'quenched', 'cosine'}))
    P.fp = kd3_a10_fixed_points(kd3_a10_frozen_kick(mode, seed, S3), ph);
end
end

function sh = kd3_a10_chance(kk, lc, S3, ph)
% Chance for part (b): products of independent random Jacobians whose slopes are drawn from every
% pixel of these kicks, so nothing remembers where a ray was. The model of P1 (kd3_tracers:
% RM_SAMPLES products, stream mt19937ar with RM_SEED), scored against cuts that move with N.
% lc: ln of the cut, one row per multiple, column N + 1 = cycle N. sh: the shares, same size.
% Annealed kicks are drawn anew every cycle, independent of where the rays are, so there the rays
% should agree with chance up to the finite kicks of a seed: a check. Quenched and cosine repeat one
% kick, so a difference there comes from the repetition.
Rw = ph.cols;  Tau = ph.Tau;  C = size(lc, 2) - 1;
sl = zeros(Rw * C, 1);
for i = 1:C, sl((i - 1) * Rw + (1:Rw)) = circshift(kk{i}, -1) - kk{i}; end
rsm = RandStream('mt19937ar', 'Seed', S3.RM_SEED);
M = S3.RM_SAMPLES;
a = ones(M, 1);  b = zeros(M, 1);  c = zeros(M, 1);  d = ones(M, 1);
sh = double(lc >= 0);                                  % cycle 0: S = 1; the other columns follow
for N = 1:C
    fs = sl(randi(rsm, numel(sl), M, 1));
    g = 1 + Tau * fs;
    a2 = g .* a + Tau * c;  b2 = g .* b + Tau * d;
    c = fs .* a + c;        d = fs .* b + d;
    a = a2;  b = b2;
    sh(:, N + 1) = mean(log(kd3_sigma(a, b, c, d)) <= lc(:, N + 1).', 1).';
end
end

function [lam, p, rssE, rssA, ymax] = kd3_a10_fits(Y, Ns)
% Least-squares fits of every row of Y (rays x cycles Ns) in closed form, no loop over rays:
% y = c1 + lam * N (residual sum rssE) and y = c2 + p * ln N (rssA); ymax = max y over Ns.
Ns = double(Ns(:).');
Yc = Y - mean(Y, 2);
syy = sum(Yc.^2, 2);
xe = Ns - mean(Ns);         sxxE = sum(xe.^2);
xa = log(Ns) - mean(log(Ns));  sxxA = sum(xa.^2);
sxyE = Yc * xe.';  sxyA = Yc * xa.';
lam = sxyE / sxxE;  p = sxyA / sxxA;
rssE = max(syy - sxyE.^2 / sxxE, 0);
rssA = max(syy - sxyA.^2 / sxxA, 0);
ymax = max(Y, [], 2);
end

function c = kd3_a10_rule(lam, p, ymax, S3, pmax)
% class of every ray from p (the fitted slope of ln S against ln N over A10_FIT; free flight has
% p ~ 1, exponential growth lambda N has p ~ lambda N) and lambda; the residuals are not used:
%   1 bounded           p < A10_P_FLAT and max ln S over the window < ln A10_BOUNDED_S
%   2 free-flight-like  A10_P_FLAT <= p <= pmax
%   3 exponential       p > pmax and lam > A10_LAM_MIN
%   4 unclear           everything else (p < A10_P_FLAT with large S; p > pmax with small lam; NaN)
% pmax: A10_P_MAX by default; other values give the sensitivity shares. The three sets are disjoint.
if nargin < 5 || isempty(pmax), pmax = S3.A10_P_MAX; end
c = 4 * ones(numel(lam), 1, 'int8');
ex = p > pmax & lam > S3.A10_LAM_MIN;
ff = p >= S3.A10_P_FLAT & p <= pmax;
bo = p < S3.A10_P_FLAT & ymax < log(S3.A10_BOUNDED_S);
c(ex) = 3;  c(ff) = 2;  c(bo) = 1;
end

function c = kd3_a10_classify(Y, Ns, S3, pmax)
% kd3_a10_fits then kd3_a10_rule (the classifier checks use it on made-up rays)
if nargin < 4, pmax = []; end
[lam, p, ~, ~, ym] = kd3_a10_fits(Y, Ns);
c = kd3_a10_rule(lam, p, ym, S3, pmax);
end

function sh = kd3_a10_noise_check(S3)
% check A10-classifier-noise: the classifier (A10_FIT, A10_P_FLAT, A10_P_MAX, A10_LAM_MIN,
% A10_BOUNDED_S) on two sets of 20,000 made-up rays over cycles 0..A10_FIT(2):
%   random walks  ln S_0 = 0, ln S_N = ln S_(N-1) + step, steps normal with mean 0.15 and
%                 variance 0.164                         -> sh(1) = share called exponential
%   free flight   ln S_N = ln(N/4 + 1) + 0.15 sin(1.3 N + phase), phase uniform in [0, 2 pi)
%                                                        -> sh(2) = share called free-flight-like
% Own stream (mt19937ar, seed 10); the global stream is untouched.
rs = RandStream('mt19937ar', 'Seed', 10);
nr = 20000;  Nmax = S3.A10_FIT(2);  Nf = S3.A10_FIT(1):S3.A10_FIT(2);  N = 0:Nmax;
Y = [zeros(nr, 1), cumsum(0.15 + sqrt(0.164) * randn(rs, nr, Nmax), 2)];
c = kd3_a10_classify(Y(:, Nf + 1), Nf, S3);
sh = [mean(c == 3), NaN];
phs = 2 * pi * rand(rs, nr, 1);
Y = log(N / 4 + 1) + 0.15 * sin(1.3 * N + phs);
c = kd3_a10_classify(Y(:, Nf + 1), Nf, S3);
sh(2) = mean(c == 2);
end

function dp = kd3_a10_frozen_kick(mode, seed, S3)
% the frozen kick kk{1} of a quenched or cosine run (the first draw after rng(seed), as s2_kicks)
ph = S3.PHYS;
rs0 = rng;
kk = s2_kicks(mode, seed, 1, ph.K, ph.cf_x, ph.K_STD, ph.Tau, ph.cols, ph.nJit);
rng(rs0);
dp = kk{1};
end

function F = kd3_a10_fixed_points(dp, ph)
% Fixed points at y = row0 of a kick that repeats every cycle: x* where dp crosses zero, by linear
% interpolation on the segment [i, i + 1) the map uses (0-based px; a crossing when dp(i) and
% dp(i + 1) have opposite signs, or dp(i) = 0 and dp(i + 1) ~= 0). a = dp(i + 1) - dp(i) is the
% kick slope there; |tr J| = |2 + Tau a| < 2, i.e. -4 < Tau a < 0, makes it elliptic, else
% hyperbolic. n_total counts the sign changes of dp round the frame separately (zeros dropped).
dp = double(dp(:));  Rw = numel(dp);
nx = [2:Rw 1].';
s = dp;  t = dp(nx);
k = find((s .* t < 0) | (s == 0 & t ~= 0));
a = t(k) - s(k);
x = (k - 1) - s(k) ./ a;
ta = ph.Tau * a;
ell = ta > -4 & ta < 0;
sg = sign(dp);  sg = sg(sg ~= 0);
nt = 0;
if numel(sg) > 1, nt = nnz(sg ~= sg([2:end 1])); end
F = struct('x', x, 'a', a, 'tau_a', ta, 'elliptic', ell, 'row0', ph.row0, ...
           'n_ell', nnz(ell), 'n_hyp', nnz(~ell), 'n_total', nt);
end

function f = kd3_a10_branch_seed(fn, S3, ph)
% A10(f) per annealed seed, from the run file when it holds A3's data (ex, br, tb or tm): every
% caustic record of the exact centre lines (t <= the run's Cf = FOLD_CYCLES), hit from kd3_a3_hit
% for band_thr20_w4 and line_thr20_w4, counts and hits per bin of u = ln S - ln S_drift(t)
% (edges -4:0.5:8) and of ln S (edges 0:0.5:10, as P7) in the windows a < t <= b of [12 18; 18 24].
W = [12 18; 18 24];  ue = -4:0.5:8;  le = 0:0.5:10;
nbu = numel(ue) - 1;  nbl = numel(le) - 1;  nW = size(W, 1);
f = struct('why', '', 'keys', {{}}, 'missing', {{}}, 'W', W, 'uedges', ue, 'ledges', le, 'Cf', NaN, ...
           'n_caustics', 0, 'nu', zeros(nW, nbu), 'nl', zeros(nW, nbl), 'hu', [], 'hl', []);
if ~isfile(fn), f.why = 'no run file'; return; end
v = whos('-file', fn);  v = {v.name};
if ~all(ismember({'ex', 'br', 'Cf', 'nsub'}, v)) || ~any(ismember({'tb', 'tm'}, v))
    f.why = 'the run file holds no A3 data (ex, br, tb / tm)';
    return;
end
[D, keys, miss] = kd3_defs_by_key(S3, {'band_thr20_w4', 'line_thr20_w4'});
f.keys = keys;  f.missing = miss;
if isempty(D), f.why = 'neither band_thr20_w4 nor line_thr20_w4 exists with these S3.THRESHOLDS / WIDTHS'; return; end
L = load(fn, 'ex', 'br', 'Cf', 'nsub');
sim = struct('Cf', double(L.Cf), 'nsub', double(L.nsub));
if sim.nsub ~= S3.NSUB || ~isequal(size(L.br.band), [numel(S3.THRESHOLDS) numel(S3.WIDTHS) 3])
    f.why = 'the run file was made with other S3.NSUB / THRESHOLDS / WIDTHS';
    return;
end
if any(strcmp(keys, 'line_thr20_w4')) && ~isfield(L.br, 'line')       % older run file: band definition only
    D = D(~strcmp(keys, 'line_thr20_w4'));  f.missing{end + 1} = 'line_thr20_w4';
    keys = keys(~strcmp(keys, 'line_thr20_w4'));  f.keys = keys;
    if isempty(D), f.why = 'the run file holds no branch maps for these definitions'; return; end
end
sim.br = kd3_br_double(L.br, sim.nsub);
sim.ex = L.ex;
for k = 1:numel(sim.ex), sim.ex(k).rec = double(sim.ex(k).rec); end
clear L
cs = kd3_caustics(sim, sim.Cf);
f.Cf = sim.Cf;  f.n_caustics = numel(cs.t);
u = cs.lnS - log(kd3_a10_sdrift(cs.t, ph.Tau));
iu = kd3_digitize(ue, u) - 1;      okU = iu >= 0 & iu < nbu;
il = kd3_digitize(le, cs.lnS) - 1; okL = il >= 0 & il < nbl;
sw = cell(1, nW);
for j = 1:nW
    sw{j} = cs.t > W(j, 1) & cs.t <= W(j, 2);
    f.nu(j, :) = accumarray(iu(sw{j} & okU) + 1, 1, [nbu 1]).';
    f.nl(j, :) = accumarray(il(sw{j} & okL) + 1, 1, [nbl 1]).';
end
f.hu = zeros(numel(D), nW, nbu);  f.hl = zeros(numel(D), nW, nbl);
for di = 1:numel(D)
    hit = double(kd3_a3_hit(sim, S3, D(di), cs));
    for j = 1:nW
        s = sw{j} & okU;
        f.hu(di, j, :) = reshape(accumarray(iu(s) + 1, hit(s), [nbu 1]), 1, 1, nbu);
        s = sw{j} & okL;
        f.hl(di, j, :) = reshape(accumarray(il(s) + 1, hit(s), [nbl 1]), 1, 1, nbl);
    end
end
end

% ------------------------------------------------------------------------- A10 per mode
function o = kd3_sum_a10(Ps, S3)
% A10 over the seeds of one mode. Spread is always over seeds (min-max for curves, sd for rates
% and class shares); cosine has one run and no spread.
ns = numel(Ps);  p1 = Ps{1};
o = struct('mode', p1.mode, 'seeds', cellfun(@(p) p.seed, Ps), 'C', p1.C, 'n', p1.n, 'N', p1.N, 'ld', p1.ld, ...
           'g0', p1.g0, 'pct', S3.A10_PCT(:).', 'one_run', ns == 1, ...
           'how', {cellfun(@(p) p.how, Ps, 'UniformOutput', false)}, 'loaded', cellfun(@(p) p.loaded, Ps), ...
           'fit_win', S3.A10_FIT, 'rate_win', S3.A10_RATE_WIN);
% (a) percentile curves of ln S: mean over seeds, min-max over seeds
PC = cellfun(@(p) p.pct, Ps, 'UniformOutput', false);  PC = cat(3, PC{:});
o.pct_mean = mean(PC, 3);  o.pct_lo = min(PC, [], 3);  o.pct_hi = max(PC, [], 3);
MN = cell2mat(cellfun(@(p) p.mean, Ps(:), 'UniformOutput', false));
o.mean_mean = mean(MN, 1);  o.mean_lo = min(MN, [], 1);  o.mean_hi = max(MN, [], 1);
im = find(o.pct == 50, 1);
if isempty(im), [~, im] = min(abs(o.pct - 50)); end
o.i_med = im;
Nf = S3.A10_FIT(1):S3.A10_FIT(2);
y = o.pct_mean(im, Nf + 1);
o.med_lam = kd3_slope(Nf, y);   o.med_lam_c = mean(y) - o.med_lam * mean(Nf);
o.med_p = kd3_slope(log(Nf), y);  o.med_p_c = mean(y) - o.med_p * mean(log(Nf));
% growth ratio of the median: [ln S(60) - ln S(30)] / [ln S(30) - ln S(15)]; 2 exponential, 1 algebraic
o.med_ratio = NaN;  o.med_ratio_seed = NaN(1, ns);
if o.C >= 60
    gr = @(y) (y(61) - y(31)) / (y(31) - y(16));
    o.med_ratio = gr(o.pct_mean(im, :));
    for i = 1:ns, o.med_ratio_seed(i) = gr(Ps{i}.pct(im, :)); end
end
% (b) shares and their decay rates (slope of ln share over A10_RATE_WIN, zeros skipped)
o.mult = p1.mult;
SD = cellfun(@(p) p.share_drift, Ps, 'UniformOutput', false);  SD = cat(3, SD{:});
o.share_drift_mean = mean(SD, 3);  o.share_drift_lo = min(SD, [], 3);  o.share_drift_hi = max(SD, [], 3);
S2 = cell2mat(cellfun(@(p) p.share2, Ps(:), 'UniformOutput', false));
o.share2_mean = mean(S2, 1);  o.share2_lo = min(S2, [], 1);  o.share2_hi = max(S2, [], 1);
Nr = S3.A10_RATE_WIN(1):S3.A10_RATE_WIN(2);
nm = numel(o.mult);
o.rate_drift = NaN(ns, nm);  o.rate2 = NaN(ns, 1);
for i = 1:ns
    for m = 1:nm, o.rate_drift(i, m) = kd3_decay(Nr, SD(m, Nr + 1, i)); end
    o.rate2(i) = kd3_decay(Nr, S2(i, Nr + 1));
end
o.rate_drift_m = NaN(1, nm);  o.rate_drift_sd = NaN(1, nm);
for m = 1:nm, [o.rate_drift_m(m), o.rate_drift_sd(m)] = kd3_mean_sd(o.rate_drift(:, m)); end
[o.rate2_m, o.rate2_sd] = kd3_mean_sd(o.rate2);
% (b) against chance (kd3_a10_chance). vs_rm: share / chance per cycle (mean share over mean chance;
% lo, hi: smallest and largest seed). win_rm: per seed, mean share / mean chance over A10_RATE_WIN
% (means first, so a cycle with a zero share still counts)
RM = cellfun(@(p) p.share_rm, Ps, 'UniformOutput', false);  RM = cat(3, RM{:});
o.share_rm_mean = mean(RM, 3);
q = SD ./ RM;  q(RM == 0) = NaN;
o.vs_rm = o.share_drift_mean ./ o.share_rm_mean;  o.vs_rm(o.share_rm_mean == 0) = NaN;
o.vs_rm_lo = min(q, [], 3);  o.vs_rm_hi = max(q, [], 3);
o.win_rm = reshape(mean(SD(:, Nr + 1, :), 2) ./ mean(RM(:, Nr + 1, :), 2), nm, ns).';
% (c) finite-time exponents: pooled counts as a density (per ray of all seeds, per unit lambda)
o.hist_N = p1.hist_N;  o.edges = p1.edges;
H = cellfun(@(p) p.hist, Ps, 'UniformOutput', false);  H = sum(cat(3, H{:}), 3);
HO = cellfun(@(p) p.hist_out, Ps, 'UniformOutput', false);  HO = sum(cat(3, HO{:}), 3);
o.dens = H / (ns * o.n * 0.005);
o.out_share = HO / (ns * o.n);
o.med_ftle = cell2mat(cellfun(@(p) p.med_ftle, Ps(:), 'UniformOutput', false));
o.med_ftle_m = mean(o.med_ftle, 1);  o.med_ftle_lo = min(o.med_ftle, [], 1);  o.med_ftle_hi = max(o.med_ftle, [], 1);
% (d) class shares: mean and sd over seeds, every p_max; fit summaries at A10_P_MAX (mean over seeds)
o.pmax = p1.pmax;  o.pmax_main = p1.pmax_main;
CS = cellfun(@(p) p.class_share, Ps, 'UniformOutput', false);  CS = cat(3, CS{:});
o.class_seed = CS;
o.class_m = mean(CS, 3);
if ns > 1, o.class_sd = std(CS, 0, 3); else, o.class_sd = NaN(size(o.class_m)); end
for f = {'class_lam_med', 'class_p_med', 'class_rssE_med', 'class_rssA_med', 'class_E_better'}
    o.(f{1}) = mean(cell2mat(cellfun(@(p) p.(f{1}), Ps(:), 'UniformOutput', false)), 1, 'omitnan');
end
o.E_better = cellfun(@(p) p.E_better, Ps);
o.map = [];  o.map_fit = [];  o.map_seed = NaN;
for i = 1:ns
    if ~isempty(Ps{i}.map), o.map = Ps{i}.map;  o.map_fit = Ps{i}.map_fit;  o.map_seed = Ps{i}.seed;  break; end
end
% (e) fixed points (quenched, cosine)
o.fp = cellfun(@(p) p.fp, Ps, 'UniformOutput', false);
o.n_ell = NaN(1, ns);  o.n_hyp = NaN(1, ns);  o.n_total = NaN(1, ns);
for i = 1:ns
    if ~isempty(Ps{i}.fp)
        o.n_ell(i) = Ps{i}.fp.n_ell;  o.n_hyp(i) = Ps{i}.fp.n_hyp;  o.n_total(i) = Ps{i}.fp.n_total;
    end
end
% (f) annealed: P7's chance against u, seeds pooled
o.f = [];
if strcmp(o.mode, 'annealed')
    o.f = kd3_a10_pool_f(Ps, S3);
end
end

function g = kd3_a10_pool_f(Ps, S3)
% A10(f) over the seeds whose run files hold A3's data: counts and hits pooled (bands and seeds,
% as P7), chance per bin where the pooled count reaches S3.P7_MIN, halfway u and halfway ln S
% per window from kd3_halfway (unchanged; P7 uses it). Its start and floor levels (ln S < 1,
% 6 < ln S < 9) are for ln S, so u is shifted by c0 = mean ln S_drift(t) over t = 12..24 first:
% half_u = ln(kd3_halfway(pu, ucen + c0)) - c0, half_ratio = e^half_u (S / S_drift at the halfway).
ok = cellfun(@(p) isfield(p, 'f') && isempty(p.f.why), Ps);
whys = unique(cellfun(@(p) p.f.why, Ps(~ok), 'UniformOutput', false));
g = struct('why', '', 'seeds', cellfun(@(p) p.seed, Ps(ok)), 'seeds_missing', cellfun(@(p) p.seed, Ps(~ok)), ...
           'why_missing', strjoin(whys(:).', '; '));
if ~any(ok)
    g.why = ['no annealed run file holds A3''s data: ' g.why_missing];
    return;
end
F = Ps(ok);  f1 = F{1}.f;
keys = f1.keys;
for i = 2:numel(F)
    if ~isequal(F{i}.f.keys, keys), error('Stage 3: A10(f): the run files have different branch definitions.'); end
end
g.keys = keys;  g.missing = f1.missing;  g.W = f1.W;  g.Cf = f1.Cf;
g.uedges = f1.uedges;  g.ledges = f1.ledges;
g.ucen = 0.5 * (g.uedges(1:end - 1) + g.uedges(2:end));
g.lcen = 0.5 * (g.ledges(1:end - 1) + g.ledges(2:end));
g.c0 = mean(log(kd3_a10_sdrift(12:24, S3.PHYS.Tau)));
g.nu = 0;  g.nl = 0;  g.hu = 0;  g.hl = 0;  g.n_caustics = 0;
for i = 1:numel(F)
    g.nu = g.nu + F{i}.f.nu;  g.nl = g.nl + F{i}.f.nl;
    g.hu = g.hu + F{i}.f.hu;  g.hl = g.hl + F{i}.f.hl;
    g.n_caustics = g.n_caustics + F{i}.f.n_caustics;
end
nd = numel(keys);  nW = size(g.W, 1);
g.pu = NaN(nd, nW, numel(g.ucen));  g.pl = NaN(nd, nW, numel(g.lcen));
g.half_u = NaN(nd, nW);  g.half_ratio = NaN(nd, nW);  g.half_S = NaN(nd, nW);  g.half_lnS = NaN(nd, nW);
for d = 1:nd
    for j = 1:nW
        pu = reshape(g.hu(d, j, :), 1, []) ./ max(g.nu(j, :), 1);  pu(g.nu(j, :) < S3.P7_MIN) = NaN;
        pl = reshape(g.hl(d, j, :), 1, []) ./ max(g.nl(j, :), 1);  pl(g.nl(j, :) < S3.P7_MIN) = NaN;
        g.pu(d, j, :) = reshape(pu, 1, 1, []);  g.pl(d, j, :) = reshape(pl, 1, 1, []);
        g.half_u(d, j) = log(kd3_halfway(pu, g.ucen + g.c0)) - g.c0;
        g.half_ratio(d, j) = exp(g.half_u(d, j));
        g.half_S(d, j) = kd3_halfway(pl, g.lcen);
        g.half_lnS(d, j) = log(g.half_S(d, j));
    end
end
end

% ------------------------------------------------------------------------- A10 checks
function K = kd3_a10_checks(K, R, S3, Z)
% the A10 rows (source 'A10'); never tuned to pass
src = 'A10';
K = kd3_ck(K, 'A10-zero-kick', sprintf(['every kick zero for 10 cycles: max over %s rays and cycles 0-10 of ' ...
           '|S_N - S_drift(N)|'], kd3_big(Z.zero_n)), 0, Z.zero, 1e-12, 'abs', src, '', '');
nd = kd3_ternary(abs(S3.PHYS.Tau - 0.5) > 1e-12, sprintf('needs Tau = 0.5 (this run: %g)', S3.PHYS.Tau), '');
K = kd3_ck(K, 'A10-drift3', 'free-flight stretch S_drift(3) at Tau = 0.5', 2, Z.sd3, 0, 'abs', src, nd, '');
ce = [10 0.08816; 20 0.01819];
for i = 1:2
    c = ce(i, 1);
    nd = Z.share_why;
    if isempty(nd) && S3.A10_CYCLES < c, nd = sprintf('needs S3.A10_CYCLES >= %d', c); end
    K = kd3_ck(K, sprintf('A10-share%d', c), sprintf(['A10 tracer rays (%s): share with S <= 2 at cycle %d, ' ...
               'annealed seed 0 (= CR-share%d)'], Z.share_how, c, c), ce(i, 2), Z.share(i), 1e-5, 'abs', src, nd, '');
end
K = kd3_ck(K, 'A10-loader', ['annealed seed 0: max |ln S difference| between the loaded tr.lnS and 20 cycles ' ...
           'simulated now with kd3_a10_tracers (single precision)'], 1e-4, Z.loader, [], 'le', src, Z.loader_why, '');
K = kd3_ck(K, 'A10-classifier', sprintf(['made-up rays y = 0.15 N, y = ln S_drift(N), y = 0.1 sin N, cycles 20-60, ' ...
           'p_max %g: classes 3 (exponential), 2 (free-flight-like), 1 (bounded)'], S3.A10_P_MAX), [3 2 1], ...
           double(Z.cls(:).'), [0 0 0], 'abs', src, '', '');
nt = '';
if ~isequal(S3.A10_FIT, [20 60]) || S3.A10_P_FLAT ~= 0.3 || S3.A10_P_MAX ~= 2 || S3.A10_LAM_MIN ~= 0.02 || S3.A10_BOUNDED_S ~= 4
    nt = 'the bounds 0.85 / 0.95 are for the default classifier (A10_FIT [20 60], P_FLAT 0.3, P_MAX 2, LAM_MIN 0.02, BOUNDED_S 4)';
end
K = kd3_ck(K, 'A10-classifier-noise', sprintf(['20,000 random walks (ln S_0 = 0, normal steps, mean 0.15, variance ' ...
           '0.164) and 20,000 rays ln(N/4 + 1) + 0.15 sin(1.3 N + random phase), cycles %d-%d: share of the walks ' ...
           'called exponential (>= 0.85) and of the second set called free-flight-like (>= 0.95); shares are <= 1, ' ...
           'so this is |share - 1| <= 0.15 / 0.05'], S3.A10_FIT(1), S3.A10_FIT(2)), [1 1], Z.noise, [0.15 0.05], ...
           'abs', src, '', nt);
for mo = {'quenched', 'cosine'}
    if ~isfield(R.m, mo{1}) || ~isfield(R.m.(mo{1}), 'a10'), continue; end
    a = R.m.(mo{1}).a10;
    ok = isfinite(a.n_total);
    bad = a.seeds(ok & (a.n_ell + a.n_hyp ~= a.n_total));
    if isempty(bad)
        nt = 'elliptic + hyperbolic = all sign changes in every seed';
    else
        nt = ['elliptic + hyperbolic DIFFERS from the sign changes in seeds ' mat2str(bad)];
    end
    K = kd3_ck(K, ['A10-fixed-points-' mo{1}], sprintf(['%s: zero crossings of the frozen kick at y = row0, ' ...
               'summed over %s: elliptic, hyperbolic, all sign changes'], mo{1}, kd3_seeds_text(a.seeds(ok))), ...
               [], [sum(a.n_ell(ok)), sum(a.n_hyp(ok)), sum(a.n_total(ok))], [], 'info', src, '', nt);
end
for mo = {'annealed', 'quenched', 'cosine'}
    if ~isfield(R.m, mo{1}) || ~isfield(R.m.(mo{1}), 'a10') || ~isfield(R.m.(mo{1}).a10, 'win_rm'), continue; end
    a = R.m.(mo{1}).a10;  v = a.win_rm(:, kd3_a10_one(a));
    K = kd3_ck(K, ['A10-chance-' mo{1}], sprintf(['%s: share of rays with S_N <= %g S_drift(N) over the same share for ' ...
               'independent random matrices, cycles %d-%d: mean, smallest and largest seed'], mo{1}, ...
               a.mult(kd3_a10_one(a)), a.rate_win(1), a.rate_win(2)), [], [mean(v), min(v), max(v)], [], 'info', src, '', ...
               kd3_ternary(strcmp(mo{1}, 'annealed'), 'near 1 is expected: a fresh kick every cycle has no memory', ...
                           'a value away from 1 comes from repeating the same kick'));
end
end

function j = kd3_a10_one(a)
% the row of the multiple 1 of S_drift (the first row when 1 is not in A10_DRIFT_MULT)
j = find(abs(a.mult - 1) < 1e-12, 1);
if isempty(j), j = 1; end
end

% ------------------------------------------------------------------------- A10 figures
function kd3_a10_figures(R, S3)
% Only the A10 figures, one panel per figure, with the loop of kd3_figures (title first, then
% the panel, its CSV, kd3_save). Names carry the mode where a figure is per mode. S3.FIGS: 'all'
% or a list of prefixes; a list without any 'A10' prefix draws every A10 figure.
md = {};
for mo = {'annealed', 'quenched', 'cosine'}
    if isfield(R.m, mo{1}) && isfield(R.m.(mo{1}), 'a10'), md{end + 1} = mo{1}; end %#ok<AGROW>
end
L = cell(0, 2);
for i = 1:numel(md), L(end + 1, :) = {sprintf('A10a_%s_semilog', md{i}), @(ax, R, S3) kd3_a10_panel_a(ax, R, S3, md{i})}; end %#ok<AGROW>
for i = 1:numel(md), L(end + 1, :) = {sprintf('A10b_%s_loglog', md{i}), @(ax, R, S3) kd3_a10_panel_b(ax, R, S3, md{i})}; end %#ok<AGROW>
L(end + 1, :) = {'A10c_below_free_flight', @kd3_a10_panel_c};
for i = 1:numel(md), L(end + 1, :) = {sprintf('A10d_%s_ftle', md{i}), @(ax, R, S3) kd3_a10_panel_d(ax, R, S3, md{i})}; end %#ok<AGROW>
L(end + 1, :) = {'A10e_class_shares', @kd3_a10_panel_e};
for i = 1:numel(md), L(end + 1, :) = {sprintf('A10f_%s_class_map', md{i}), @(ax, R, S3) kd3_a10_panel_f(ax, R, S3, md{i})}; end %#ok<AGROW>
L(end + 1, :) = {'A10g_branch_chance_vs_free_flight', @kd3_a10_panel_g};
L(end + 1, :) = {'A10h_below_free_flight_vs_chance', @kd3_a10_panel_h};
want = true(size(L, 1), 1);
if iscell(S3.FIGS) || ~strcmpi(S3.FIGS, 'all')
    pre = cellstr(S3.FIGS);
    pre = pre(strncmp(pre, 'A10', 3));
    if ~isempty(pre), want = cellfun(@(n) any(cellfun(@(p) strncmp(n, p, numel(p)), pre)), L(:, 1)); end
end
if S3.SAVE && ~isfolder(S3.FOLDER), mkdir(S3.FOLDER); end
fprintf('Drawing %d A10 figures ...\n', nnz(want));
nbad = 0;
for i = find(want).'
    name = L{i, 1};  fn = L{i, 2};
    try
        T0 = fn([], R, S3);
        [f, ax] = kd3_fig(S3, name, T0.ttl, T0.sub);
        T = fn(ax, R, S3);
        if S3.SAVE && ~isempty(T.head)
            kd3_a10_csv(fullfile(S3.FOLDER, [name '.csv']), T.head, T.rows);
        end
        kd3_save(f, S3, name);
    catch err
        nbad = nbad + 1;
        fprintf('  figure %s failed: %s (%s, line %d)\n', name, err.message, err.stack(1).name, err.stack(1).line);
    end
end
fprintf('A10 figures done (%d failed); PNG, .fig and CSV in %s\n', nbad, S3.FOLDER);
end

function kd3_a10_csv(fn, head, rows)
% kd3_write_csv, with a fast path for large numeric tables (the class map: one row per ray)
if ~(isnumeric(rows) && numel(rows) > 1e5), kd3_write_csv(fn, head, rows); return; end
fid = fopen(fn, 'w');
if fid < 0, warning('Stage 3: cannot write %s', fn); return; end
fprintf(fid, '%s\n', strjoin(cellfun(@kd3_csv_cell, head, 'UniformOutput', false), ','));
fmt = [strjoin(repmat({'%.6g'}, 1, size(rows, 2)), ',') '\n'];
fprintf(fid, fmt, double(rows).');
fclose(fid);
end

function [a, why] = kd3_a10_get(R, mode)
a = [];  why = '';
if ~isfield(R, 'm') || ~isfield(R.m, mode) || ~isfield(R.m.(mode), 'a10') || isempty(R.m.(mode).a10)
    why = sprintf('no A10 results for %s: run with S3.A10_ONLY = true and ''%s'' in S3.A10_MODES', mode, mode);
    return;
end
a = R.m.(mode).a10;
end

function s = kd3_a10_sub(a)
% subtitle: mode, seeds, cycles, rays, spread
if a.one_run
    sp = 'one run (the kick does not depend on the seed): no spread';
else
    sp = 'shading: min-max over seeds';
end
s = sprintf('%s, %s, cycles 0-%d, %s rays per run; %s', a.mode, kd3_seeds_text(a.seeds), a.C, kd3_big(a.n), sp);
end

function s = kd3_a10_mtext(mode)
s = [upper(mode(1)) mode(2:end)];
end

function s = kd3_a10_rtext(m, sd)
% a rate with its sd over seeds (none for one run)
if isfinite(sd), s = sprintf('%.3f \\pm %.3f', m, sd); else, s = sprintf('%.3f', m); end
end

function md = kd3_a10_modes(R)
md = {};
for mo = {'annealed', 'quenched', 'cosine'}
    if isfield(R.m, mo{1}) && isfield(R.m.(mo{1}), 'a10') && ~isempty(R.m.(mo{1}).a10), md{end + 1} = mo{1}; end %#ok<AGROW>
end
end

function T = kd3_a10_panel_a(ax, R, S3, mode)
% S percentiles against N, log y, linear N: exponential growth is a straight line
C = kd3_palette();
[a, why] = kd3_a10_get(R, mode);
if ~isempty(why), T = kd3_missing(ax, ['A10a ' mode], why);  return; end
N = a.N;  sd = kd3_a10_sdrift(N, S3.PHYS.Tau);  im = a.i_med;  w = a.fit_win;
T = kd3_T(sprintf(['%s: %s S at cycle %d is %.3g, free flight %.3g; exponential rate fitted over cycles %d-%d: ' ...
          '%.3f per cycle'], kd3_a10_mtext(mode), kd3_ternary(a.pct(im) == 50, 'median', sprintf('%g%%', a.pct(im))), ...
          a.C, exp(a.pct_mean(im, end)), sd(end), w(1), w(2), a.med_lam), kd3_a10_sub(a));
if isempty(ax), return; end
set(ax, 'YScale', 'log');
np = numel(a.pct);  col = kd3_steps(np);
ef = exp(a.med_lam_c + a.med_lam * N);
for i = 1:np
    if ~a.one_run, kd3_spread(ax, N, exp(a.pct_lo(i, :)), exp(a.pct_hi(i, :)), col(i, :)); end
end
for i = np:-1:1
    kd3_plot(ax, N, exp(a.pct_mean(i, :)), '-', col(i, :), sprintf('%g%% of rays below', a.pct(i)), 1.8);
end
kd3_plot(ax, N, sd, ':', C.gray, 'free flight S_{drift}(N)', 2.2);
kd3_plot(ax, N, ef, '--', C.ink, sprintf('e^{%.3f N}, fitted to the %s over cycles %d-%d', a.med_lam, ...
         kd3_ternary(a.pct(im) == 50, 'median', 'middle curve'), w(1), w(2)), 1.4);
xlim(ax, [0 a.C]);
xlabel(ax, 'cycle N');  ylabel(ax, 'S (largest singular value of the stability matrix)');
kd3_legend(ax, 'northwest');
T.head = [{'cycle', 'S free flight', 'S exponential fit'}, ...
          reshape([arrayfun(@(p) sprintf('S %g%% mean over seeds', p), a.pct, 'UniformOutput', false); ...
                   arrayfun(@(p) sprintf('S %g%% min', p), a.pct, 'UniformOutput', false); ...
                   arrayfun(@(p) sprintf('S %g%% max', p), a.pct, 'UniformOutput', false)], 1, [])];
X = zeros(numel(N), 3 + 3 * np);
X(:, 1:3) = [N(:), sd(:), ef(:)];
for i = 1:np
    X(:, 3 + 3 * (i - 1) + (1:3)) = exp([a.pct_mean(i, :).', a.pct_lo(i, :).', a.pct_hi(i, :).']);
end
T.rows = X;
end

function T = kd3_a10_panel_b(ax, R, S3, mode)
% the same on log-log axes: algebraic growth is a straight line
C = kd3_palette();
[a, why] = kd3_a10_get(R, mode);
if ~isempty(why), T = kd3_missing(ax, ['A10b ' mode], why);  return; end
N = a.N(2:end);  sd = kd3_a10_sdrift(N, S3.PHYS.Tau);  im = a.i_med;  w = a.fit_win;
mn = kd3_ternary(a.pct(im) == 50, 'median', sprintf('%g%%', a.pct(im)));
ttl = sprintf('%s on log-log axes: the %s S rises with slope %.2f over cycles %d-%d (free flight: slope 1)', ...
              kd3_a10_mtext(mode), mn, a.med_p, w(1), w(2));
if isfield(a, 'med_ratio') && isfinite(a.med_ratio)       % second line; only when A10_CYCLES >= 60
    ttl = sprintf(['%s\ngrowth ratio of the %s [ln S(60) - ln S(30)] / [ln S(30) - ln S(15)] = %.2f ' ...
                   '(2 exponential, 1 algebraic)'], ttl, mn, a.med_ratio);
end
T = kd3_T(ttl, kd3_a10_sub(a));
if isempty(ax), return; end
set(ax, 'XScale', 'log', 'YScale', 'log');
np = numel(a.pct);  col = kd3_steps(np);
for i = 1:np
    if ~a.one_run, kd3_spread(ax, N, exp(a.pct_lo(i, 2:end)), exp(a.pct_hi(i, 2:end)), col(i, :)); end
end
for i = np:-1:1
    kd3_plot(ax, N, exp(a.pct_mean(i, 2:end)), '-', col(i, :), sprintf('%g%% of rays below', a.pct(i)), 1.8);
end
kd3_plot(ax, N, sd, ':', C.gray, 'free flight S_{drift}(N)', 2.2);
g1 = exp(a.pct_mean(im, w(1) + 1)) * N / w(1);
kd3_plot(ax, N, g1, '-.', C.ink2, sprintf('slope 1 (S \\propto N), through the %s at N = %d', ...
         kd3_ternary(a.pct(im) == 50, 'median', 'middle curve'), w(1)), 1.2);
xlim(ax, [1 a.C]);
xlabel(ax, 'cycle N');  ylabel(ax, 'S (largest singular value of the stability matrix)');
kd3_legend(ax, 'northwest');
T.head = [{'cycle', 'S free flight', 'slope-1 guide'}, ...
          arrayfun(@(p) sprintf('S %g%% mean over seeds', p), a.pct, 'UniformOutput', false)];
T.rows = [N(:), sd(:), g1(:), exp(a.pct_mean(:, 2:end)).'];
end

function T = kd3_a10_panel_c(ax, R, S3)
% share with S_N <= S_drift(N) per mode (with spread), <= 2 S_drift dashed, S <= 2 thin
C = kd3_palette();
md = kd3_a10_modes(R);
if isempty(md), T = kd3_missing(ax, 'A10c', 'no A10 results: run with S3.A10_ONLY = true');  return; end
a1 = R.m.(md{1}).a10;  w = a1.rate_win;
j1 = find(abs(a1.mult - 1) < 1e-12, 1);
if isempty(j1), j1 = 1; end
parts = cellfun(@(m) sprintf('%.3f (%s)', R.m.(m).a10.rate_drift_m(j1), m), md, 'UniformOutput', false);
T = kd3_T(sprintf('Share with S_N \\leq %s S_{drift}(N) falls by %s per cycle (cycles %d-%d)', ...
          kd3_ternary(a1.mult(j1) == 1, '', sprintf('%g', a1.mult(j1))), strjoin(parts, ', '), w(1), w(2)), ...
          sprintf(['%s; solid: S_N \\leq %g S_{drift}(N) (shading: min-max over seeds); dashed: other multiples; ' ...
                   'thin: S \\leq 2'], kd3_seeds_text(a1.seeds), a1.mult(j1)));
if isempty(ax), return; end
set(ax, 'YScale', 'log');
head = {'cycle'};  X = a1.N(:);
for i = 1:numel(md)
    a = R.m.(md{i}).a10;  col = kd3_mcol(md{i});  N = a.N;
    if ~a.one_run
        kd3_spread(ax, N, kd3_pos(a.share_drift_lo(j1, :)), kd3_pos(a.share_drift_hi(j1, :)), col);
    end
    for m = 1:numel(a.mult)
        if m == j1, sp = '-'; lw = 2; else, sp = '--'; lw = 1.6; end
        kd3_plot(ax, N, kd3_pos(a.share_drift_mean(m, :)), sp, col, sprintf('%s: S_N \\leq %g S_{drift}, rate %s', ...
                 md{i}, a.mult(m), kd3_a10_rtext(a.rate_drift_m(m), a.rate_drift_sd(m))), lw);
        head = [head, {sprintf('%s share S <= %g S_drift mean', md{i}, a.mult(m)), sprintf('%s min', md{i}), ...
                       sprintf('%s max', md{i})}]; %#ok<AGROW>
        X = [X, a.share_drift_mean(m, :).', a.share_drift_lo(m, :).', a.share_drift_hi(m, :).']; %#ok<AGROW>
    end
    kd3_plot(ax, N, kd3_pos(a.share2_mean), '-', kd3_tint(col, 0.6), sprintf('%s: S \\leq 2, rate %s', md{i}, ...
             kd3_a10_rtext(a.rate2_m, a.rate2_sd)), 0.9);
    head = [head, {sprintf('%s share S <= 2 mean', md{i}), sprintf('%s min', md{i}), sprintf('%s max', md{i})}]; %#ok<AGROW>
    X = [X, a.share2_mean(:), a.share2_lo(:), a.share2_hi(:)]; %#ok<AGROW>
end
xlim(ax, [0 a1.C]);
xlabel(ax, 'cycle N');  ylabel(ax, 'share of rays');
kd3_legend(ax, 'southwest');
T.head = head;  T.rows = X;
end

function T = kd3_a10_panel_h(ax, R, S3) %#ok<INUSD>
% A10h: the share of A10c with S_N <= S_drift(N) divided by the same share by chance (independent
% random matrices with the kicks' own slopes, kd3_a10_chance), one line per mode
C = kd3_palette();
md = kd3_a10_modes(R);
md = md(cellfun(@(m) isfield(R.m.(m).a10, 'vs_rm'), md));
if isempty(md), T = kd3_missing(ax, 'A10h', 'no chance curve in these results: run A10 again');  return; end
a1 = R.m.(md{1}).a10;  w = a1.rate_win;  j1 = kd3_a10_one(a1);
parts = cellfun(@(m) sprintf('%.3g (%s)', mean(R.m.(m).a10.win_rm(:, j1)), m), md, 'UniformOutput', false);
mt = kd3_ternary(a1.mult(j1) == 1, '', sprintf('%g ', a1.mult(j1)));
T = kd3_T(sprintf('Share with S_N \\leq %sS_{drift}(N) over chance: %s', mt, strjoin(parts, ', ')), ...
          sprintf(['%s; title: cycles %d-%d; shading: min-max over seeds; chance: independent random matrices, ' ...
                   'same slopes\n1 is expected for annealed (no memory, a check); away from 1 in the others: the ' ...
                   'repeated kick'], kd3_seeds_text(a1.seeds), w(1), w(2)));
if isempty(ax), return; end
set(ax, 'YScale', 'log');
kd3_plot(ax, [0 a1.C], [1 1], '--', C.ink2, 'chance', 1.2);
head = {'cycle'};  X = a1.N(:);
for i = 1:numel(md)
    a = R.m.(md{i}).a10;  col = kd3_mcol(md{i});
    if ~a.one_run, kd3_spread(ax, a.N, kd3_pos(a.vs_rm_lo(j1, :)), kd3_pos(a.vs_rm_hi(j1, :)), col); end
    kd3_plot(ax, a.N, kd3_pos(a.vs_rm(j1, :)), '-', col, md{i}, 2);
    head = [head, {sprintf('%s share', md{i}), sprintf('%s share by chance', md{i}), sprintf('%s ratio', md{i}), ...
                   sprintf('%s ratio min', md{i}), sprintf('%s ratio max', md{i})}]; %#ok<AGROW>
    X = [X, a.share_drift_mean(j1, :).', a.share_rm_mean(j1, :).', a.vs_rm(j1, :).', a.vs_rm_lo(j1, :).', ...
         a.vs_rm_hi(j1, :).']; %#ok<AGROW>
end
xlim(ax, [0 a1.C]);
xlabel(ax, 'cycle N');  ylabel(ax, 'share of rays / share by chance');
kd3_legend(ax, 'northwest');
T.head = head;  T.rows = X;
end

function T = kd3_a10_panel_d(ax, R, S3, mode)
% finite-time exponent densities at A10_HIST_N; ticks: pure shear ln S_drift(N) / N and the median
C = kd3_palette();
[a, why] = kd3_a10_get(R, mode);
if ~isempty(why), T = kd3_missing(ax, ['A10d ' mode], why);  return; end
HN = a.hist_N;  nH = numel(HN);  cen = 0.5 * (a.edges(1:end - 1) + a.edges(2:end));
sh = log(kd3_a10_sdrift(HN, S3.PHYS.Tau)) ./ HN;
T = kd3_T(sprintf('%s: median finite-time exponent %.3f at N = %d, %.3f at N = %d; pure shear would give %.3f', ...
          kd3_a10_mtext(mode), a.med_ftle_m(1), HN(1), a.med_ftle_m(end), HN(end), sh(end)), ...
          [kd3_a10_sub(a) '; density over all rays and seeds; ticks: shear (grey, below 0) and median (coloured)']);
if isempty(ax), return; end
col = kd3_steps(nH);
ym = max([a.dens(:); 1]);
for i = 1:nH
    kd3_plot(ax, cen, a.dens(i, :), '-', col(i, :), sprintf('N = %d (%.1f%% outside the axis)', HN(i), ...
             100 * sum(a.out_share(i, :))), 1.8);
end
for i = 1:nH
    kd3_plot(ax, sh(i) * [1 1], [-0.07 0] * ym, '-', C.gray, '', 2.2);
    kd3_plot(ax, a.med_ftle_m(i) * [1 1], [0 0.09] * ym, '-', col(i, :), '', 2.2);
end
kd3_plot(ax, NaN, NaN, '-', C.gray, 'pure shear ln S_{drift}(N) / N', 2.2);
kd3_plot(ax, NaN, NaN, '-', C.ink2, 'median (tick in the colour of N)', 2.2);
xlim(ax, a.edges([1 end]));  ylim(ax, [-0.08 1.05] * ym);
xlabel(ax, 'finite-time exponent \lambda_N = ln S_N / N');  ylabel(ax, 'density');
kd3_legend(ax, 'northeast');
rows = num2cell([a.edges(1:end - 1).', a.edges(2:end).', a.dens.']);
rows(end + 1, :) = [{'median (mean over seeds)', NaN}, num2cell(a.med_ftle_m)];
rows(end + 1, :) = [{'pure shear ln S_drift(N)/N', NaN}, num2cell(sh)];
rows(end + 1, :) = [{'share below the first edge', NaN}, num2cell(a.out_share(:, 1).')];
rows(end + 1, :) = [{'share above the last edge', NaN}, num2cell(a.out_share(:, 2).')];
T.head = [{'lambda from', 'lambda to'}, arrayfun(@(v) sprintf('density N = %d', v), HN, 'UniformOutput', false)];
T.rows = rows;
end

function T = kd3_a10_panel_e(ax, R, S3)
% stacked class shares per mode for p_max = 1.5, 2, 3 (three bars per mode), error bars = sd over seeds
C = kd3_palette();
md = kd3_a10_modes(R);
if isempty(md), T = kd3_missing(ax, 'A10e', 'no A10 results: run with S3.A10_ONLY = true');  return; end
cn = {'bounded', 'free-flight-like', 'exponential', 'unclear'};
cc = [C.green; C.orange; C.blue; C.gray];
a1 = R.m.(md{1}).a10;  w = a1.fit_win;  j = a1.pmax_main;
pe = cellfun(@(m) sprintf('%.0f%% (%s)', 100 * R.m.(m).a10.class_m(3, j), m), md, 'UniformOutput', false);
pu = cellfun(@(m) sprintf('%.0f%%', 100 * R.m.(m).a10.class_m(4, j)), md, 'UniformOutput', false);
T = kd3_T(sprintf('Growth law per ray, cycles %d-%d, p_{max} = %g: exponential %s\nunclear %s; bars: p_{max} = %s', ...
          w(1), w(2), a1.pmax(j), strjoin(pe, ', '), strjoin(pu, ', '), strjoin(arrayfun(@(v) sprintf('%g', v), ...
          a1.pmax, 'UniformOutput', false), ', ')), ...
          sprintf(['p: slope of ln S against ln N; bounded: p < %g and S < %g throughout; free-flight-like: ' ...
          '%g \\leq p \\leq p_{max}; exponential: p > p_{max} and \\lambda > %g; error bars: sd over seeds'], ...
          S3.A10_P_FLAT, S3.A10_BOUNDED_S, S3.A10_P_FLAT, S3.A10_LAM_MIN));
if isempty(ax), return; end
nm = numel(md);  np = numel(a1.pmax);
off = ((1:np) - (np + 1) / 2) * (0.8 / np);         % bar offsets within a mode's group (groups 1 apart)
xp = zeros(nm * np, 1);  Y = zeros(nm * np, 4);  E = NaN(nm * np, 4);  lab = cell(1, nm * np);
for i = 1:nm
    a = R.m.(md{i}).a10;
    for jj = 1:np
        r = (i - 1) * np + jj;
        xp(r) = i + off(jj);
        Y(r, :) = 100 * a.class_m(:, jj).';
        E(r, :) = 100 * a.class_sd(:, jj).';
        lab{r} = sprintf('%g', a.pmax(jj));
    end
end
b = bar(ax, xp, Y, 'stacked', 'EdgeColor', 'none', 'BarWidth', 0.85);
for k = 1:4, set(b(k), 'FaceColor', cc(k, :), 'DisplayName', cn{k}); end
cy = cumsum(Y, 2);
for k = 1:4
    errorbar(ax, xp, cy(:, k), E(:, k), 'LineStyle', 'none', 'Color', C.ink, 'LineWidth', 1, 'HandleVisibility', 'off');
end
for i = 1:nm
    text(ax, i, 104, md{i}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', C.ink);
end
set(ax, 'XTick', xp, 'XTickLabel', lab);
xlim(ax, [0.5 nm + 0.5]);  ylim(ax, [0 112]);
xlabel(ax, 'p_{max}: fitted p above it is exponential');  ylabel(ax, '% of rays');
kd3_legend(ax, 'eastoutside');
rows = {};
for i = 1:nm
    a = R.m.(md{i}).a10;
    for jm = 1:np
        main = jm == a.pmax_main;
        for k = 1:4
            rows(end + 1, :) = {md{i}, a.pmax(jm), cn{k}, 100 * a.class_m(k, jm), 100 * a.class_sd(k, jm), ...
                                kd3_ternary(main, a.class_lam_med(k), NaN), kd3_ternary(main, a.class_p_med(k), NaN), ...
                                kd3_ternary(main, a.class_rssE_med(k), NaN), kd3_ternary(main, a.class_rssA_med(k), NaN), ...
                                kd3_ternary(main, a.class_E_better(k), NaN)}; %#ok<AGROW>
        end
    end
end
T.head = {'mode', 'p_max', 'class', 'share % (mean over seeds)', 'sd % over seeds', ...
          'median fitted lambda (A10_P_MAX only)', 'median fitted p (A10_P_MAX only)', ...
          'median rssE (A10_P_MAX only)', 'median rssA (A10_P_MAX only)', 'share with rssE < rssA (A10_P_MAX only)'};
T.rows = rows;
end

function T = kd3_a10_panel_f(ax, R, S3, mode)
% the class of every ray of the first seed at its launch position; fixed points at (x*, row0)
C = kd3_palette();
[a, why] = kd3_a10_get(R, mode);
if isempty(why) && isempty(a.map), why = sprintf('no class map: the first seed of S3.A10_SEEDS was not run for %s', mode); end
if ~isempty(why), T = kd3_missing(ax, ['A10f ' mode], why);  return; end
cn = {'bounded', 'free-flight-like', 'exponential', 'unclear'};
cc = [C.green; C.orange; C.blue; C.gray];
sh = accumarray(double(a.map), 1, [4 1]).' / numel(a.map);
fp = [];
i0 = find(a.seeds == a.map_seed, 1);
if ~isempty(a.fp) && ~isempty(a.fp{i0}), fp = a.fp{i0}; end
ttl = sprintf('%s, seed %d: exponential %.0f%%, free-flight-like %.0f%%, bounded %.0f%%, unclear %.0f%% of launch positions', ...
              kd3_a10_mtext(mode), a.map_seed, 100 * sh(3), 100 * sh(2), 100 * sh(1), 100 * sh(4));
if ~isempty(fp), ttl = sprintf('%s\n%d elliptic, %d hyperbolic fixed points of the frozen kick', ttl, fp.n_ell, fp.n_hyp); end
T = kd3_T(ttl, sprintf('%s, seed %d, fit over cycles %d-%d, p_{max} %g; %s rays every %d px; y grows down the page', ...
          mode, a.map_seed, a.fit_win(1), a.fit_win(2), a.pmax(a.pmax_main), kd3_big(numel(a.map)), ...
          S3.TRACER_DX));
if isempty(ax), return; end
g0 = a.g0;  ng = numel(g0);
img = reshape(double(a.map), ng, ng).';             % rays are x fastest: rows of img = launch y
image(ax, g0, g0, img);
colormap(ax, cc);
set(ax, 'YDir', 'reverse', 'Layer', 'top');  grid(ax, 'off');  axis(ax, 'image');
xlim(ax, [g0(1) - S3.TRACER_DX / 2, g0(end) + S3.TRACER_DX / 2]);
ylim(ax, [g0(1) - S3.TRACER_DX / 2, g0(end) + S3.TRACER_DX / 2]);
for k = 1:4
    plot(ax, NaN, NaN, 's', 'MarkerFaceColor', cc(k, :), 'MarkerEdgeColor', 'none', 'MarkerSize', 9, 'DisplayName', cn{k});
end
if ~isempty(fp)
    e = fp.elliptic;
    plot(ax, fp.x(e), fp.row0 + 0 * fp.x(e), 'x', 'Color', C.ink, 'LineWidth', 1.8, 'MarkerSize', 10, ...
         'DisplayName', 'elliptic fixed point');
    plot(ax, fp.x(~e), fp.row0 + 0 * fp.x(~e), 'o', 'Color', C.ink, 'LineWidth', 1.5, 'MarkerSize', 8, ...
         'DisplayName', 'hyperbolic fixed point');
end
xlabel(ax, 'launch x (px)');  ylabel(ax, 'launch y (px)');
kd3_legend(ax, 'eastoutside');
[Xg, Yg] = meshgrid(g0, g0);
mf = NaN(numel(a.map), 4);
if isfield(a, 'map_fit') && ~isempty(a.map_fit), mf = double(a.map_fit); end
X = [reshape(Xg.', [], 1), reshape(Yg.', [], 1), double(a.map(:)), mf];
if ~isempty(fp)
    X = [X; fp.x(:), fp.row0 + 0 * fp.x(:), 5 + double(~fp.elliptic(:)), NaN(numel(fp.x), 4)];
end
T.head = {'launch x (px)', 'launch y (px)', ...
          'class: 1 bounded, 2 free-flight-like, 3 exponential, 4 unclear; rows with 5 / 6 are elliptic / hyperbolic fixed points', ...
          'fitted lambda', 'fitted p', 'rssE', 'rssA'};
T.rows = X;
end

function T = kd3_a10_panel_g(ax, R, S3)
% annealed: P7's chance against u = ln(S / S_drift(t)), one line per window, band solid, line dashed
C = kd3_palette();
[a, why] = kd3_a10_get(R, 'annealed');
if isempty(why)
    g = a.f;
    if isempty(g), why = 'no A10(f) results';
    elseif ~isempty(g.why), why = g.why;
    end
end
if ~isempty(why), T = kd3_missing(ax, 'A10g', why);  return; end
nW = size(g.W, 1);  nd = numel(g.keys);
d1 = find(strcmp(g.keys, 'band_thr20_w4'), 1);
if isempty(d1), d1 = 1; end
pu = arrayfun(@(j) sprintf('%.2f (cycles %g-%g)', g.half_u(d1, j), g.W(j, 1), g.W(j, 2)), 1:nW, 'UniformOutput', false);
pl = arrayfun(@(j) sprintf('%.2f', g.half_lnS(d1, j)), 1:nW, 'UniformOutput', false);
T = kd3_T(sprintf('Halfway u = %s against halfway ln S = %s (%s)', strjoin(pu, ', '), strjoin(pl, ', '), ...
          kd3_keytext(g.keys{d1})), sprintf(['annealed, %s, %s caustic records (t <= %g); u = ln S - ln S_{drift}(t); ' ...
          'halfway u from kd3\\_halfway on u + c_0, c_0 = mean ln S_{drift}(12..24) = %.2f; bins with < %d caustics ' ...
          'left out'], kd3_seeds_text(g.seeds), kd3_big(g.n_caustics), g.Cf, g.c0, S3.P7_MIN));
if isempty(ax), return; end
col = kd3_steps(nW);
rows = {};
for d = 1:nd
    sp = kd3_ternary(strncmp(g.keys{d}, 'band', 4), '-o', '--s');
    for j = 1:nW
        p = reshape(g.pu(d, j, :), 1, []);
        kd3_plot(ax, g.ucen, p, sp, col(j, :), sprintf('%s, cycles %g-%g: halfway u %.2f', ...
                 kd3_ternary(strncmp(g.keys{d}, 'band', 4), 'thick band', 'single line'), g.W(j, 1), g.W(j, 2), ...
                 g.half_u(d, j)), 1.8, 'MarkerSize', 4);
        for b = 1:numel(g.ucen)
            rows(end + 1, :) = {kd3_keytext(g.keys{d}), g.W(j, 1), g.W(j, 2), g.uedges(b), g.uedges(b + 1), ...
                                g.nu(j, b), g.hu(d, j, b), p(b), g.half_u(d, j), g.half_ratio(d, j), ...
                                g.half_lnS(d, j), g.half_S(d, j), g.c0}; %#ok<AGROW>
        end
    end
end
yl = get(ax, 'YLim');
kd3_plot(ax, [0 0], yl, ':', C.gray, 'S = S_{drift}(t)', 1.2);
ylim(ax, yl);  xlim(ax, g.uedges([1 end]));
xlabel(ax, 'u = ln(S / S_{drift}(t)) at the caustic');  ylabel(ax, 'chance the caustic is inside a branch');
kd3_legend(ax, 'northeast');
T.head = {'definition', 'window from', 'window to', 'u from', 'u to', 'caustics', 'inside a branch', 'chance', ...
          'halfway u (window)', 'halfway S / S_drift (window)', 'halfway ln S (window)', 'halfway S (window)', ...
          'c0 = mean ln S_drift(12..24) (u shift for kd3_halfway)'};
T.rows = rows;
end

% ===================== A11: does the branch-formation stretch S* move with birth time? =====================
% CLAUDE_CODE_A11_PROMPT_1.md. Status: untested; only static checks were run.
% A caustic record (kd3_caustics, the unit P7 uses) at time t with stretch S is "in a branch" when
% kd3_a3_hit says so for a definition. Per birth window j (a < t <= b) and definition:
%     P = f_j + (h_j - f_j) / (1 + exp(k (ln S - s0 - gamma ln S_drift(t))))
% H_raw: gamma = 0 (S* fixed in raw S); H_drift: gamma = 1 (S* grows like S_drift(t)). Every window
% has its own floor f_j and plateau h_j; only k and (s0, gamma) are shared. Also fitted: gamma = 0,
% gamma = 1, linear-t (ln S* = s0 + eta t / 10) and per-window (one s*_j per window, shared k).
% Uncertainty comes only from the seeds: seed bootstrap (S3.A11_BOOT resamples of the seed list with
% replacement; a seed drawn twice counts twice) and leave-one-seed-out. Log-likelihood differences
% are descriptive. Primary result: annealed, S3.A11_PRIMARY (band_thr20_w4), gamma with its
% seed-bootstrap 95% interval; everything else is secondary and reported in full.
% Optimiser. fminsearch alone, in 11-13 dimensions, from 6 starts, for 5 fits of every definition
% plus 2 x 2000 bootstrap refits, would take days on a few million caustic records. So each start
% runs a Levenberg-Marquardt (Fisher-scoring) ascent on the prompt's parametrisation (f_j =
% logistic(a_j), h_j = f_j + (1 - f_j) logistic(b_j), k = exp(c)); the best start is kept and, for
% the fits S3.A11_POLISH names, polished with fminsearch (MaxFunEvals = MaxIter = 2e4, TolX 1e-6);
% the polish gain is a check (A11-optimiser). Bootstrap and leave-one-seed-out refits start from the
% full-data optimum (the grid of starts only if that fails). With 5 seeds a resample is one of 126
% multisets of seeds; each distinct multiset is fitted once and its fit reused for every draw.
% Fit cells: caustics of one seed and one record moment whose ln S agree to S3.A11_LNS_ROUND are
% fitted together as a binomial count (0.01: at most 0.005 in ln S); S3.A11_LNS_ROUND = 0 fits every
% caustic on its own. The binned table and the alignment score use every caustic's own ln S.

function S3 = kd3_a11_defaults(S3)
% the A11 settings, with these defaults when the settings block predates them
d = struct('A11_ONLY', false, 'A11_MODES', {{'annealed', 'quenched'}}, 'A11_SEEDS', S3.SEEDS, ...
           'A11_WINDOWS', [4 8; 8 12; 12 16; 16 20], 'A11_PRIMARY', 'band_thr20_w4', 'A11_DEFS', 'all', ...
           'A11_BIN', 0.75, 'A11_MIN_BIN', 40, 'A11_BOOT', 2000, 'A11_BOOT_RNG', 11, ...
           'A11_LNS_ROUND', 0.01, 'A11_POLISH', 'primary');
f = fieldnames(d);
for i = 1:numel(f)
    if ~isfield(S3, f{i}), S3.(f{i}) = d.(f{i}); end
end
end

function kd3_a11_validate(S3)
% A11 settings that would make the analysis meaningless stop the run here. The windows against
% Cf - MINLIFE - 1 are checked once the run files are read (kd3_a11_windows).
if ~iscell(S3.A11_MODES) || isempty(S3.A11_MODES)
    error('Stage 3: S3.A11_MODES must be a non-empty cell array, e.g. {''annealed'', ''quenched''}.');
end
for i = 1:numel(S3.A11_MODES)
    if ~any(strcmp(S3.A11_MODES{i}, {'annealed', 'quenched', 'cosine'}))
        error('Stage 3: S3.A11_MODES may hold only ''annealed'', ''quenched'' and ''cosine''.');
    end
end
if isempty(S3.A11_SEEDS), error('Stage 3: S3.A11_SEEDS is empty.'); end
W = S3.A11_WINDOWS;
if ~isnumeric(W) || size(W, 2) ~= 2 || size(W, 1) < 2
    error('Stage 3: S3.A11_WINDOWS must be an n x 2 matrix [from to] with at least 2 rows.');
end
if any(W(:, 2) <= W(:, 1)), error('Stage 3: every row of S3.A11_WINDOWS needs from < to.'); end
if any(diff(W(:, 1)) <= 0) || any(W(2:end, 1) < W(1:end - 1, 2))
    error('Stage 3: S3.A11_WINDOWS must be increasing and must not overlap.');
end
if ~(S3.A11_BIN > 0), error('Stage 3: S3.A11_BIN must be positive.'); end
if ~(S3.A11_MIN_BIN >= 1), error('Stage 3: S3.A11_MIN_BIN must be at least 1.'); end
if ~(S3.A11_BOOT >= 1) || S3.A11_BOOT ~= round(S3.A11_BOOT)
    error('Stage 3: S3.A11_BOOT must be a whole number >= 1.');
end
if ~(S3.A11_LNS_ROUND >= 0), error('Stage 3: S3.A11_LNS_ROUND must be >= 0 (0 = no grouping).'); end
if ~ischar(S3.A11_POLISH) || ~any(strcmp(S3.A11_POLISH, {'primary', 'all', 'none'}))
    error('Stage 3: S3.A11_POLISH must be ''primary'', ''all'' or ''none''.');
end
if ~ischar(S3.A11_PRIMARY) || isempty(S3.A11_PRIMARY), error('Stage 3: S3.A11_PRIMARY must be a definition key.'); end
AD = kd3_a3_defs(S3);
j = find(strcmp({AD.key}, S3.A11_PRIMARY), 1);
if isempty(j) || ~strcmp(AD(j).kind, 'region') || ~any(strcmp(AD(j).src, {'band', 'line'}))
    error(['Stage 3: S3.A11_PRIMARY = ''%s'' is not a band_thrXX_wY or line_thrXX_wY definition of these ' ...
           'S3.THRESHOLDS / WIDTHS.'], S3.A11_PRIMARY);
end
if ~(ischar(S3.A11_DEFS) && strcmpi(S3.A11_DEFS, 'all')) && ~iscellstr(S3.A11_DEFS)
    error('Stage 3: S3.A11_DEFS must be ''all'' or a cell array of definition keys.');
end
end

function [W, drop, lim] = kd3_a11_windows(S3, Cf)
% the windows A11 uses: inside [1, Cf - MINLIFE - 1]; a branch born later cannot last MINLIFE
% cycles before its map ends at Cf. The rest are dropped with a note.
lim = Cf - S3.MINLIFE - 1;
W0 = S3.A11_WINDOWS;
keep = W0(:, 1) >= 1 & W0(:, 2) <= lim + 1e-9;
W = W0(keep, :);  drop = W0(~keep, :);
for i = 1:size(drop, 1)
    fprintf('    A11: window %g-%g dropped (windows must lie inside [1, Cf - MINLIFE - 1] = [1, %g]).\n', ...
            drop(i, 1), drop(i, 2), lim);
end
if size(W, 1) < 2
    error(['Stage 3: A11 needs at least 2 windows inside [1, %g] (Cf = %g, S3.MINLIFE = %g); ' ...
           'S3.A11_WINDOWS leaves %d.'], lim, Cf, S3.MINLIFE, size(W, 1));
end
end

function keys = kd3_a11_keys(S3)
% the definitions A11 fits, primary first. 'all' = every region definition of the thick band and
% of the single line (band_thrXX_wY, line_thrXX_wY); peak definitions need the amount maps, which
% the run-file route of kd3_a10_branch_seed does not load.
if ischar(S3.A11_DEFS) && strcmpi(S3.A11_DEFS, 'all')
    AD = kd3_a3_defs(S3);
    keep = strcmp({AD.kind}, 'region') & ismember({AD.src}, {'band', 'line'});
    keys = {AD(keep).key};
else
    keys = cellstr(S3.A11_DEFS);
    keys = keys(:).';
end
keys = [{S3.A11_PRIMARY}, keys(~strcmp(keys, S3.A11_PRIMARY))];
end

% ------------------------------------------------------------------------- loading (run files only)
function L = kd3_a11_load_seed(fn, S3, want)
% one run file, read as kd3_a10_branch_seed reads it (ex, br, Cf, nsub; kd3_br_double,
% kd3_caustics, kd3_a3_hit), for every definition in want: each caustic record's continuous t,
% ln S and hit. No simulation, no new kicks.
L = struct('why', '', 'keys', {{}}, 'missing', {{}}, 'Cf', NaN, 'nsub', NaN, 't', [], 'lnS', [], ...
           'hit', false(0, 0));
if ~isfile(fn), L.why = 'no run file';  return; end
v = whos('-file', fn);  v = {v.name};
if ~all(ismember({'ex', 'br', 'Cf', 'nsub'}, v))
    L.why = 'the run file holds no A3 data (ex, br, Cf, nsub)';
    return;
end
[D, keys, miss] = kd3_defs_by_key(S3, want);
if ~isempty(D)
    rg = strcmp({D.kind}, 'region');
    miss = [miss, keys(~rg)];  D = D(rg);  keys = keys(rg);
end
if isempty(D), L.why = 'none of the wanted definitions exists with these S3 settings';  return; end
Lf = load(fn, 'ex', 'br', 'Cf', 'nsub');
sim = struct('Cf', double(Lf.Cf), 'nsub', double(Lf.nsub));
if sim.nsub ~= S3.NSUB || ~isequal(size(Lf.br.band), [numel(S3.THRESHOLDS) numel(S3.WIDTHS) 3])
    L.why = 'the run file was made with other S3.NSUB / THRESHOLDS / WIDTHS';
    return;
end
isLine = strcmp({D.src}, 'line');
if any(isLine) && ~isfield(Lf.br, 'line')               % older run file: band definitions only
    miss = [miss, keys(isLine)];  D = D(~isLine);  keys = keys(~isLine);
    if isempty(D), L.why = 'the run file holds no branch maps for these definitions';  return; end
end
sim.br = kd3_br_double(Lf.br, sim.nsub);
sim.ex = Lf.ex;
for k = 1:numel(sim.ex), sim.ex(k).rec = double(sim.ex(k).rec); end
clear Lf
cs = kd3_caustics(sim, sim.Cf);
L.Cf = sim.Cf;  L.nsub = sim.nsub;  L.keys = keys;  L.missing = miss;
L.t = cs.t(:);  L.lnS = cs.lnS(:);
L.hit = false(numel(cs.t), numel(D));
for di = 1:numel(D)
    L.hit(:, di) = kd3_a3_hit(sim, S3, D(di), cs);
end
end

function M = kd3_a11_load_mode(mode, rd, S3, want)
% every seed of one mode: caustic records (t <= Cf) of all seeds stacked, the seed index of each,
% and hit for the definitions present in every seed's file (order of want)
M = struct('mode', mode, 'why', '', 'seeds', [], 'keys', {{}}, 'missing', {{}}, 'Cf', NaN, 'nsub', NaN, ...
           't', [], 'lnS', [], 'sid', [], 'hit', false(0, 0), 'skipped', {{}});
P = {};  sd = [];
for seed = S3.A11_SEEDS(:).'
    fn = fullfile(rd, sprintf('%s_seed%d.mat', mode, seed));
    t1 = tic;
    L = kd3_a11_load_seed(fn, S3, want);
    if ~isempty(L.why)
        fprintf('    A11 %s seed %d: skipped (%s).\n', mode, seed, L.why);
        M.skipped{end + 1} = sprintf('seed %d: %s', seed, L.why);
        continue;
    end
    fprintf('    A11 %s seed %d: %s caustic records (t <= %g), %d definitions, %.1f s\n', ...
            mode, seed, kd3_big(numel(L.t)), L.Cf, numel(L.keys), toc(t1));
    P{end + 1} = L; %#ok<AGROW>
    sd(end + 1) = seed; %#ok<AGROW>
end
if isempty(P), M.why = 'no run file with A3 data for any seed';  return; end
ks = want;
for i = 1:numel(P), ks = ks(ismember(ks, P{i}.keys)); end
M.missing = want(~ismember(want, ks));
if isempty(ks), M.why = 'no definition is present in every run file';  return; end
Cfs = cellfun(@(L) L.Cf, P);
M.Cf = min(Cfs);  M.nsub = P{1}.nsub;
if any(Cfs ~= M.Cf)
    fprintf('    A11 %s: the run files differ in Cf; every seed is cut at the smallest, %g.\n', mode, M.Cf);
end
use = @(L) L.t <= M.Cf + 1e-9 & isfinite(L.t) & isfinite(L.lnS);
n = cellfun(@(L) nnz(use(L)), P);
nbad = sum(cellfun(@(L) nnz(L.t <= M.Cf + 1e-9 & ~(isfinite(L.t) & isfinite(L.lnS))), P));
if nbad > 0, fprintf('    A11 %s: %d caustic records with a non-finite t or ln S left out.\n', mode, nbad); end
M.t = zeros(sum(n), 1);  M.lnS = M.t;  M.sid = zeros(sum(n), 1);  M.hit = false(sum(n), numel(ks));
o = 0;
for i = 1:numel(P)
    m = use(P{i});
    r = o + (1:n(i));
    [~, ic] = ismember(ks, P{i}.keys);
    M.t(r) = P{i}.t(m);  M.lnS(r) = P{i}.lnS(m);  M.sid(r) = i;  M.hit(r, :) = P{i}.hit(m, ic);
    o = o + n(i);
    P{i} = [];
end
M.keys = ks;  M.seeds = sd;
end

% ------------------------------------------------------------------------- the A11-only path
function R = kd3_a11_only(S3)
% S3.A11_ONLY = true: per mode in A11_MODES, the run files of A11_SEEDS (modes without run files are
% skipped with a note); per definition the five fits, the seed bootstrap and leave-one-seed-out, the
% alignment scores; R.m.<mode>.a11 added to stage3_results.mat (or a minimal one), the A11 checks
% appended, A11_fits.csv and A11_table.csv written, only the A11 figures drawn.
S3 = kd3_a11_defaults(S3);
kd3_a11_validate(S3);
if ~isfolder(S3.FOLDER), mkdir(S3.FOLDER); end
wst = warning;                       % Fisher information near singular at a boundary (f -> 0, h -> 1)
warning('off', 'MATLAB:nearlySingularMatrix');  warning('off', 'MATLAB:singularMatrix');
warning('off', 'MATLAB:illConditionedMatrix');
cln = onCleanup(@() warning(wst)); %#ok<NASGU>
ph = S3.PHYS;
rd = fullfile(S3.FOLDER, 'runs');
rfile = fullfile(S3.FOLDER, 'stage3_results.mat');
want = kd3_a11_keys(S3);
fprintf(['A11 (does S* move with birth time?): %s; seeds %s; windows %s; primary %s; %d definitions; ' ...
         '%d bootstrap resamples (rng %d).\n'], strjoin(S3.A11_MODES, ', '), mat2str(S3.A11_SEEDS), ...
        mat2str(S3.A11_WINDOWS), S3.A11_PRIMARY, numel(want), S3.A11_BOOT, S3.A11_BOOT_RNG);
Z = struct('route', struct('why', 'needs annealed seed 0 with a run file holding band_thr20_w4', ...
                           'expected', NaN(1, 4), 'got', NaN(1, 4)), ...
           'syn', NaN(2, 1), 'syn_why', 'needs annealed in S3.A11_MODES', ...
           'drop', zeros(0, 2), 'lim', NaN, 'Wmax', NaN, 'notes', {{}});
A = struct();
for mi = 1:numel(S3.A11_MODES)
    mode = S3.A11_MODES{mi};
    fprintf('\n--- A11 %s ---\n', mode);
    M = kd3_a11_load_mode(mode, rd, S3, want);
    if isempty(M.seeds)
        fprintf('A11 %s: skipped (%s).\n', mode, M.why);
        Z.notes{end + 1} = sprintf('%s skipped: %s', mode, M.why);
        continue;
    end
    if ~any(strcmp(M.keys, S3.A11_PRIMARY))
        error('Stage 3: A11 %s: the primary definition %s is not in the run files (S3.A11_PRIMARY).', ...
              mode, S3.A11_PRIMARY);
    end
    [W, drop, lim] = kd3_a11_windows(S3, M.Cf);
    Z.drop = unique([Z.drop; drop], 'rows');
    Z.lim = min([Z.lim, lim], [], 'omitnan');  Z.Wmax = max([Z.Wmax, W(end, 2)], [], 'omitnan');
    if strcmp(mode, 'annealed') && any(M.seeds == 0) && any(strcmp(M.keys, 'band_thr20_w4'))
        Z.route = kd3_a11_route(M, fullfile(rd, 'annealed_seed0.mat'), S3, ph);
    end
    if strcmp(mode, 'annealed')
        Z.syn = kd3_a11_synthetic(M, W, S3, ph);
        Z.syn_why = '';
        fprintf('  A11-synthetic: mean recovered gamma %.3f (truth 0) and %.3f (truth 1)\n', mean(Z.syn, 2, 'omitnan'));
    end
    A.(mode) = kd3_a11_mode(M, W, S3, ph);
    clear M
end
if isempty(fieldnames(A))
    error('Stage 3: A11 found no run files with A3 data in %s for %s.', rd, strjoin(S3.A11_MODES, ', '));
end
kd3_a11_print(A, S3);
% results file: the loaded one, or a minimal one
minimal = ~isfile(rfile);
if ~minimal
    L = load(rfile, 'R');  R = L.R;  clear L
    fprintf('\nA11 added to %s (results saved %s).\n', rfile, R.info.saved);
else
    s3 = S3;  s3.PHYS = rmfield(s3.PHYS, 'cf_x');
    R = struct('info', struct('S3', s3, 'saved', '', 'modes', {{}}), 'primary', '', 'm', struct());
    fprintf('\nA11: %s not found, so a minimal one holding only A11 is written.\n', rfile);
end
if ~isfield(R, 'm'), R.m = struct(); end
if ~isfield(R.info, 'modes'), R.info.modes = {}; end
md = fieldnames(A).';
for mi = 1:numel(md)
    mode = md{mi};
    if ~isfield(R.m, mode)
        R.m.(mode) = struct('mode', mode, 'seeds', A.(mode).seeds, 'C', A.(mode).Cf);
        R.info.modes{end + 1} = mode;
    end
    R.m.(mode).a11 = A.(mode);
end
if isempty(R.primary), R.primary = R.info.modes{1}; end
R.info.a11_checks_input = Z;
K = kd3_checks_empty();
if isfield(R, 'checks') && ~isempty(R.checks)
    K = R.checks(~strcmp({R.checks.source}, 'A11'));     % earlier A11 rows are replaced
end
R.checks = kd3_a11_checks(K, R, S3, Z);
R.info.saved_a11 = datestr(now, 'yyyy-mm-dd HH:MM'); %#ok<TNOW1,DATST>
if minimal, R.info.saved = R.info.saved_a11; end
save(rfile, 'R', '-v7.3');
d = dir(rfile);
fprintf('Results: %s (%.1f MB).\n', rfile, d.bytes / 2^20);
kd3_print_checks(R.checks);
kd3_write_checks(R.checks, fullfile(S3.FOLDER, 'checks_stage3.csv'));
kd3_a11_tables(R, S3);
kd3_a11_figures(R, S3);
if minimal
    fprintf('stage3_results.mat holds only A11; the A11 figures are drawn only by S3.A11_ONLY.\n');
end
end

function r = kd3_a11_route(M, fn, S3, ph)
% A11-route: kd3_a10_branch_seed on the same run file (windows 12-18 and 18-24, 0 <= ln S < 10)
% against the A11 data of that seed: caustic counts and hits of band_thr20_w4 must be equal
r = struct('why', '', 'expected', NaN(1, 4), 'got', NaN(1, 4));
f = kd3_a10_branch_seed(fn, S3, ph);
d1 = find(strcmp(f.keys, 'band_thr20_w4'), 1);
if ~isempty(f.why), r.why = ['kd3_a10_branch_seed: ' f.why];  return; end
if isempty(d1), r.why = 'kd3_a10_branch_seed has no band_thr20_w4';  return; end
r.expected = [sum(f.nl(1, :)), sum(f.nl(2, :)), sum(f.hl(d1, 1, :)), sum(f.hl(d1, 2, :))];
s0 = M.sid == find(M.seeds == 0, 1);
hd = M.hit(:, strcmp(M.keys, 'band_thr20_w4'));
in = s0 & M.lnS >= 0 & M.lnS < 10;
w1 = in & M.t > f.W(1, 1) & M.t <= f.W(1, 2);
w2 = in & M.t > f.W(2, 1) & M.t <= f.W(2, 2);
r.got = [nnz(w1), nnz(w2), nnz(w1 & hd), nnz(w2 & hd)];
fprintf('  A11-route (annealed seed 0, band_thr20_w4, 12-18 / 18-24): kd3_a10_branch_seed %s, A11 %s\n', ...
        mat2str(r.expected), mat2str(r.got));
end

% ------------------------------------------------------------------------- data for the fits
function Cc = kd3_a11_cells(M, W, S3, ph)
% fit cells: the caustics inside the windows, grouped by seed, record moment and ln S rounded to
% S3.A11_LNS_ROUND (0: every caustic its own cell). in: the caustics used; ic: their cell.
nW = size(W, 1);
j = zeros(numel(M.t), 1);
for q = 1:nW, j(M.t > W(q, 1) & M.t <= W(q, 2)) = q; end
in = find(j > 0);
mo = round(M.t(in) * M.nsub);
if S3.A11_LNS_ROUND > 0
    lb = round(M.lnS(in) / S3.A11_LNS_ROUND);
    [~, ~, ic] = unique([M.sid(in), mo, lb], 'rows');
else
    ic = (1:numel(in)).';
end
nc = max([ic; 0]);
Cc = struct('in', in, 'ic', ic, 'nW', nW, 'ncaus', numel(in));
Cc.n = accumarray(ic, 1, [nc 1]);
Cc.x = accumarray(ic, M.lnS(in), [nc 1]) ./ max(Cc.n, 1);
Cc.t = accumarray(ic, M.t(in), [nc 1]) ./ max(Cc.n, 1);         % one record moment per cell: its t
Cc.z = log(kd3_a10_sdrift(Cc.t, ph.Tau));
Cc.tt = Cc.t / 10;
Cc.j = accumarray(ic, j(in), [nc 1], @max);
Cc.sid = accumarray(ic, M.sid(in), [nc 1], @max);
Cc.zmid = log(kd3_a10_sdrift(mean(W, 2), ph.Tau));
Cc.nj = accumarray(j(in), 1, [nW 1]);                                    % caustics per window
Cc.njs = accumarray([j(in), M.sid(in)], 1, [nW numel(M.seeds)]);        % ... and per seed
end

function D = kd3_a11_data(Cc, y)
D = struct('x', Cc.x, 'z', Cc.z, 'tt', Cc.tt, 'j', Cc.j, 'sid', Cc.sid, 'n', Cc.n, 'y', y, ...
           'nW', Cc.nW, 'zmid', Cc.zmid);
end

function B = kd3_a11_bins(M, Cc, S3, ph)
% counts and hits per seed, window and bin of width A11_BIN, from every caustic's own ln S (no
% grouping), on the raw ln S axis and on u = ln S - ln S_drift(t); bin k covers [k, k + 1) A11_BIN
in = Cc.in;  j = Cc.j(Cc.ic);  s = M.sid(in);
ns = numel(M.seeds);  nW = Cc.nW;  nd = numel(M.keys);
x = M.lnS(in);  u = x - log(kd3_a10_sdrift(M.t(in), ph.Tau));
B = struct('bin', S3.A11_BIN);
axn = {'raw', 'u'};  vals = {x, u};
for a = 1:2
    k = floor(vals{a} / S3.A11_BIN);
    k0 = min(k);  nb = max(k) - k0 + 1;
    sub = [s, j, k - k0 + 1];
    N = accumarray(sub, 1, [ns nW nb]);
    H = zeros(ns, nW, nb, nd);
    for di = 1:nd
        H(:, :, :, di) = accumarray(sub, double(M.hit(in, di)), [ns nW nb]);
    end
    B.(axn{a}) = struct('lo', (k0:k0 + nb - 1) * S3.A11_BIN, 'N', N, 'H', H);
end
end

% ------------------------------------------------------------------------- one mode
function o = kd3_a11_mode(M, W, S3, ph)
% every definition of one mode: fits, bootstrap, leave-one-seed-out, alignment scores
nW = size(W, 1);  ns = numel(M.seeds);  nd = numel(M.keys);
Cc = kd3_a11_cells(M, W, S3, ph);
if Cc.ncaus == 0, error('Stage 3: A11 %s: no caustic record lies in any window.', M.mode); end
o = struct('mode', M.mode, 'seeds', M.seeds, 'keys', {M.keys}, 'missing', {M.missing}, ...
           'primary', S3.A11_PRIMARY, 'W', W, 'Cf', M.Cf, 'mid', mean(W, 2).', 'nj', Cc.nj.', ...
           'njs', Cc.njs, 'ncaus', Cc.ncaus, 'ncells', numel(Cc.n), 'lns_round', S3.A11_LNS_ROUND, ...
           'boot', S3.A11_BOOT, 'boot_rng', S3.A11_BOOT_RNG, 'skipped', {M.skipped});
zc = log(kd3_a10_sdrift(M.t(Cc.in), ph.Tau));
o.zbar = (accumarray(Cc.j(Cc.ic), zc, [nW 1]) ./ max(Cc.nj, 1)).';      % mean ln S_drift per window
o.bins = kd3_a11_bins(M, Cc, S3, ph);
% the resamples: rng(A11_BOOT_RNG) here, so every definition of the mode sees the same draws
rng(S3.A11_BOOT_RNG, 'twister');
dr = randi(ns, ns, S3.A11_BOOT);
cnt = zeros(S3.A11_BOOT, ns);
for b = 1:S3.A11_BOOT, cnt(b, :) = accumarray(dr(:, b), 1, [ns 1]).'; end
[U, ~, iu] = unique(cnt, 'rows');
o.n_multisets = size(U, 1);
fprintf(['  A11 %s: %s caustic records in %d windows (%s fit cells), %s; %d resamples = %d distinct ' ...
         'seed multisets\n'], M.mode, kd3_big(Cc.ncaus), nW, kd3_big(numel(Cc.n)), kd3_seeds_text(M.seeds), ...
        S3.A11_BOOT, size(U, 1));
if ns < 2, fprintf('  A11 %s: one seed only, so the bootstrap has no spread and there is no leave-one-out.\n', M.mode); end
o.d = cell(1, nd);
for di = 1:nd
    t1 = tic;
    y = accumarray(Cc.ic, double(M.hit(Cc.in, di)), [numel(Cc.n) 1]);
    D = kd3_a11_data(Cc, y);
    pol = strcmp(S3.A11_POLISH, 'all') || (strcmp(S3.A11_POLISH, 'primary') && strcmp(M.keys{di}, S3.A11_PRIMARY));
    r = kd3_a11_def(D, o.bins, di, U, iu, S3, pol);
    r.key = M.keys{di};
    r.nhit = sum(y);
    o.d{di} = r;
    fprintf('    %-16s gamma %6.2f [%6.2f, %6.2f]  dlogL raw %8.1f drift %8.1f  score raw %.4f u %.4f  (%.0f s)\n', ...
            M.keys{di}, r.fit.free.gamma, r.gamma_ci(1), r.gamma_ci(2), r.dLL_raw, r.dLL_drift, ...
            r.score_raw, r.score_u, toc(t1));
end
end

function r = kd3_a11_def(D, B, di, U, iu, S3, pol)
% one mode and definition: free, raw, drift, linear-t and per-window fits on all seeds; the seed
% bootstrap of free and per-window (each distinct multiset U once, mapped back to the draws by iu);
% leave-one-seed-out gamma; the alignment scores
ns = size(U, 2);  nW = D.nW;
kinds = {'free', 'raw', 'drift', 'lint', 'pw'};
w1 = ones(1, ns);
F = struct();
for q = 1:numel(kinds)
    F.(kinds{q}) = kd3_a11_fit(D, w1, kinds{q}, [], pol);
end
r = struct('fit', F);
% descriptive only: caustics of one seed are not independent, so no p-values from these
r.dLL_raw = F.raw.LL - F.free.LL;  r.dLL_drift = F.drift.LL - F.free.LL;  r.dLL_lint = F.lint.LL - F.free.LL;
[r.score_raw, r.score_u, r.score_nbins] = kd3_a11_score(B, w1, F.pw.f, F.pw.h, S3.A11_MIN_BIN, di);
nu = size(U, 1);
gU = NaN(nu, 1);  sU = NaN(nu, nW);  scU = NaN(nu, 2);  okF = false(nu, 1);  okP = false(nu, 1);
for b = 1:nu
    fb = kd3_a11_fit(D, U(b, :), 'free', F.free.th, false);
    pb = kd3_a11_fit(D, U(b, :), 'pw', F.pw.th, false);
    okF(b) = fb.ok;  okP(b) = pb.ok;
    if fb.ok, gU(b) = fb.gamma; end
    if pb.ok
        sU(b, :) = pb.sstar;
        [scU(b, 1), scU(b, 2)] = kd3_a11_score(B, U(b, :), pb.f, pb.h, S3.A11_MIN_BIN, di);
    end
end
r.boot_gamma = gU(iu);  r.boot_sstar = sU(iu, :);  r.boot_score = scU(iu, :);
r.boot_fail_free = mean(~okF(iu));  r.boot_fail_pw = mean(~okP(iu));
r.gamma_ci = kd3_quantile(r.boot_gamma, [0.025 0.975]);
r.sstar_ci = NaN(2, nW);
for j = 1:nW, r.sstar_ci(:, j) = kd3_quantile(r.boot_sstar(:, j), [0.025; 0.975]); end
r.score_raw_ci = kd3_quantile(r.boot_score(:, 1), [0.025 0.975]);
r.score_u_ci = kd3_quantile(r.boot_score(:, 2), [0.025 0.975]);
% the two scores share every resample, so their difference has its own (paired) interval;
% H_raw predicts u - raw > 0, H_drift u - raw < 0
r.score_diff = r.score_u - r.score_raw;
r.score_diff_ci = kd3_quantile(r.boot_score(:, 2) - r.boot_score(:, 1), [0.025 0.975]);
r.loso_gamma = NaN(1, ns);
if ns >= 2
    for s = 1:ns
        w = w1;  w(s) = 0;
        fl = kd3_a11_fit(D, w, 'free', F.free.th, false);
        if fl.ok, r.loso_gamma(s) = fl.gamma; end
    end
end
r.verdict = kd3_a11_verdict(F.free.gamma, r.gamma_ci);
r.agree = kd3_a11_agree(F.free.gamma, r.gamma_ci, r.score_diff_ci);
end

% ------------------------------------------------------------------------- the model and its fit
function [X, off] = kd3_a11_design(E, kind, nW)
% ln S* of each cell = off + X * phi
n = numel(E.x);  off = zeros(n, 1);
switch kind
    case 'free',  X = [ones(n, 1), E.z];          % s0 + gamma ln S_drift(t)
    case 'raw',   X = ones(n, 1);                 % gamma = 0
    case 'drift', X = ones(n, 1);  off = E.z;     % gamma = 1
    case 'lint',  X = [ones(n, 1), E.tt];         % s0 + eta t / 10
    case 'pw',    X = full(sparse((1:n).', E.j, 1, n, nW));   % one s*_j per window
    otherwise,    error('kd3_a11_design: unknown fit %s', kind);
end
end

function [LL, P, G] = kd3_a11_eval(th, E, X, off, nW)
% log-likelihood (binomial cells n, y), P per cell and, if asked, dP / d theta.
% theta = [c; phi; a_1..a_nW; b_1..b_nW], k = exp(c), f_j = logistic(a_j),
% h_j = f_j + (1 - f_j) logistic(b_j); P = f_j + (h_j - f_j) / (1 + exp(k (x - ln S*)))
np = size(X, 2);  n = numel(E.x);
c = th(1);  phi = th(2:1 + np);  a = th(2 + np:1 + np + nW);  b = th(2 + np + nW:1 + np + 2 * nW);
k = exp(c);
v = min(max(k * (E.x - off - X * phi), -700), 700);
g = 1 ./ (1 + exp(v));
f = 1 ./ (1 + exp(-a(:)));  be = 1 ./ (1 + exp(-b(:)));
fj = f(E.j);  bj = be(E.j);
P = fj + (1 - fj) .* bj .* g;
P = min(max(P, 1e-12), 1 - 1e-12);
LL = sum(E.y .* log(P) + (E.n - E.y) .* log(1 - P));
if nargout > 2
    Dj = (1 - fj) .* bj;                      % h_j - f_j
    gg = g .* (1 - g);
    G = zeros(n, 1 + np + 2 * nW);
    G(:, 1) = -Dj .* gg .* v;
    G(:, 2:1 + np) = (Dj .* gg * k) .* X;
    rr = (1:n).';
    G(sub2ind(size(G), rr, 1 + np + E.j)) = fj .* (1 - fj) .* (1 - bj .* g);
    G(sub2ind(size(G), rr, 1 + np + nW + E.j)) = (1 - fj) .* bj .* (1 - bj) .* g;
end
end

function [th, LL, ok] = kd3_a11_lm(th, E, X, off, nW)
% Levenberg-Marquardt on the expected (Fisher) information. A step is kept only if it raises the
% log-likelihood. Converged when the predicted gain of a full Newton step is below 1e-6
% (log-likelihood units); when no step raises it any more, converged only if that gain is below
% 1e-4; not converged after 500 steps.
ok = false;  lam = 1e-3;
[LL, P, G] = kd3_a11_eval(th, E, X, off, nW);
if ~isfinite(LL), return; end
for it = 1:500
    q = P .* (1 - P);
    s = G.' * ((E.y - E.n .* P) ./ q);
    I = G.' * (G .* (E.n ./ q));
    dI = max(diag(I), 1e-12);
    gain = s.' * ((I + 1e-9 * diag(dI)) \ s) / 2;
    if ~isfinite(gain), return; end
    if gain < 1e-6, ok = true;  return; end
    moved = false;
    while lam <= 1e10
        th2 = th + (I + lam * diag(dI)) \ s;
        [LL2, P2] = kd3_a11_eval(th2, E, X, off, nW);
        if isfinite(LL2) && LL2 > LL
            th = th2;  LL = LL2;  P = P2;
            [~, ~, G] = kd3_a11_eval(th, E, X, off, nW);
            lam = max(lam / 10, 1e-9);  moved = true;
            break;
        end
        lam = lam * 10;
    end
    if ~moved, ok = gain < 1e-4;  return; end
end
end

function S = kd3_a11_starts(kind, nW, zmid)
% the grid of starts: s0 in {2, 2.8, 3.5} x c in {0, 0.7}; gamma0 = 0.3 (linear-t: eta0 = 0.3;
% per window: s*_j0 = s0 + 0.3 ln S_drift(window middle)); a_j = -2.5, b_j = 0.5
S = {};
for s0 = [2 2.8 3.5]
    for c = [0 0.7]
        switch kind
            case {'free', 'lint'}, ph = [s0; 0.3];
            case {'raw', 'drift'}, ph = s0;
            case 'pw',             ph = s0 + 0.3 * zmid(:);
        end
        S{end + 1} = [c; ph; -2.5 * ones(nW, 1); 0.5 * ones(nW, 1)]; %#ok<AGROW>
    end
end
end

function ok = kd3_a11_sane(th, kind, nW)
% a fit that ran away counts as failed: anything not finite, k = exp(c) outside [e^-6, e^6],
% a ln S* parameter beyond +-30, or |gamma| / |eta| > 20. (f_j -> 0 or h_j -> 1 is allowed.)
ok = all(isfinite(th)) && abs(th(1)) <= 6;
np = numel(th) - 1 - 2 * nW;
ph = th(2:1 + np);
if any(strcmp(kind, {'free', 'lint'}))
    ok = ok && abs(ph(1)) <= 30 && abs(ph(2)) <= 20;
else
    ok = ok && all(abs(ph) <= 30);
end
end

function F = kd3_a11_pack(F, th, LL, kind, nW)
np = numel(th) - 1 - 2 * nW;
ph = th(2:1 + np);  a = th(2 + np:1 + np + nW);  b = th(2 + np + nW:end);
f = 1 ./ (1 + exp(-a(:)));  be = 1 ./ (1 + exp(-b(:)));
F.th = th;  F.LL = LL;  F.k = exp(th(1));
F.f = f.';  F.h = (f + (1 - f) .* be).';
switch kind
    case 'free',  F.s0 = ph(1);  F.gamma = ph(2);
    case 'raw',   F.s0 = ph(1);  F.gamma = 0;
    case 'drift', F.s0 = ph(1);  F.gamma = 1;
    case 'lint',  F.s0 = ph(1);  F.eta = ph(2);
    case 'pw',    F.sstar = exp(ph(:).');
end
end

function F = kd3_a11_fit(D, w, kind, th0, polish)
% Bernoulli maximum likelihood of one model on the cells D, seed s weighted by w(s) (a seed drawn
% twice counts twice; 0 leaves it out). th0 empty: Levenberg-Marquardt from every start of the grid,
% the best kept, then the fminsearch polish if asked. th0 given (bootstrap, leave-one-seed-out):
% from th0, the grid only if that fails. F.ok false = the fit failed (counted, never used).
nW = D.nW;
ww = w(D.sid);  ww = ww(:);
keep = ww > 0;
E = struct('x', D.x(keep), 'z', D.z(keep), 'tt', D.tt(keep), 'j', D.j(keep), ...
           'n', D.n(keep) .* ww(keep), 'y', D.y(keep) .* ww(keep));
F = struct('kind', kind, 'ok', false, 'LL', -Inf, 'th', [], 'nstart_ok', 0, 'nstart_best', 0, ...
           'polish_gain', NaN, 'k', NaN, 's0', NaN, 'gamma', NaN, 'eta', NaN, 'sstar', NaN(1, nW), ...
           'f', NaN(1, nW), 'h', NaN(1, nW), 'n', sum(E.n), 'ncells', numel(E.x));
if isempty(E.x) || any(accumarray(E.j, E.n, [nW 1]) == 0), return; end    % a window left empty
[X, off] = kd3_a11_design(E, kind, nW);
if ~isempty(th0)
    [th, LL, ok] = kd3_a11_lm(th0, E, X, off, nW);
    if ok && kd3_a11_sane(th, kind, nW)
        F = kd3_a11_pack(F, th, LL, kind, nW);
        F.ok = true;  F.nstart_ok = 1;  F.nstart_best = 1;
        return;
    end
end
S = kd3_a11_starts(kind, nW, D.zmid);
LLs = NaN(1, numel(S));  best = -Inf;  thb = [];
for i = 1:numel(S)
    [th, LL, ok] = kd3_a11_lm(S{i}, E, X, off, nW);
    if ok && kd3_a11_sane(th, kind, nW)
        LLs(i) = LL;
        if LL > best, best = LL;  thb = th; end
    end
end
if isempty(thb), return; end
F.nstart_ok = nnz(isfinite(LLs));  F.nstart_best = nnz(LLs >= best - 0.01);
if polish
    ntot = sum(E.n);
    obj = @(t) -kd3_a11_eval(t, E, X, off, nW) / ntot;
    opt = optimset('MaxFunEvals', 2e4, 'MaxIter', 2e4, 'TolX', 1e-6, 'TolFun', 1e-12, 'Display', 'off');
    [thp, fp] = fminsearch(obj, thb, opt);
    LLp = -fp * ntot;
    F.polish_gain = LLp - best;
    if LLp > best && kd3_a11_sane(thp, kind, nW), thb = thp;  best = LLp; end
end
F = kd3_a11_pack(F, thb, best, kind, nW);
F.ok = true;
end

function [sr, su, nb] = kd3_a11_score(B, w, f, h, minb, di)
% alignment score per axis (raw ln S, u): in every (window, bin) with >= minb caustics (seeds
% weighted by w), q = (p - f_j) / (h_j - f_j) with the per-window fit's floor and plateau; then the
% mean, over bins filled in >= 3 windows, of the variance (n - 1) of q across windows. Lower = the
% windows line up better on that axis.
out = NaN(1, 2);  nb = [0 0];  axn = {'raw', 'u'};
if any(isnan(f)) || any(isnan(h)), sr = NaN;  su = NaN;  return; end
for a = 1:2
    Bx = B.(axn{a});
    sz = size(Bx.N);  sz(end + 1:3) = 1;
    N = reshape(sum(Bx.N .* w(:), 1), sz(2), sz(3));
    H = reshape(sum(Bx.H(:, :, :, di) .* w(:), 1), sz(2), sz(3));
    ok = N >= minb;
    q = (H ./ N - f(:)) ./ (h(:) - f(:));
    q(~ok) = NaN;
    full = sum(ok, 1) >= 3;
    if any(full)
        out(a) = mean(var(q(:, full), 0, 1, 'omitnan'));
        nb(a) = nnz(full);
    end
end
sr = out(1);  su = out(2);
end

function g = kd3_a11_synthetic(M, W, S3, ph)
% A11-synthetic / A11-power: the real (t, ln S) of every annealed seed in the used windows; 20 sets
% of outcomes drawn from the model with k = 1.5, s0 = 3.3, f_j = 0.07, h_j = 0.45 and gamma = 0, then
% gamma = 1 (rng 12); the free fit of each (no polish). Returns 2 x 20 recovered gammas. (One draw on
% one seed scatters by about +-0.7 around the truth, so a single draw cannot be held to a narrow
% tolerance.)
nrep = 20;  nW = size(W, 1);
Cc = kd3_a11_cells(M, W, S3, ph);
x = M.lnS(Cc.in);  z = log(kd3_a10_sdrift(M.t(Cc.in), ph.Tau));
rng(12, 'twister');
g = NaN(2, nrep);  gt = [0 1];
lgt = @(p) log(p / (1 - p));
for q = 1:2
    P = 0.07 + (0.45 - 0.07) ./ (1 + exp(1.5 * (x - 3.3 - gt(q) * z)));
    th0 = [log(1.5); 3.3; gt(q); lgt(0.07) * ones(nW, 1); lgt(0.38 / 0.93) * ones(nW, 1)];
    for i = 1:nrep
        y = accumarray(Cc.ic, double(rand(numel(x), 1) < P), [numel(Cc.n) 1]);
        F = kd3_a11_fit(kd3_a11_data(Cc, y), ones(1, numel(M.seeds)), 'free', th0, false);
        if F.ok, g(q, i) = F.gamma; end
    end
end
end

function s = kd3_a11_verdict(g, ci)
% the wording rules of the prompt (Section 9)
if isnan(g), s = 'the free fit failed';  return; end
if any(isnan(ci)), s = sprintf('gamma = %.2f, no bootstrap interval', g);  return; end
lo = ci(1);  hi = ci(2);
if hi < 0
    s = sprintf('S* falls with birth time: gamma = %.2f [%.2f, %.2f], below both hypotheses', g, lo, hi);
elseif lo > 1
    s = sprintf('S* rises faster than S_drift: gamma = %.2f [%.2f, %.2f], above both hypotheses', g, lo, hi);
else
    in0 = lo <= 0 && 0 <= hi;  in1 = lo <= 1 && 1 <= hi;
    if in0 && ~in1
        s = sprintf('consistent with H_raw (S* fixed): gamma = %.2f [%.2f, %.2f]', g, lo, hi);
    elseif in1 && ~in0
        s = sprintf('consistent with H_drift (S* moves like S_drift): gamma = %.2f [%.2f, %.2f]', g, lo, hi);
    else
        s = sprintf('undecided: gamma = %.2f [%.2f, %.2f]', g, lo, hi);
    end
end
end

function c = kd3_a11_class(g, ci)
% the verdict as a class: raw, drift, falls, rises, undecided (or none: no interval)
c = 'none';
if isnan(g) || any(isnan(ci)), return; end
in0 = ci(1) <= 0 && 0 <= ci(2);  in1 = ci(1) <= 1 && 1 <= ci(2);
if ci(2) < 0, c = 'falls';
elseif ci(1) > 1, c = 'rises';
elseif in0 && ~in1, c = 'raw';
elseif in1 && ~in0, c = 'drift';
else, c = 'undecided';
end
end

function s = kd3_a11_agree(g, ci, dci)
% Section 4: the model-light alignment score must agree with the model, or the text says so.
% The score compares only two axes (raw ln S, u), so it can favour one of them or neither.
m = kd3_a11_class(g, ci);
if any(isnan(dci)), s = 'alignment score: no interval';  return; end
if dci(1) > 0, a = 'raw'; elseif dci(2) < 0, a = 'drift'; else, a = 'none'; end
at = struct('raw', 'favours raw ln S (H_raw)', 'drift', 'favours u (H_drift)', 'none', 'favours neither axis');
if strcmp(m, a) && ~strcmp(a, 'none')
    s = sprintf('alignment score agrees with the model: both favour H_%s', a);
elseif strcmp(m, 'undecided') && strcmp(a, 'none')
    s = 'alignment score agrees with the model: neither decides';
elseif strcmp(m, 'falls') && strcmp(a, 'raw')
    s = ['alignment score favours raw ln S and the model finds S* falling with birth time: both reject H_drift ' ...
         '(the score compares only raw ln S and u, so it cannot show the fall)'];
elseif strcmp(m, 'rises') && strcmp(a, 'drift')
    s = ['alignment score favours u and the model finds S* rising faster than S_drift: both reject H_raw ' ...
         '(the score compares only raw ln S and u)'];
elseif strcmp(m, 'none')
    s = sprintf('alignment score %s; the model has no gamma interval', at.(a));
elseif strcmp(a, 'none') || strcmp(m, 'undecided')
    s = sprintf('alignment score %s, the model says %s: one of them is inconclusive, no contradiction', at.(a), m);
else
    s = sprintf('alignment score DISAGREES with the model: the score %s, the model says %s', at.(a), m);
end
end

function kd3_a11_print(A, S3)
% the primary result first, then every mode and definition
md = fieldnames(A).';
fprintf('\n==================== A11 results ====================\n');
if isfield(A, 'annealed')
    o = A.annealed;  r = o.d{strcmp(o.keys, o.primary)};
    fprintf('PRIMARY (annealed, %s): %s\n', o.primary, r.verdict);
    fprintf('  logL raw - free %.1f, drift - free %.1f, linear-t - free %.1f (descriptive; no p-values)\n', ...
            r.dLL_raw, r.dLL_drift, r.dLL_lint);
    fprintf('  leave-one-seed-out gamma: %s\n', mat2str(r.loso_gamma, 3));
    fprintf('  alignment score: raw ln S %.4f [%.4f, %.4f], u %.4f [%.4f, %.4f] (lower = windows line up)\n', ...
            r.score_raw, r.score_raw_ci(1), r.score_raw_ci(2), r.score_u, r.score_u_ci(1), r.score_u_ci(2));
    fprintf('  u - raw %.4f [%.4f, %.4f]; %s\n', r.score_diff, r.score_diff_ci(1), r.score_diff_ci(2), r.agree);
    fprintf('  S*_j (per-window fit) with seed-bootstrap 95%%:\n');
    for j = 1:size(o.W, 1)
        fprintf('    cycles %4g-%-4g  S* %8.2f [%8.2f, %8.2f]  (%s caustic records)\n', o.W(j, 1), o.W(j, 2), ...
                r.fit.pw.sstar(j), r.sstar_ci(1, j), r.sstar_ci(2, j), kd3_big(o.nj(j)));
    end
    fprintf('  failed bootstrap fits: free %.1f%%, per-window %.1f%%\n', 100 * r.boot_fail_free, 100 * r.boot_fail_pw);
else
    fprintf('PRIMARY (annealed, %s): not computed (no annealed run files).\n', S3.A11_PRIMARY);
end
for mi = 1:numel(md)
    o = A.(md{mi});
    fprintf('\n%s (%s; windows %s):\n', md{mi}, kd3_seeds_text(o.seeds), mat2str(o.W));
    for di = 1:numel(o.keys)
        r = o.d{di};
        fprintf('  %-16s %s; %s\n', o.keys{di}, r.verdict, r.agree);
    end
end
fprintf('=====================================================\n');
end

function K = kd3_a11_checks(K, R, S3, Z)
src = 'A11';
sm = mean(Z.syn, 2, 'omitnan').';  ss = std(Z.syn, 0, 2, 'omitnan').';
K = kd3_ck(K, 'A11-synthetic', ['free fit on 20 sets of outcomes drawn from the model (k 1.5, s0 3.3, f 0.07, ' ...
           'h 0.45) at the real (t, ln S) of every annealed seed: |mean recovered gamma - truth| in units of ' ...
           'the scatter, truth 0 and 1'], 1, abs(sm - [0 1]) ./ ss, 0, 'le', src, Z.syn_why, ...
           sprintf('mean gamma %.2f (truth 0) and %.2f (truth 1)', sm(1), sm(2)));
K = kd3_ck(K, 'A11-power', ['scatter (sd) of the recovered gamma for truth 0 and 1 if records were independent ' ...
           '(they are not: the real scatter over seeds is larger)'], [], ss, 0, 'info', src, Z.syn_why, ...
           ['these windows and seeds ' kd3_ternary(max(Z.syn(1, :)) < min(Z.syn(2, :)), 'can at best', ...
           'can NOT reliably') ' tell gamma = 0 from gamma = 1']);
dn = '';
if ~isempty(Z.drop)
    dn = ['dropped: ' strjoin(arrayfun(@(i) sprintf('%g-%g', Z.drop(i, 1), Z.drop(i, 2)), 1:size(Z.drop, 1), ...
          'UniformOutput', false), ', ')];
end
K = kd3_ck(K, 'A11-windows', 'every window used ends at or before Cf - MINLIFE - 1', Z.lim, Z.Wmax, 0, 'le', ...
           src, kd3_ternary(isnan(Z.lim), 'no mode was read', ''), dn);
K = kd3_ck(K, 'A11-windows-dropped', 'windows of S3.A11_WINDOWS dropped (outside [1, Cf - MINLIFE - 1])', [], ...
           size(Z.drop, 1), 0, 'info', src, '', kd3_ternary(isempty(dn), 'none dropped', dn));
md = {};  fb = [];  fbP = NaN;  pg = [];
for mo = {'annealed', 'quenched', 'cosine'}
    if isfield(R.m, mo{1}) && isfield(R.m.(mo{1}), 'a11'), md{end + 1} = mo{1}; end %#ok<AGROW>
end
for i = 1:numel(md)
    o = R.m.(md{i}).a11;
    cn = strjoin(arrayfun(@(j) sprintf('%g-%g: %d', o.W(j, 1), o.W(j, 2), o.nj(j)), 1:numel(o.nj), ...
                 'UniformOutput', false), ', ');
    K = kd3_ck(K, 'A11-counts', sprintf('%s: fewest caustic records in a used window (all seeds; >= 300)', md{i}), ...
               [300 Inf], min(o.nj), 0, 'either-range', src, '', cn);
    for di = 1:numel(o.d)
        r = o.d{di};
        fb = [fb, r.boot_fail_free, r.boot_fail_pw]; %#ok<AGROW>
        if strcmp(md{i}, 'annealed') && strcmp(o.keys{di}, o.primary)
            fbP = max(r.boot_fail_free, r.boot_fail_pw);
        end
        for q = {'free', 'raw', 'drift', 'lint', 'pw'}
            if ~isnan(r.fit.(q{1}).polish_gain), pg(end + 1) = r.fit.(q{1}).polish_gain; end %#ok<AGROW>
        end
    end
end
K = kd3_ck(K, 'A11-bootstrap', 'share of bootstrap fits (free and per-window, every mode and definition) that failed', ...
           0.05, mean(fb), 0, 'le', src, kd3_ternary(isempty(fb), 'no A11 results', ''), ...
           sprintf('primary (annealed): %.3f', fbP));
K = kd3_ck(K, 'A11-route', ['annealed seed 0, band_thr20_w4, 0 <= ln S < 10: [caustics 12-18, 18-24, hits 12-18, ' ...
           '18-24] from kd3_a10_branch_seed and from the A11 data'], Z.route.expected, Z.route.got, 0, 'abs', src, ...
           Z.route.why, '');
K = kd3_ck(K, 'A11-optimiser', ['largest log-likelihood gain of the fminsearch polish over the Levenberg-Marquardt ' ...
           'optimum (S3.A11_POLISH fits)'], 0.01, max([pg, -Inf]), 0, 'le', src, ...
           kd3_ternary(isempty(pg), 'no polished fit (S3.A11_POLISH = ''none'')', ''), '');
end

% ------------------------------------------------------------------------- tables
function kd3_a11_tables(R, S3)
% A11_fits.csv: every fit's parameters and log-likelihood (+ bootstrap, leave-one-out and scores on
% the free and per-window rows); A11_table.csv: binned counts and hits per seed and pooled
if ~S3.SAVE, return; end
md = {};
for mo = {'annealed', 'quenched', 'cosine'}
    if isfield(R.m, mo{1}) && isfield(R.m.(mo{1}), 'a11'), md{end + 1} = mo{1}; end %#ok<AGROW>
end
if isempty(md), return; end
nWm = max(cellfun(@(m) size(R.m.(m).a11.W, 1), md));
jw = @(p) arrayfun(@(j) sprintf('%s %d', p, j), 1:nWm, 'UniformOutput', false);
head = [{'mode', 'definition', 'primary', 'fit', 'caustic records', 'fit cells', 'seeds', 'windows', 'logL', ...
         'logL - free', 'k', 's0', 'gamma', 'eta'}, jw('f window'), jw('h window'), jw('S* window'), ...
        jw('S* 2.5% window'), jw('S* 97.5% window'), {'gamma boot 2.5%', 'gamma boot 97.5%', 'failed bootstrap fits', ...
        'leave-one-seed-out gamma', 'score raw lnS', 'score raw 2.5%', 'score raw 97.5%', 'score u', 'score u 2.5%', ...
        'score u 97.5%', 'score u - raw', 'score u - raw 2.5%', 'score u - raw 97.5%', 'starts converged', ...
        'starts within 0.01 of the best', 'fminsearch polish gain', 'verdict', 'alignment score vs model'}];
rows = {};
pad = @(v) [v(:).', NaN(1, nWm - numel(v))];
for i = 1:numel(md)
    o = R.m.(md{i}).a11;
    wt = strjoin(arrayfun(@(j) sprintf('%g-%g', o.W(j, 1), o.W(j, 2)), 1:size(o.W, 1), 'UniformOutput', false), ' ');
    for di = 1:numel(o.keys)
        r = o.d{di};
        for q = {'free', 'raw', 'drift', 'lint', 'pw'}
            F = r.fit.(q{1});
            isF = strcmp(q{1}, 'free');  isP = strcmp(q{1}, 'pw');
            sc = NaN(1, 9);  gci = NaN(1, 2);  fail = NaN;  lo = '';  sci = NaN(2, nWm);
            if isF
                gci = r.gamma_ci;  fail = r.boot_fail_free;  lo = mat2str(r.loso_gamma, 4);
            end
            if isP
                sci(:, 1:size(r.sstar_ci, 2)) = r.sstar_ci;  fail = r.boot_fail_pw;
                sc = [r.score_raw, r.score_raw_ci, r.score_u, r.score_u_ci, r.score_diff, r.score_diff_ci];
            end
            rows(end + 1, :) = [{md{i}, o.keys{di}, double(strcmp(o.keys{di}, o.primary)), q{1}, F.n, F.ncells, ...
                                 kd3_seeds_text(o.seeds), wt, F.LL, F.LL - r.fit.free.LL, F.k, F.s0, F.gamma, F.eta}, ...
                                num2cell(pad(F.f)), num2cell(pad(F.h)), num2cell(pad(F.sstar)), num2cell(sci(1, :)), ...
                                num2cell(sci(2, :)), {gci(1), gci(2), fail, lo}, num2cell(sc), ...
                                {F.nstart_ok, F.nstart_best, F.polish_gain, kd3_ternary(isF, r.verdict, ''), ...
                                 kd3_ternary(isF, r.agree, '')}]; %#ok<AGROW>
        end
    end
end
kd3_write_csv(fullfile(S3.FOLDER, 'A11_fits.csv'), head, rows);
head = {'mode', 'definition', 'axis', 'seed', 'window from', 'window to', 'bin from', 'bin to', 'caustic records', ...
        'inside a branch', 'chance'};
rows = {};
for i = 1:numel(md)
    o = R.m.(md{i}).a11;
    for di = 1:numel(o.keys)
        for axn = {'raw', 'u'}
            Bx = o.bins.(axn{1});
            for s = 0:numel(o.seeds)
                if s == 0
                    N = reshape(sum(Bx.N, 1), size(Bx.N, 2), []);
                    H = reshape(sum(Bx.H(:, :, :, di), 1), size(Bx.N, 2), []);  sl = 'all';
                else
                    N = reshape(Bx.N(s, :, :), size(Bx.N, 2), []);
                    H = reshape(Bx.H(s, :, :, di), size(Bx.N, 2), []);  sl = o.seeds(s);
                end
                for j = 1:size(N, 1)
                    for b = find(N(j, :) > 0)
                        rows(end + 1, :) = {md{i}, o.keys{di}, kd3_ternary(strcmp(axn{1}, 'raw'), 'ln S', ...
                                            'u = ln S - ln S_drift(t)'), sl, o.W(j, 1), o.W(j, 2), Bx.lo(b), ...
                                            Bx.lo(b) + o.bins.bin, N(j, b), H(j, b), H(j, b) / N(j, b)}; %#ok<AGROW>
                    end
                end
            end
        end
    end
end
kd3_write_csv(fullfile(S3.FOLDER, 'A11_table.csv'), head, rows);
fprintf('A11 tables: A11_fits.csv and A11_table.csv in %s\n', S3.FOLDER);
end

% ------------------------------------------------------------------------- figures
function kd3_a11_figures(R, S3)
% Only the A11 figures, one panel per figure, with the loop of kd3_a10_figures. S3.FIGS: 'all' or
% a list of prefixes; a list without any 'A11' prefix draws every A11 figure.
md = {};
for mo = {'annealed', 'quenched', 'cosine'}
    if isfield(R.m, mo{1}) && isfield(R.m.(mo{1}), 'a11'), md{end + 1} = mo{1}; end %#ok<AGROW>
end
L = cell(0, 2);
for i = 1:numel(md), L(end + 1, :) = {sprintf('A11a_%s_raw', md{i}), @(ax, R, S3) kd3_a11_panel_ab(ax, R, S3, md{i}, 'raw')}; end %#ok<AGROW>
for i = 1:numel(md), L(end + 1, :) = {sprintf('A11b_%s_drift', md{i}), @(ax, R, S3) kd3_a11_panel_ab(ax, R, S3, md{i}, 'u')}; end %#ok<AGROW>
for i = 1:numel(md), L(end + 1, :) = {sprintf('A11c_%s_Sstar', md{i}), @(ax, R, S3) kd3_a11_panel_c(ax, R, S3, md{i})}; end %#ok<AGROW>
L(end + 1, :) = {'A11d_gamma_by_definition', @kd3_a11_panel_d};
want = true(size(L, 1), 1);
if iscell(S3.FIGS) || ~strcmpi(S3.FIGS, 'all')
    pre = cellstr(S3.FIGS);
    pre = pre(strncmp(pre, 'A11', 3));
    if ~isempty(pre), want = cellfun(@(n) any(cellfun(@(p) strncmp(n, p, numel(p)), pre)), L(:, 1)); end
end
if S3.SAVE && ~isfolder(S3.FOLDER), mkdir(S3.FOLDER); end
fprintf('Drawing %d A11 figures ...\n', nnz(want));
nbad = 0;
for i = find(want).'
    name = L{i, 1};  fn = L{i, 2};
    try
        T0 = fn([], R, S3);
        [f, ax] = kd3_fig(S3, name, T0.ttl, T0.sub);
        T = fn(ax, R, S3);
        if S3.SAVE && ~isempty(T.head)
            kd3_write_csv(fullfile(S3.FOLDER, [name '.csv']), T.head, T.rows);
        end
        kd3_save(f, S3, name);
    catch err
        nbad = nbad + 1;
        fprintf('  figure %s failed: %s (%s, line %d)\n', name, err.message, err.stack(1).name, err.stack(1).line);
    end
end
fprintf('A11 figures done (%d failed); PNG, .fig and CSV in %s\n', nbad, S3.FOLDER);
end

function [o, why] = kd3_a11_get(R, mode)
o = [];  why = '';
if ~isfield(R.m, mode) || ~isfield(R.m.(mode), 'a11')
    why = sprintf('no A11 results for %s: run with S3.A11_ONLY = true and ''%s'' in S3.A11_MODES', mode, mode);
    return;
end
o = R.m.(mode).a11;
end

function s = kd3_a11_ci(v, ci)
s = sprintf('%.3g [%.3g, %.3g]', v, ci(1), ci(2));
end

function s = kd3_a11_tex(s)
% plain verdict text -> TeX for a title (S_drift, H_raw, H_drift as subscripts)
s = strrep(strrep(strrep(s, 'S_drift', 'S_{drift}'), 'H_raw', 'H_{raw}'), 'H_drift', 'H_{drift}');
end

function [lo, hi] = kd3_a11_wilson(h, n)
% binomial 95% interval (Wilson) of h hits in n trials; treats the trials as independent
z = 1.959964;  p = h ./ n;
den = 1 + z^2 ./ n;  cen = (p + z^2 ./ (2 * n)) ./ den;
hw = z * sqrt(p .* (1 - p) ./ n + z^2 ./ (4 * n.^2)) ./ den;
lo = cen - hw;  hi = cen + hw;
end

function kd3_a11_vbars(ax, x, lo, hi, col)
% vertical bars from lo to hi at x, one line object, kept out of the legend
x = x(:).';  lo = lo(:).';  hi = hi(:).';
if isempty(x), return; end
X = [x; x; NaN(size(x))];  Y = [lo; hi; NaN(size(x))];
kd3_plot(ax, X(:), Y(:), '-', col, '', 1);
end

function T = kd3_a11_panel_ab(ax, R, S3, mode, which)
% A11a (raw ln S) / A11b (u = ln S - ln S_drift(t)): chance per bin and window, primary definition,
% with each window's curve from the free fit at that window's mean ln S_drift(t)
nm = kd3_ternary(strcmp(which, 'raw'), 'A11a', 'A11b');
[o, why] = kd3_a11_get(R, mode);
if ~isempty(why), T = kd3_missing(ax, nm, why);  return; end
dp = find(strcmp(o.keys, o.primary), 1);
r = o.d{dp};  F = r.fit.free;  nW = size(o.W, 1);
dci = r.score_diff_ci;
if isnan(r.score_diff) || any(isnan(dci))
    lowr = 'alignment score not computed for both axes';
elseif dci(1) > 0
    lowr = 'windows line up better on raw ln S (as H_{raw} predicts)';
elseif dci(2) < 0
    lowr = 'windows line up better on u (as H_{drift} predicts)';
else
    lowr = 'no clear difference in how the windows line up';
end
ttl = sprintf('%s: %s; score raw %s, u %s, u - raw %s', mode, lowr, kd3_a11_ci(r.score_raw, r.score_raw_ci), ...
              kd3_a11_ci(r.score_u, r.score_u_ci), kd3_a11_ci(r.score_diff, dci));
sub = sprintf(['%s, %s, %s caustic records, %s. Points: bins of %.2f with >= %d records (all seeds); bars: ' ...
               'binomial 95%% (caustic records treated as independent; see A11c for the seed bootstrap); lines: ' ...
               'free fit (gamma = %.2f) at each window''s mean ln S_{drift}(t), dotted where the window has no drawn bin. Score: variance of (p - f_j)/(h_j - f_j) ' ...
               'across windows (per-window fit), mean over bins in >= 3 windows; [seed bootstrap 95%%]. %s'], ...
              mode, kd3_seeds_text(o.seeds), kd3_big(o.ncaus), kd3_keytext(o.primary), S3.A11_BIN, ...
              S3.A11_MIN_BIN, F.gamma, kd3_a11_tex(r.agree));
T = kd3_T(ttl, sub);
if isempty(ax), return; end
Bx = o.bins.(which);
N = reshape(sum(Bx.N, 1), nW, []);  H = reshape(sum(Bx.H(:, :, :, dp), 1), nW, []);
xc = Bx.lo + o.bins.bin / 2;
okA = N >= S3.A11_MIN_BIN;
if ~any(okA(:)), T = kd3_missing(ax, nm, sprintf('no bin holds %d records', S3.A11_MIN_BIN));  return; end
xr = [min(Bx.lo(any(okA, 1))), max(Bx.lo(any(okA, 1))) + o.bins.bin];
xs = linspace(xr(1), xr(2), 200);
col = kd3_steps(nW);
rows = {};
for j = 1:nW
    ok = okA(j, :);
    p = H(j, :) ./ N(j, :);
    [lo, hi] = kd3_a11_wilson(H(j, :), N(j, :));
    kd3_a11_vbars(ax, xc(ok), lo(ok), hi(ok), col(j, :));
    kd3_plot(ax, xc(ok), p(ok), 'o', col(j, :), sprintf('cycles %g-%g (%s records)', o.W(j, 1), o.W(j, 2), ...
             kd3_big(o.nj(j))), 1.2, 'MarkerSize', 4);
    lnS = xs + kd3_ternary(strcmp(which, 'raw'), 0, o.zbar(j));
    Pc = F.f(j) + (F.h(j) - F.f(j)) ./ (1 + exp(F.k * (lnS - F.s0 - F.gamma * o.zbar(j))));
    ins = false(size(xs));
    if any(ok), ins = xs >= min(Bx.lo(ok)) & xs <= max(Bx.lo(ok)) + o.bins.bin; end
    Pin = Pc;  Pin(~ins) = NaN;  Pout = Pc;  Pout(ins) = NaN;
    kd3_plot(ax, xs, Pin, '-', col(j, :), '', 1.8);
    kd3_plot(ax, xs, Pout, ':', col(j, :), '', 1.0);      % beyond the window's data
    lnc = xc + kd3_ternary(strcmp(which, 'raw'), 0, o.zbar(j));
    Pb = F.f(j) + (F.h(j) - F.f(j)) ./ (1 + exp(F.k * (lnc - F.s0 - F.gamma * o.zbar(j))));
    for b = find(N(j, :) > 0)
        rows(end + 1, :) = {o.W(j, 1), o.W(j, 2), Bx.lo(b), Bx.lo(b) + o.bins.bin, N(j, b), H(j, b), p(b), ...
                            lo(b), hi(b), double(ok(b)), Pb(b), o.zbar(j)}; %#ok<AGROW>
    end
end
xlim(ax, xr);  ylim(ax, [0 1]);
if strcmp(which, 'raw')
    xlabel(ax, 'ln S at the caustic');
else
    xlabel(ax, 'u = ln(S / S_{drift}(t)) at the caustic');
end
ylabel(ax, 'chance the caustic is inside a branch');
kd3_legend(ax, 'northeast');
T.head = {'window from', 'window to', 'bin from', 'bin to', 'caustic records', 'inside a branch', 'chance', ...
          'binomial 95% low', 'binomial 95% high', 'drawn (>= A11_MIN_BIN)', 'free fit at bin centre', ...
          'window mean ln S_drift(t)'};
T.rows = rows;
end

function T = kd3_a11_panel_c(ax, R, S3, mode)
% A11c: S*_j of the per-window fit with seed-bootstrap 95% intervals against the window middle (log
% y); H_raw flat at the caustic-weighted geometric mean, H_drift proportional to S_drift(t) through
% that mean at the weighted mean middle; the free fit's S*(t) for reference
C = kd3_palette();
[o, why] = kd3_a11_get(R, mode);
if ~isempty(why), T = kd3_missing(ax, 'A11c', why);  return; end
dp = find(strcmp(o.keys, o.primary), 1);
r = o.d{dp};  pw = r.fit.pw;  F = r.fit.free;  nW = size(o.W, 1);
if ~pw.ok, T = kd3_missing(ax, 'A11c', 'the per-window fit failed');  return; end
nj = o.nj;  mid = o.mid;
gm = exp(sum(nj .* log(pw.sstar)) / sum(nj));
tb = sum(nj .* mid) / sum(nj);
ttl = sprintf('%s: %s; logL raw - free %.1f, drift - free %.1f', mode, kd3_a11_tex(r.verdict), r.dLL_raw, r.dLL_drift);
sub = sprintf(['%s, %s, %s caustic records, %s. S*_j: per-window fit (shared k, own floor and plateau); bars: ' ...
               'seed bootstrap 95%% (%d resamples, %d distinct seed multisets); leave-one-seed-out gamma %s; ' ...
               'linear-t logL - free %.1f. The test separates "S* fixed" from "S* moves like S_{drift}", not ' ...
               'cause; logL differences are descriptive (no p-values)'], mode, kd3_seeds_text(o.seeds), ...
              kd3_big(o.ncaus), kd3_keytext(o.primary), o.boot, o.n_multisets, mat2str(r.loso_gamma, 2), r.dLL_lint);
T = kd3_T(ttl, sub);
if isempty(ax), return; end
col = kd3_steps(nW);
tt = linspace(o.W(1, 1), o.W(end, 2), 200);
kd3_plot(ax, [o.W(1, 1), o.W(end, 2)], [gm gm], '--', C.ink, sprintf('H_{raw}: S* fixed at %.3g', gm), 1.4);
kd3_plot(ax, tt, gm * kd3_a10_sdrift(tt, S3.PHYS.Tau) / kd3_a10_sdrift(tb, S3.PHYS.Tau), ':', C.ink, ...
         'H_{drift}: S* \propto S_{drift}(t)', 1.8);
kd3_plot(ax, tt, exp(F.s0 + F.gamma * log(kd3_a10_sdrift(tt, S3.PHYS.Tau))), '-', C.gray, ...
         sprintf('free fit: ln S* = %.2f + %.2f ln S_{drift}(t)', F.s0, F.gamma), 1.4);
rows = cell(nW, 8);
for j = 1:nW
    kd3_a11_vbars(ax, mid(j), r.sstar_ci(1, j), r.sstar_ci(2, j), col(j, :));
    kd3_plot(ax, mid(j), pw.sstar(j), 'o', col(j, :), sprintf('cycles %g-%g: S* %.3g [%.3g, %.3g]', o.W(j, 1), ...
             o.W(j, 2), pw.sstar(j), r.sstar_ci(1, j), r.sstar_ci(2, j)), 1.4, 'MarkerSize', 6);
    rows(j, :) = {o.W(j, 1), o.W(j, 2), mid(j), nj(j), pw.sstar(j), r.sstar_ci(1, j), r.sstar_ci(2, j), ...
                  kd3_a10_sdrift(mid(j), S3.PHYS.Tau)};
end
set(ax, 'YScale', 'log');
xlim(ax, [o.W(1, 1), o.W(end, 2)]);
xlabel(ax, 'birth time t (cycles); points at the window middle');
ylabel(ax, 'S* (where the chance has fallen halfway)');
kd3_legend(ax, 'eastoutside');
T.head = {'window from', 'window to', 'window middle', 'caustic records', 'S* (per-window fit)', 'S* 2.5%', ...
          'S* 97.5%', 'S_drift(middle)'};
T.rows = rows;
end

function T = kd3_a11_panel_d(ax, R, S3)
% A11d: gamma of the free fit with its seed-bootstrap 95% interval for every definition and mode
C = kd3_palette();
md = {};
for mo = {'annealed', 'quenched', 'cosine'}
    if isfield(R.m, mo{1}) && isfield(R.m.(mo{1}), 'a11'), md{end + 1} = mo{1}; end %#ok<AGROW>
end
if isempty(md), T = kd3_missing(ax, 'A11d', 'no A11 results: run with S3.A11_ONLY = true');  return; end
lab = {};  g = [];  lo = [];  hi = [];  pri = [];  mcol = zeros(0, 3);  rows = {};
for i = 1:numel(md)
    o = R.m.(md{i}).a11;
    for di = 1:numel(o.keys)
        r = o.d{di};
        isP = strcmp(md{i}, 'annealed') && strcmp(o.keys{di}, o.primary);
        lab{end + 1} = sprintf('%s %s%s', md{i}, o.keys{di}, kd3_ternary(isP, '  (PRIMARY)', '')); %#ok<AGROW>
        g(end + 1) = r.fit.free.gamma;  lo(end + 1) = r.gamma_ci(1);  hi(end + 1) = r.gamma_ci(2); %#ok<AGROW>
        pri(end + 1) = isP;  mcol(end + 1, :) = C.mode.(md{i}); %#ok<AGROW>
        rows(end + 1, :) = {md{i}, o.keys{di}, double(isP), r.fit.free.gamma, r.gamma_ci(1), r.gamma_ci(2), ...
                            mat2str(r.loso_gamma, 4), r.dLL_raw, r.dLL_drift, r.dLL_lint, r.verdict}; %#ok<AGROW>
    end
end
ip = find(pri, 1);
if isempty(ip)
    ttl = 'gamma per definition and mode (the primary, annealed, was not computed)';
else
    ttl = sprintf('Primary (annealed, %s): %s', strrep(R.m.annealed.a11.primary, '_', '\_'), kd3_a11_tex(rows{ip, 11}));
end
T = kd3_T(ttl, sprintf(['gamma of the free fit, ln S* = s0 + gamma ln S_{drift}(t); bars: seed bootstrap 95%%; ' ...
          'gamma = 0: S* fixed (H_{raw}); gamma = 1: S* moves like S_{drift} (H_{drift}); %d rows (every ' ...
          'definition and mode, none selected); the primary row is marked'], numel(g)));
if isempty(ax), return; end
n = numel(g);  y = 1:n;
for i = 1:n
    kd3_plot(ax, [lo(i) hi(i)], [y(i) y(i)], '-', mcol(i, :), '', kd3_ternary(pri(i), 2.6, 1.4));
    kd3_plot(ax, g(i), y(i), kd3_ternary(pri(i), 'd', 'o'), mcol(i, :), '', 1.2, ...
             'MarkerSize', kd3_ternary(pri(i), 8, 4));
end
for i = 1:numel(md)
    kd3_plot(ax, NaN, NaN, 'o', C.mode.(md{i}), md{i}, 1.2, 'MarkerSize', 4);
end
kd3_plot(ax, [0 0], [0 n + 1], '--', C.ink, 'H_{raw}: \gamma = 0', 1.2);
kd3_plot(ax, [1 1], [0 n + 1], ':', C.ink, 'H_{drift}: \gamma = 1', 1.6);
set(ax, 'YTick', y, 'YTickLabel', lab, 'YDir', 'reverse', 'TickLabelInterpreter', 'none', 'FontSize', 7);
ylim(ax, [0 n + 1]);
xlabel(ax, '\gamma (free fit) with seed-bootstrap 95% interval');
kd3_legend(ax, 'eastoutside');
T.head = {'mode', 'definition', 'primary', 'gamma', 'gamma boot 2.5%', 'gamma boot 97.5%', ...
          'leave-one-seed-out gamma', 'logL raw - free', 'logL drift - free', 'logL linear-t - free', 'verdict'};
T.rows = rows;
end

% ===================================================================== A12, A13 (Paper 1)
% A12 what sets how long a branch stays visible: stretch at birth, birth time, or S / S_drift?
% A13 does a fold's brightness follow its stretch at birth or its stretch now?
% Both simulate what they need (no run files), keep one small file per seed in
% S3.FOLDER/runs_a12 and runs_a13 (an interrupted run goes on where it stopped), and write
% their own results: A12_results.mat, A13_results.mat, CSVs, checks and figures.
% stage3_results.mat is neither read nor changed.

function S3 = kd3_step(S3, step)
% The STEP number at the top of the file, turned into the Stage 3 switches (0: nothing changes).
if step == 0, return; end
if ~any(step == 1:5), error('STEP must be 0, 1, 2, 3, 4 or 5.'); end
off = {'CHECK_RUN', 'REPLOT_ONLY', 'EXTRA_FROM_RUNS', 'PAPER1', 'A10_ONLY', 'A11_ONLY', 'A12_ONLY', 'A13_ONLY'};
for i = 1:numel(off), S3.(off{i}) = false; end
S3.FIGS = 'all';
switch step
    case 1
        S3.REPLOT_ONLY = true;
        what = 'redraw the plots from the saved results';
    case 2                                  % seeds that are never used for a result, in their own folder
        S3.PAPER1 = true;  S3.P1_JOBS = {'A12', 'A13'};  S3.P1_MAKE_RUNS = false;
        S3.A12_SEEDS = 5000:5009;  S3.A13_SEEDS = 5000:5009;
        S3.FOLDER = [S3.FOLDER '_quicktest'];
        what = 'quick test of A12 and A13 (not for the paper)';
    case 3
        S3.PAPER1 = true;  S3.P1_JOBS = {'A12'};
        what = 'A12, the main test';
    case 4
        S3.PAPER1 = true;  S3.P1_JOBS = {'A13', 'A10', 'A11'};
        what = 'A13, A10 and A11';
    otherwise
        what = 'the main kick-drift script';
end
fprintf('STEP %d: %s. Output folder: %s\n', step, what, S3.FOLDER);
end

function S3 = kd3_p1_defaults(S3)
% the PAPER1, A12 and A13 settings, with these defaults when the settings block predates them
d = struct('PAPER1', false, 'P1_JOBS', 'all', 'P1_MAKE_RUNS', true, 'A12_ONLY', false, 'A12_MODES', {{'annealed'}}, 'A12_SEEDS', 2000:2039, ...
           'A12_CYCLES', 36, 'A12_BORN', [0.5 30], 'A12_LONG', 3, 'A12_LONG_ALL', [2 3 4 5], ...
           'A12_WINDOWS', [0.5 3; 3 6; 6 10; 10 15; 15 22; 22 30], 'A12_S_EDGES', [1 2 4 8 16 32 Inf], ...
           'A12_AFTER', 3, 'A12_S_TRY', 2, 'A12_BAND_SCALE', 1, 'A12_MIN_N', 20, 'A12_BOOT', 2000, 'A12_BOOT_RNG', 12, ...
           'A13_ONLY', false, 'A13_MEDIA', {{'base'}}, 'A13_SEEDS', 2000:2039, 'A13_DENS', 128, ...
           'A13_AGES', [0.25 0.5 0.75 1 1.25], 'A13_MAIN_AGE', 1, 'A13_SMALL', 0.05, ...
           'A13_BOOT', 5000, 'A13_BOOT_RNG', 13);
f = fieldnames(d);
for i = 1:numel(f)
    if ~isfield(S3, f{i}), S3.(f{i}) = d.(f{i}); end
end
end

function kd3_p1_all(S3)
% S3.PAPER1 = true: A10, A12, A13, A11, one after the other. A11 reads run files; the annealed
% ones that are missing are simulated first (S3.P1_MAKE_RUNS). One analysis that stops with an
% error is reported and the next one still runs.
jobs = {'A10', @kd3_a10_only,  'question 1: is there stable material in a fresh random kick?'; ...
        'A12', @kd3_a12_only,  'questions 2, 3, 4: stretch at birth, birth time, choice of S'; ...
        'A13', @kd3_a13_only,  'question 6: does a fold keep the memory of its birth stretch?'; ...
        'A11', @kd3_p1_a11,    'question 5: does the stretch limit for a new branch move with time?'};
if iscell(S3.P1_JOBS)                   % only some of them, in the order given
    [ok, k] = ismember(S3.P1_JOBS, jobs(:, 1));
    if ~all(ok), error('S3.P1_JOBS: unknown test %s.', S3.P1_JOBS{find(~ok, 1)}); end
    jobs = jobs(k, :);
end
nJ = size(jobs, 1);
state = cell(nJ, 1);
for i = 1:nJ
    t1 = tic;
    fprintf('\n########## %s  %s ##########\n', jobs{i, 1}, jobs{i, 3});
    try
        jobs{i, 2}(S3);
        state{i} = sprintf('done in %.1f min', toc(t1) / 60);
    catch err
        state{i} = sprintf('STOPPED: %s (%s, line %d)', err.message, err.stack(1).name, err.stack(1).line);
        fprintf('%s %s\n', jobs{i, 1}, state{i});
    end
end
fprintf('\n==================== Paper 1 tests ====================\n');
for i = 1:nJ, fprintf('  %-4s %-70s %s\n', jobs{i, 1}, jobs{i, 3}, state{i}); end
end

function kd3_p1_a11(S3)
% A11 after making the annealed run files it reads (the same files the full Stage 3 run saves)
S = kd3_a11_defaults(S3);
rd = fullfile(S.FOLDER, 'runs');
sd = S.A11_SEEDS(:).';
miss = sd(~arrayfun(@(k) isfile(fullfile(rd, sprintf('annealed_seed%d.mat', k))), sd));
if ~isempty(miss) && S.P1_MAKE_RUNS
    fprintf('A11 needs %d annealed run files that are not there yet (seeds %s); simulating them.\n', numel(miss), mat2str(miss));
    for k = miss, kd3_job('annealed', k, S); end
elseif ~isempty(miss)
    fprintf('A11: no run files for seeds %s (S3.P1_MAKE_RUNS = false).\n', mat2str(miss));
end
kd3_a11_only(S);
end

function W = kd3_p1_boot(nS, B, seed)
% B x nS counts: how often each seed is drawn when nS seeds are resampled with replacement.
% Seeds are the independent units: branches (folds) of one seed crossed the same medium.
rs0 = rng;
rng(seed, 'twister');
W = zeros(B, nS);
for b = 1:B, W(b, :) = accumarray(randi(nS, nS, 1), 1, [nS 1]).'; end
rng(rs0);
end

function kd3_p1_figures(L, R, S3, tag)
% the figures of one analysis, with the loop of kd3_a11_figures
want = true(size(L, 1), 1);
if iscell(S3.FIGS) || ~strcmpi(S3.FIGS, 'all')
    pre = cellstr(S3.FIGS);
    pre = pre(strncmp(pre, tag, numel(tag)));
    if ~isempty(pre), want = cellfun(@(n) any(cellfun(@(p) strncmp(n, p, numel(p)), pre)), L(:, 1)); end
end
fprintf('Drawing %d %s figures ...\n', nnz(want), tag);
nbad = 0;
for i = find(want).'
    name = L{i, 1};  fn = L{i, 2};
    try
        T0 = fn([], R, S3);
        [f, ax] = kd3_fig(S3, name, T0.ttl, T0.sub);
        T = fn(ax, R, S3);
        if S3.SAVE && ~isempty(T.head)
            kd3_write_csv(fullfile(S3.FOLDER, [name '.csv']), T.head, T.rows);
        end
        kd3_save(f, S3, name);
    catch err
        nbad = nbad + 1;
        fprintf('  figure %s failed: %s (%s, line %d)\n', name, err.message, err.stack(1).name, err.stack(1).line);
    end
end
fprintf('%s figures done (%d failed); PNG, .fig and CSV in %s\n', tag, nbad, S3.FOLDER);
end

function [D, ok] = kd3_p1_cache(fn, sig)
% the saved per-seed table, when it was made with the same settings
D = [];  ok = false;
if ~isfile(fn), return; end
try
    L = load(fn);
    if isfield(L, 'sig') && isequal(L.sig, sig), D = L.D;  ok = true; end
catch
end
end

% ------------------------------------------------------------------------- A12
function R = kd3_a12_only(S3)
% Every branch of the three thick bands: when it was born, how stretched its material was then
% (raw S), how bright, how long it stayed at amount >= threshold. Then: which of these, known at
% birth, tells how long it stays visible? Rules, fixed before this code was first run on
% S3.A12_SEEDS:
%   birth          the first moment of the branch; stretch at birth = the mean ln S of the band
%                  material in the branch over its first half cycle;
%   long-lived     visible life >= A12_LONG cycles (others in A12_LONG_ALL are secondary);
%   scores         log loss on seeds the fit never saw (5 groups of seeds), intervals by
%                  resampling whole seeds;
%   birth time     enters as a curve (t0 and ln t0). A straight line in t0 is too weak a rival: on
%                  the development seeds (300-339, Python) it hid that the earliest births live
%                  longer than their stretch alone explains;
%   stretch matters         the ln S coefficient stays below 0 (95 % interval) with that curve in the fit;
%   birth time matters too  adding the curve to ln S gains more than 10 % of what ln S gains
%                  (and the interval is above 0); it adds nothing that matters when the whole
%                  interval is below that 10 %; anything else is undecided;
%   equal brightness        a control for "stretch matters": the ln S coefficient is taken again with
%                  brightness at birth (ln amount and its square) in the fit next to the time curve.
%                  Below 0 (95 % interval): stretch is not just a stand-in for being born bright.
%                  Otherwise it is "not shown": low stretch may act through brightness or only go
%                  with it, and this test cannot tell which. It changes no other verdict. Added from
%                  reading the code, not from any result;
%   the first births        everything is scored again for births after cycle A12_AFTER;
%   choice of a low-stretch value   (kd3_a12_choice) no lifetime cutoff: the S that best splits
%                  ln(visible life). S = A12_S_TRY is "supported as a choice" when (1) it lies in the
%                  95 % interval of the best split, (2) on unseen seeds the best split is not
%                  better by more than 10 % of its own R^2, (3) on unseen seeds S_TRY itself predicts
%                  (R^2 interval above 0) and (4) branches at or below it live longer. Otherwise the
%                  fitted value is reported. (1) and (2) were written after seeing seeds 300-339 and
%                  before seeds 2000-2039; (3) and (4) were added from reading the code, not from any
%                  result: without them S_TRY passes when no split predicts anything.
S3 = kd3_p1_defaults(S3);
C = S3.A12_CYCLES;  B = S3.A12_BORN;
if numel(S3.A12_SEEDS) < 10, error('Stage 3: A12 needs at least 10 seeds (S3.A12_SEEDS).'); end
if B(2) + max([S3.A12_LONG, S3.A12_LONG_ALL]) > C
    error('Stage 3: A12: births up to %g and lives of %g cycles need S3.A12_CYCLES >= %g.', B(2), ...
          max([S3.A12_LONG, S3.A12_LONG_ALL]), B(2) + max([S3.A12_LONG, S3.A12_LONG_ALL]));
end
if ~all(cellfun(@(m) any(strcmp(m, {'annealed', 'quenched'})), S3.A12_MODES))
    error('Stage 3: S3.A12_MODES may hold only ''annealed'' and ''quenched'' (the sine kick has one run).');
end
if ~any(S3.THRESHOLDS == 2), error('Stage 3: A12 needs 2 in S3.THRESHOLDS.'); end
rd = fullfile(S3.FOLDER, 'runs_a12');
if ~isfolder(rd), mkdir(rd); end
R = struct('S3', kd3_p1_slim(S3), 'm', struct(), 'saved', '');
K = kd3_checks_empty();
for mi = 1:numel(S3.A12_MODES)
    mode = S3.A12_MODES{mi};
    fprintf('\n--- A12 %s: %d seeds, %d cycles ---\n', mode, numel(S3.A12_SEEDS), C);
    T = cell(1, numel(S3.A12_SEEDS));
    for si = 1:numel(S3.A12_SEEDS)
        seed = S3.A12_SEEDS(si);
        t1 = tic;
        fn = fullfile(rd, sprintf('%s_seed%d.mat', mode, seed));
        sig = kd3_a12_sig(S3, mode, seed);
        [D, hit] = kd3_p1_cache(fn, sig);
        if ~hit
            D = kd3_a12_seed(kd3_a10_kicks(mode, seed, C, S3), seed, S3, S3.PHYS);
            save(fn, 'D', 'sig');
        end
        T{si} = D;
        fprintf('    seed %d: %d branches at the main definition%s (%.0f s)\n', seed, ...
                nnz(D(:, 2) == 2 & D(:, 3) == kd3_main_width(S3)), kd3_ternary(hit, ', read from file', ''), toc(t1));
    end
    R.m.(mode) = kd3_a12_analyse(vertcat(T{:}), mode, S3);
    kd3_a12_print(R.m.(mode));
    K = kd3_a12_checks(K, R.m.(mode));
end
R.checks = K;
R.saved = datestr(now, 'yyyy-mm-dd HH:MM'); %#ok<TNOW1,DATST>
save(fullfile(S3.FOLDER, 'A12_results.mat'), 'R');
kd3_print_checks(K);
kd3_write_checks(K, fullfile(S3.FOLDER, 'checks_A12.csv'));
L = cell(0, 2);
for mi = 1:numel(S3.A12_MODES)
    md = S3.A12_MODES{mi};
    L(end + 1, :) = {sprintf('A12a_%s_life_vs_stretch', md), @(ax, R, S3) kd3_a12_panel_a(ax, R, S3, md)}; %#ok<AGROW>
    L(end + 1, :) = {sprintf('A12b_%s_same_stretch_other_time', md), @(ax, R, S3) kd3_a12_panel_b(ax, R, S3, md)}; %#ok<AGROW>
    L(end + 1, :) = {sprintf('A12c_%s_best_predictor', md), @(ax, R, S3) kd3_a12_panel_c(ax, R, S3, md)}; %#ok<AGROW>
    L(end + 1, :) = {sprintf('A12d_%s_even_odds_stretch', md), @(ax, R, S3) kd3_a12_panel_d(ax, R, S3, md)}; %#ok<AGROW>
    L(end + 1, :) = {sprintf('A12e_%s_choice_of_S', md), @(ax, R, S3) kd3_a12_panel_e(ax, R, S3, md)}; %#ok<AGROW>
    L(end + 1, :) = {sprintf('A12f_%s_equal_brightness', md), @(ax, R, S3) kd3_a12_panel_f(ax, R, S3, md)}; %#ok<AGROW>
end
kd3_p1_figures(L, R, S3, 'A12');
end

function s = kd3_p1_slim(S3)
s = S3;
if isfield(s, 'PHYS') && isfield(s.PHYS, 'cf_x'), s.PHYS = rmfield(s.PHYS, 'cf_x'); end
end

function sig = kd3_a12_sig(S3, mode, seed)
% everything that changes a seed's table
ph = S3.PHYS;
sig = struct('mode', mode, 'seed', seed, 'C', S3.A12_CYCLES, 'nsub', S3.NSUB, 'dx', S3.DX, 'dy', S3.DY, ...
             'W', S3.WIDTHS, 'TH', S3.THRESHOLDS, 'minlife', S3.MINLIFE, 'scale', S3.A12_BAND_SCALE, ...
             'Tau', ph.Tau, 'K', ph.K, 'cols', ph.cols, 'nJit', ph.nJit, 'cf', sum(ph.cf_x(:).^2), 'version', 1);
end

function D = kd3_a12_seed(kk, seed, S3, ph)
% One row per branch: seed, threshold, strip width, band, birth t0, visible life, ln S at birth,
% amount at birth (mean over the first half cycle), peak amount.
Rw = ph.cols;  Tau = ph.Tau;  row0 = ph.row0;  NS = S3.NSUB;  C = S3.A12_CYCLES;
W = S3.WIDTHS;  nW = numel(W);  TH = S3.THRESHOLDS;
Tn = C * NS + 1;
xs0 = (0:ceil(Rw / S3.DX) - 1) * S3.DX;  xs0 = xs0(xs0 < Rw);
out = cell(3, nW, numel(TH));
for k = 1:3
    bd = ph.bands(k);
    hw = S3.A12_BAND_SCALE * (bd.b - bd.a) / 2;
    rk = ceil(bd.yc - hw - 1e-9):S3.DY:floor(bd.yc + hw + 1e-9);
    [X, Y] = meshgrid(xs0, rk);
    x = reshape(X.', [], 1);  y = reshape(Y.', [], 1);
    n = numel(x);
    a = ones(n, 1);  b = zeros(n, 1);  c = zeros(n, 1);  d = ones(n, 1);
    H = cell(1, nW);  LS = cell(1, nW);
    for wi = 1:nW
        nb = Rw / W(wi);
        H{wi} = zeros(Tn, nb, 'single');  LS{wi} = zeros(Tn, nb, 'single');
        H{wi}(1, :) = accumarray(min(floor(mod(x, Rw) / W(wi)), nb - 1) + 1, 1, [nb 1]).' / (n / nb);
    end
    i = 1;
    for N = 1:C
        dp = kk{N};
        xf = floor(x);  i0 = mod(xf, Rw);
        d0 = dp(i0 + 1);  fp = dp(mod(i0 + 1, Rw) + 1) - d0;
        y = y + d0 + fp .* (x - xf);                     % the kick
        c = c + fp .* a;  d = d + fp .* b;
        ym = y - row0;
        for j = 1:NS
            i = i + 1;
            u = j / NS;
            xm = mod(x + u * Tau * ym, Rw);
            lS = log(kd3_sigma(a + u * Tau * c, b + u * Tau * d, c, d));
            for wi = 1:nW
                nb = Rw / W(wi);
                kb = min(floor(xm / W(wi)), nb - 1) + 1;
                H{wi}(i, :) = accumarray(kb, 1, [nb 1]).' / (n / nb);
                LS{wi}(i, :) = accumarray(kb, lS, [nb 1]).' / (n / nb);
            end
        end
        x = x + Tau * ym;  a = a + Tau * c;  b = b + Tau * d;   % the drift
    end
    for wi = 1:nW
        for ti = 1:numel(TH)
            [lab, t0, t1] = kd3_find_branches(double(H{wi}), TH(ti), S3.MINLIFE, NS);
            nB = numel(t0);
            if nB == 0, continue; end
            [r, s] = find(lab > 0);
            q = sub2ind(size(lab), r, s);
            id = double(lab(q));  h = double(H{wi}(q));  l = double(LS{wi}(q));
            early = r - 1 <= round(t0(id) * NS) + floor(NS / 2);
            hs = accumarray(id(early), h(early), [nB 1]);
            z = ones(nB, 1);
            out{k, wi, ti} = [seed * z, TH(ti) * z, W(wi) * z, k * z, t0(:), t1(:) - t0(:), ...
                              accumarray(id(early), l(early), [nB 1]) ./ hs, ...
                              hs ./ accumarray(id(early), 1, [nB 1]), accumarray(id, h, [nB 1], @max)];
        end
    end
end
D = vertcat(out{:});
if isempty(D), D = zeros(0, 9); end
end

function [b, ok] = kd3_a12_logit(X, y, w)
% weighted logistic regression by Newton steps with step halving; X holds its own column of ones
b = zeros(size(X, 2), 1);  ok = false;
f = @(b) sum(w .* (max(X * b, 0) + log1p(exp(-abs(X * b))) - y .* (X * b)));
v = f(b);
for it = 1:60
    p = 1 ./ (1 + exp(-X * b));
    g = X.' * (w .* (y - p));
    Hs = X.' * (X .* (w .* p .* (1 - p)));
    s = (Hs + 1e-9 * trace(Hs) * eye(numel(b))) \ g;
    k = 1;  v2 = f(b + s);
    while ~(v2 <= v) && k > 1e-6, k = k / 2;  v2 = f(b + k * s); end
    if ~(v2 <= v), ok = true; return; end                 % no step improves it: at the optimum
    b = b + k * s;
    if v - v2 < 1e-9 * (1 + abs(v)), ok = true; return; end
    v = v2;
end
end

function l = kd3_a12_loss(b, X, y)
% log loss per row
z = X * b;
l = max(z, 0) + log1p(exp(-abs(z))) - y .* z;
end

function o = kd3_a12_analyse(D, mode, S3)
% the statistics of one mode; D: every branch of every definition (kd3_a12_seed)
ph = S3.PHYS;  w0 = kd3_main_width(S3);  BR = S3.A12_BORN;  Lm = S3.A12_LONG;
born = D(:, 5) >= BR(1) & D(:, 5) <= BR(2);
M = D(born & D(:, 2) == 2 & D(:, 3) == w0, :);
[sd, ~, is] = unique(M(:, 1));
nS = numel(sd);
W = kd3_p1_boot(nS, S3.A12_BOOT, S3.A12_BOOT_RNG);
t0 = M(:, 5);  life = M(:, 6);  lS = M(:, 7);  n = numel(t0);
y = double(life >= Lm - 1e-9);
o = struct('mode', mode, 'seeds', sd.', 'n', n, 'share_long', mean(y), 'width', w0, 't0', t0, 'life', life, ...
           'lnS', lS, 'seed', M(:, 1), 'rho_t_S', kd3_spearman(t0, lS));
% rank correlations of the visible life with what is known at birth, and with the peak (known only later)
o.rho = [kd3_spearman(life, lS), kd3_spearman(life, t0), kd3_spearman(life, M(:, 8)), kd3_spearman(life, M(:, 9))];
% --- median life and chance of a long life per stretch bin
e = S3.A12_S_EDGES;  nE = numel(e) - 1;
S = exp(lS);
o.bin = struct('edges', e, 'n', zeros(1, nE), 'med', NaN(1, nE), 'ci', NaN(2, nE), 'p', NaN(1, nE), 'S', NaN(1, nE));
for j = 1:nE
    in = S >= e(j) & S < e(j + 1);
    o.bin.n(j) = nnz(in);
    if nnz(in) < S3.A12_MIN_N, continue; end
    o.bin.med(j) = median(life(in));  o.bin.p(j) = mean(y(in));  o.bin.S(j) = exp(median(lS(in)));
    [v, k] = sort(life(in));  q = is(in);  q = q(k);
    cw = cumsum(W(:, q), 2);                               % weighted medians, one per resample
    m = NaN(size(W, 1), 1);
    for b = 1:size(W, 1)
        i1 = find(cw(b, :) >= cw(b, end) / 2, 1);
        if ~isempty(i1) && cw(b, end) > 0, m(b) = v(i1); end
    end
    o.bin.ci(:, j) = kd3_quantile(m, [0.025 0.975]).';
end
% --- chance of a long life per birth window and stretch bin
WN = S3.A12_WINDOWS;
o.win = struct('W', WN, 'n', zeros(size(WN, 1), nE), 'k', zeros(size(WN, 1), nE), 'S', NaN(size(WN, 1), nE), ...
               'n_all', zeros(size(WN, 1), 1), 'S_med', NaN(size(WN, 1), 1), 'life_med', NaN(size(WN, 1), 1), ...
               'p_all', NaN(size(WN, 1), 1), 'lo', NaN(size(WN, 1), nE), 'hi', NaN(size(WN, 1), nE));
for i = 1:size(WN, 1)
    iw = t0 >= WN(i, 1) & (t0 < WN(i, 2) | (i == size(WN, 1) & t0 <= WN(i, 2)));
    o.win.n_all(i) = nnz(iw);
    if any(iw)
        o.win.S_med(i) = exp(median(lS(iw)));  o.win.life_med(i) = median(life(iw));  o.win.p_all(i) = mean(y(iw));
    end
    for j = 1:nE
        in = iw & S >= e(j) & S < e(j + 1);
        o.win.n(i, j) = nnz(in);  o.win.k(i, j) = sum(y(in));
        if ~any(in), continue; end
        o.win.S(i, j) = exp(median(lS(in)));
        ks = accumarray(is(in), y(in), [nS 1]);  ns = accumarray(is(in), 1, [nS 1]);
        ci = kd3_quantile((W * ks) ./ (W * ns), [0.025 0.975]);    % whole seeds resampled
        o.win.lo(i, j) = ci(1);  o.win.hi(i, j) = ci(2);
    end
end
% --- which predictor known at birth does best on seeds the fit has not seen? All births, then
%     only those after the first cycles
o.all = kd3_a12_predict(t0, life, lS, M(:, 8), is, nS, W, S3, ph);
q = t0 >= S3.A12_AFTER;
o.after = kd3_a12_predict(t0(q), life(q), lS(q), M(q, 8), is(q), nS, W, S3, ph);
% --- one value of S as the "low stretch" label: the best split, for every definition
o.choice = kd3_a12_choice(life, lS, is, nS, W, S3);
o.choice_after = kd3_a12_choice(life(q), lS(q), is(q), nS, W, S3);
o.low = [nnz(S <= S3.A12_S_TRY), nnz(S <= S3.A12_S_TRY & t0 < S3.A12_AFTER)];
nBt = size(W, 1);  La = S3.A12_LONG_ALL;
% --- the stretch at which a long life has even odds, for every definition of a branch
df = unique(D(:, 2:3), 'rows');
o.cut = zeros(0, 7);                                       % threshold, width, L, S_c, lo, hi, branches
o.split = zeros(0, 6);                                     % threshold, width, best split, lo, hi, branches
for i = 1:size(df, 1)
    m = born & D(:, 2) == df(i, 1) & D(:, 3) == df(i, 2);
    [ok, ii] = ismember(D(m, 1), sd);
    l = D(m, 6);  X = [ones(nnz(m), 1), D(m, 7)];
    l = l(ok);  X = X(ok, :);  ii = ii(ok);
    isMain = df(i, 1) == 2 && df(i, 2) == w0;
    h = kd3_a12_choice(l, X(:, 2), ii, nS, W, S3);
    o.split(end + 1, :) = [df(i, :), h.best, numel(l)];
    for L = kd3_ternary(isMain, La, Lm)
        yi = double(l >= L - 1e-9);
        b0 = kd3_a12_logit(X, yi, ones(size(yi)));
        sc = NaN(nBt, 1);
        for b = 1:nBt
            bb = kd3_a12_logit(X, yi, W(b, ii).');
            sc(b) = exp(-bb(1) / bb(2));
        end
        o.cut(end + 1, :) = [df(i, :), L, exp(-b0(1) / b0(2)), kd3_quantile(sc, [0.025 0.975]), numel(yi)];
    end
end
end

function o = kd3_a12_predict(t0, life, lS, h, is, nS, W, S3, ph)
% log loss of "visible for A12_LONG cycles" on held-out seeds for each predictor, the gains with
% intervals, and the ln S coefficient at equal birth time for every long-life cutoff
n = numel(t0);  u = ones(n, 1);
y = double(life >= S3.A12_LONG - 1e-9);
tc = [t0 log(t0)];                                         % birth time as a curve
hb = log(h) - mean(log(h));  hb = [hb hb.^2];              % brightness at birth as a curve
PX = {u, [u lS], [u tc], [u lS tc], [u lS - log(kd3_a10_sdrift(t0, ph.Tau))], [u log(h)], [u t0], ...
      [u tc hb], [u lS tc hb]};
o = struct('n', n);
o.pred = {'no predictor', 'S at birth', 'birth time (curve)', 'S + birth time (curve)', 'S / S_drift', ...
          'brightness at birth', 'birth time (straight line)', 'birth time + brightness', ...
          'S + birth time + brightness'};
grp = mod(is - 1, 5);
G = zeros(numel(PX), nS);                                  % summed loss per seed
for j = 1:numel(PX)
    l = zeros(n, 1);
    for g = 0:4
        te = grp == g;
        l(te) = kd3_a12_loss(kd3_a12_logit(PX{j}(~te, :), y(~te), u(~te)), PX{j}(te, :), y(te));
    end
    G(j, :) = accumarray(is, l, [nS 1]).';
end
nb = accumarray(is, 1, [nS 1]);
o.loss = sum(G, 2).' / n;
bl = (W * G.') ./ (W * nb);                                % resamples x predictors
dif = @(i, j) [(sum(G(i, :)) - sum(G(j, :))) / n, kd3_quantile(bl(:, i) - bl(:, j), [0.025 0.975])];
o.gain = zeros(numel(PX), 3);                              % gain over "no predictor" with its interval
for j = 1:numel(PX), o.gain(j, :) = dif(1, j); end
o.add_time = dif(2, 4);                                    % what the time curve adds to S
o.add_S = dif(3, 4);                                       % what S adds to the time curve
o.add_S_b = dif(8, 9);                                     % what S adds to the time and brightness curves
o.S_vs_time = dif(3, 2);                                   % > 0: S alone beats the time curve alone
o.S_vs_drift = dif(5, 2);                                  % > 0: raw S beats S / S_drift
o.margin = 0.1 * max(o.gain(2, 1), 0);
o.La = S3.A12_LONG_ALL;
o.coef = NaN(numel(o.La), 3);                              % ln S at equal birth time: value, lo, hi
o.coef_b = o.coef;                                         % the same at equal brightness at birth too
for i = 1:numel(o.La)
    yi = double(life >= o.La(i) - 1e-9);
    o.coef(i, :) = kd3_a12_coef(PX{4}, yi, is, W);
    o.coef_b(i, :) = kd3_a12_coef(PX{9}, yi, is, W);
end
i = find(o.La == S3.A12_LONG, 1);
if isempty(i), i = 1; end
o.S_matters = o.coef(i, 3) < 0;
o.S_matters_b = o.coef_b(i, 3) < 0;                        % the brightness control (rules in kd3_a12_only)
o.time_matters = o.add_time(2) > 0 && o.add_time(1) > o.margin;
o.time_small = o.add_time(3) < o.margin;                   % the whole interval is below the margin
end

function c = kd3_a12_coef(X, y, is, W)
% the coefficient of column 2 of X (ln S) with its 95 % interval over resampled seeds
b0 = kd3_a12_logit(X, y, ones(size(y)));
bb = NaN(size(W, 1), 1);
for b = 1:size(W, 1)
    q = kd3_a12_logit(X, y, W(b, is).');
    bb(b) = q(2);
end
c = [b0(2), kd3_quantile(bb, [0.025 0.975])];
end

function o = kd3_a12_choice(life, lS, is, nS, W, S3)
% The one value of S that best splits short from long visible lives. Score: the share of the
% variance of ln(life) explained by "S <= c". Lives are capped at A12_CYCLES - last birth, so
% every branch could have been seen that long and no lifetime cutoff is needed.
cap = S3.A12_CYCLES - S3.A12_BORN(2);
y = log(min(life, cap));  n = numel(y);
c = (0.1:0.02:3.7);  nc = numel(c);                        % ln c: S from 1.1 to 40
[ls, k] = sort(lS);  ys = y(k);  iss = is(k);
A = zeros(nS, nc);  B = zeros(nS, nc);                     % per seed: count and sum below each c
for s = 1:nS
    q = iss == s;
    e = kd3_searchsorted(ls(q), c, 'right');
    cy = [0; cumsum(ys(q))];
    A(s, :) = e(:).';  B(s, :) = reshape(cy(e(:) + 1), 1, []);
end
N1 = accumarray(is, 1, [nS 1]);  Y1 = accumarray(is, y, [nS 1]);  Q1 = accumarray(is, y.^2, [nS 1]);
sp = @(w) kd3_a12_r2(w * A, w * B, w * N1, w * Y1, w * Q1);
o = struct('S', exp(c), 'cap', cap, 'n', n);
o.r2 = sp(ones(1, nS));
[~, j] = max(o.r2);
r = sp(W);
[~, jb] = max(r, [], 2);
o.best = [exp(c(j)), exp(kd3_quantile(c(jb), [0.025 0.975]))];
o.band = zeros(2, nc);
for i = 1:nc, o.band(:, i) = kd3_quantile(r(:, i), [0.025 0.975]).'; end
% on unseen seeds: the best split (chosen on the other seeds), S = A12_S_TRY, a straight line in ln S
grp = mod(is - 1, 5);
E = zeros(n, 4);
for g = 0:4
    te = grp == g;  tr = ~te;
    w = double(mod(0:nS - 1, 5) ~= g);
    [~, j] = max(sp(w));
    E(te, 1) = (y(te) - mean(y(tr))).^2;
    v = [c(j), log(S3.A12_S_TRY)];
    for i = 1:2
        lo = lS <= v(i) + 1e-12;
        m = [mean(y(tr)), mean(y(tr))];
        if any(tr & lo), m(1) = mean(y(tr & lo)); end
        if any(tr & ~lo), m(2) = mean(y(tr & ~lo)); end
        E(te, 1 + i) = (y(te) - m(1) * lo(te) - m(2) * ~lo(te)).^2;
    end
    b = [ones(nnz(tr), 1), lS(tr)] \ y(tr);
    E(te, 4) = (y(te) - [ones(nnz(te), 1), lS(te)] * b).^2;
end
G = zeros(nS, 4);
for i = 1:4, G(:, i) = accumarray(is, E(:, i), [nS 1]); end
T = sum(G, 1);  Bt = W * G;
o.out = 1 - T(2:4) / T(1);                                 % R^2: best split, S_TRY, straight line
o.best_minus_try = [(T(3) - T(2)) / T(1), kd3_quantile((Bt(:, 3) - Bt(:, 2)) ./ Bt(:, 1), [0.025 0.975])];
o.line_minus_split = [(T(2) - T(4)) / T(1), kd3_quantile((Bt(:, 2) - Bt(:, 4)) ./ Bt(:, 1), [0.025 0.975])];
% R^2 on unseen seeds with its interval; a split "works" when the whole interval is above 0. Without
% this S_TRY would pass whenever no split predicts anything, because it is then no worse than the best.
o.best_r2 = [o.out(1), kd3_quantile(1 - Bt(:, 2) ./ Bt(:, 1), [0.025 0.975])];
o.try_r2 = [o.out(2), kd3_quantile(1 - Bt(:, 3) ./ Bt(:, 1), [0.025 0.975])];
o.works = o.best_r2(2) > 0;
low = lS <= log(S3.A12_S_TRY) + 1e-12;
o.try_longer = mean(y(low)) > mean(y(~low));               % low stretch must live longer, not shorter
o.supported = S3.A12_S_TRY >= o.best(2) && S3.A12_S_TRY <= o.best(3) && ...
              o.best_minus_try(1) <= 0.1 * max(o.out(1), 0) && o.try_r2(2) > 0 && o.try_longer;
end

function r = kd3_a12_r2(n1, s1, n, s, q)
% variance explained by a split into two groups; rows: resamples, columns: split values
n2 = n - n1;  m = s.^2 ./ n;
r = (s1.^2 ./ max(n1, 1) + (s - s1).^2 ./ max(n2, 1) - m) ./ (q - m);
r(n1 < 1 | n2 < 1) = 0;
end

function s = kd3_a12_verdict(p)
% p: o.all or o.after; by the rules fixed in kd3_a12_only
if p.S_matters && p.time_matters, s = 'stretch and birth time both matter';
elseif p.S_matters && p.time_small, s = 'stretch matters at equal birth time; birth time adds nothing that matters';
elseif p.S_matters, s = 'stretch matters at equal birth time; whether birth time adds to it is undecided';
elseif p.time_matters, s = 'birth time matters; stretch not shown to matter at equal birth time';
else, s = 'undecided';
end
if p.S_matters && p.S_matters_b, s = [s '; stretch still matters at equal brightness at birth'];
elseif p.S_matters, s = [s '; NOT shown at equal brightness at birth (stretch may act through it or only go with it)'];
elseif p.S_matters_b, s = [s '; stretch matters only when brightness at birth is held equal too'];
end
end

function kd3_a12_print(o)
fprintf('\nA12 %s: %d branches, %d seeds; %.0f %% live long.\n', o.mode, o.n, numel(o.seeds), 100 * o.share_long);
fprintf('  rank correlation of birth time and stretch at birth: %.2f\n', o.rho_t_S);
fprintf('  visible life against: ln S at birth %.2f, birth time %.2f, brightness at birth %.2f, peak %.2f\n', o.rho);
fprintf('  median visible life by stretch at birth:\n');
for j = 1:numel(o.bin.n)
    fprintf('    S %3g-%-4g n %4d  %.2f cycles [%.2f, %.2f], long %.0f %%\n', o.bin.edges(j), o.bin.edges(j + 1), ...
            o.bin.n(j), o.bin.med(j), o.bin.ci(:, j), 100 * o.bin.p(j));
end
for w = {'all', 'after'}
    p = o.(w{1});
    fprintf('  --- %s (%d branches): %s\n', kd3_ternary(strcmp(w{1}, 'all'), 'all births', 'births after the first cycles'), ...
            p.n, kd3_a12_verdict(p));
    for j = 1:numel(p.pred), fprintf('    log loss on unseen seeds  %-28s %.4f\n', p.pred{j}, p.loss(j)); end
    fprintf('    birth time adds to S: %.4f [%.4f, %.4f] (matters if above %.4f)\n', p.add_time, p.margin);
    fprintf('    S adds to birth time: %.4f [%.4f, %.4f]\n', p.add_S);
    fprintf('    S alone minus birth time alone: %.4f [%.4f, %.4f] (above 0: S is better)\n', p.S_vs_time);
    fprintf('    raw S minus S / S_drift:        %.4f [%.4f, %.4f] (above 0: raw S is better)\n', p.S_vs_drift);
    for i = 1:numel(p.La)
        fprintf('    life >= %d: doubling S at equal birth time multiplies the odds by %.2f [%.2f, %.2f]\n', p.La(i), 2.^p.coef(i, :));
        fprintf('              ... and at equal brightness at birth too: by %.2f [%.2f, %.2f]\n', 2.^p.coef_b(i, :));
    end
    fprintf('    S adds to birth time + brightness: %.4f [%.4f, %.4f]\n', p.add_S_b);
end
fprintf('  stretch with even odds of a long life (below 1 = never even odds, since S >= 1):\n');
for i = 1:size(o.cut, 1)
    fprintf('    amount >= %.1f, %d px, life >= %d: %.2f [%.2f, %.2f], %d branches\n', o.cut(i, :));
end
for w = {'choice', 'choice_after'}
    h = o.(w{1});
    fprintf('  best single split, %s: S = %.2f [%.2f, %.2f]\n', kd3_ternary(strcmp(w{1}, 'choice'), 'all births', ...
            'births after the first cycles'), h.best);
    fprintf('    R^2 on unseen seeds: best split %.3f, S = 2 (A12_S_TRY) %.3f, smooth line in ln S %.3f\n', h.out);
    fprintf('    best split minus S_TRY %.3f [%.3f, %.3f]; line minus best split %.3f [%.3f, %.3f]\n', h.best_minus_try, h.line_minus_split);
    fprintf('    R^2 intervals: best split [%.3f, %.3f], S_TRY [%.3f, %.3f]; at or below S_TRY lives are %s\n', ...
            h.best_r2(2:3), h.try_r2(2:3), kd3_ternary(h.try_longer, 'longer', 'not longer'));
    fprintf('    S_TRY is %s as a choice\n', kd3_ternary(h.supported, 'SUPPORTED', 'NOT supported'));
end
fprintf('  %d branches are born with S <= S_TRY; %d of them in the first cycles\n', o.low);
fprintf('  best split per definition (amount, strip px, S, 2.5%%, 97.5%%, branches):\n');
fprintf('    %.1f  %d  %.2f [%.2f, %.2f]  %d\n', o.split.');
end

function K = kd3_a12_checks(K, o)
src = ['A12 ' o.mode];
K = kd3_ck(K, 'A12-count', 'branches at the main definition (at least 500 for a usable answer)', [500 Inf], o.n, 0, ...
           'either-range', src, '', '');
K = kd3_ck(K, 'A12-seeds', 'seeds that gave branches', [], numel(o.seeds), 0, 'info', src, '', '');
K = kd3_ck(K, 'A12-stretch', 'stretch at equal birth time: the odds of a long life are multiplied by this when S doubles', [], ...
           2.^o.all.coef(max([find(o.all.La == 3, 1), 1]), :), 0, 'info', src, '', kd3_a12_verdict(o.all));
K = kd3_ck(K, 'A12-brightness', 'the same at equal birth time AND equal brightness at birth', [], ...
           2.^o.all.coef_b(max([find(o.all.La == 3, 1), 1]), :), 0, 'info', src, '', ...
           kd3_ternary(o.all.S_matters_b, 'stretch matters at equal brightness', 'not shown at equal brightness'));
K = kd3_ck(K, 'A12-choice', 'the S that best splits short from long visible lives, with its 95 % interval', [], o.choice.best, 0, ...
           'info', src, '', kd3_ternary(o.choice.supported, 'S_TRY supported as a choice', 'S_TRY not supported'));
K = kd3_ck(K, 'A12-choice-after', 'the same for births after the first cycles', [], o.choice_after.best, 0, 'info', src, '', ...
           kd3_ternary(o.choice_after.supported, 'S_TRY supported as a choice', 'S_TRY not supported'));
if strcmp(o.mode, 'annealed')
    i = find(o.cut(:, 1) == 2 & o.cut(:, 2) == o.width & o.cut(:, 3) == 3, 1);
    if ~isempty(i)
        K = kd3_ck(K, 'A12-python', ['stretch with even odds of living 3 cycles; Python, other seeds (300-339): ' ...
                   '1.76 [1.53, 2.01]'], [], o.cut(i, 4:6), 0, 'info', src, '', 'the intervals should overlap');
    end
end
end

function s = kd3_a12_sub(o)
s = sprintf('%s, %d seeds, %s branches; amount %s 2, %d px strips; bars: 95%% over seeds', ...
            o.mode, numel(o.seeds), kd3_big(o.n), '\geq', o.width);
end

function lab = kd3_a12_blab(e)
lab = cell(1, numel(e) - 1);
for j = 1:numel(lab)
    if isinf(e(j + 1)), lab{j} = sprintf('> %g', e(j)); else, lab{j} = sprintf('%g-%g', e(j), e(j + 1)); end
end
end

function T = kd3_a12_panel_a(ax, R, S3, mode)
% A12a: median visible life against stretch at birth
o = R.m.(mode);  C = kd3_palette();  b = o.bin;
j = find(isfinite(b.med));
T = kd3_T(sprintf('Median visible life: %.1f cycles for S %s at birth, %.1f for S %s', b.med(j(1)), ...
          kd3_a12_one(b.edges, j(1)), b.med(j(end)), kd3_a12_one(b.edges, j(end))), kd3_a12_sub(o));
if isempty(ax), return; end
col = kd3_mcol(mode);
set(ax, 'XScale', 'log');
set(ax, 'YScale', 'log');
kd3_plot(ax, exp(o.lnS), o.life, '.', 0.35 * C.gray + 0.65, 'one branch', 1, 'MarkerSize', 5);
kd3_a11_vbars(ax, b.S(j), b.ci(1, j), b.ci(2, j), col);
kd3_plot(ax, b.S(j), b.med(j), 'o-', col, 'median', 2);
xlim(ax, [1 1.3 * max(exp(o.lnS))]);  ylim(ax, [0.9 1.3 * max(o.life)]);
kd3_p1_ticks(ax, 'X', 2.^(0:9));  kd3_p1_ticks(ax, 'Y', 2.^(0:5));
xlabel(ax, 'stretch S at birth (log axis)');  ylabel(ax, 'visible life (cycles, log axis)');
kd3_legend(ax, 'northeast');
T.head = {'S from', 'S to', 'branches', 'median S', 'median life', 'life 2.5%', 'life 97.5%', 'share long'};
T.rows = [b.edges(1:end - 1).', b.edges(2:end).', b.n.', b.S.', b.med.', b.ci.', b.p.'];
end

function kd3_p1_ticks(ax, w, v)
% plain numbers on a log axis; w = 'X' or 'Y'
l = get(ax, [w 'Lim']);
v = v(v >= l(1) & v <= l(2));
set(ax, [w 'Tick'], v, [w 'TickLabel'], arrayfun(@(q) sprintf('%g', q), v, 'UniformOutput', false));
end

function s = kd3_a12_one(e, j)
if isinf(e(j + 1)), s = sprintf('> %g', e(j));
elseif e(j) <= 1, s = sprintf('< %g', e(j + 1));
else, s = sprintf('%g-%g', e(j), e(j + 1));
end
end

function T = kd3_a12_panel_b(ax, R, S3, mode)
% A12b: chance of a long life against stretch at birth, one line per birth window
o = R.m.(mode);  w = o.win;
if o.all.S_matters && o.all.time_matters, ttl = 'Stretch at birth and birth time both set how long a branch stays visible';
elseif o.all.S_matters, ttl = 'At equal birth time, more stretch at birth means a shorter visible life';
elseif o.all.time_matters, ttl = 'Birth time matters; stretch is not shown to matter at equal birth time';
else, ttl = 'Stretch against birth time: not decided';
end
if o.all.S_matters && ~o.all.S_matters_b, ttl = [ttl sprintf('\n(stretch not shown to matter at equal brightness)')]; end
T = kd3_T(ttl, sprintf(['%s, %d seeds, %s branches; groups under %d left out; bars: 95%% over seeds ' ...
          '(no bar where the share is 0 or 1)'], o.mode, numel(o.seeds), kd3_big(o.n), S3.A12_MIN_N));
if isempty(ax), return; end
nW = size(w.W, 1);
m = kd3_blues(256, true);
set(ax, 'XScale', 'log');
rows = zeros(0, 8);
for i = 1:nW
    j = find(w.n(i, :) >= S3.A12_MIN_N);
    for jj = 1:size(w.n, 2)
        rows(end + 1, :) = [w.W(i, :), jj, w.S(i, jj), w.n(i, jj), w.k(i, jj) / max(w.n(i, jj), 1), ...
                            w.lo(i, jj), w.hi(i, jj)]; %#ok<AGROW>
    end
    if isempty(j), continue; end
    p = w.k(i, j) ./ w.n(i, j);
    col = m(round(60 + 196 * (i - 1) / max(nW - 1, 1)), :);
    mk = 'osd^v>';
    kd3_a11_vbars(ax, w.S(i, j), w.lo(i, j), w.hi(i, j), col);
    kd3_plot(ax, w.S(i, j), p, [mk(mod(i - 1, 6) + 1) '-'], col, sprintf('born in cycles %g-%g', w.W(i, :)), 1.5);
end
xlim(ax, [1 100]);  ylim(ax, [0 1]);
kd3_p1_ticks(ax, 'X', 2.^(0:6));
xlabel(ax, 'stretch S at birth (log axis)');
ylabel(ax, sprintf('share visible for %s %g cycles', '\geq', S3.A12_LONG));
kd3_legend(ax, 'northeast');
T.head = {'born from', 'born to', 'S bin', 'median S', 'branches', 'share long', '2.5%', '97.5%'};
T.rows = rows;
end

function T = kd3_a12_panel_c(ax, R, S3, mode) %#ok<INUSL>
% A12c: how much each predictor known at birth helps on unseen seeds
o = R.m.(mode);  C = kd3_palette();
p = o.all;  d = p.S_vs_drift;
if d(2) > 0, ttl = 'Raw stretch at birth predicts visible life better than S / S_{drift}';
elseif d(3) < 0, ttl = 'S / S_{drift} predicts visible life better than raw stretch at birth';
else, ttl = 'Raw stretch and S / S_{drift} predict visible life about equally well';
end
T = kd3_T(ttl, sprintf('%s, %d seeds; scored on seeds the fit never saw; bars: 95%% over seeds', o.mode, numel(o.seeds)));
if isempty(ax), return; end
j = 2:numel(p.pred);  y = 1:numel(j);
col = kd3_mcol(mode);
kd3_plot(ax, [0 0], [0 numel(j) + 1], '--', C.ink2, '', 1);
for i = y
    g = p.gain(j(i), :);
    kd3_plot(ax, g(2:3), [i i], '-', col, '', 2);
    kd3_plot(ax, g(1), i, 'o', col, '', 1.2, 'MarkerSize', 7);
end
set(ax, 'YTick', y, 'YTickLabel', p.pred(j), 'YDir', 'reverse', 'TickLabelInterpreter', 'none');
ylim(ax, [0.4 numel(j) + 0.6]);
xlabel(ax, 'gain over no predictor (log loss per branch; right is better)');
T.head = {'predictor', 'held-out log loss', 'gain', 'gain 2.5%', 'gain 97.5%'};
T.rows = [p.pred(:), num2cell([p.loss(:), p.gain])];
end

function T = kd3_a12_panel_f(ax, R, S3, mode)
% A12f: what doubling the stretch at birth does to the odds of a long life, at equal birth time, and
% at equal birth time and equal brightness at birth, for every long-life cutoff
o = R.m.(mode);  C = kd3_palette();  p = o.all;  La = p.La(:).';
if p.S_matters && p.S_matters_b, ttl = 'More stretch at birth: shorter visible life, also at equal brightness at birth';
elseif p.S_matters, ttl = 'Between branches born equally bright, stretch at birth is not shown to matter';
elseif p.S_matters_b, ttl = 'Stretch at birth matters only between branches born equally bright';
else, ttl = 'Stretch at birth is not shown to matter, with or without equal brightness';
end
T = kd3_T(ttl, sprintf(['%s, %d seeds, %s branches; title: lives of %g cycles or more; bars: 95%% over seeds\n' ...
          'below 1: more stretch, shorter life'], o.mode, numel(o.seeds), kd3_big(o.n), S3.A12_LONG));
if isempty(ax), return; end
set(ax, 'YScale', 'log');
col = kd3_mcol(mode);  A = 2.^p.coef;  B = 2.^p.coef_b;
xr = [min(La) - 0.5, max(La) + 0.5];
kd3_plot(ax, xr, [1 1], '--', C.ink2, 'no effect', 1);
kd3_a11_vbars(ax, La - 0.07, A(:, 2), A(:, 3), col);
kd3_plot(ax, La - 0.07, A(:, 1), 'o', col, 'at equal birth time', 1.4, 'MarkerSize', 7);
kd3_a11_vbars(ax, La + 0.07, B(:, 2), B(:, 3), C.ink);
kd3_plot(ax, La + 0.07, B(:, 1), 's', C.ink, 'at equal birth time and brightness at birth', 1.4, 'MarkerSize', 7);
xlim(ax, xr);  set(ax, 'XTick', unique(La));
xlabel(ax, 'a long life: visible for at least this many cycles');
ylabel(ax, 'odds of a long life when S at birth doubles (times)');
kd3_legend(ax, 'best');
T.head = {'life at least', 'odds x, equal birth time', '2.5%', '97.5%', 'odds x, equal birth time and brightness', '2.5%', '97.5%'};
T.rows = [La(:), A, B];
end

function T = kd3_a12_panel_d(ax, R, S3, mode)
% A12d: the stretch with even odds of a long life, for every definition
o = R.m.(mode);  C = kd3_palette();  c = o.cut;
i0 = find(c(:, 1) == 2 & c(:, 2) == o.width & c(:, 3) == S3.A12_LONG, 1);
q = c(c(:, 3) == S3.A12_LONG, 5:6);                        % the same life cutoff, every branch rule
if size(q, 1) < 2 || any(isnan(q(:))), s = '';
elseif max(q(:, 1)) <= min(q(:, 2)), s = sprintf('; one value lies in the intervals of all %d branch rules', size(q, 1));
else, s = sprintf('; no one value fits all %d branch rules', size(q, 1));
end
if c(i0, 4) >= 1
    ttl = [sprintf('Even odds of lasting %g cycles at S = %.1f', c(i0, 3:4)), s];
else
    ttl = sprintf('No stretch gives even odds of %g visible cycles', S3.A12_LONG);
end
T = kd3_T(ttl, sprintf('%s, %d seeds; bars: 95%% over seeds; left of S = 1: never even odds', o.mode, numel(o.seeds)));
if isempty(ax), return; end
n = size(c, 1);  lab = cell(1, n);
set(ax, 'XScale', 'log');
kd3_plot(ax, [1 1], [0 n + 1], '--', C.ink2, 'S = 1 (no stretch)', 1);
kd3_plot(ax, [2 2], [0 n + 1], ':', C.ink, 'S = 2', 1.4);
for i = 1:n
    main = i == i0;
    lab{i} = sprintf('amount >= %.1f, %d px, life >= %d%s', c(i, 1:3), kd3_ternary(main, '  (main)', ''));
    col = kd3_ternary(main, kd3_mcol(mode), C.gray);
    kd3_plot(ax, max(c(i, 5:6), 0.2), [i i], '-', col, '', kd3_ternary(main, 2.6, 1.6));
    kd3_plot(ax, max(c(i, 4), 0.2), i, 'o', col, '', 1.2, 'MarkerSize', kd3_ternary(main, 8, 5));
end
set(ax, 'YTick', 1:n, 'YTickLabel', lab, 'YDir', 'reverse', 'TickLabelInterpreter', 'none', 'FontSize', 8.5);
ylim(ax, [0.4 n + 0.6]);  xlim(ax, [max(0.2, 0.8 * min(c(:, 5))) 1.3 * max(c(:, 6))]);
kd3_p1_ticks(ax, 'X', [0.25 0.5 1 2 4 8 16]);
xlabel(ax, 'stretch S at birth with even odds (log axis)');
kd3_legend(ax, 'southeast');
T.head = {'amount threshold', 'strip width', 'life at least', 'S even odds', '2.5%', '97.5%', 'branches'};
T.rows = c;
end

function T = kd3_a12_panel_e(ax, R, S3, mode)
% A12e: how well "S <= c" splits short from long visible lives, for every c
o = R.m.(mode);  C = kd3_palette();  h = o.choice;  g = o.choice_after;  v = S3.A12_S_TRY;
if h.supported
    ttl = sprintf('S %s %g is a supported choice: best split at S = %.1f [%.1f, %.1f]', '\leq', v, h.best);
elseif ~h.works
    ttl = 'No single stretch value is shown to split short from long visible lives';
else
    ttl = sprintf('S %s %g is not a supported choice: best split at S = %.1f [%.1f, %.1f]', '\leq', v, h.best);
end
T = kd3_T(ttl, sprintf('%s, %d seeds; %d of %d branches with S %s %g are born before cycle %g; bands: 95%% over seeds', ...
          o.mode, numel(o.seeds), o.low(2), o.low(1), '\leq', v, S3.A12_AFTER));
if isempty(ax), return; end
set(ax, 'XScale', 'log');
kd3_spread(ax, h.S, h.band(1, :), h.band(2, :), kd3_mcol(mode));
kd3_spread(ax, g.S, g.band(1, :), g.band(2, :), C.gray);
kd3_plot(ax, h.S, h.r2, '-', kd3_mcol(mode), 'all births', 2.2);
kd3_plot(ax, g.S, g.r2, '--', C.ink2, sprintf('born after cycle %g', S3.A12_AFTER), 1.8);
yt = 1.15 * max(h.band(2, :));
kd3_plot(ax, [v v], [0 yt], ':', C.ink, sprintf('S = %g', v), 1.6);
kd3_plot(ax, h.best(2:3), 0.97 * yt * [1 1], '-', C.orange, 'best split, 95% interval', 3);
kd3_plot(ax, h.best(1), 0.97 * yt, 'o', C.orange, '', 1.2, 'MarkerSize', 7);
xlim(ax, [1 40]);  ylim(ax, [0 yt]);
kd3_p1_ticks(ax, 'X', 2.^(0:5));
xlabel(ax, 'split value c (log axis)');
ylabel(ax, 'variance of ln(visible life) explained by S \leq c');
kd3_legend(ax, 'northeast');
T.head = {'c', 'all births', '2.5%', '97.5%', 'after the first cycles', '2.5%', '97.5%'};
T.rows = [h.S(:), h.r2(:), h.band.', g.r2(:), g.band.'];
end

% ------------------------------------------------------------------------- A13
function q = kd3_a13_media()
% name, factor on K, factor on the correlation length, rough potential, same kick every cycle,
% rays from one point, 1 / lambda in cycles (measured beforehand on other seeds), seed offset
q = {'base', 1, 1, 0, 0, 0, 6.6, 0;      'quenched', 1, 1, 0, 1, 0, 6.6, 0; ...
     'halfK', 0.5, 1, 0, 0, 0, 10.7, 1e5; 'dblK', 2, 1, 0, 0, 0, 3.9, 2e5; ...
     'halfxi', 1, 0.5, 0, 0, 0, 4.0, 3e5; 'dblxi', 1, 2, 0, 0, 0, 10.2, 4e5; ...
     'rough', 1, 1, 1, 0, 0, 3.8, 5e5;    'point', 1, 1, 0, 0, 1, 6.6, 0};
end

function R = kd3_a13_only(S3)
% Follow every fold (caustic, m11 = 0) of two launched lines from its birth. At fixed ages, ask
% which stretch tells its brightness better: S when it was born, or the best of four measures of
% stretch now. The plan (fixed before the Python run on seeds 200-239, repeated here on new seeds):
%   A  the fold alone: 2 sqrt(2 / (b |x''|)), the amount one fold gives a strip of width b;
%   B  what is counted: every ray in the strip on the fold's bright side;
%   now: S at the fold; S now of the ray that was there at birth; mean ln S of the rays in the
%        strip; ln |m21| at the fold (the rarefaction exponent there);
%   score: variance explained on seeds the fit never saw (5 groups, quadratic curve); the best
%        "now" measure is chosen on the training seeds;
%   main age: one Lyapunov time (1 / lambda); a difference below A13_SMALL is too small to matter.
% The curvature x'' needs a kick with a second derivative, so here the kick is a cubic spline
% through the SAME pixel values. Everywhere else in this file it is joined by straight lines.
S3 = kd3_p1_defaults(S3);
if numel(S3.A13_SEEDS) < 10, error('Stage 3: A13 needs at least 10 seeds (S3.A13_SEEDS).'); end
if mod(S3.NSUB, 4) ~= 0, error('Stage 3: A13 needs S3.NSUB divisible by 4.'); end
Q = kd3_a13_media();
md = S3.A13_MEDIA;
if ischar(md) && strcmpi(md, 'all'), md = Q(:, 1).'; end
md = cellstr(md);
if ~all(ismember(md, Q(:, 1))), error('Stage 3: S3.A13_MEDIA: use ''all'' or names from %s.', strjoin(Q(:, 1).', ', ')); end
if ~any(S3.A13_AGES == S3.A13_MAIN_AGE), error('Stage 3: S3.A13_MAIN_AGE must be one of S3.A13_AGES.'); end
rd = fullfile(S3.FOLDER, 'runs_a13');
if ~isfolder(rd), mkdir(rd); end
R = struct('S3', kd3_p1_slim(S3), 'media', {md}, 'm', struct(), 'saved', '');
for mi = 1:numel(md)
    q = Q(strcmp(Q(:, 1), md{mi}), :);
    fprintf('\n--- A13 %s: %d seeds ---\n', md{mi}, numel(S3.A13_SEEDS));
    T = cell(1, numel(S3.A13_SEEDS));  np = [0 0];
    for si = 1:numel(S3.A13_SEEDS)
        seed = S3.A13_SEEDS(si);
        t1 = tic;
        fn = fullfile(rd, sprintf('%s_seed%d.mat', md{mi}, seed));
        sig = struct('q', {q}, 'seed', seed, 'dens', S3.A13_DENS, 'ages', S3.A13_AGES, 'nsub', S3.NSUB, ...
                     'K', S3.PHYS.K, 'Tau', S3.PHYS.Tau, 'cf', sum(S3.PHYS.cf_x(:).^2), 'version', 2);
        [D, hit] = kd3_p1_cache(fn, sig);                  % version 2: a lone fold is followed (files of 1 are made again)
        if ~hit
            [Z, pr] = kd3_a13_seed(q, seed, S3, S3.PHYS);
            D = struct('Z', Z, 'pr', pr);
            save(fn, 'D', 'sig');
        end
        T{si} = D.Z;  np = np + D.pr;
        fprintf('    seed %d: %d folds at the main age%s (%.0f s)\n', seed, nnz(D.Z(:, 4) == S3.A13_MAIN_AGE), ...
                kd3_ternary(hit, ', read from file', ''), toc(t1));
    end
    R.m.(md{mi}) = kd3_a13_analyse(vertcat(T{:}), np, q, S3);
end
R = kd3_a13_decide(R, S3);
K = kd3_checks_empty();
for mi = 1:numel(md), K = kd3_a13_checks(K, R.m.(md{mi}), md{mi}); end
R.checks = K;
R.saved = datestr(now, 'yyyy-mm-dd HH:MM'); %#ok<TNOW1,DATST>
save(fullfile(S3.FOLDER, 'A13_results.mat'), 'R');
kd3_print_checks(K);
kd3_write_checks(K, fullfile(S3.FOLDER, 'checks_A13.csv'));
L = {'A13a_fold_alone_by_age', @(ax, R, S3) kd3_a13_panel_ab(ax, R, S3, 'A'); ...
     'A13b_counted_by_age', @(ax, R, S3) kd3_a13_panel_ab(ax, R, S3, 'B'); ...
     'A13c_birth_minus_now', @kd3_a13_panel_c};
kd3_p1_figures(L, R, S3, 'A13');
end

function cf = kd3_a13_cf(q, ph)
% the amplitudes sqrt(P(k)) of the medium's correlation, built as the main file builds cf_x
if q{3} == 1 && ~q{4}, cf = ph.cf_x(:); return; end       % the main file's own medium
n = ph.cols;
x = min(0:n - 1, n - (0:n - 1)).';
xi = 96 * q{3};
if q{4}, c = (1 + 3 * x / xi) .* exp(-3 * x / xi); else, c = exp(-(x / xi).^2); end
cf = sqrt(max(real(fft(c)), 0));
end

function kk = kd3_a13_kicks(q, seed, C, ph)
% C kicks of this medium, from MATLAB's own stream (seed plus the medium's offset)
rs0 = rng;
rng(seed + q{8}, 'twister');
cf = kd3_a13_cf(q, ph);
kk = cell(1, C);
for N = 1:C
    if N > 1 && q{5}, kk{N} = kk{1}; else, kk{N} = q{2} * ph.K * randpot1d_four(cf); end
end
rng(rs0);
end

function s = kd3_a13_lnS(a, b, c, d)
t = a.^2 + b.^2 + c.^2 + d.^2;
s = log((sqrt(t + 2) + sqrt(max(t - 2, 0))) / 2);
end

function [Z, pr] = kd3_a13_seed(q, seed, S3, ph)
% One row per fold and age: seed, line, fold id, age, birth time, ln S at birth, ln brightness
% alone, ln brightness counted, and the four "now" measures. pr: births, births in pairs.
Rw = ph.cols;  Tau = ph.Tau;  row0 = ph.row0;  NS = S3.NSUB;  D = S3.A13_DENS;
TL = q{7};  AG = S3.A13_AGES;
C = ceil((2 + max(AG)) * TL + 0.05 * TL);
bw = 4 * q{3};                                             % strip width, scaled with the medium
kk = kd3_a13_kicks(q, seed, C, ph);
n = Rw * D;  every = NS / 4;
hb = 0.125;  nb = Rw / hb;  nw = round(bw / hb);
out = {};  pr = [0 0];
yl = [ph.bands(1).yc, ph.bands(3).yc];                     % the red and the blue centre line
for line = 1:2
    s0 = (0:n - 1).' / D;
    if q{6}                                                % a fan of directions from one point
        x = repmat(960 + 200 * (line - 1), n, 1);  y = s0;
        a = zeros(n, 1);  b = -ones(n, 1);  c = ones(n, 1);  d = zeros(n, 1);
    else
        x = s0;  y = repmat(yl(line), n, 1);
        a = ones(n, 1);  b = zeros(n, 1);  c = zeros(n, 1);  d = ones(n, 1);
    end
    x2 = zeros(n, 1);  p2 = zeros(n, 1);
    px = zeros(0, 1);  ps = zeros(0, 1);  pt = zeros(0, 4);  nid = 0;
    for N = 1:C
        pp = spline(-16:Rw + 16, kk{N}(mod(-16:Rw + 16, Rw) + 1));
        cs = pp.coefs(17:16 + Rw, :);                      % cell j: pixel j-1 to j
        f = floor(x);  j = mod(f, Rw) + 1;  u = x - f;
        c3 = cs(j, 1);  c2 = cs(j, 2);  c1 = cs(j, 3);
        y = y + ((c3 .* u + c2) .* u + c1) .* u + cs(j, 4);   % the kick
        v1 = (3 * c3 .* u + 2 * c2) .* u + c1;
        p2 = p2 + v1 .* x2 + (6 * c3 .* u + 2 * c2) .* a.^2;
        c = c + v1 .* a;  d = d + v1 .* b;
        ym = y - row0;
        for m = 1:NS                                       % moments of the drift
            h = m / NS * Tau;  t = N - 1 + m / NS;
            am = a + h * c;
            i = find((am > 0) ~= (am([2:n 1]) > 0));
            if q{6}, i = i(i ~= n); end                    % the end of the fan is not a fold
            i1 = mod(i, n) + 1;
            w = am(i) ./ (am(i) - am(i1));
            g = @(v) (1 - w) .* v(i) + w .* v(i1);
            pos = (i - 1 + w) / D;  sg = sign(am(i1) - am(i));
            new = NaN(numel(i), 4);
            for sv = [-1 1]                                % same fold = nearest both ways, same side
                qq = find(sg == sv);  ip = find(ps == sv);
                if isempty(qq) || isempty(ip), continue; end     % one fold a side is enough to follow it
                ab = kd3_a13_near(px(ip), pos(qq), Rw);
                ba = kd3_a13_near(pos(qq), px(ip), Rw);
                ok = ba(ab) == (1:numel(ip)).';
                new(qq(ab(ok)), :) = pt(ip(ok), :);
            end
            cf = g(c);  bf = g(b) + h * g(d);  df = g(d);
            nu = find(isnan(new(:, 1)));  k = numel(nu);
            if k > 0
                lb = kd3_a13_lnS(0, bf(nu), cf(nu), df(nu));
                new(nu, :) = [nid + (0:k - 1).', repmat(t, k, 1), lb, floor(pos(nu) * D)];
                nid = nid + k;
                if t <= 2 * TL
                    nx = [diff(nu) == 1; false];           % born side by side at the same moment
                    pr = pr + [k, nnz(nx | [false; nx(1:end - 1)])];
                end
            end
            px = pos;  ps = sg;  pt = new;
            if mod(m, every) ~= 0 || isempty(i), continue; end
            age = (t - new(:, 2)) / TL;
            [da, ka] = min(abs(age - AG), [], 2);
            r = find(da * TL <= 0.1251 & new(:, 2) <= 2 * TL);
            if isempty(r), continue; end
            Sa = kd3_a13_lnS(am, b + h * d, c, d);
            ib = min(floor(mod(x + h * ym, Rw) / hb), nb - 1) + 1;
            Hc = [0; cumsum(repmat(accumarray(ib, 1, [nb 1]), 3, 1))];
            Hs = [0; cumsum(repmat(accumarray(ib, Sa, [nb 1]), 3, 1))];
            xs = g(x2) + h * g(p2);
            e0 = floor(mod(g(x) + h * g(ym), Rw) / hb) + nb;
            lo = e0;  lo(xs <= 0) = e0(xs <= 0) + 1 - nw;
            cn = Hc(lo + nw + 1) - Hc(lo + 1);
            mS = (Hs(lo + nw + 1) - Hs(lo + 1)) ./ max(cn, 1);
            Sn = kd3_a13_lnS(0, bf, cf, df);
            z = ones(numel(r), 1);
            out{end + 1, 1} = [seed * z, line * z, new(r, 1), AG(ka(r)).', new(r, 2:3), ...
                               log(2) + 0.5 * log(2 ./ (bw * max(abs(xs(r)), realmin))), ...
                               log(max(cn(r), 1) / (bw * D)), Sn(r), Sa(mod(new(r, 4), n) + 1), mS(r), log(abs(cf(r)))]; %#ok<AGROW>
        end
        x = x + Tau * ym;  a = a + Tau * c;  b = b + Tau * d;  x2 = x2 + Tau * p2;   % the drift
    end
end
Z = vertcat(out{:});
if isempty(Z), Z = zeros(0, 12); return; end
[~, ix] = unique(Z(:, 2:4), 'rows', 'first');              % one row per fold and age
Z = Z(ix, :);
end

function k = kd3_a13_near(A, B, Rw)
% for each A the index of the nearest B on a circle of length Rw; B is sorted
m = numel(B);
i = kd3_searchsorted(B, A, 'left');
c1 = mod(i - 1, m) + 1;  c2 = mod(i, m) + 1;
dd = @(v) abs(mod(v - A(:) + Rw / 2, Rw) - Rw / 2);
k = c2;
f = dd(B(c1)) <= dd(B(c2));
k(f) = c1(f);
end

function o = kd3_a13_analyse(Z, np, q, S3)
AG = S3.A13_AGES;
o = struct('name', q{1}, 'TL', q{7}, 'seeds', unique(Z(:, 1)).', 'pairs', np, 'ages', AG, 'A', {cell(1, numel(AG))}, ...
           'B', {cell(1, numel(AG))}, 'shuffle', NaN);
for i = 1:numel(AG)
    z = Z(Z(:, 4) == AG(i), :);
    o.A{i} = kd3_a13_score(z, 7, S3);
    o.B{i} = kd3_a13_score(z, 8, S3);
end
z = Z(Z(:, 4) == S3.A13_MAIN_AGE, :);                      % check: birth S shuffled among folds of the
rs0 = rng;  rng(S3.A13_BOOT_RNG, 'twister');               % same seed and birth cycle must lose the link
[~, ~, g] = unique([z(:, 1), floor(z(:, 5))], 'rows');
for k = 1:max(g)
    i = find(g == k);
    z(i, 6) = z(i(randperm(numel(i))), 6);
end
rng(rs0);
s = kd3_a13_score(z, 7, S3);
o.shuffle = s.birth(1);
end

function s = kd3_a13_score(Z, yc, S3)
% variance explained on held-out seeds by birth, by each "now" measure, by the best of them
% (chosen on the training seeds) and by all of them with and without birth
y = Z(:, yc);  n = numel(y);
[sd, ~, is] = unique(Z(:, 1));  nS = numel(sd);
grp = mod(is - 1, 5);
sets = {6, 9, 10, 11, 12, 9:12, [9:12 6]};
nm = {'birth', 'N1', 'N2', 'N3', 'N4', 'allnow', 'allplus'};
E = zeros(n, numel(sets) + 2);                             % errors: mean, sets, best rival
for g = 0:4
    te = grp == g;  tr = ~te;
    E(te, 1) = (y(te) - mean(y(tr))).^2;
    etr = zeros(1, numel(sets));
    for j = 1:numel(sets)
        mu = mean(Z(tr, sets{j}), 1);  sg = std(Z(tr, sets{j}), 0, 1) + 1e-12;
        X = @(r) [ones(nnz(r), 1), (Z(r, sets{j}) - mu) ./ sg, ((Z(r, sets{j}) - mu) ./ sg).^2];
        b = X(tr) \ y(tr);
        etr(j) = mean((y(tr) - X(tr) * b).^2);
        E(te, j + 1) = (y(te) - X(te) * b).^2;
    end
    [~, jb] = min(etr(2:5));
    E(te, end) = E(te, jb + 2);
end
G = zeros(nS, size(E, 2));
for j = 1:size(E, 2), G(:, j) = accumarray(is, E(:, j), [nS 1]); end
W = kd3_p1_boot(nS, S3.A13_BOOT, S3.A13_BOOT_RNG);
Bt = W * G;  T = sum(G, 1);
r2 = @(j) [1 - T(j) / T(1), kd3_quantile(1 - Bt(:, j) ./ Bt(:, 1), [0.025 0.975])];
s = struct('n', n);
for j = 1:numel(nm), s.(nm{j}) = r2(j + 1); end
s.rival = r2(size(E, 2));
d = (Bt(:, end) - Bt(:, 2)) ./ Bt(:, 1);
s.diff = [(T(end) - T(2)) / T(1), kd3_quantile(d, [0.025 0.975])];
s.p = min(1, 2 * max(min(mean(d <= 0), mean(d >= 0)), 1 / numel(d)));
d = (Bt(:, 7) - Bt(:, 8)) ./ Bt(:, 1);
s.add = [(T(7) - T(8)) / T(1), kd3_quantile(d, [0.025 0.975])];
end

function R = kd3_a13_decide(R, S3)
% Holm over the media, A and B apart, then the verdict of each
md = R.media;  im = find(S3.A13_AGES == S3.A13_MAIN_AGE, 1);
for w = 'AB'
    p = cellfun(@(m) R.m.(m).(w){im}.p, md);
    d = cell2mat(cellfun(@(m) R.m.(m).(w){im}.diff, md(:), 'UniformOutput', false));
    [ps, o] = sort(p);  m = numel(p);
    ph = zeros(1, m);  ph(o) = min(1, cummax((m:-1:1) .* ps));
    v = cell(1, m);
    for i = 1:m
        if ph(i) > 0.05, v{i} = 'undecided';
        elseif abs(d(i, 1)) < S3.A13_SMALL, v{i} = 'too small to matter';
        elseif d(i, 1) > 0, v{i} = 'birth wins';
        else, v{i} = 'now wins';
        end
    end
    R.(['v' w]) = struct('p_holm', ph, 'diff', d, 'verdict', {v});
    fprintf('\nA13 %s (main age): birth, best now, difference\n', kd3_ternary(w == 'A', 'fold alone', 'counted in the strip'));
    for i = 1:m
        s = R.m.(md{i}).(w){im};
        fprintf('  %-9s %.2f  %.2f  %+.2f [%+.2f, %+.2f]  Holm p %.4f  %s (%d folds)\n', md{i}, s.birth(1), s.rival(1), ...
                s.diff, ph(i), v{i}, s.n);
    end
end
end

function K = kd3_a13_checks(K, o, name)
src = ['A13 ' name];
im = find(cellfun(@(s) ~isempty(s), o.A), 1, 'last');
K = kd3_ck(K, 'A13-pairs', 'share of folds born side by side with a partner (folds are born in twos)', [0.97 1], ...
           o.pairs(2) / max(o.pairs(1), 1), 0, 'either-range', src, '', sprintf('%d births', o.pairs(1)));
K = kd3_ck(K, 'A13-shuffle', ['fold alone: variance explained by birth stretch after shuffling it among folds of the same ' ...
           'seed and birth cycle; must fall below half of the real value'], 0.5 * o.A{o.ages == o.ages(kd3_a13_main(o))}.birth(1), ...
           o.shuffle, 0, 'le', src, '', '');
K = kd3_ck(K, 'A13-folds', 'folds at the oldest age', [], o.A{im}.n, 0, 'info', src, '', '');
end

function i = kd3_a13_main(o)
[~, i] = min(abs(o.ages - 1));
end

function T = kd3_a13_panel_ab(ax, R, S3, w)
% variance explained against age: stretch at birth and the best current stretch
o = R.m.(R.media{1});  C = kd3_palette();
im = find(S3.A13_AGES == S3.A13_MAIN_AGE, 1);
s = o.(w){im};  v = R.(['v' w]).verdict{1};
nm = kd3_ternary(w == 'A', 'A fold alone', 'Counted brightness');
switch v
    case 'birth wins', t = 'follows its stretch at birth';
    case 'now wins',   t = 'follows the stretch now';
    case 'too small to matter', t = 'follows both about equally';
    otherwise,         t = 'not decided';
end
T = kd3_T(sprintf('%s: %s (birth %.2f, now %.2f)', nm, t, s.birth(1), s.rival(1)), ...
          sprintf('%s, %d seeds; 1 Lyapunov time = %.1f cycles; scored on unseen seeds; bars: 95%% over seeds', ...
          o.name, numel(o.seeds), o.TL));
if isempty(ax), return; end
g = @(f) cell2mat(cellfun(@(q) q.(f), o.(w)(:), 'UniformOutput', false));
b = g('birth');  r = g('rival');  x = o.ages;
kd3_a11_vbars(ax, x(:), b(:, 2), b(:, 3), C.blue);
kd3_plot(ax, x(:), b(:, 1), 'o-', C.blue, 'stretch at birth', 2);
kd3_a11_vbars(ax, x(:), r(:, 2), r(:, 3), C.orange);
kd3_plot(ax, x(:), r(:, 1), 's--', C.orange, 'best of four measures of stretch now', 2);
xlim(ax, [0 1.1 * x(end)]);  ylim(ax, [min(0, min([b(:, 2); r(:, 2)])) 1]);
xlabel(ax, 'age of the fold (Lyapunov times)');  ylabel(ax, 'variance explained (R^2, unseen seeds)');
kd3_legend(ax, 'northeast');
T.head = {'age', 'folds', 'birth', 'birth 2.5%', 'birth 97.5%', 'best now', 'best now 2.5%', 'best now 97.5%', ...
          'S at fold now', 'S now of the birth ray', 'mean ln S in strip', 'ln|m21| at fold', 'all four now', 'birth adds to all four'};
c1 = @(f) subsref(g(f), struct('type', '()', 'subs', {{':', 1}}));
T.rows = [x(:), g('n'), b, r, c1('N1'), c1('N2'), c1('N3'), c1('N4'), c1('allnow'), c1('add')];
end

function T = kd3_a13_panel_c(ax, R, S3)
% birth minus best current, fold alone and counted, every medium
C = kd3_palette();  md = R.media;  n = numel(md);
nA = nnz(strcmp(R.vA.verdict, 'birth wins'));  nB = nnz(strcmp(R.vB.verdict, 'now wins'));
T = kd3_T(sprintf('Alone: birth stretch wins in %d of %d media; counted: stretch now in %d', nA, n, nB), ...
          sprintf('age %g Lyapunov time, %d seeds per medium; bars: 95%% over seeds; Holm-corrected', ...
          S3.A13_MAIN_AGE, numel(S3.A13_SEEDS)));
if isempty(ax), return; end
kd3_plot(ax, [0 0], [0 n + 1], '--', C.ink2, '', 1);
a = R.vA.diff;  b = R.vB.diff;
for i = 1:n
    kd3_plot(ax, a(i, 2:3), [i i] - 0.12, '-', C.blue, '', 2);
    kd3_plot(ax, b(i, 2:3), [i i] + 0.12, '-', C.orange, '', 2);
end
kd3_plot(ax, a(:, 1), (1:n) - 0.12, 'o', C.blue, 'the fold alone', 1.2, 'MarkerSize', 7);
kd3_plot(ax, b(:, 1), (1:n) + 0.12, 's', C.orange, 'counted in the strip', 1.2, 'MarkerSize', 7);
set(ax, 'YTick', 1:n, 'YTickLabel', md, 'YDir', 'reverse', 'TickLabelInterpreter', 'none');
ylim(ax, [0.4 n + 0.9]);
xlabel(ax, 'R^2 of stretch at birth minus R^2 of the best stretch now');
kd3_legend(ax, 'southeast');
T.head = {'medium', 'alone: birth - now', '2.5%', '97.5%', 'Holm p', 'verdict', 'counted: birth - now', '2.5%', '97.5%', 'Holm p', 'verdict'};
T.rows = [md(:), num2cell([a, R.vA.p_holm(:)]), R.vA.verdict(:), num2cell([b, R.vB.p_holm(:)]), R.vB.verdict(:)];
end

% ===================== colours and figure helpers: kd3_style_reference.m, copied verbatim =====================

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

function m = kd3_rdbu(n)
% Diverging, for signed values: blue = negative (focusing kick slope, valley of V),
% white = 0, red = positive. Always use a symmetric caxis, e.g. caxis(ax, [-1 1]*v).
if nargin < 1 || isempty(n), n = 256; end
m = kd3_ramp({'#053061', '#2166ac', '#4393c3', '#92c5de', '#d1e5f0', '#f7f7f7', ...
              '#fddbc7', '#f4a582', '#d6604d', '#b2182b', '#67001f'}, n);
end

function m = kd3_sbins12()
% The 12 S bins of band_cmap: S<1, 1-1.3, 1.3-1.5, 1.5-1.8, 1.8-2, | 2-2.2, 2.2-2.5,
% 2.5-2.7, 2.7-3, 3-3.5, 3.5-4, >4. Oranges below S = 2 (darkest = least stretched),
% blues above (darkest = most stretched).
s = {'#7f2704', '#a63603', '#e6550d', '#fd8d3c', '#fdbe85', ...
     '#c6dbef', '#9ecae1', '#6baed6', '#4292c6', '#2171b5', '#08519c', '#08306b'};
m = zeros(12, 3);
for i = 1:12, m(i, :) = kd3_hex(s{i}); end
end

function m = kd3_sbins6()
% The 6 S bands of dot_cmap: S<1.5, 1.5-1.8, 1.8-2, | 2-2.2, 2.2-2.5, 2.5-3.
s = {'#a63603', '#e6550d', '#fdae6b', '#9ecae1', '#4292c6', '#08519c'};
m = zeros(6, 3);
for i = 1:6, m(i, :) = kd3_hex(s{i}); end
end

function m = kd3_blobfill(n)
% Fill colours for n numbered low-stretch blobs: three oranges alternate so touching
% blobs differ; the NUMBER drawn on each blob carries its identity, not the colour.
s = [kd3_hex('#fdae6b'); kd3_hex('#f47230'); kd3_hex('#a63603')];
m = s(mod((1:max(n, 1)) - 1, 3) + 1, :);
end

function m = kd3_brightmap(n)
% Brightness / amount maps. Blues by default (as in the draft figures);
% STYLE.BRIGHT_MAP = 'magma' at the top of the file keeps the old magma map.
if nargin < 1 || isempty(n), n = 256; end
if strcmpi(getappdata(groot, 'KD3_BRIGHT_MAP'), 'magma')
    m = bandfig_magma(n);            % defined in the main file
else
    m = kd3_blues(n);
end
end

function [c, word] = kd3_outline_color()
% Branch outlines and numbers drawn ON a brightness map: orange on Blues,
% the old cyan on magma. 'word' is for figure text ("... (orange outline) ...").
if strcmpi(getappdata(groot, 'KD3_BRIGHT_MAP'), 'magma')
    c = [0 1 1];  word = 'cyan';
else
    c = kd3_hex('#f47230');  word = 'orange';
end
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

function kd3_style_undo_hint()
fprintf(['To get MATLAB''s own look back in this session, restart MATLAB or run:\n' ...
         '  p = fieldnames(get(groot, ''default'')); for i = 1:numel(p), ' ...
         'set(groot, p{i}, ''remove''); end\n']);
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

function h = kd3_spread(ax, x, lo, hi, col)
% Shaded spread over seeds. NaN points are skipped (never plot zeros on log axes).
C = kd3_palette();
x = x(:).';  lo = lo(:).';  hi = hi(:).';
ok = isfinite(x) & isfinite(lo) & isfinite(hi);
if strcmp(get(ax, 'YScale'), 'log'), ok = ok & lo > 0 & hi > 0; end
if nnz(ok) < 2, h = gobjects(0); return; end
h = fill(ax, [x(ok) fliplr(x(ok))], [lo(ok) fliplr(hi(ok))], col, ...
         'FaceAlpha', C.spread_alpha, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

function h = kd3_cloud(ax, x, y, col, sz)
% Scatter cloud: filled, no edge, see-through. Never pass 4-element colours.
C = kd3_palette();
if nargin < 5, sz = 12; end
h = scatter(ax, x, y, sz, 'filled', 'MarkerFaceColor', col, 'MarkerEdgeColor', 'none', ...
            'MarkerFaceAlpha', C.scatter_alpha);
end

function kd3_legend(ax, loc)
% Legend in ink, no box. Orange series must always appear here or be labelled directly
% (orange on white is only 2.9:1 contrast).
C = kd3_palette();
if nargin < 2, loc = 'best'; end
lg = legend(ax, 'Location', loc, 'Box', 'off');
set(lg, 'TextColor', C.ink, 'FontSize', 9.5);
end

function thr = s_rule_thr(SP, N, Tau)
% Low-stretch threshold for an S that covers N cycles (SP.S_RULE):
%   'fixed' -> SP.S_THR_FIXED (2.0);
%   'drift' -> S_drift(N) = (sqrt(4 + (N*Tau)^2) + N*Tau)/2, the largest
%              singular value of the free-flight stability matrix [1 N*Tau; 0 1]
%              (every kick slope zero). S_drift(0) = 1, S_drift(3) = 2 at Tau = 0.5.
if strcmp(SP.S_RULE, 'drift')
    thr = (sqrt(4 + (N*Tau).^2) + N*Tau) / 2;
else
    thr = SP.S_THR_FIXED;
end
end
