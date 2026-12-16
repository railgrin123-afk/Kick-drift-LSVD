# Paper 3: report

Every number here comes from the Python runs in `Paper3/python`: 20 seeds for T1 and T4 at kick strength 1, 10 seeds for T2b, T3, T4 at strength 2, T5 and T7, 200 seeds for T2a/c, 2000 seeds for the T2 diagnostic, and 5 seeds for T6. Error bars and ± are 1 SE unless a line says 2 SE or "95% range".

**MATLAB was not run**: the machine that built this folder has no MATLAB. `matlab/paper3.m` is complete. Its check run was smoke-tested in GNU Octave 8.4, which is not MATLAB (section 6). The MATLAB column of the pass/fail table therefore says "not run".

**A match below means only that this code and the earlier analysis agree.** It is not proof of the physics. T6 (waves) is the test that bears on the physics.

## Read this first

- **Of the 49 rows in the checks and pass/fail tables, 37 pass, 11 fail and 1 is not run** (Stage 3's A7 cohort run, which needs MATLAB).
- **Three of the 11 failures are numerical round-off, not physics.** These are section-2 checks 1b, 1d and 3. With the same filter, the kicks agree with the Stage 3 script to 3e-13 px.
- **The real failures:**
  - **T1 rotation:** 0.06–0.10 per cycle is true for seed 0 only. Over 20 seeds it is 0.035–0.183, and 59 of 90 stable points fall outside 0.06–0.10.
  - **T1 unpredicted islands:** "None expected" fails. 242 island regions cross y = 960 with no predicted point. They are small (0.9% of the island area), but 9 are 400 px² or larger.
  - **T2 at lc = 0.1:** 2.355 stable points against 2.483 predicted, −3.4 SE. A 2000-seed check pins the cause on the script's kick: it has fixed amplitudes, so it is not Gaussian. A Gaussian kick with the same spectrum matches the prediction.
  - **T4 fit:** the expected numbers (7.8%·e^(−0.60M), r/λ ≈ 3.9 / 4.5) come back only with an equal-weight fit. My primary fit weights each M by 1/SE² and gives r = 0.663 at strength 1, which is +10.5% and fails the 10% rule.
  - **T3 fresh kick:** "0 island parcels in every seed" fails: 2 parcels in 4.6 million (seeds 2 and 18 of T4's 20-seed fresh-kick runs). Both are chaotic parcels whose stretch stalled for 200 cycles, not islands.
  - **T5:** branch totals are 721 / 710, not ≈773 / ≈772. The seed-0 red census gives 28 / 22 branches, not 29 / 25. No sampling variant I tried gives both 29 and 25. Every T5 correlation and regression claim still holds.
- **T6 is a positive result with a limit.**
  - Waves follow the predicted channels as rays do, at every ħ tested (10–80). The plane wave keeps 63.5% of |ψ|² inside the island x-ranges under the repeated kick, against the 40.9% the ranges cover; rays give 63.5%.
  - The channels fade with M exactly as the ray islands do.
  - The limit: only one island is small enough to test the wave regime (island area / 2πħ below 10). There the wave and the rays lose the same amount, so the test never reaches a regime where waves differ from rays.
- **T7 holds, with a soft spot.**
  - r/λ = 4.49 across kick strengths 0.5–3, largest deviation 8.2%, so "constant within ±15%" passes.
  - The fits at strengths 2 and 3 rest on 5 and 2 points of M. Moving the 3-SE inclusion cut to 2.5 or 3.5 SE pushes the deviation to 13.5% or 14.9%, and the ratio then rises with strength (section 4.3).
- **Bug found in Stage 3.** `kd3_find_branches` in `kick_drift_stage3.m` has a row/column bug (section 5.8). Run unchanged on 12 real band maps, it stopped with an error on 1 of them. Every Stage 3 branch table goes through it, not only A7–A9. The one-line fix is now in both `paper3.m` and `kick_drift_stage3.m`. The bug could only stop a run, never change one, so Stage 3 results from runs that finished are unaffected.
- **`paper3_code.zip` was not found anywhere in the project.** `reference/` is empty, so every disagreement was traced from the definitions instead.

## Words used once here and never on the figures

- **elliptic point:** a stable point, where the repeated kick crosses zero going down with −4 < Tau·f′ < 0. A tracer there circles instead of running away.
- **hyperbolic point:** an unstable point, where the kick crosses zero going up.
- **KAM curves:** closed curves around a stable point that a tracer cannot cross. They bound an island.
- **regular:** not chaotic; stretch grows slowly, not exponentially.
- **monodromy matrix:** M, the product of the one-cycle matrices. S is its largest singular value.
- **FTLE:** finite-time stretching rate, ln S / N. λ in T4/T7 is its median over parcels under the fresh kick.
- **Rice formula:** the expected number of zero crossings of a random smooth function, from its spectrum. Here it is called "the prediction from the kick alone".
- **Rayleigh:** the distribution of the amplitude of a Gaussian random signal. The script's kick has fixed amplitudes instead, which matters in T2 (section 5.3).
- **superlattice / superwire:** the M-periodic medium of T4/T7 and the channels it supports. Here: "the kick repeats every M cycles".

## 1. Section-2 checks

| check | result | detail |
|---|---|---|
| 1a stream: Python seed 0 = MATLAB `rng(0,'twister')` | PASS | first uniforms 0.8147, 0.9058, 0.1270 (MATLAB seed 0 is MT seed 5489) |
| 1b kicks: Python = the script's `s2_kicks` (Octave), seeds 0–4, 3 modes, 60 cycles, < 1e-10 px | **FAIL** | 6.38e-6 px. The filter `cf_x = sqrt(abs(fft(c)))` differs by 1.5e-7 between FFT libraries in its round-off tail; sqrt lifts 1e-16 to 1e-8 |
| 1c the same with the same filter | PASS | 3.1e-13 px: the transcription is exact |
| 1d kicks saved by the script's own Octave run (seed 0 annealed, 13 cycles) | **FAIL** | 5.41e-6 px, same cause as 1b |
| 2 S closed form = svd, 1000 tracers, cycle 30, relative difference < 1e-9 | PASS | 1.7e-15 (S from 1.41 to 3.3e5) |
| 3 det M = 1 to 1e-9 at cycle 30 | **FAIL** | 3.8e-6; 23 of 1000 tracers above 1e-9, all at S > 4021. Every one is within 30·eps·\|M\|², the round-off of a product of that size |
| 3b det M = 1 to 1e-9 where round-off allows (S < 1000), and within 30·eps·\|M\|² everywhere | PASS | 5.2e-10 over 794 tracers |
| 4 seed-0 fresh kick P(S ≤ 2), 4-px grid, cycles 5/10/13 = the script's own run | PASS | 0.25003 / 0.08816 / 0.05476; 0 of 230,400 parcels differ |
| 5 a_rms of the seed-0 kick = 0.3704 ± 0.0005 | PASS | 0.37042 |
| 6 coordinates | PASS | 0-based x, y in px; MATLAB column = x + 1 (README) |

The three FAILs are kept as FAILs because the rule was < 1e-10. None of them moves a result: 6e-6 px is 1e-7 of the kick's rms (48 px), and det M drifts only where S > 4000.

## 2. Pass/fail table

MATLAB column: "not run" throughout. Section 6 lists the Octave smoke run of `paper3.m`'s check run.

### T1: where the channels form (repeated kick, 20 seeds, 400 cycles, 2-px tracers)

| claim | expected | Python | MATLAB | verdict | difference |
|---|---|---|---|---|---|
| stable points | 90; per seed 4 4 4 5 5 5 5 5 2 3 5 7 5 4 6 5 4 4 4 4; mean 4.50 | 90; identical per seed; 4.50 | not run | PASS | 0 |
| found by island material (b) and by S ≤ 2 (c) | 90 of 90 | 90 / 90 | not run | PASS | 0 (see 5.2: the 30-px radius is loose) |
| seed-0 x* | ≈ 405, 879, 1241, 1759 | 404.7, 878.9, 1241.2, 1758.5 | not run | PASS | < 0.5 px |
| seed-0 island share (200→400) | 10.4% | 10.45% | not run | PASS | +0.05 points |
| (e) S ≤ 2 near a stable point | 43%–95%, median ≈ 80% | 42.9%–95.0%, median 79.9% | not run | PASS | ≤ 0.1 points |
| rotation per cycle | 0.06–0.10 (sway 10–17 cycles) | seed 0: 0.059–0.099 (10.1–16.8 cycles); 20 seeds: 0.035–0.183, 31 of 90 inside | not run | **FAIL** (as a statement about all seeds); seed 0 matches | 59 of 90 outside |
| unpredicted island regions crossing y = 960 | none expected | 242 regions, 0.87% of the island area; 9 are ≥ 400 px², largest 10,612 px² | not run | **FAIL** | 242 vs 0 |

### T2: how many channels (kick only, 200 seeds)

| claim | expected | Python | MATLAB | verdict | difference |
|---|---|---|---|---|---|
| prediction from the kick alone | 4.72 (4.50 continuous) | 4.718 (4.502 continuous) | not run | PASS | 0.002 |
| downhill crossings | 4.765 ± 0.066 | 4.765 ± 0.066 | not run | PASS | 0 |
| g = 8 | 2.79 vs 2.82 | 2.790 vs 2.821 | not run | PASS | 0 |
| g = 10 | 2.08 vs 2.08 | 2.080 vs 2.084 | not run | PASS | 0 |
| g = 12 | 1.585 vs 1.571 | 1.585 vs 1.571 | not run | PASS | 0 |
| island area 100→200 at g = 0.5 / 1 / 8 | 19.7 / 7.8 / 0.6% | 19.67 / 7.76 / 0.64% | not run | PASS | ≤ 0.04 points |
| within 2.5 SE at every g | rule | largest \|z\| = 0.83 over 11 strengths | not run | PASS | – |
| within 2.5 SE at every lc | rule | lc 0.025: +0.16; 0.05: +0.72; **0.1: −3.41** (2.355 vs 2.483) | not run | **FAIL** | −0.128 = −3.4 SE |

### T3: what S ≤ 2 misses (10 seeds; repeated kick 1000 cycles, fresh kick 100)

| claim | expected | Python | MATLAB | verdict | difference |
|---|---|---|---|---|---|
| fresh-kick decay rate (cycles 20–60) | 0.109 ± 0.005 | 0.1086 ± 0.0007 | not run | PASS | −0.0004 |
| fresh-kick P(S ≤ 2) at 100 | ≈ 5.5e-6 | 5.53e-6 | not run | PASS | +0.6% |
| repeated-kick P(S ≤ 2) at 60/100/200/1000 | 0.75 / 0.52 / 0.29 / 0.096% | 0.753 / 0.516 / 0.289 / 0.096% | not run | PASS | ≤ 0.004 points |
| power-law exponent (100–1000) | −0.70 ± 0.08 | −0.695 ± 0.048 | not run | PASS | +0.005 |
| island share, three windows | 7.8 / 5.9 / 5.2% ± 1.6 | 7.76 / 5.89 / 5.16% | not run | PASS | ≤ 0.04 points |
| fresh-kick strict island material | 0 parcels in every seed | 2 parcels in 20 seeds (1 each in seeds 2 and 18) of 4.6 million; 0 in 10 seeds at strength 2 | not run | **FAIL** (literally; not islands, see 5.5) | 2 vs 0 |

### T4: how often the medium must repeat (strict test 200→400, 20 seeds at strength 1, 10 at strength 2)

| claim | expected | Python | MATLAB | verdict | difference |
|---|---|---|---|---|---|
| island % at strength 1, M = 1 … 16, ∞ | 6.31 ± 0.38, 2.56, 0.94, 0.68, 0.39, 0.16, 0.053, 0.023, 0.006, 0.001, 0 | 6.31 ± 0.38, 2.56, 0.94, 0.68, 0.39, 0.157, 0.054, 0.023, 0.0065, 0.0008, 0.00004 | not run | PASS (every M within 3 SE or 20%) | largest 0.0002 points |
| fit at strength 1 (weights 1/SE², my primary) | 7.8%·e^(−0.60M) | 10.2%·e^(−0.663M), r 95% range [0.604, 0.716] | not run | **FAIL** | r +10.5% |
| fit at strength 1 (equal weights) | 7.8%·e^(−0.60M) | 7.83%·e^(−0.602M) | not run | PASS | +0.4% |
| fit at strength 2 | rate 1.15; nothing left by M = 8 | 1/SE²: 1.245 (+8.3%); equal: 1.147; first M below 3 SE: 6 | not run | PASS | ≤ 8.3% |
| λ (fresh kick, median ln S / 400) | 0.155 / 0.256 | 0.1550 / 0.2559 | not run | PASS | 0 |
| r/λ (the 10% rule applied to the ratio) | ≈ 3.9 / 4.5 | 1/SE²: 4.28 / 4.86; equal: 3.89 / 4.48 | not run | PASS, narrowly with 1/SE² | 1/SE²: +9.7% / +8.0%; equal: −0.3% / −0.4% |
| P(S ≤ 2) at cycle 60, M = 12 vs fresh kick | 0.022% vs 0.020% | 0.0216% vs 0.0198% | not run | PASS | 0.0004 points |
| (e) chance a product of M steps is stable | ≈ 0.5 for M ≤ 5, ≈ 0.12 at M = 16 | 0.50, 0.53, 0.56, 0.57, 0.50; 0.124 at 16 | not run | PASS | ≤ 0.07 |

The prompt's rule for T4 is "every M within 3 SE (or 20%) and r within 10%". Every M passes, so the verdict on T4 as a whole is the verdict on r: **FAIL** under my primary fit (1/SE², +10.5%), PASS under equal weights (+0.4%).

### T5: branch lifetime against stretch at birth (10 seeds × 3 bands, 40 cycles)

| claim | expected | Python | MATLAB | verdict | difference |
|---|---|---|---|---|---|
| census, seed 0 red, fresh kick | 29 branches, median 2.05 | 28, median 2.22 | not run | **FAIL** | −1 branch, +0.17 cycles |
| census, seed 0 red, repeated kick | 25, median 4.15 | 22, median 4.30 | not run | **FAIL** | −3 branches, +0.15 cycles |
| totals | ≈ 773 / ≈ 772 | 721 / 710 | not run | **FAIL** | −6.7% / −8.0% |
| fresh kick: birth cycle vs stretch at birth | +0.94 | +0.940 | not run | PASS | 0 |
| fresh kick: born after cycle 5 with S ≤ 2 | 1 of 567 | 0 of 540 | not run | PASS (none or almost none) | −1 |
| fresh-kick regression (both coefficients) | ≈ −0.14 to −0.15 | birth cycle −0.123 [−0.243, −0.006], stretch −0.196 [−0.307, −0.080] | not run | PASS (both expected values inside the 95% ranges) | +0.02 / −0.05 |
| repeated-kick regression | birth cycle +0.05 [−0.01, +0.11]; stretch −0.34 [−0.43, −0.29] | −0.015 [−0.091, +0.069]; −0.278 [−0.366, −0.187] | not run | PASS (each expected value inside my 95% range; the conclusion is the same) | −0.065 / +0.062; my values sit just outside the earlier ranges |
| repeated kick, within-window pooled correlation | −0.24 | −0.217 | not run | PASS | +0.02 |
| repeated kick, medians after cycle 5 by S | 4.2 (1.5–2), 5.0 (2–3), 3.9 (3–5), 2.3 (5–10), 1.9 (10+), smooth | 4.13, 5.05, 3.75, 2.35, 1.93; smooth | not run | PASS | ≤ 0.15 |
| Stage 3's A7 with both modes, cohort figures | report next to mine | not run (needs MATLAB); this code's Kaplan–Meier cohort medians are below | not run | **not run** | – |

Cohort medians from this code, with the Kaplan–Meier median life in cycles for cohorts born in cycles 0–2 / 2–6 / 6–12 / 12–24 / 24–40:
- fresh kick: 3.95 / 2.75 / 1.85 / 1.70 / 1.35;
- repeated kick: 4.75 / 3.15 / 3.20 / 2.50 / 2.50.

`paper3.m` also builds Stage 3's own `kd3_a7_table` for every run (field `a7` of `T5.mat`), so the MATLAB run will give A7's table next to these.

**Count:** 49 rows over section 1 and this section (10 checks, 7 T1, 8 T2, 6 T3, 8 T4, 10 T5). 37 PASS, 11 FAIL, 1 not run.
- The 11 failures: section-2 checks 1b, 1d and 3 (round-off); T1 rotation and unpredicted regions; T2 at lc = 0.1; T3's two fresh-kick parcels; T4's fit at strength 1 with 1/SE² weights; T5's two seed-0 censuses and the totals.
- Each row counts once. T4's equal-weight fit is a separate row (PASS) next to the 1/SE² row (FAIL), so the count does not hide the failure.

## 3. Figures

All are in `figures/` (PNG 200 dpi + PDF), with their numbers in `data/csv/<name>.csv`. Mode colours are the same throughout: fresh kick (annealed) blue, repeated kick (quenched) orange, sine kick (cosine) green, extra series purple. `figures/ALL_FIGURES.png` is the contact sheet.

### T1

**P3_1a: Seed 0: the kick crosses zero going down at 4 stable points, x* ≈ 405, 879, 1241, 1759 px.**
- What: the repeated kick dp(x) of seed 0, with its stable points (filled) and unstable points (open).
- Read: a stable point is where dp falls through zero with −4 < Tau·slope < 0; those four x* are what T1 predicts islands at.

**P3_1b: Seed 0: island material (10.4% of the frame) surrounds all 4 predicted stable points.**
- What: the frame by start position, orange where stretch grew less than 20× from cycle 200 to 400, with + at the predicted points on y = 960.
- Read: every + sits inside an orange island. The × marks (unstable points) sit between them.

**P3_1c: Seed 0: 69% of the low-stretch band material sits in island x-ranges covering 54% of x.**
- What: where the three bands' S ≤ 2 material sits in x, cycle by cycle (log colour), with the predicted x* dashed and the island x-ranges as orange bars.
- Read: bright streaks line up under the bars. Over 20 seeds the share in the ranges is 51%–92% (median 77%), against 18%–54% of x covered (median 35%).

**P3_1d: Island material within 30 px of every predicted stable point: 90 of 90 (20 seeds).**
- What: stable points per seed (grey), how many have island material within 30 px (orange), and how many have S ≤ 2 material within 60 px at cycle 60 (purple dots).
- Read: the bars fill the grey completely in every seed. Section 5.2 shows the finer version: every stable point has island material within 1.35 px.

**P3_1e: 242 island regions cross y = 960 away from any predicted point; they hold 0.9% of the island area.**
- What: each such region's area against its distance to the nearest predicted stable point, with the median predicted island as a dashed line.
- Read: nearly all lie far below the dashed line (median 12 px² against 10⁴–10⁵). 9 are 400 px² or larger; these are the claim's failure (section 5.2).

### T2

**P3_2a: Stable points per frame follow the prediction from the kick alone at all 11 strengths (largest gap 0.8 SE).**
- What: measured stable points per frame against kick strength (±2 SE), the prediction (dashed) and all downhill crossings (dotted).
- Read: the points ride the dashed curve. It is flat at 4.72 until Tau·slope starts to exceed 4 (strength ≈ 4), then falls.

**P3_2b: Island area falls with kick strength: 19.7% → 7.8% → 0.6% of the frame at strength 0.5, 1, 8 (100→200 test).**
- What: island share against strength for the 100→200 and 200→400 tests, on log–log axes (±2 SE).
- Read: both tests fall together, by about 30× from strength 0.5 to 8.

**P3_2c: Stable points scale as 1/lc at lc = 0.025 and 0.05 but fall short at 0.1: 2.35 vs 2.48 predicted (−3.4 SE).**
- What: stable points per frame against correlation length at a fixed a_rms, with the 2000-seed check and a Gaussian kick of the same spectrum (open purple).
- Read: at lc = 0.1 the script's kick (orange) lies below the line and the Gaussian kick does not. The shortfall belongs to the kick, not to the prediction (section 5.3).

### T3

**P3_3a: Low-stretch share: the fresh kick falls as e^(−0.109 × cycle); the repeated kick still has 0.29% at cycle 200.**
- What: P(S ≤ 2) against cycle for the three kicks, on a log axis.
- Read: the fresh kick is a straight line on a log axis (exponential). The repeated and sine kicks bend over into slow tails.

**P3_3b: Repeated kick: the low-stretch share falls as cycle^(−0.70) from cycle 100 to 1000 (0.096% at 1000).**
- What: the same on log–log axes, with the fitted power law.
- Read: a straight line on log–log axes is a power law. The sine kick runs parallel with exponent −0.79.

**P3_3c: Island material stays as the window moves later: 7.8%, 5.9%, 5.2% of the frame (repeated kick).**
- What: island share for three doubling windows and for the 200→400 window at cuts of 5×, 20× and 100× (±2 SE), repeated kick against sine kick.
- Read: the repeated kick keeps 5%–8% whatever the window or cut. The sine kick is 90%–98% islands.

**P3_3d: One S ≤ 2 snapshot sees a shrinking part of the islands: 25% of island material at cycle 20, 3.0% at 400 (repeated kick).**
- What: solid lines are the share of island material that has S ≤ 2 at a snapshot. Dashed lines are the share of S ≤ 2 tracers that are island material.
- Read: S ≤ 2 picks almost only island material after cycle 60 (87%–100%), but it sees a falling fraction of it. The 100% at 400 holds by construction (section 4.1).

**P3_3e: A one-cycle snapshot misses 20%–57% of the tracers that are S ≤ 2 within two cycles of it.**
- What: for tracers that are S ≤ 2 at some cycle in N−2 … N+2, the share with S > 2 at cycle N itself.
- Read: S oscillates. A single snapshot drops about half of the low-stretch tracers of the fresh and repeated kicks.

**P3_3f: S ≤ 2 rarely lasts: of the tracers with S ≤ 2 at cycle 20, 17.2% (repeated) and 0.73% (fresh) stay ≤ 2 for 10 cycles.**
- What: the share still S ≤ 2 at every one of the next 1, 3, 5 and 10 cycles.
- Read: the gap between orange and blue at 10 cycles (24×) is the islands. The sine kick keeps 56%.

**P3_3g: The cutoff moves the levels, not the picture: S ≤ 1.5 / 2 / 3 see 1.2% / 3.0% / 6.1% of island material at cycle 400.**
- What: the diagnostics of 3d–3f at three cutoffs.
- Read: every bar keeps its order across cutoffs, so none of the T3 conclusions depends on the choice of 2.

### T4

**P3_4a: Island area falls about e^(−0.6 M): 6.31% of the frame at M = 1, 0.0065% at M = 12 (kick strength 1).**
- What: island share against M at strengths 1 and 2 (±2 SE; points within 2 SE of zero not drawn), with both fits, by 1/SE² weights and by equal weights.
- Read: both strengths are straight lines on the log axis. The two fits differ by 10% in rate at strength 1 (section 5.4).

**P3_4b: Island maps thin out as the kick repeats less often: 10%, 1.9%, 0.57%, 0.039% of the frame at M = 1, 2, 4, 8 (seed 0).**
- What: four island maps of seed 0, by start position.
- Read: the islands shrink and vanish rather than move. By M = 8 a few specks remain (5 regions ≥ 64 px², the largest 516 px²).

**P3_4c: Fewer islands, and smaller: from M = 1 to 8 the count falls 22× and the mean size 8× (strength 1).**
- What: the number of island regions (≥ 4 cells) and their mean area, relative to M = 1, with the total share for comparison.
- Read: the total falls as count × size. Both shrink, the count a little faster.

**P3_4d: A product of M random steps is stable 50% of the time at M = 5 and 12% at M = 16 (strength 1).**
- What: the chance that the product of M random one-cycle matrices has |trace| < 2.
- Read: this chance falls far more slowly than the island share (0.12 against 1e-5 at M = 16). A stable product is needed for an island but is far from enough.

### T5

**P3_5a: Within each birth window, more-stretched branches die sooner in the repeated kick: pooled correlation −0.22.**
- What: the Spearman correlation of lifetime with stretch at birth inside each birth-cycle window (±2 SE by the Fisher transform), for both kicks.
- Read: orange sits below zero in every window after cycle 3. Blue is near zero (pooled −0.11), so in the fresh kick stretch adds little once birth time is fixed.

**P3_5b: Repeated kick: stretch at birth, not birth time, sets lifetime (−0.28 vs −0.02 per standard deviation).**
- What: the two coefficients of ln(lifetime) ~ birth cycle + ln S at birth, standardised, with 95% ranges from 2000 resamples of the seeds.
- Read: in the repeated kick only stretch is away from zero. In the fresh kick the two predictors correlate +0.94, so their split is not meaningful.

**P3_5c: No step at S = 2: median branch lifetime falls smoothly with stretch at birth (repeated kick, born after cycle 5).**
- What: median lifetime by S at birth for branches born before and after cycle 5, both kicks.
- Read: nothing changes at the dotted S = 2 line. The repeated kick's branches live about twice as long as the fresh kick's at the same S.

**P3_5d: 73% of long-lived branches (≥ 10 cycles) sit in island x-ranges that cover 36% of x (repeated kick).**
- What: the share of branches whose mean x lies inside T1's island x-ranges: long-lived, all, and the share of x those ranges cover.
- Read: long-lived branches are twice as likely as chance to sit on a predicted channel. All branches (43%) are only slightly above chance.

### T6

**P3_6a: Wave in the repeated kick: 74% of |ψ|² inside island x-ranges that cover 54% of x (seed 0, ħ = 20).**
- What: |ψ|² of a plane wave against x and cycle (log colour, 1 = uniform), with the island x-ranges (orange bars) and the predicted points (dashed).
- Read: the wave piles up in vertical bands under the bars. Over seeds 0–4: 63% inside against 41% cover.

**P3_6b: Wave in the fresh kick: 54% of |ψ|² inside island x-ranges that cover 54% of x (seed 0, ħ = 20).**
- What: the same with the fresh kick and the same colour scale.
- Read: no bands. The share inside equals the cover, so there are no channels.

**P3_6c: Wave packets stay in their islands as rays do (largest gap 7 points): median kept 100% (wave), 100% (rays), 88 packets, down to island area / 2πħ = 1.2.**
- What: the share of a Gaussian packet's |ψ|² left in its island's x-range after 200 cycles, against island area / 2πħ, with rays from the same start (×).
- Read: wave and rays sit on top of each other at every island size. The 4 packets below 10 are one island (seed 3, x = 864 px), where rays lose as much as the wave.

**P3_6d: The plane wave keeps the rays' share in the islands: rays 74%, wave 74% at every ħ from 10 to 80 (repeated kick, seed 0).**
- What: the share inside the island x-ranges against cycle for the wave at four ħ and for rays.
- Read: the five curves follow each other cycle by cycle, oscillations included. Here waves add nothing that rays miss.

**P3_6e: Wave channels fade as the kick repeats less often: 63% inside at M = 1, 41% at M = 8, cover 41% (ħ = 20).**
- What: the plane wave's share inside the M = 1 island x-ranges for M = 1, 2, 4, 8 and the fresh kick (±2 SE over 5 seeds).
- Read: the excess over cover halves with each doubling of M and is gone by M = 8, as the ray islands in T4.

### T7

**P3_7a: The fall rate r grows with the stretching rate λ: r ≈ 4.5 λ over kick strengths 0.5–3 and lc = 0.025–0.1.**
- What: r (from share = A·e^(−rM)) against λ for six kick strengths and two other correlation lengths, with 95% ranges and the line r = 4.5λ.
- Read: the points lie on one line through zero. The two lc points (purple) sit on top of the strength-1 point, because they have the same a_rms and the same λ.

**P3_7b: r/λ runs from 4.2 to 4.9 across kick strengths: constant within ±15% of its mean 4.5.**
- What: r/λ against a_rms, with the ±15% band around the mean.
- Read: every point is inside the band and every 95% range overlaps the mean.

## 4. New results

### 4.1 T3 (c)–(f): what a single S ≤ 2 snapshot sees

- **(c) The islands are stable in time and cut.**
  - Repeated kick: 7.76 / 5.89 / 5.16% of the frame over 100→200, 250→500 and 500→1000.
  - 200→400 at cuts 5× / 20× / 100×: 5.39 / 6.17 / 6.81%.
  - The sine kick is 90%–98% island.
- **(d) S ≤ 2 finds islands but sees less and less of them.** Repeated kick, cutoff 2:
  - share of island material with S ≤ 2 at a snapshot: 24.7% at cycle 20, 10.6% at 60, 8.0% at 100, 4.6% at 200, 3.0% at 400, 1.6% at 1000;
  - share of S ≤ 2 tracers that are island material: 52% at 20, 87% at 60, 94% at 100, 96% at 200, 100% at 400, 100% at 1000.
  - The 100% at 400 is forced: S ≥ 1 means ln S(400) − ln S(200) ≤ ln 2 < ln 20 for any tracer with S(400) ≤ 2. The 100% at 1000 is a finding.
- **(e) A one-cycle snapshot misses about half.** Of the tracers that are S ≤ 2 somewhere in cycles N−2 … N+2, the snapshot at N misses:
  - repeated kick: 57% (N = 5), 46% (20), 40% (40);
  - fresh kick: 55%–57% at every N;
  - sine kick: 20%–45%.
- **(f) Persistence separates the kicks.** Of the tracers with S ≤ 2 at cycle 20, the share that stays S ≤ 2 for the next 10 cycles:
  - repeated kick: 17.2%;
  - fresh kick: 0.73%;
  - sine kick: 56%.
- **Cutoffs.** At cycle 400, S ≤ 1.5 / 2 / 3 see 1.2 / 3.0 / 6.1% of island material.

What this means: S ≤ 2 at one moment is a poor island detector after the first few tens of cycles. It is nearly always right about what it flags but finds only a few per cent of the island material. The doubling-window test (ln S(2N) − ln S(N) < ln 20) is the one to use.

### 4.2 T6: do waves follow the predicted channels?

Split-step Fourier on the same kicks as the rays: 61,440 points (dx = 1/32 px), ħ = 10, 20, 40, 80, 200 cycles, seeds 0–4.

- **Checks.**
  - The phase Φ is periodic: its linear part is 1.3e-11.
  - Without the absorber, the norm is kept to 2.8e-14 over 200 cycles.
  - From x0 = 612 px, the gap between the wave packet's centre and the ray cloud's grows over 10 cycles to 0.75 px (ħ = 10) and 0.46 px (ħ = 80) under the repeated kick. It stays below 0.18 px under the fresh kick.
- **(a) Plane wave.** Mean over seeds 0–4, cycles 50–200:

  | | repeated kick: inside | fresh kick: inside | cover |
  |---|---|---|---|
  | wave, ħ = 10 | 63.6% | 40.9% | 40.9% |
  | wave, ħ = 20 | 63.5% | 40.9% | 40.9% |
  | wave, ħ = 40 | 63.4% | 41.0% | 40.9% |
  | wave, ħ = 80 | 63.4% | 40.9% | 40.9% |
  | rays | 63.5% | 40.9% | 40.9% |

  The wave reproduces the rays' channel share to 0.1 points at every ħ. Under the fresh kick both equal the cover: no channels.
- **(b) Packets on all 22 stable points of seeds 0–4, at each of the 4 ħ (88 packets).**
  - Their islands are 588 to 124,988 px² (median 33,648 px²).
  - Median kept: 100% for wave and for rays. The largest wave–ray gap is 6.5 points.
  - The smallest island in units of 2πħ (seed 3, x = 864 px; area / 2πħ = 9.4, 4.7, 2.3, 1.2) keeps 68%–76% (wave) against 73%–75% (rays).
  - A packet on an unstable point (seed 0, x = 238 px) keeps 15% (wave) and 14% (rays) in ±30 px.
- **(c) By M at ħ = 20.** 63.5% / 51.0% / 43.8% / 41.2% / 40.9% inside for M = 1 / 2 / 4 / 8 / fresh kick, against 40.9% cover. The same at every ħ to 0.4 points.
- **Absorber.** The cos² momentum absorber (|p| > 0.9 p_max, p_max ≈ 100ħ) removes:
  - repeated kick: 0.7% of the norm at ħ = 10 and < 1e-5 at ħ ≥ 20;
  - fresh kick: 31% at ħ = 10, 1% at ħ = 20, nothing at ħ ≥ 40. The fresh kick's random walk in momentum reaches p_max at small ħ.

  Shares are of the remaining norm, and the fresh-kick shares equal the cover at every ħ, so the loss does not bias them.

**What T6 shows and what it does not.** Waves follow the predicted channels as rays do, and the channels fade with M exactly as the ray islands do. But every island tested except one is large in units of 2πħ, and on that one the rays lose as much as the wave. So the test confirms that the ray channels carry over to waves. It does not reach the regime where wave effects (tunnelling out, or localisation in the fresh kick) would show. That regime needs island area / 2πħ ≲ 1.
- Only one island (588 px²) gets there at moderate ħ: about ħ = 100.
- The next smallest (5,600 px²) needs ħ ≈ 900.
- The median island (33,648 px²) needs ħ ≈ 5,000.

Reaching it for typical islands needs ħ in the thousands, or a kick whose islands are smaller (stronger kick, larger M). I have not run ħ above 80.

### 4.3 T7: the fall rate against the stretching rate

- **The fits.** r comes from share = A·e^(−rM) over M = 1–10 (strict test, weights 1/SE², 10 seeds per run). λ is the fresh kick's median ln S / 400.

  | kick strength | lc | λ | r [95% range] | r/λ [95% range] | r/λ, equal weights |
  |---|---|---|---|---|---|
  | 0.5 | 0.05 | 0.0967 | 0.425 [0.397, 0.450] | 4.39 [4.10, 4.65] | 4.34 |
  | 0.75 | 0.05 | 0.1270 | 0.540 [0.506, 0.586] | 4.25 [3.98, 4.62] | 4.18 |
  | 1 | 0.05 | 0.1549 | 0.652 [0.593, 0.711] | 4.21 [3.83, 4.59] | 4.11 |
  | 1.5 | 0.05 | 0.2068 | 0.978 [0.856, 1.053] | 4.73 [4.14, 5.09] | 4.60 |
  | 2 | 0.05 | 0.2559 | 1.245 [1.099, 1.463] | 4.86 [4.29, 5.72] | 4.48 |
  | 3 | 0.05 | 0.3488 | 1.575 [1.378, 2.239] | 4.51 [3.95, 6.42] | 4.51 |
  | 1 | 0.025 | 0.1551 | 0.652 [0.614, 0.690] | 4.20 [3.97, 4.45] | 3.86 |
  | 1 | 0.1 | 0.1547 | 0.648 [0.585, 0.715] | 4.19 [3.78, 4.63] | 4.08 |

- **The fall rate is set by the stretching rate.** Over the six strengths, r/λ = 4.50 ± 8% (equal weights: 4.37 ± 6%). The least-squares line through zero is r = 4.53λ.
- **Correlation length does not matter at fixed a_rms.** At a_rms = 0.37, lc = 0.025 and 0.1 give the same λ and the same r as lc = 0.05 to within their ranges.
- **Summary.** Islands of an M-periodic medium survive in proportion e^(−4.5 λM). The medium must repeat within about 1/λ cycles (the stretching time) for islands to hold more than a few per cent of the frame.
- **A weak rise with strength.** The ratio drifts up with strength, 4.2 → 4.9 from strength 1 to 2. All its 95% ranges overlap the mean, so it is not established; 20 seeds per run would settle it.
- **The strong kicks rest on few points.** The fit uses only M values whose share is above 3 SE. At strength 3 that leaves M = 1 and 2: M = 3 and 4 are at 2.8 SE. At strength 2 it leaves M = 1–5. Moving the cut changes those fits (r/λ by strength 0.5 / 0.75 / 1 / 1.5 / 2 / 3):

  | cut | r/λ | mean | largest deviation |
  |---|---|---|---|
  | 2.5 SE | 4.39 / 4.25 / 4.21 / 4.50 / 4.86 / 5.18 | 4.57 | 13.5% |
  | 3 SE (the prompt's rule, used throughout) | 4.39 / 4.25 / 4.21 / 4.73 / 4.86 / 4.51 | 4.49 | 8.2% |
  | 3.5 SE | 4.39 / 4.25 / 4.21 / 4.73 / 5.23 / 4.51 | 4.55 | 14.9% |

  The claim "constant within ±15%" passes at all three cuts, but only narrowly at 2.5 and 3.5 SE. At those cuts the rise with strength is plainer: from 4.2 at strength 1 to 5.2 at strength 3 (cut 2.5 SE) or at strength 2 (cut 3.5 SE). Strengths 0.5–1 do not move at all. This was a check of robustness; the reported numbers stay at the prompt's 3 SE.

## 5. Failures and surprises: what was checked

### 5.1 Section 2: kicks and det M (1b, 1d, 3)

Python and the script's own `s2_kicks` (run in Octave with MATLAB's stream) differ by 6e-6 px. Two checks pin this on the filter:
- Swapping in Octave's `cf_x` brings the kicks to 3e-13 px.
- `cf_x` itself differs by 1.5e-7, entirely in the bins where |fft(c)| is round-off (1e-16 → sqrt → 1e-8).

det M − 1 reaches 3.8e-6 only for tracers with S > 4000, and every case is within 30·eps·|M|² (check 3b). The map is exactly area-preserving; this is floating-point.

### 5.2 T1: rotation, unpredicted regions, and how sharp "found" is

- **Rotation.** The expected 0.06–0.10 (sway 10–17 cycles) is exactly seed 0's: 0.059, 0.074, 0.098, 0.099 per cycle, sway 10.1–16.8 cycles. Over 20 seeds the 90 stable points give 0.035–0.183, with quartiles 0.084 / 0.105 / 0.129.
  - The measured sway of band material about each x* (periodogram over cycles 5–60) follows 1/rotation with a median relative difference of 16%.
  - The claim fails as a range for the model, not as a fact about seed 0.
- **Unpredicted regions.** I placed island parcels where they are at cycle 400 (2-px cells, 8-connected, periodic in x). A region counts as predicted if it holds a stable point or surrounds one; one ring-shaped region of 124,076 px² surrounds its point.
  - 242 regions cross y = 960 without one: 39,768 px² in all, 0.87% of the 4.55 million px² of island material. Their median is 12 px².
  - Regions holding a predicted point hold 82.1% of the island area. The rest lie off the row y = 960 (islands near y ≈ 0 / 1920 and higher-order islands).
  - Nine regions are ≥ 400 px²; the largest is 10,612 px² (seed 19, x ≈ 1401), then 6,588 (seed 3, x ≈ 792) and 6,416 (seed 10, x ≈ 1390). Most lie 50–400 px from the nearest stable point.
  - In the launch picture (by start position) the count is 183. So "none" fails, but the unpredicted material is small.
- **"Found within 30 px" is loose.** The same 30-px test also finds island material near 68 of the 90 unstable points. By distance the separation is sharp:
  - every stable point has island material within 1.35 px (median 0.68 px);
  - only 1 of 90 unstable points has any within 2 px (median 11 px).

  So 90 of 90 holds at any radius ≥ 1.4 px, and the claim stands. The 30-px radius alone would not show it.

### 5.3 T2 at lc = 0.1: the kick, not the prediction

At lc = 0.1, 200 seeds give 2.355 ± 0.037 stable points against 2.483 predicted (z = −3.4). With 2000 seeds:

| lc | prediction | script kick (z) | Gaussian kick, same spectrum (z) |
|---|---|---|---|
| 0.025 | 9.214 | 9.200 ± 0.028 (−0.5) | 9.181 ± 0.036 (−0.9) |
| 0.05 | 4.718 | 4.695 ± 0.019 (−1.2) | 4.683 ± 0.025 (−1.4) |
| 0.1 | 2.483 | 2.412 ± 0.012 (**−5.9**) | 2.464 ± 0.017 (−1.1) |

The prediction assumes a Gaussian kick. The script's `randpot1d_four` gives every Fourier mode a fixed amplitude and a random phase. At lc = 0.1 only about 5 modes carry the slope: the participation number of the slope spectrum, (Σw)²/Σw² with w = k²·|amplitude|² over positive k, is 5.3. That is 10.6 at lc = 0.05 and 21.3 at 0.025. Five random phases are too few for the slope statistics to be Gaussian. The Octave run of `paper3.m`'s own diagnostic, on the same 200 seeds, reproduces this: 2.355 ± 0.037 (z = −3.4) for the script kick and z = +0.4 for the Gaussian kick. So the claim fails because the model's kick is not the Gaussian the formula assumes. It is not an error in the count.

### 5.4 T4: which fit

The shares themselves match the table at every M. The rate depends on how the fit weights the points:
- With 1/SE² weights on ln(share), the precise small-M points dominate: r = 0.663 (strength 1) and 1.245 (strength 2).
- With equal weights, the tail counts as much: r = 0.602 and 1.147, which is exactly the earlier 0.60 and 1.15.

The earlier analysis evidently used equal weights; its r/λ (3.9 / 4.5) is also my equal-weight value (3.89 / 4.48). I keep 1/SE² as my primary because it is the standard fit for points of unequal precision. Under it the 10% rule fails at strength 1 (+10.5%). Both fits are in every summary and on P3_4a. T7's conclusion (r/λ constant) holds under either.

### 5.5 T3: two "island" parcels under the fresh kick (found in the T4 runs)

The strict test flags 1 parcel in seed 2 and 1 in seed 18, out of 4.6 million parcels at strength 1; none at strength 2. Their ln S histories (every 20 cycles):
- seed 2: 0, 2.0, 5.1, … 27.4, 30.6, then 29.8, 29.6, 31.0, 31.2, 31.1, 33.0, 32.8, 32.6, 30.2, 30.2;
- seed 18: …, 30.7, 34.4, then 33.3, 34.0, 35.5, 37.3, 39.5, 36.5, 35.4, 32.8, 34.2, 36.3.

Both stretched normally to ln S ≈ 30 by cycle 200 and then stalled. Their growth over 200→400 (−0.44 and 1.87) is 5.4σ and 5.0σ below the mean (30.9 ± 5.8). They are not islands, and not round-off either: renormalisation starts at ln S > 345. The island test has a false-positive rate of about 1 in 2 million under the fresh kick.

### 5.6 T5: counts and census

All correlation and regression claims hold, but the branch counts are 7%–8% low and the seed-0 census misses by 1 and 3. I checked the census against four changes of sampling (seed 0, red band):

| variant | fresh kick: branches / median | repeated kick: branches / median |
|---|---|---|
| Stage 3 rules (this run: dy = 2, life = last − first moment) | 28 / 2.22 | 22 / 4.30 |
| life counted inclusive of both ends | 28 / 2.27 | 23 / 4.2 |
| 4-connected, no seam join | 25 / 2.1 | 23 / 4.3 |
| band points every 1 px in y (dy = 1) | 30 / 1.80 | 25 / 4.05 |
| dy = 1 and inclusive life | 31 | 26 |

No variant gives both 29 and 25. The census moves by ±2–3 branches with the point spacing in y alone, so the earlier counts are within the method's own sampling noise, and the totals likely carry the same dependence. Without `paper3_code.zip` I cannot say which settings the earlier run used. Every T5 conclusion holds in every variant.

Two more checks:
- **Stage 3's A7 stretch at birth** (the median ln S of the exact centre line's caustic records within 0.25 cycles of birth) is a much weaker predictor. In the repeated kick, life vs ln S correlates −0.02 (n = 446). The exact line exhausts its 8e6-piece budget at cycles 30–33 (fresh kick) and 33–40 (repeated kick), so branches born later have no A7 value.
- **Long-lived branches sit on the channels.** In the repeated kick, 73% of the 73 branches living ≥ 10 cycles lie in T1's island x-ranges, against 43% of all branches and 36% of x.

### 5.7 T5: Stage 3's A7 not run

The prompt asks for Stage 3's A7 run with `S3.MODES = {'annealed','quenched'}` and its cohort figures next to mine. That needs MATLAB and was not run. `paper3.m` calls Stage 3's own `kd3_a7_table` on every T5 run (field `a7`), so the MATLAB run gives A7's numbers for direct comparison. The Python cohort medians are in section 2, after the T5 table.

### 5.8 A bug in Stage 3's `kd3_find_branches`

`kick_drift_stage3.m`, line 8343: `E{t} = [ia(i), ib(j)];` throws an error when moment t has exactly one run and moment t + 1 has two or more touching it.
- **Why.** `find` on a one-row matrix returns row vectors. Then `ia(i)` (ia a scalar) is a row and `ib(j)` (ib a column) is a column, and the two cannot be joined side by side. MATLAB and Octave index the same way here.
- **How it was found.** The Octave smoke test hit it in `paper3.m`'s own labelling, which used the same construction.
- **It happens on real data.** I ran Stage 3's original function, unchanged, on the 12 band maps of the T5 check run (2 kicks × 2 seeds × 3 bands, 20 cycles). It ran on 11 and stopped on 1: repeated kick, seed 1, band 3, with "horizontal dimensions mismatch (1x2 vs 2x1)". On the other 11 its branches equal the fixed copy's. This was in Octave; the indexing rule behind it is MATLAB's too.
- **Scope.** Every Stage 3 branch table goes through `kd3_find_branches` (via `kd3_branch_struct`):
  - `br.band`, `br.line`, `br.full` and `br.rows` (lines 8293–8303);
  - A7's exact-line branches (line 11838).

  So any Stage 3 run that builds branch tables can stop on it, not only A7–A9. The chance grows with the number of maps. The T5 full run alone has 60 band maps (10 seeds × 3 bands × 2 kicks) of 40 cycles each. If the rate of 1 in 12 holds, a run of 60 maps hits the bug with probability 1 − (11/12)⁶⁰ ≈ 99.5%. That rate comes from 12 maps, so it is rough.
- **Fix.** `[ia(i(:)), ib(j(:))]`, in `paper3.m` (marked `PAPER 3 FIX`) and, at the user's request after this report was first written, in `kick_drift_stage3.m` line 8343. It is the only change to that file.
  - The edited Stage 3 function runs on all 12 maps, including the one that stopped. Its labels and branch times equal the Paper 3 copy's on every map.
  - The fix changes nothing where the old line worked: if both sides were already columns, or both 1 × 1, the two forms give the same matrix, and with no touching runs both add no rows. So every Stage 3 run that finished before the fix stands as it was.

### 5.9 Missing reference code

`paper3_code.zip` was searched for in the whole project and is not there. `reference/` is empty. Every disagreement above was traced from the definitions in the prompt and in `kick_drift_stage3.m`.

## 6. Run times

Python, 4 worker processes on 4 cores, in minutes:

| test | check run | full run |
|---|---|---|
| section-2 checks | – | 0.01 |
| T1 | 0.11 | 2.47 |
| T2 / T2 diagnostic | 0.07 | 1.22 / 0.03 |
| T3 | 0.16 | 1.39 |
| T4 | 0.22 | 6.10 |
| T7 | 0.32 | 13.01 |
| T5 | not recorded | 4.11 |
| T6 | 0.18 | 4.83 |
| figures (30 + contact sheet) | – | 0.5 |

MATLAB: not run, so no times.

**Octave 8.4 smoke test of `paper3.m`'s check run** (one core, no parfor). This was not a MATLAB run. MATLAB's own `rand` stream was replayed from numpy, with Octave's generator after a stream file ran out.
- Section-2 checks: same verdicts as Python. 1b 5.7e-6 px; 1c 1.7e-13 px; 3 round-off; 3b, 4, 5 PASS.
- T1 (0.6 min): x* to 4e-6 px; island share per seed to 2e-4; same stable counts.
- T2 (0.4 min): stable points and downhill crossings identical on the same 20 seeds. The lc = 0.1 diagnostic is reproduced (section 5.3).
- T3 (0.7 min): fresh-kick rate 0.1078 against Python's 0.10777 on the same check run.
- T4 (1.1 min): island shares at M = 1, 2, 4 and the fresh kick equal Python's to 1.2e-4 (strength 1).
  - A first run differed by 0.003 at the fresh kick. The replayed stream had run out at cycle 63 and Octave's own generator took over.
  - With a stream long enough for 100 cycles the gap closed.
- T7 (2.4 min): λ equals Python's to 1.2e-4 in all 8 runs. r agrees to 0.005 in 7 of 8 runs.
  - The exception is strength 3: 1.288 against Python's 1.759.
  - The fit takes only M values whose share is above 3 SE. At M = 4, Octave has 0.00109 ± 0.00036 (3.07 SE), so the point is in. Python has 0.00113 ± 0.00040 (2.79 SE), so it is out.
  - Per-seed shares differ by up to 8e-5. The kicks differ by 6e-6 px (check 1b), and the chaotic motion amplifies that for parcels on the edge of the ln 20 cut.
  - The same edge exists in the full run: at strength 3, M = 3 and 4 sit at 2.8 SE, just outside the fit (section 4.3).
- T7's check-run r/λ is not constant: 0.45–3.66, a FAIL in both Python and Octave. 100 cycles with a 25→50 window is too short for the rate. The check run exists to compare the two codes, not to judge the claim; the 400-cycle Python run judges it (section 4.3).
- T5 (0.7 min): 106 / 73 branches, equal to Python. The seed-0 census (18, median 3.00; 13, median 4.00), the pooled within-window correlations (−0.053 / −0.188) and the long-branch share (91% in ranges covering 54%) are Python's too.
- T6 (0.1 min; the check run is seed 0, ħ = 20 and 80, 60 cycles): plane-wave shares at ħ = 20 / 80 are 0.783 / 0.781 (repeated kick), 0.596 / 0.592 (fresh kick) and 0.584 (cover). Python's check run gives the same to 0.001. The norm without the absorber is kept to 1.3e-15.
- Every figure function ran and wrote its PNG, PDF and CSV. Octave first stopped on T7's figures (`round(x, 2)`); that was fixed and the rerun wrote both.
- **Stage 3's original `kd3_find_branches`** on the 12 band maps of the T5 check run: it stopped with an error on 1 (section 5.8).
