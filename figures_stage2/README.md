# Stage 2: does the past matter, low stretch without the number 2, orientation, cusps

## Run it in MATLAB

`kick_drift_stage2.m` is the full kick-drift script, `Kick-drift LSVD` with every existing number unchanged,
plus a **STAGE 2** block that runs after the main run.

1. Set `KICK_MODE` at the top: `'annealed'`, `'quenched'` or `'cosine'`.
2. Run the script. Run it once per mode. The cross-mode figures use every mode whose `stage2_<mode>.mat`
   is in the same folder, so run annealed and quenched (and cosine) one after the other in the same folder.

Stage-2 settings are `STAGE2.*`, just below the `BANDFIG` settings:

| setting | default | meaning |
|---|---|---|
| `STAGE2.CYCLES` | 30 | stage-2 length; independent of the main run's `cycles` |
| `STAGE2.SEEDS` | 0:4 | seeds analysed; each seed's kicks are re-drawn from MATLAB's own stream |
| `STAGE2.TRACER_STEP` | 4 | tracer grid spacing in px: 230,400 parcels |
| `STAGE2.ENABLE` | true | false skips stage 2 entirely |

Stage 2 only reads the run. It saves the run's random-number state, draws what it needs (each seed's
kicks, the 300 parcels of Part 4A, a few fixed subsamples, the fresh-kick diagnostic), and restores the
state at the end. It checks that the kicks it re-draws for `randomSeed` are bit-identical to this run's
own kicks.

**Cost (estimated).** About 2–3 minutes per seed at 30 cycles, plus the figures, so roughly 15 minutes per
mode for 5 seeds. That is in addition to the main run. The exact centre lines reach about 7 million pieces
at 30 annealed cycles, so allow 2 GB of memory for them.

## Output

All output goes into the folder the run starts in.

* `figures_stage2/<mode>/`: 1A, 1B, 1C (annealed), 2A heat map, 3B, 3D (two pictures).
* `figures_stage2/all_modes/`: 2A decay rate, 2B, 3C, 4A, 4B (i)–(iv) and the worked cusp example.
* `stage2_<mode>.mat`: every number behind the figures, per seed (variable `s2save`), next to
  `full_cycle_data_<mode>.mat`.
* Console output: the PASS/FAIL checks and the run time of every part.

The PNGs already in this folder came from the Python version (`python/kd_stage2*.py`), the first run with
15 cycles and seed 0. The MATLAB port reproduces its numbers; see the checks below.

## Checks, and the two that fail

These checks should PASS:

* kicks re-drawn equal to this run's own;
* stage-2 checkpoint and resume (10 + 5 cycles == 15 straight) bit-identical;
* angles against `svd` (< 1e-8 rad) and the identity for `a` (< 1e-10 relative to S);
* P(S <= s) at cycle 1 identical in annealed and quenched;
* band amounts average to 1.

These two FAIL on seed 0 as specified:

* annealed memory ratio within 1 +- 0.05 (S + orientation): 0.879 at cycle 10;
* re-entry vs orientation near the random-matrix reference: 0.22 vs 0.30 at 45–60 deg, cycle 8.

Both come from the single next kick that every parcel shares, not from memory or a convention error. The
script prints a DIAGNOSTIC line under the checks that repeats both numbers with the next kick averaged over
64 fresh kicks:

* memory ratio: 0.954;
* re-entry: 0.04 0.26 0.34 0.30 0.20 0.12, matching the reference.

One kick alone moves the memory ratio by about +-0.06, which is wider than the +-0.05 the check allows.
The checks are left as specified until you decide how to redefine them.
