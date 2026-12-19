# Circular-orbit distances for every putative-real tracklet

*The write-up of the circular-orbit method, with its equations and every test of it, is `../EXPLAIN.md`
(`results/distances/circle/EXPLAIN.md`, in PR #55).*

A single-night distance for each of the **66,302** putative-real VR tracklets, from the Ivezić et al. (2001)
circular-orbit method. The error is measured on the **29,811** of them matched to mpchecker or synthetic objects.
Nothing is re-measured. The inputs are each result's fitted linear tracklet in the results database and, for the
truth, deep-db's ephemerides.

**Summary:**

- Within 35° of opposition, with an estimate of 1–6 AU, the calibrated distance has a median error of 12–13%, and
  76–78% of tracklets are within 25%. That is **55,613 tracklets (84%)**, 31,508 of them with no
  mpchecker/synthetic match.
- **Elsewhere it is unreliable**: beyond 35°, estimates under 1 AU, and estimates of 6 AU or more. These are
  flagged `poor` (7,180 tracklets). 3,509 tracklets (5%) have no circular solution at all.
- **The main systematic is the population.** mpchecker and synthetic objects with the same estimate have different
  true distances. For the unmatched tracklets, a correction from either population alone gives distances that
  differ by about 20% (see below).
- **Measurement noise doesn't matter.** The tracklet's own rates and the known object's exact rates give the same
  error distribution. The error is the method's: the orbit isn't circular.

## Sample

Authoritative results (one per `dedup` cluster) of band='VR' searches that pass the putative-real cuts of
`crossmatch/classify.py`: sigma_v < 0.00025 deg/day, and a speed strictly inside the search's velocity range.

| group | tracklets | median magnitude | median estimate |
|---|---|---|---|
| mpchecker match (< 2″) | 20,663 | 21.5 | 1.99 AU |
| synthetic match (< 2″) | 9,167 | 23.2 | 3.14 AU |
| submitted (MPC-linked) only | 17,092 | 23.3 | 2.11 AU |
| unmatched | 19,380 | 24.0 | 2.10 AU |

## Method (`circular_distance.py`)

1. **Circular-orbit distance** (Ivezić et al. 2001, App. A–B):
   - The input is the tracklet's position and its rates (vra × cos dec, vdec), evaluated at the mean of the
     search's exposure times inside the tracklet's time span.
   - The method finds every distance at which some radial velocity makes the heliocentric orbit exactly circular.
   - **The observer is CTIO, not Earth's centre.** The tracklet's rates are a straight-line fit to positions seen
     from CTIO. They include Earth's rotation, ~0.4 km/s, which is 10–20% of a main-belt rate at 1–2 AU. So the
     observer's position and velocity are the least-squares line through CTIO's barycentric position at those
     same exposures.
2. **Root choice.** There are usually 2–3 roots.
   - The rule: among roots with inclination < 40°, keep the one whose heliocentric distance is nearest 2.7 AU
     (a main-belt prior).
   - Within 30° of opposition this is the same root as Ivezić et al.'s lowest-inclination rule.
   - At 30–35° it picks the root nearest the truth almost as often as an oracle does. Within 25% of truth:
     mpchecker 35% vs 19% for the lowest-inclination rule; synthetics 42% vs 27% (`root_choice.txt`).
   - Beyond 35° no root lies near the truth, even for the oracle.
   - All roots are kept in the `roots` column.
3. **Debias.** Ivezić et al.'s App. B, R_best = R_app (1.16 − 0.03 R_app), applied for R_app ≤ 5 AU.
4. **Truth** for the matched tracklets:
   - A noise-free 2-body fit (`shortarc.py`, a copy of `../../parallax/shortarc.py` from PR #55, validated there against JPL Horizons) to the object's
     deep-db ephemeris positions at the same exposures, giving the distance at the same mean time.
   - 29,811 of 29,830 matched tracklets have a fit; 4 have rms > 1 mas.
   - For synthetics, the injected RA/Dec are used.
5. **Error model** (`calibrate.py`, `error_model.csv`):
   - The ratio of estimated to true distance, in bins of the observables only: estimated distance × |angle from
     opposition| (0–15, 15–25, 25–35, ≥ 35°). Both populations together.
   - Applied to the catalogue as D_calibrated = D_est / median ratio, with a 16–84% range, where a bin has ≥ 20
     calibration tracklets.
   - Each population's own correction is also given, as `D_calibrated_mpchecker` and `D_calibrated_synthetic`.

## Results (`circular_distance.txt`)

Estimated ÷ true distance, before calibration (Ivezić-debiased):

| | no root | median | 16–84% | median abs. error | within 25% |
|---|---|---|---|---|---|
| mpchecker | 2.8% | +8.9% | −13% to +58% | 17.8% | 60% |
| mpchecker, exact rates | 2.8% | +8.9% | −13% to +58% | 17.8% | 61% |
| synthetic | 15.3% | −7.2% | −31% to +12% | 14.2% | 71% |
| synthetic, exact rates | 15.3% | −7.0% | −31% to +12% | 14.1% | 71% |

**Angle from opposition.** The method holds up to ~25–30°. Median abs. error, mpchecker / synthetic:

| \|φ\| | mpchecker | synthetic |
|---|---|---|
| 0–5° | 12% | 10% |
| 20–25° | 16% | 12.5% |
| 25–30° | 21% | 17.5% |
| 30–35° | 43% | 24% |
| 35–40° | 86% | 42% |

One sixth of the catalogue is at 30–45°: the B1 fields in October 2020, and the B0 fields in September 2021.

**True distance and eccentricity.** Within 1 AU the method fails: mpchecker NEOs come out at +128% (median), and
20% have no root. Beyond 2 AU it is best: the median abs. error is 2–12% for mpchecker and 10–23% for synthetics.
The error grows with eccentricity, from 7% (synthetics) and 13% (mpchecker) at e < 0.1 to 18–28% at e > 0.3.

**Failure modes, all flagged `poor`:**
- A spurious near-Earth root at ~0.18 AU when the true root is missing. This is the cluster at the bottom of
  panel (a).
- A wrong far root of 6–10 AU at large angles from opposition. The true distance is ~4.5× closer.

**Calibrated distance vs truth** (in-sample: the same tracklets built the model):

| quality | catalogue | no match | mpchecker within 25% | median abs. error | synthetic within 25% | median abs. error |
|---|---|---|---|---|---|---|
| good (\|φ\| < 35°, 1 ≤ D_est < 6 AU) | 55,613 | 31,508 | 76% | 13.3% | 78% | 11.9% |
| poor | 7,180 | 3,435 | 50% | 24.8% | 37% | 34.7% |
| no root | 3,509 | 1,529 | | | | |

**The population systematic.** At the same estimate and angle, mpchecker and synthetic objects need different
corrections. For example, at D_est 1.5–2 AU and |φ| < 15°, the median ratio is 1.10 for mpchecker and 0.91 for
synthetics. For the 31.4k unmatched good-quality tracklets, `D_calibrated_mpchecker / D_calibrated_synthetic` has
a median of 0.80 (16–84%: 0.78–0.89). The combined `D_calibrated` lies in between.

Which correction applies to the unmatched objects depends on their true population:
- Their distribution of estimated distance follows mpchecker's and the submitted tracklets', not the synthetics'
  (panel d).
- But they are 2.5 mag fainter than the mpchecker objects.

![circular distance](circular_distance.png)

- (a) Estimate vs truth.
- (b) Error by estimated distance.
- (c) Error by angle from opposition.
- (d) Estimated distance of each catalogue group.

## Files

- `catalog_distance.csv.gz`: every tracklet, with:
  - the result's id, run and number, night and field;
  - sigma_v, speed, magnitude, span;
  - position and rates at `tm` (TAI MJD);
  - φ, β and elongation;
  - all roots and the chosen one, raw and debiased;
  - for matched tracklets, the match and the circular distance from the known object's exact rates.
- `catalog_distance_errors.csv.gz`: per tracklet:
  - `D_calibrated` with its 16–84% range `D_lo`–`D_hi`;
  - the per-population `D_calibrated_mpchecker` and `D_calibrated_synthetic`;
  - `quality` (good / poor / no root).
- `truth.csv`: the truth fit (D, R, a, e, i) for each matched tracklet.
- `error_model.csv`: ratio percentiles per bin, overall and per population.
- `circular_distance.txt`, `root_choice.txt`: printed tables.

## Reproduce

```bash
sbatch circular_distance.sbatch        # about 6 min on 32 CPUs; set PY to use another Python
# or, step by step inside a Slurm job:
python circular_distance.py estimate   # ~2.5 min on 32 CPUs
python circular_distance.py truth      # ~2.5 min on 32 CPUs (deep-db read-only)
python circular_distance.py calibrate > circular_distance.txt
python root_choice.py > root_choice.txt
```

The scripts need numpy, scipy, astropy and matplotlib. `DEEP_DB` sets the deep-db SQLite path, and
`DEEP_ASTEROIDS_DB` the results database (SQLite).
