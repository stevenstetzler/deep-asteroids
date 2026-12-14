# Diurnal parallax curves a night-long asteroid track

Over a DEEP night (3.5–4.5 h) an asteroid's track is measurably **not** a straight line. The main cause is
the reflex of Earth's rotation, i.e. topocentric or diurnal parallax. Its size scales as 1/distance.
This directory fits one night of re-measured centroids with a **short-arc 2-body model seen from CTIO**.
The fit returns the object's distance, so known objects test it against truth:
1. whether the curvature is there;
2. whether we recover the right distance.

| result | object | distance truth | fitted D | fitted − truth |
|---|---|---|---|---|
| `deep-decam-A0b-ccd41-20190402-VR` #24 (the #52 ADES example) | unidentified | none | 1.95 ± 0.30 AU | – |
| `deep-decam-A0c-ccd29-20190403-VR` #11 | 2019 GP3 (mpchecker) | 0.4946 AU (JPL Horizons) | 0.502 ± 0.015 AU | +1.5%, +0.5σ |
| `deep-decam-A1a-ccd20-20210516-VR` #13 | synthetic asteroid 4478565 | 0.870 AU (implied by the injected positions, see below) | 0.858 ± 0.007 AU | −1.4%, −1.7σ |
| `deep-decam-A0b-ccd42-20190402-VR` #0 (snr_3 search) | unidentified, SNR ~15 | none | 1.79 ± 0.26 AU | – |
| `deep-decam-A0b-ccd41-20190402-VR` #49 (snr_3 search) | unidentified, SNR ~7 | none | 1.89 ± 0.45 AU | – |

- **The signal is there in all five.** Holding the distance at 100 AU (no parallax; the other 5
  parameters refitted) worsens χ² by 40, 3,061 and 41,387 for the first three, and by 48 and 17 for the
  two snr_3 results.
- **The distances are right** to 1.5%, within the errors. Errors are scaled by √(χ²/dof) where that
  exceeds 1.

References:
- Heinze & Metchev 2015, AJ 150, 124, "Precise distances for main-belt asteroids in only two nights".
  Its §5.2–5.3 measure this within-night curvature (under 0.1″ rms at 2 AU).
- Fernandes et al. 2026, PSJ 7, 76, "Measuring the distances to asteroids from one observatory in one
  night". It uses the same topocentric signal to get single-night NEO distances.

![2019 GP3: residuals about a straight line and about the 2-body fit, with the Horizons track](deep-decam-A0c-ccd29-20190403-VR_11_line_deviation.png)

![Synthetic 4478565: residuals about a straight line and about the 2-body fit, with the injected track](deep-decam-A1a-ccd20-20210516-VR_13_line_deviation.png)

![The ADES example: residuals about a straight line and about the 2-body fit](deep-decam-A0b-ccd41-20190402-VR_24_line_deviation.png)

![snr_3 search, ccd42 #0 (SNR ~15): residuals about a straight line and about the 2-body fit](deep-decam-A0b-ccd42-20190402-VR_0_line_deviation.png)

![snr_3 search, ccd41 #49 (SNR ~7): residuals about a straight line and about the 2-body fit](deep-decam-A0b-ccd41-20190402-VR_49_line_deviation.png)

How to read the figures:
- **Grey points:** the per-exposure centroids.
- **Black squares:** the 4 per-quarter measurements of #52's scheme B. Each is a weighted line through
  one quarter's exposures, evaluated at the quarter's middle exposure.
- **Top row:** residuals about a straight line through the 4 measurements. The blue curve is the 2-body
  fit and the green dashed curve is the truth ephemeris.
- **Bottom row:** residuals about the 2-body fit.
- **Aligning the truth:** the truth track has its best-fit offset and rate relative to the data removed.
  Only its curvature is compared, since the ephemeris may be offset from the data.

## Data

- **Re-measured centroids** (`<run>_<result>.csv`). PR #52's `results/publishing_uncertainty/remeasure.py`
  re-measures every exposure the result's tracklet touches, with the SdssCentroid columns from #46/#54. It
  keeps the detection nearest the tracklet's prediction, within 1.5″.

  | result | exposures | measured | median SNR | median error (east, north) |
  |---|---|---|---|---|
  | example #24 | 103 | 103 | 11.7 | 0.089″, 0.080″ |
  | 2019 GP3 | 104 | 73 | 71 | 0.038″, 0.036″ |
  | synthetic 4478565 | 89 | 72; 68 unflagged; 1 clipped as an outlier | 1012 | 0.0009″, 0.0008″ |
  | snr_3 ccd42 #0 | 103 | 103 | 14.9 | 0.076″, 0.063″ |
  | snr_3 ccd41 #49 | 103 | 101 | 7.2 | 0.154″, 0.131″ |

  - **The two snr_3 results** come from the `deep_asteroids_snr_3` database (the 3σ search of night
    20190402, #43), so `remeasure.py` was run with `DEEP_ASTEROIDS_DB` pointing there. They are the
    results rendered in `docs/examples/viz/result_20190402_snr_3_ccd42_1` and `..._ccd41_50`; the
    result numbers (0 and 49) were checked against those renders' tracklets. Each is fainter than the
    first three: about mag 23.1 and 23.9.

  - **The 31 missing 2019 GP3 exposures** have no detection within 2″ of the Horizons position; most are
    over 40″ away. The tracklet's prediction is within 0.6″ of Horizons, so this is a detection or
    masking gap, not a matching failure. I didn't investigate it further.
- **Truth** (`*_truth_*.csv`, written by `fetch_truth.py`):
  - **2019 GP3:** JPL Horizons astrometric RA/Dec and observer distance from W84 at every exposure
    mid-time. Requests are sequential, in batches of 50 times, because Horizons caps the list length.
  - **Synthetic 4478565:** the injected RA/Dec from deep-db's `synthetic_object_ephemeris`, matched by
    detector exposure.
- **Choice of objects:**
  - **Mpchecker side:** fast, bright, long-span crossmatched results, with distances checked in Horizons.
    2019 GP3 was the nearest found (0.49 AU, V ≈ 20.9).
  - **Synthetic side:** the nearest bright synthetic with a long span. Its nightly distance is 0.87–0.93 AU
    (whichever truth is used) and its magnitude 18.4.
  - **snr_3 side:** two unidentified results from the deeper search, to test the fit at lower SNR (15 and 7
    per exposure). They have no truth, so they test only whether the curvature is detected and how large
    the error is.

## Method

### Short-arc 2-body model (`shortarc.py`)

- **Coordinates.** Centroids become gnomonic offsets (arcsec) about the track's mean direction, so a
  great circle is a straight line.
  - The earlier version used RA·cos(Dec₀) offsets. Those bend a fast track by up to ~0.1″, which matters
    for 2019 GP3 (0.54°/day).
- **Object.** It moves under the Sun's gravity: X(t) = X₀ + V·Δt + ½a(X₀)·Δt². The change in
  acceleration over a night moves the object by ~50 m and is ignored.
- **Observer.** CTIO's barycentric position, i.e. Earth's orbit plus its rotation, from astropy.
- **Prediction.** The direction X(t) − O(t), projected exactly.
- **Six parameters** at the mean time:
  - RA₀, Dec₀;
  - distance D from CTIO;
  - two angular rates;
  - radial velocity dD/dt.
- **Light-time** is a near-constant delay over a night, so it only re-labels t₀.
- **Fitting.** Weighted least squares from several starting distances.
- **Outliers.** Exposures more than 5× the robust (MAD) scatter from the fit are dropped one at a time.
  This removed only one point: synthetic, at 28.8 robust σ.
- **Errors.** The distance error comes from the fit covariance, multiplied by √(χ²/dof) where that
  exceeds 1. At SNR ≳ 50 a per-exposure systematic floor dominates (χ²/dof ≈ 3).

**Validation on noise-free ephemerides:**
- **Horizons' track for 2019 GP3** at the 104 exposure times gives D = 0.4947 AU, against Horizons'
  0.4946 AU. Residuals are 0.005 mas, at Horizons' output precision.
- **Tracks rebuilt from deep-db's stored synthetic state vectors** (`xv`, see below) recover their
  distances to ≤ 0.0005 AU, with 0.0004 mas residuals.

**The earlier model is biased for nearby objects.** "Straight line + diurnal parallax" had rotation only,
no Earth orbital curvature, no gravity, no perspective (dD/dt) term, and RA·cos(Dec₀) offsets.
- **Its fitted distances:** 1.97 AU (example), 0.554 AU (2019 GP3, +12%), 1.076 AU (synthetic, +24%).
- **What it misses:**
  - Earth's orbital acceleration (~6 mm/s²) curves the track by up to ~0.1″ at 2 AU over half a night.
  - The object's own acceleration and its radial velocity bend the track by comparable amounts for nearby
    objects.

The 2-body model includes all of these.

### Truth for the synthetic: what deep-db stores

deep-db's `synthetic_object_ephemeris` keeps DESTNOSIM's raw columns `RA`, `DEC`, `d`, `r` and `xv`. For
the two synthetics I checked, those columns don't describe the same object:
- **`xv`, `d` and `r` match the stored orbit.** `xv` is a barycentric equatorial state that reproduces the
  stored elements (a, e, i) (checked for 799797). `d` = |xv|, and `r` = |xv − CTIO| to 10⁻⁹ AU.
- **`RA`/`DEC` (the injected positions) are elsewhere.** They lie tens of degrees from where `xv`
  points.
- **The injected positions are still a physical track.** A topocentric 2-body track fits them to
  0.1–0.3 mas, with a different distance:

  | orbit_id | `r` (from `xv`) | distance implied by the injected RA/Dec |
  |---|---|---|
  | 4478565 | 0.929 AU | 0.870 AU |
  | 799797 | 0.946 AU | 1.501 AU |

- **Possible explanation:** the injection rotated each orbit into the field. The inclinations agree
  (15.24° vs 15.40°, 24.03° vs 23.98°), but I couldn't reproduce a and e, so this is unresolved.

The test needs the distance of what was actually injected, so the synthetic's truth is the distance its
injected positions imply under the same validated model (`--truth-distance fit`). `fetch_truth.py` still
writes `r` in the `delta_au` column for reference.

## Results

| | example #24 | 2019 GP3 | synthetic 4478565 | snr_3 ccd42 #0 | snr_3 ccd41 #49 |
|---|---|---|---|---|---|
| span; hour angle | 4.2 h; −1.2 to +3.0 h | 4.2 h; −1.1 to +3.1 h | 3.6 h; +1.1 to +4.8 h | 4.2 h; −1.2 to +3.0 h | 4.2 h; −1.2 to +3.1 h |
| median SNR | 11.7 | 71 | 1012 | 14.9 | 7.2 |
| largest deviation from one straight line (east, north) | 0.14″, 0.10″ | 0.51″, 0.29″ | 0.60″, 0.19″ | 0.10″, 0.13″ | 0.11″, 0.13″ |
| exposures about a straight line, χ²/dof (east, north) | 1.00, 1.06 | 31, 19 | 47,000, 11,000 | 0.87, 1.13 | 0.79, 0.80 |
| exposures about the 2-body fit, χ²/dof | 0.83, 0.80 | 2.97, 2.74 | 3.48, 2.73 | 0.77, 0.61 | 0.73, 0.70 |
| exposures about the aligned truth track, χ²/dof | – | 2.98, 2.77 | 3.24, 2.44 | – | – |
| Δχ², distance held at 100 AU − free | 40 | 3,061 | 41,387 | 48 | 17 |
| fitted D (formal error; scaled error) | 1.949 AU (0.300) | 0.5019 AU (0.0086; 0.0146) | 0.8579 AU (0.0040; 0.0070) | 1.791 AU (0.256) | 1.888 AU (0.454) |
| truth D | – | 0.4946 AU | 0.8699 AU | – | – |
| the 4 measurements about a straight line, χ² (2 dof; east, north) | 7.3, 18.3 | 811, 299 | 2.5×10⁶, 5.6×10⁵ | 5.9, 37.2 | 4.0, 8.7 |
| the 4 measurements about the 2-body fit, joint χ² (2 dof) | 1.6 (p = 0.44) | 51 | 22,800 | 2.2 (p = 0.34) | 1.9 (p = 0.39) |

- **How significant is the parallax?** The Δχ² row holds the distance at 100 AU and refits the other 5
  parameters; √Δχ² is roughly the significance of 1/D > 0. An earlier version of this table instead
  compared with a geocentric observer (no diurnal parallax) with the distance left free. That test is
  unreliable at low SNR: the geocentric fit can fall into a spurious near solution, where the
  object's own perspective acceleration mimics the curvature. For ccd42 #0 it found D = 0.023 AU and
  Δχ² = 5.4, though the parallax is detected at ~7σ. Both numbers are still printed in `*_fit.txt`.
- **The snr_3 results behave like the example.** Both are on the same night and field, with almost the
  same geometry. At SNR 7 (ccd41 #49) the parallax is still a 4σ detection at 1.9 AU, with a 24%
  distance. The exposures scatter about the fit with χ²/dof below 1, so the faint-object centroid errors
  are, if anything, slightly too large.

- **The excess χ² at high SNR is per-exposure noise, not model error.** For 2019 GP3 and the synthetic,
  the data scatter about the truth track exactly as much as about the 2-body fit (χ²/dof ≈ 3).
  - **2019 GP3:** the SdssCentroid errors are about 1.7× too small at SNR ~70. Adding a floor of
    about 0.05″ in quadrature accounts for the excess. The object trails ~2.7″ per 120 s exposure.
  - **Synthetic:** the injected fakes scatter by ~1.5 mas.

  This is the systematic floor #52 already lists as a to-do.
- **The example (unidentified) is consistent with a main-belt object** at D = 1.95 ± 0.30 AU. That is
  essentially the earlier 1.98 AU; at 2 AU the terms the earlier model missed are small compared with
  its error.

## How far out can one night measure a distance? (`reach.py`)

![Single-night distance reach](reach.png)

### Size of the signal

From a site at geocentric latitude φ′ and distance ρ (in Earth radii) from Earth's centre, an object at
distance D, hour angle H and declination δ is displaced by:
- Δ(east) = −(π⊕/D) · ρcosφ′ · sin H
- Δ(north) = −(π⊕/D) · (ρsinφ′ · cos δ − ρcosφ′ · sin δ · cos H)

Here π⊕ = 8.794″ is Earth's radius seen from 1 AU. At CTIO ρcosφ′ = 0.865, so the full daily swing is
**±7.6″/D** (D in AU).

**What survives a straight-line fit.** A line absorbs the offset and the linear part. Expand around the
hour angle at the middle of the night, H₀, for a night spanning ΔH (in radians; 4.2 h = 1.10 rad):
- **Quadratic part:** east ≈ (7.6″/D) · 0.037 ΔH² · |sin H₀|, and north ≈ (7.6″/D) · 0.037 ΔH² ·
  |sin δ cos H₀|.
- **Cubic part:** east ≈ (7.6″/D) · 0.0032 ΔH³ · |cos H₀|. It is smaller.

For the example's night this predicts 0.079″ rms per axis at 1 AU; the measured value is 0.083″. So a
4 h night keeps only ~1% of the ±7.6″ swing as curvature, about 0.1″/D.

### Only the cross-track curvature measures distance

A changing distance makes the object speed up or slow down along its own track (the fit's dD/dt term).
That looks like a quadratic along the direction of motion. So the fit can absorb the along-track part of
the parallax curvature, and **only the cross-track part carries distance information.** The synthetic
night shows this:
- **Its curvature is almost all along-track:** 0.200″ along vs 0.025″ across, at 1 AU.
- **Its usable signal is therefore 6× smaller** than the transit-straddling nights' (0.024″ vs 0.11″),
  even though its total curvature is larger.

### Distance error

The distance model is close to linear in k = 1/D, so the Fisher matrix of the 2-body fit gives:
- σ(1/D) = σ / (S_eff · √N), where σ is the per-exposure error per axis and N the number of exposures;
- σ_D / D = D · σ(1/D);
- at nσ significance, the parallax is detectable out to D_max = S_eff · √N / (n · σ).

S_eff is the rms (at 1 AU) of the curvature left after everything else the fit can absorb is removed.
It is roughly the cross-track curvature. It depends only on the night's geometry: the span, the hour
angles, the declination and the axis of motion. It does not depend on the distance (0.098 → 0.095″ from
0.3 to 3 AU).

**Check against the measured nights.** `reach.py` simulates a night with each one's geometry and recovers
its S_eff:

| night | S_eff from the real fit | S_eff simulated |
|---|---|---|
| example | 0.108″ | 0.108″ |
| 2019 GP3 | 0.115″ | 0.109″ |
| synthetic | 0.024″ | 0.023″ |
| snr_3 ccd42 #0 | 0.084″ | 0.084″ |
| snr_3 ccd41 #49 | 0.108″ | 0.107″ |

### Reach

**Panel (a): distance error vs distance.** The reference night is 4.2 h, N = 100, H₀ = +0.9 h, δ = −12°,
motion axis 160°, like the example. Its S_eff = 0.096″, so σ(1/D) ≈ σ / 0.96″.

| per-exposure error σ | σ(1/D) | 10% distance out to | 3σ detection out to |
|---|---|---|---|
| 0.03″ | 0.031 AU⁻¹ | 3.2 AU | 10.7 AU |
| 0.065″ (SNR ~70 plus the ~0.05″ floor; 2019 GP3's effective error) | 0.068 AU⁻¹ | 1.5 AU | 4.9 AU |
| 0.09″ (SNR ~12, the example) | 0.094 AU⁻¹ | 1.1 AU | 3.6 AU |
| 0.2″ | 0.21 AU⁻¹ | 0.48 AU | 1.6 AU |
| 0.4″ (SNR ~2–3) | 0.42 AU⁻¹ | 0.24 AU | 0.8 AU |

The black points are the five measured results, each on its own night. Each is labelled with the
per-exposure error its measured σ_D implies.

**Panel (b): geometry.** The map shows S_eff against H₀ and the axis of motion, for a 4.2 h night at
δ = −12°.
- **Transit-centred nights do moderately well** for any axis of motion (0.04–0.09″).
- **Nights well before or after transit** do best for motion with a north–south component (up to
  ~0.3″) and worst for nearly east–west motion (~0.05″).
- **The synthetic's night** (+1 to +5 h, motion axis 27°) sits in that low band.

**Panel (c): night length** (median over axes of motion, centred on transit).
- **S_eff grows roughly as span² to span³.** For δ = −15° it is 0.069″ at 4 h and 0.32″ at 8 h.
- **Southern fields do better at transit,** because the north curvature scales with sin δ: at 4 h,
  0.034″ at δ = 0° vs 0.124″ at δ = −30°.

### What this means

- **Bright main-belt objects:** a single DEEP night gives ~10–15% distances out to ~1.5–2 AU. Beyond
  that the result is a detection of finite distance rather than a measurement. The ~0.05″ systematic
  floor sets this limit, not photon noise.
- **Fainter objects follow the formula.** ccd41 #49 (SNR 7, σ_eff 0.14″) lands on its predicted error:
  24% at 1.9 AU.
- **SNR 2–3 per exposure (σ ≈ 0.3–0.5″):** the parallax is detectable only within ~1 AU, and a 10%
  distance only within ~0.25 AU. Single-night distances for the faint search are therefore an NEO tool.
  Stacking can't help, since √N is already in the formula.
- **Geometry matters as much as SNR.** A night that straddles transit, or an object whose motion crosses
  the parallax curvature, is worth several times more than an unlucky one.

## Comparison with the circular-orbit method (Ivezić et al. 2001) (`circular_orbit.py`)

SDSS saw each object for only ~5 minutes, which is far too short for parallax. Ivezić et al. (2001, AJ 122,
2749, App. A–B, after Jedicke 1996) instead get a distance by assuming the orbit is circular.

### Method

From the position and angular rates alone, find the distance Δ along the line of sight at which some
radial velocity dΔ/dt makes the heliocentric velocity exactly circular: v ⊥ r and |v|² = GM☉/R.
- **Implementation:** that gives 2 equations in (Δ, dΔ/dt). It is the exact-geometry form of the paper's
  4-equation system in (R, i, Ω, dΔ/dt), which the paper solves iteratively; i and Ω follow from r × v.
  - **Inputs:** the position and rates at t₀ from our night fit. They are relative to CTIO's own velocity,
    i.e. corrected for Earth's rotation, as in the paper.
  - **Root choice:** when there are several roots, I keep the one with the lowest inclination. The
    others here are at i > 60°.
- **Debiasing (the paper's App. B):** R_best = R_app(1.16 − 0.03 R_app), with quoted scatter σ_R =
  0.28 AU, and a_best = a_app(1.085 − 0.03 a_app), with σ_a = 0.07 AU. Δ_best is the distance along the
  line of sight at R_best.
- **Calibration range:** the debiasing was calibrated on objects within |φ| < 15° of opposition, mostly
  main-belt. The paper says R is unreliable at larger φ. **Our five objects are all just outside that
  range** (φ = +25° for the three 20190402 results, +24° for 2019 GP3, +16° for the synthetic).

![Circular-orbit vs diurnal-parallax distances](circular_orbit.png)

How to read the figure:
- **Black curve:** the heliocentric speed the measured rates imply at each trial distance.
- **Grey dashed curve:** the circular speed at that heliocentric distance.
- **Circular solutions:** where the two curves meet.
- **Vertical lines:**
  - blue: the parallax distance, with its ±1σ band;
  - orange dotted: the debiased circular distance;
  - green dashed: the truth.

### Results

Δ in AU, errors 1σ:

| | diurnal parallax | circular, raw | circular, debiased (±0.28 AU in R) | truth |
|---|---|---|---|---|
| example #24 (φ = +25°) | **1.94 ± 0.30** | 1.925 | 2.14 (1.86–2.42) | – |
| 2019 GP3 (φ = +24°; a 1.87, e 0.46) | **0.502 ± 0.015** | 0.023 | 0.17 (≤0–0.46) | 0.4946 |
| synthetic 4478565 (φ = +16°; e ≈ 0.11) | **0.858 ± 0.007** | 0.645 | 0.83 (0.55–1.11) | 0.869 |
| snr_3 ccd42 #0 (φ = +25°) | **1.79 ± 0.26** | 2.433 (i 25.5°) | 2.63 (2.35–2.92) | – |
| snr_3 ccd41 #49 (φ = +25°) | **1.89 ± 0.45** | 2.246 | 2.45 (2.17–2.74) | – |

- **Main-belt-like objects: the two methods agree.**
  - **Example:** 1.93 vs 1.94 AU. The circular estimate is formally sharper; its real error is
    eccentricity, ±0.28 AU in R.
  - **Synthetic:** debiased circular 0.83 vs truth 0.87 AU (−5%). The raw value is −26%.
- **snr_3 results.**
  - **ccd41 #49 agrees** within 1σ of parallax's error (2.45 vs 1.89 ± 0.45 AU).
  - **ccd42 #0 disagrees by ~2.5–3σ** (raw 2.43, debiased 2.63 vs 1.79 ± 0.26 AU). Its circular solution
    also needs i = 25.5°, where the parallax fit gives i = 17 ± 3°.
  - **There is no truth for either, so this can't be settled here.** ccd42 #0's implied and circular speed
    curves run nearly together from 1.5 to 4 AU (see the figure), so its circular root is poorly
    conditioned. It could also be a moderately eccentric orbit: the best parallax fit has e = 0.33.
- **Eccentric near-Earth object (2019 GP3, e = 0.46): the circular method fails.** No circular orbit
  matches the observed motion near the true distance: there, the velocity that is perpendicular to r
  is 13% slower than circular. The
  low-inclination root is at 0.023 AU (debiased 0.17 AU), 3–20× too close. Diurnal parallax gets 0.502 ±
  0.015 AU, because it doesn't assume anything about the orbit.
- **The circular solution is ill-conditioned when the curves run nearly parallel.** For the synthetic
  the two speeds differ by under 1 km/s from 0.01 to 1 AU, so a few percent of eccentricity moves the root
  a long way.
- **Earth's rotation matters for the circular method too.** If the rates are not corrected for CTIO's
  ~0.4 km/s rotational velocity, the roots move:
  - example: 1.93 → 1.75 AU;
  - synthetic: 0.65 → 0.21 / 0.35 AU;
  - 2019 GP3: the near root disappears.

**One night's full 2-body state also gives elements,** but only a, e are hard to get:

| | a | e | i |
|---|---|---|---|
| 2019 GP3, fit | 2.22 (+0.34/−0.21) | 0.55 ± 0.06 | 8.94 ± 0.32° |
| 2019 GP3, Horizons | 1.866 | 0.460 | 8.85° |
| synthetic, fit | 1.81 ± 0.03 | 0.05 (+0.03/−0.01) | 15.20 ± 0.03° |
| synthetic, injected-track truth | 1.88 | 0.11 | 15.23° |

- **Inclination is excellent.**
- **a and e are biased by ~1.5–2σ.** They depend on dΔ/dt, which one night constrains only through the
  small perspective acceleration.
- **At the example's SNR, a and e are meaningless:** the best fit is hyperbolic. The synthetic's "truth"
  a and e are themselves from a short-arc fit to its injected positions, so they are approximate.

### What it means

- **The circular method is a good main-belt prior** that needs no parallax.
- **It is wrong exactly for the objects where a single-night distance matters most:** nearby, eccentric
  NEOs.
- **Diurnal parallax makes no orbital assumption** and was right in both cases with truth.
- **They can be combined.** Where parallax is weak (beyond ~1.5 AU or at low SNR, see the reach section),
  the circular solution is a reasonable fallback or prior. Where the two disagree by much more than
  parallax's error, as for 2019 GP3, that flags a non-main-belt orbit.

## Consequences for #51 / #52

- **Interpolating a straight-line tracklet is biased.** The error is up to 0.1″ at 2 AU and 0.5–0.6″ for
  these nearby objects, far above any measurement error. The export must report measured positions.
- **The per-quarter scheme (B) needs a curvature term when the object is near or bright.** A straight
  line within a ~1 h quarter, evaluated at the middle exposure, is biased by the track's curvature. The
  bias below is measured by fitting each quarter of the noise-free 2-body model:

  | | largest bias | per-quarter error |
  |---|---|---|
  | example | 6 mas | 14–21 mas |
  | 2019 GP3 | 22 mas | 7–8 mas |
  | synthetic | 26 mas | 0.2–0.4 mas |

  That is why the 4 measurements of the two nearby objects don't fit the 2-body model (joint χ² of 51 and
  22,800) while the example's do (1.6). Options:
  - fit each quarter with the globally fitted curvature held fixed (a line plus the 2-body model's
    curvature);
  - fit each quarter with a quadratic;
  - add a bias term to the error.
- **The curvature is signal, not error.** The MPC fits orbits from the station's position (W84), so a line
  through the reported points isn't expected to fit.
- **Single-night distances work.** The 2-body short-arc fit gives distances good to ~1–2% for objects
  within ~1 AU at SNR ≳ 50, and ~15% at 2 AU and SNR ~12. See the reach section above for the general
  scaling.

Not checked:
- **The example has no identification, so no ephemeris comparison.**
- **Only one synthetic and one known object were tested.** This shows the method works; it doesn't
  measure its error distribution.

## Reproduce

```bash
# re-measure with PR #52's script (on its branch; it writes next to itself, so copy the CSVs here).
# Run inside a Slurm job; ~10 min per 100 images on 2 CPUs.
python ../publishing_uncertainty/remeasure.py deep-decam-A0c-ccd29-20190403-VR 11
python ../publishing_uncertainty/remeasure.py deep-decam-A1a-ccd20-20210516-VR 13
# the snr_3 results live in the deeper-search database (#43)
DEEP_ASTEROIDS_DB=postgresql://$USER@localhost:55432/deep_asteroids_snr_3 \
    python ../publishing_uncertainty/remeasure.py deep-decam-A0b-ccd42-20190402-VR 0
DEEP_ASTEROIDS_DB=postgresql://$USER@localhost:55432/deep_asteroids_snr_3 \
    python ../publishing_uncertainty/remeasure.py deep-decam-A0b-ccd41-20190402-VR 49
# truth (one Horizons request per 50 times; deep-db read-only)
python fetch_truth.py horizons "2019 GP3" deep-decam-A0c-ccd29-20190403-VR_11.csv \
    deep-decam-A0c-ccd29-20190403-VR_11_truth_horizons.csv
python fetch_truth.py synthetic asteroid 4478565 primary deep-decam-A1a-ccd20-20210516-VR_13.csv \
    deep-decam-A1a-ccd20-20210516-VR_13_truth_injected.csv
# fits and figures (printed output saved as *_fit.txt)
python plot_line_deviation.py deep-decam-A0b-ccd41-20190402-VR_24.csv \
    --title "deep-decam-A0b-ccd41-20190402-VR result 24 (unidentified)"
python plot_line_deviation.py deep-decam-A0c-ccd29-20190403-VR_11.csv \
    --truth deep-decam-A0c-ccd29-20190403-VR_11_truth_horizons.csv \
    --title "deep-decam-A0c-ccd29-20190403-VR result 11 = 2019 GP3 (truth: JPL Horizons)"
python plot_line_deviation.py deep-decam-A1a-ccd20-20210516-VR_13.csv \
    --truth deep-decam-A1a-ccd20-20210516-VR_13_truth_injected.csv --truth-distance fit \
    --title "deep-decam-A1a-ccd20-20210516-VR result 13 = synthetic asteroid 4478565 (truth: injected positions)"
python plot_line_deviation.py deep-decam-A0b-ccd42-20190402-VR_0.csv \
    --title "deep-decam-A0b-ccd42-20190402-VR result 0 (snr_3 search; unidentified)"
python plot_line_deviation.py deep-decam-A0b-ccd41-20190402-VR_49.csv \
    --title "deep-decam-A0b-ccd41-20190402-VR result 49 (snr_3 search; unidentified)"
# reach figure (about 5 min on 1 CPU; printed output saved as reach.txt)
python reach.py
# circular-orbit comparison (about 2 min; printed output saved as circular_orbit.txt)
python circular_orbit.py
```

This needs astropy, matplotlib and scipy, all in the project's `.venv`. IERS auto-download is
disabled because astropy's bundled IERS-B table covers 2019–2021.
