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
| `deep-decam-A1a-ccd37-20190602-VR` #5 (at opposition) | 2019 LP27 (mpchecker) | 1.0714 AU (JPL Horizons) | 1.19 ± 0.32 AU | +11%, +0.4σ |
| `deep-decam-A1a-ccd58-20190602-VR` #2 (at opposition) | synthetic asteroid 2221093 | 1.1706 AU (implied by the injected positions) | 1.1737 ± 0.0024 AU | +0.3%, +1.3σ |

- **The signal is there in all seven.** Holding the distance at 100 AU (no parallax; the other 5
  parameters refitted) worsens χ² by:
  - 40, 3,061 and 41,387 for the first three;
  - 48 and 17 for the two snr_3 results;
  - 14 and 228,893 for the two at opposition.
- **The distances are right** within the errors for all four objects with truth: to 1.5% for the three
  with small errors, and +0.4σ for 2019 LP27. Errors are scaled by √(χ²/dof) where that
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

![2019 LP27, at opposition: residuals about a straight line and about the 2-body fit, with the Horizons track](deep-decam-A1a-ccd37-20190602-VR_5_line_deviation.png)

![Synthetic 2221093, at opposition: residuals about a straight line and about the 2-body fit, with the injected track](deep-decam-A1a-ccd58-20190602-VR_2_line_deviation.png)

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
  | 2019 LP27 | 96 | 76; 70 unflagged | 35 | 0.055″, 0.042″ |
  | synthetic 2221093 | 96 | 78; 75 unflagged; 1 clipped as an outlier | 315 | 0.0025″, 0.0023″ |

  - **The two snr_3 results** come from the `deep_asteroids_snr_3` database (the 3σ search of night
    20190402, #43), so `remeasure.py` was run with `DEEP_ASTEROIDS_DB` pointing there. They are the
    results rendered in `docs/examples/viz/result_20190402_snr_3_ccd42_1` and `..._ccd41_50`; the
    result numbers (0 and 49) were checked against those renders' tracklets. Each is fainter than the
    first three: about mag 23.1 and 23.9.

  - **The ~20 missing exposures of each 20190602 result** were not investigated either.
  - **The 31 missing 2019 GP3 exposures** have no detection within 2″ of the Horizons position; most are
    over 40″ away. The tracklet's prediction is within 0.6″ of Horizons, so this is a detection or
    masking gap, not a matching failure. I didn't investigate it further.
- **Truth** (`*_truth_*.csv`, written by `fetch_truth.py`):
  - **2019 GP3:** JPL Horizons astrometric RA/Dec and observer distance from W84 at every exposure
    mid-time. Requests are sequential, in batches of 50 times, because Horizons caps the list length.
  - **Synthetic 4478565:** the injected RA/Dec from deep-db's `synthetic_object_ephemeris`, matched by
    detector exposure.
  - **2019 LP27 and synthetic 2221093:** the same two ways. Synthetic 2221093 shows the same deep-db
    mismatch as 4478565: the table's `r` is 1.060 AU, while its injected track implies 1.171 AU.
- **Choice of objects:**
  - **Mpchecker side:** fast, bright, long-span crossmatched results, with distances checked in Horizons.
    2019 GP3 was the nearest found (0.49 AU, V ≈ 20.9).
  - **Synthetic side:** the nearest bright synthetic with a long span. Its nightly distance is 0.87–0.93 AU
    (whichever truth is used) and its magnitude 18.4.
  - **snr_3 side:** two unidentified results from the deeper search, to test the fit at lower SNR (15 and 7
    per exposure). They have no truth, so they test only whether the curvature is detected and how large
    the error is.
  - **At opposition:** for the comparison with the circular-orbit method inside its calibration range
    (`field_opposition.py`, see that section). 20190602 A1a is at φ = +0.4°. Among its long-span
    crossmatches I took the fastest mpchecker object, 2019 LP27 (a Mars-crosser: a 1.85, e 0.14,
    i 20°; mag 22.3), and a fast bright synthetic, 2221093 (mag 19.9).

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

**The two results at opposition (20190602 A1a):**

| | 2019 LP27 | synthetic 2221093 |
|---|---|---|
| span; hour angle | 4.0 h; −4.1 to −0.1 h | 4.0 h; −4.0 to −0.1 h |
| median SNR | 35 | 315 |
| largest deviation from one straight line (east, north) | 0.43″, 0.21″ | 0.42″, 0.20″ |
| exposures about a straight line, χ²/dof (east, north) | 7.4, 4.7 | 2,919, 1,176 |
| exposures about the 2-body fit, χ²/dof | 0.88, 0.89 | 0.63, 0.75 |
| exposures about the aligned truth track, χ²/dof | 0.88, 0.87 | 0.65, 0.77 |
| Δχ², distance held at 100 AU − free | 14 | 228,893 |
| fitted D | 1.191 ± 0.316 AU | 1.1737 ± 0.0024 AU |
| truth D | 1.0714 AU | 1.1706 AU |
| the 4 measurements about a straight line, χ² (2 dof; east, north) | 264, 138 | 1.9×10⁵, 7.5×10⁴ |
| the 4 measurements about the 2-body fit, joint χ² (2 dof) | 4.0 (p = 0.13) | 1,597 |

- **Both distances are right.** The synthetic is within 0.3%; 2019 LP27 is +0.4σ.
- **The track bends a lot near opposition (0.4″), but most of that is not distance information.** The
  curve is mostly along the track, which the dΔ/dt perspective term absorbs (see the reach section). For
  2019 LP27 only Δχ² = 14 is left for 1/D, so its distance is good to 27% despite SNR 35.
- **The direction of motion decides it.** The two objects share the night, the declination and the hour
  angles, but 2019 LP27 moves along 143° (east of north, mod 180°) and the synthetic along 29°. Their usable
  curvatures differ by 5×: 0.03″ vs 0.17″ (reach table below).
- **No systematic floor at SNR 300 for this synthetic** (χ²/dof < 1), unlike 4478565.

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
| 2019 LP27 | 0.032″ | 0.044″ |
| synthetic 2221093 | 0.174″ | 0.183″ |

2019 LP27's measured value is lower than the simulation, probably because 26 of its 96 exposures are
missing and the simulation assumes even sampling.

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

The black points are the seven measured results, each on its own night. Each is labelled with the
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
  main-belt. The paper says R is unreliable at larger φ. **The first five objects are just outside that
  range** (φ = +25° for the three 20190402 results, +24° for 2019 GP3, +16° for synthetic 4478565). The
  two 20190602 objects are inside it (φ = +1°); see "Near opposition" below.

**Which DEEP nights are near opposition** (`field_opposition.py`, output `field_opposition.csv` and
`field_opposition.txt`):
- **The calculation:** for every night/field/band sequence in deep-db's `exposure` table, φ is the field
  centre's ecliptic longitude minus the anti-Sun longitude at the mean mid-exposure time.
- **29 of the 94 long VR sequences** (40 or more exposures, the searched nights) are at |φ| < 15°. 16 of
  those run 3.5 h or more, and 7 are within 5° of opposition.
  - 20190504–07 A0: −7° to −9°
  - 20190601–03 A1: +0.4° to +2.8°
  - 20190926–28 B1: −13° to −14°
  - 20210503–15 A0: −3° to −15°
  - 20210903–12 B1: +2° to +12° (2.1–3.0 h)
  - 20210927–30 B1: −11° to −13°
- **The other 65 are at 15°–43°.** All fields lie within 5.1° of the ecliptic.
- **Checks:** it gives +25.0° for 20190402 A0b and +16.4° for 20210516 A1a, matching the fits.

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
| 2019 LP27 (φ = +1°; a 1.85, e 0.14) | **1.19 ± 0.32** | 0.600 | 0.78 (0.50–1.06) | 1.0714 |
| synthetic 2221093 (φ = +1°; e ≈ 0.11) | **1.1737 ± 0.0024** | 1.225 | 1.43 (1.15–1.71) | 1.1706 |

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
- **Near opposition, inside the calibration range, it still misses whenever the orbit isn't nearly
  circular at that moment.**
  - **2019 LP27** is near aphelion (true anomaly 158°), so it moves at 0.93 of circular speed. The circular
    root lands at 0.60 AU (−44%) and the debiased value at 0.78 AU (−27%), just outside its ±0.28 AU band.
  - **Synthetic 2221093** moves at 1.003 of circular speed. Even so, the raw root is +4.7% (1.225 vs
    1.171 AU), and debiasing makes it worse: 1.43 AU, +22%. The debiasing is an average correction for a
    population, not for one object.
  - **For comparison**, the speed ratio at the true distance is 0.867 for 2019 GP3 and 0.983 for
    synthetic 4478565. A few percent off circular moves the circular distance by tens of percent.
  - **Diurnal parallax got both right:** 1.19 ± 0.32 AU (weak, because of 2019 LP27's direction of motion)
    and 1.1737 ± 0.0024 AU.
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
| synthetic 2221093, fit | 2.233 (+0.008/−0.007) | 0.122 ± 0.012 | 23.71 ± 0.07° |
| synthetic 2221093, injected-track truth | 2.223 | 0.106 | 23.62° |
| 2019 LP27, fit | unconstrained (best fit 2.31) | unconstrained (best fit 0.47) | 24 (+11/−9)° |
| 2019 LP27, Horizons | 1.846 | 0.143 | 20.44° |

- **Inclination is excellent.**
- **a and e are biased by ~1.5–2σ.** They depend on dΔ/dt, which one night constrains only through the
  small perspective acceleration.
- **At the example's SNR, a and e are meaningless:** the best fit is hyperbolic. The synthetic's "truth"
  a and e are themselves from a short-arc fit to its injected positions, so they are approximate.

### What it means

- **The circular method is a rough main-belt prior** that needs no parallax. Even inside its
  calibration range (φ ≈ 1°), it was off by −27% and +22% for our two objects with truth.
- **It is wrong exactly for the objects where a single-night distance matters most:** nearby, eccentric
  NEOs.
- **Diurnal parallax makes no orbital assumption** and was right in all four cases with truth. Its
  precision depends on the geometry, so it can be weak, as for 2019 LP27.
- **They can be combined.** Where parallax is weak (beyond ~1.5 AU or at low SNR, see the reach section),
  the circular solution is a reasonable fallback or prior. Where the two disagree by much more than
  parallax's error, as for 2019 GP3, that flags a non-main-belt orbit.

## Ephemeris survey: 1,980 objects on 5 nights (`ephemeris_survey.py`, `horizons_check.py`)

The seven re-measured objects above show the methods work; they don't give an error distribution.
Re-measuring hundreds of tracklets would cost hours of photometry, so this survey uses the deep-db
ephemerides directly and predicts the error from a calibrated per-exposure noise model.

### Method

1. **Objects.** Every mpchecker or synthetic object crossmatched to a search result (mean separation
   < 1″) on 5 nights chosen to span the angle from opposition φ and the night length:

   | night | field | φ | span | exposures | objects (mpchecker / synthetic) |
   |---|---|---|---|---|---|
   | 20190602 | A1a | +0.4° | 4.0 h | 96 | 338 (194 / 144) |
   | 20210903 | B1f | +12° | 2.5 h | 61 | 374 (243 / 131) |
   | 20190507 | A0b | −9° | 3.5 h | 86 | 408 (255 / 153) |
   | 20190928 | B1c | −14° | 3.9 h | 96 | 416 (244 / 172) |
   | 20190402 | A0b | +25° | 4.2 h | 103 | 444 (287 / 157) |

   Only on-chip ephemeris rows are used (≥ 20 exposures over ≥ 1 h).
2. **Truth.** A noise-free 2-body short-arc fit (topocentric, CTIO) to the ephemeris positions
   (`mpchecker_ephemeris` or `synthetic_object_ephemeris` ra/dec). Every fit has rms < 1 mas. It gives
   the true Δ, the rates and motion axis, and the heliocentric orbit (R, a, e, i) for the circular
   comparison. deep-db doesn't store Δ or elements for mpchecker objects, which is why this step is
   needed.
3. **Error model**, calibrated on the 7 re-measured objects (scatter about 0.25 dex):
   SNR = 5 × 10^(−0.4 (m − 24.35)) with m = the result's median magnitude, and σ = k / SNR per
   exposure. k = 0.85 for synthetics (injected untrailed); for real objects k = max(0.85, 0.3 + 0.75 L)
   where L = rate (deg/day) × 5″ is the trail length in a 120 s exposure. A second scenario adds a
   0.05″ floor in quadrature (2019 GP3 needed one; the others didn't).
4. **Parallax.** Fisher σ(1/D) of the 6-parameter fit at the true geometry, and 10 noisy fits per
   object (Gaussian noise at the model σ) to check it. Significance is Δχ² of the fit with D held at
   100 AU.
5. **Circular method.** Ivezić et al. (2001), lowest-inclination root, raw and with the App. B debias,
   from the noise-free positions (its error here is the method's bias, not noise).

`analyze` takes about 5 min on 32 CPUs (`sbatch ephemeris_survey.sbatch`).

### Check against Horizons

deep-db's mpchecker positions are full precision, so the fitted truth should match JPL Horizons. Five
mpchecker objects per night (min, quartiles and max of D) were fetched from Horizons at W84 (one
request at a time), and the fitted D and elements compared (`horizons_check.txt`):

- **All 23 objects within 5 AU agree:** D within 0.07%, a, e and i within ~0.001.
- Position offsets are constant (rms ≤ 0.6 mas). They reach 274 mas for the NEO 2021 PM4 at 0.134 AU,
  probably from an older orbit in mpchecker.
- **Distant objects:** D still agrees (2010 PP81 36.81 vs 36.83 AU; 2019 QO110 44.11 vs 43.94 AU), but
  one-night elements fail (2019 QO110 e = 1.56 vs 0.04). Distance is fine; orbits are not.

### Results

D < 10 AU, medians. "Parallax" is σ_D/D from the model σ; "circular" is |error| after debiasing.

| night | φ | S_eff | mpchecker parallax | + 0.05″ floor | circular | synthetic parallax | + floor | circular |
|---|---|---|---|---|---|---|---|---|
| 20190602 A1a | +0.4° | 0.080 | 2.7% | 12.2% | 11.3% | 32.5% | 42.6% | 12.4% |
| 20210903 B1f (2.5 h) | +12° | 0.027 | 8.2% | 40.9% | 18.6% | 46.2% | 91.5% | 10.8% |
| 20190507 A0b | −9° | 0.035 | 8.3% | 30.4% | 8.7% | 34.1% | 78.2% | 10.3% |
| 20190928 B1c | −14° | 0.063 | 3.1% | 14.4% | 14.4% | 43.2% | 55.5% | 11.0% |
| 20190402 A0b | +25° | 0.103 | 3.2% | 10.8% | 16.2% | 19.2% | 27.8% | 12.1% |
| **all** | | 0.056 | **4.6%** | **18.5%** | **13.3%** | **30.0%** | **48.2%** | **11.4%** |

74% of mpchecker objects get parallax distances better than 10% (18% with the floor); the circular
method does that for 39%. Synthetics are fainter (σ ≈ 0.03–0.07″ vs 0.01–0.02″), so only 23% do.

By true distance (all objects):

| D | N | parallax | > 3σ | circular raw | circular debiased | no circular root |
|---|---|---|---|---|---|---|
| < 1 AU | 68 | 2.2% | 100% | 80% | 106% | 13% |
| 1–2 AU | 945 | 4.4% | 95% | 15.9% | 16.8% | 5% |
| 2–3.5 AU | 566 | 13.4% | 73% | 13.2% | 8.4% | 8% |
| 3.5–10 AU | 269 | 44% | 40% | 9.9% | 9.4% | 8% |
| > 10 AU | 132 | — | 0% | — | — | 99% |

By true eccentricity (D < 10 AU), the circular method's error grows with e: debiased 9.2% for
e < 0.1 (raw 6.3%: the debias hurts circular orbits), 11.4% for 0.1–0.2, 15.6% for 0.2–0.3 and 16.8%
above. Parallax doesn't depend on e except through brightness and distance.

The noisy fits confirm the Fisher errors: pull rms 0.93–1.07 and bias ≈ 0 wherever the distance is
measured (> 3σ). Where it isn't, the fits wander to large D and the pulls grow, as expected.

![ephemeris survey](ephemeris_survey.png)

(a) Parallax σ_D/D vs D; (b) circular-method debiased |error| vs D; (c) circular error vs e;
(d) S_eff vs motion axis, by night.

### What it means

- **Parallax wins for bright and nearby objects.** Inside 2 AU it gives a median 4% against the
  circular method's ~17%, and it is the only method that works below 1 AU, where the circular
  method is off by ~100%.
- **The circular method wins for faint and distant objects** (2–10 AU, or synthetics at SNR ≲ 10), where
  parallax runs out of signal. Its ~10–15% bias is roughly independent of φ out to 25° (debiased median
  12% at φ = 0.4°, 15.5% at 25°), and it fails beyond ~10 AU.
- **Night length matters most.** The 2.5 h night (20210903) has a third of the usable curvature
  (S_eff 0.027 vs ~0.08) and three times the parallax error of the 4 h nights. 20190507 is short in
  effective curvature too (0.035) despite 3.5 h; S_eff depends on hour-angle coverage and motion axis,
  not only on the span.
- **The per-exposure floor is the main unknown.** With a 0.05″ floor the mpchecker median rises from
  4.6% to 18.5% and parallax loses to the circular method on most nights. Measuring the floor on more
  re-measured tracklets would settle which case applies.
- **Combine them.** Report the parallax distance when it is significant, use the circular solution as a
  prior otherwise, and flag a disagreement beyond the parallax error as a likely non-main-belt orbit.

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
- **Only a few objects were re-measured.** The ephemeris survey above predicts the error distribution
  from a calibrated noise model; it isn't a measured distribution.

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
python ../publishing_uncertainty/remeasure.py deep-decam-A1a-ccd37-20190602-VR 5
python ../publishing_uncertainty/remeasure.py deep-decam-A1a-ccd58-20190602-VR 2
# truth (one Horizons request per 50 times; deep-db read-only)
python fetch_truth.py horizons "2019 GP3" deep-decam-A0c-ccd29-20190403-VR_11.csv \
    deep-decam-A0c-ccd29-20190403-VR_11_truth_horizons.csv
python fetch_truth.py synthetic asteroid 4478565 primary deep-decam-A1a-ccd20-20210516-VR_13.csv \
    deep-decam-A1a-ccd20-20210516-VR_13_truth_injected.csv
python fetch_truth.py horizons "2019 LP27" deep-decam-A1a-ccd37-20190602-VR_5.csv \
    deep-decam-A1a-ccd37-20190602-VR_5_truth_horizons.csv
python fetch_truth.py synthetic asteroid 2221093 primary deep-decam-A1a-ccd58-20190602-VR_2.csv \
    deep-decam-A1a-ccd58-20190602-VR_2_truth_injected.csv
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
python plot_line_deviation.py deep-decam-A1a-ccd37-20190602-VR_5.csv \
    --truth deep-decam-A1a-ccd37-20190602-VR_5_truth_horizons.csv \
    --title "deep-decam-A1a-ccd37-20190602-VR result 5 = 2019 LP27 (truth: JPL Horizons)"
python plot_line_deviation.py deep-decam-A1a-ccd58-20190602-VR_2.csv \
    --truth deep-decam-A1a-ccd58-20190602-VR_2_truth_injected.csv --truth-distance fit \
    --title "deep-decam-A1a-ccd58-20190602-VR result 2 = synthetic asteroid 2221093 (truth: injected positions)"
# reach figure (about 5 min on 1 CPU; printed output saved as reach.txt)
python reach.py
# circular-orbit comparison (about 2 min; printed output saved as circular_orbit.txt)
python circular_orbit.py
# angle from opposition of every night/field in deep-db (output field_opposition.csv / .txt)
python field_opposition.py > field_opposition.txt
# ephemeris survey: truth fits, then the analysis (about 5 min on 32 CPUs; submit from this directory),
# then the summary tables and figure (printed output saved as ephemeris_survey.txt)
python ephemeris_survey.py objects
sbatch ephemeris_survey.sbatch            # or: python ephemeris_survey.py analyze
python ephemeris_survey.py plot > ephemeris_survey.txt
# Horizons check (one request at a time; printed output saved as horizons_check.txt)
python horizons_check.py select
python horizons_check.py fetch
python horizons_check.py compare > horizons_check.txt
```

This needs astropy, matplotlib and scipy, all in the project's `.venv`. IERS auto-download is
disabled because astropy's bundled IERS-B table covers 2019–2021.
