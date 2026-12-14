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

- **The signal is there in all three.** Dropping diurnal parallax (a geocentric observer, otherwise the
  same model) worsens χ² by 42, 3,091 and 42,172 respectively.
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

| | example #24 | 2019 GP3 | synthetic 4478565 |
|---|---|---|---|
| span; hour angle | 4.2 h; −1.2 to +3.0 h | 4.2 h; −1.1 to +3.1 h | 3.6 h; +1.1 to +4.8 h |
| largest deviation from one straight line (east, north) | 0.14″, 0.10″ | 0.51″, 0.29″ | 0.60″, 0.19″ |
| exposures about a straight line, χ²/dof (east, north) | 1.00, 1.06 | 31, 19 | 47,000, 11,000 |
| exposures about the 2-body fit, χ²/dof | 0.83, 0.80 | 2.97, 2.74 | 3.48, 2.73 |
| exposures about the aligned truth track, χ²/dof | – | 2.98, 2.77 | 3.24, 2.44 |
| Δχ² (geocentric observer − topocentric) | 42 | 3,091 | 42,172 |
| fitted D (formal error; scaled error) | 1.949 AU (0.300) | 0.5019 AU (0.0086; 0.0146) | 0.8579 AU (0.0040; 0.0070) |
| truth D | – | 0.4946 AU | 0.8699 AU |
| the 4 measurements about a straight line, χ² (2 dof; east, north) | 7.3, 18.3 | 811, 299 | 2.5×10⁶, 5.6×10⁵ |
| the 4 measurements about the 2-body fit, joint χ² (2 dof) | 1.6 (p = 0.44) | 51 | 22,800 |

- **The excess χ² at high SNR is per-exposure noise, not model error.** For 2019 GP3 and the synthetic,
  the data scatter about the truth track exactly as much as about the 2-body fit (χ²/dof ≈ 3).
  - **2019 GP3:** the SdssCentroid errors are about 1.7× too small at SNR ~70. Adding a floor of
    about 0.05″ in quadrature accounts for the excess. The object trails ~2.7″ per 120 s exposure.
  - **Synthetic:** the injected fakes scatter by ~1.5 mas.

  This is the systematic floor #52 already lists as a to-do.
- **The example (unidentified) is consistent with a main-belt object** at D = 1.95 ± 0.30 AU. That is
  essentially the earlier 1.98 AU; at 2 AU the terms the earlier model missed are small compared with
  its error.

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
  within ~1 AU at SNR ≳ 50, and ~15% at 2 AU and SNR ~12.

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
```

This needs astropy, matplotlib and scipy, all in the project's `.venv`. IERS auto-download is
disabled because astropy's bundled IERS-B table covers 2019–2021.
