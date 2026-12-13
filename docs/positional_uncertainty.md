# Positional uncertainties of detections (#46)

Each peak that `detect_and_measure` finds now has a sub-pixel centroid and a
1-sigma positional uncertainty, both in pixels and on the sky. This note
describes how the engine computes them and how they were validated. It also
covers a known bias in the reported errors, which is kept on purpose. The code
is `CentroidMeasurer` in
[`detect_and_measure.cc`](../src/deep_asteroids/util/detect_engine/detect_and_measure.cc).
The validation scripts are in
[`detect_engine/validation/`](../src/deep_asteroids/util/detect_engine/validation/).

## Before this change

The peak CSV had a position (`fx`, `fy` → `ra_deg`, `dec_deg`) but no
uncertainty for it. That position is also only good to a whole pixel. The peak
finder in afw's `FootprintSet` stores the integer pixel as the "float" peak
position, so `fx == ix` and `fy == iy` for every peak. This was checked on all
235 peaks of visit 845580 N11. Only `flux_sigma` had an uncertainty, and it
comes from a fit at a fixed position. `ra_deg`/`dec_deg` are unchanged by this
PR.

## Centroid: LSST's `SdssCentroid`, unmodified

The engine links LSST's reference `SdssCentroidAlgorithm` (`meas_base`,
`w_2023_38`) directly and uses its default control: `binmax=16`, `peakMin=-1`,
`wfac=1.5`, `doFootprintCheck=true`, `maxDistToPeak=-1`. It runs on the
exposure's own unsmoothed pixels, exactly as the `base_SdssCentroid` plugin
does when no earlier centroid exists. For each peak:

1. **Start at the peak.** The starting point is the footprint's first peak,
   rounded to the nearest pixel. Each peak gets its own copy of its
   footprint's spans holding only that peak, because the algorithm always uses
   the *first* peak of a footprint.
2. **Smooth with the PSF.** A stamp around that pixel is convolved with the
   exposure PSF's local kernel. The variance plane is rescaled by `4πσ²`, which
   is exact for a Gaussian PSF, so it holds per-pixel variance again.
3. **Interpolate the 3×3 neighbourhood.** In each axis it takes the slope
   `s = ½(v₊₁ − v₋₁)` and the curvature `d = 2v₀ − v₋₁ − v₊₁` of the smoothed
   image. That gives a quadratic estimate `s/d`, which is then refined by a
   "quartic" correction along the three rows and three columns (an empirical
   coefficient of 1.33). If the object looks wider than the PSF, it bins 2×2
   and repeats; point sources normally stop at bin 1.
4. **Flag failures.** These include a peak that is not a maximum of the
   smoothed image, a vanishing curvature, and the edge cases. A failed
   centroid falls back to the peak position, and its errors are NaN.
   Negative-polarity peaks set the schema's `flags_negative`, so their
   centroids are found as minima.

## Pixel errors: `SdssCentroid`'s own error model

`xErr` and `yErr` are first-order propagation of the centroid formula,
separately per axis:

```
xVar = Var(s)·(∂x/∂s)² + Var(d)·(∂x/∂d)²
```

Here `∂x/∂s ≈ 1/d` and `∂x/∂d ≈ −s/d²`, plus the derivatives of the quartic
term. `Var(s)` and `Var(d)` are closed-form expressions for white noise
smoothed by a Gaussian of width σ. Smoothing makes neighbouring pixels
covary, for example `Var(s) = skyVar/(8πσ²)·(1 − e^{−1/σ²})`. Their sky terms
were re-derived independently and match. The model treats the slope and
curvature errors as independent, which is reasonable because one is an
antisymmetric combination of pixels and the other symmetric. There is no x–y
covariance.

**Known bias, kept as the reference implementation computes it:** the errors
are about 1.2× too large for sky-limited sources. The model adds a "source
photon" term, `sourceVar`, using the variance plane at the peak pixel. That
variance is the *total*, which includes the sky already counted by the
separate `skyVar` term (the mean of the 8 neighbouring pixels). For faint
sources this double count alone inflates the error by 1.17–1.20×.

With the sky noise counted only once, and without the quartic term, the formula
reproduces the Cramér–Rao bound for a Gaussian PSF on a sky-limited
background, `σ_pos = √2·σ_PSF/SNR` per axis. The ratio is 0.97–1.00 for
σ_PSF = 1–3 px. Here SNR is the optimal PSF-photometry SNR.

## Sky errors: WCS Jacobian into tangent-plane offsets

The pixel errors are turned into sky errors with the WCS's local Jacobian,
computed at the centroid:

1. `center = wcs.pixelToSky(x, y)`.
2. The four points `pixelToSky(x±1, y)` and `pixelToSky(x, y±1)` are each
   expressed as `center.getTangentPlaneOffset(point)`. That gives (ξ, η) on
   the plane tangent to the sky at the centroid, in arcseconds. ξ is the
   great-circle offset towards increasing RA, i.e. **ΔRA·cos(dec)**; η is ΔDec.
3. Central differences give `J = ∂(ξ, η)/∂(x, y)`, and then
   `Σ_sky = J·diag(xErr², yErr²)·Jᵀ`.

This uses the exposure's full stored WCS, distortion included, at that spot on
the chip. Working in the tangent plane makes the RA convention unambiguous.
The covariance is nonzero whenever the pixel grid is rotated relative to
RA/Dec, even though x and y are treated as independent.

afw's `SkyWcs::linearizePixelToSky` builds the same tangent-plane Jacobian,
but with one-sided 1 px differences. The engine uses central differences to
remove the first-order truncation error.

## New CSV columns

They are written after `mask`, so the existing 17 columns are unchanged.
`util/detect.py` parses them into the per-exposure catalogs.

| column | meaning |
|---|---|
| `centroid_x`, `centroid_y` | sub-pixel centroid (pixels, same frame as `fx`/`fy`) |
| `centroid_x_err`, `centroid_y_err` | 1-sigma per axis (pixels) |
| `centroid_ra_deg`, `centroid_dec_deg` | WCS at the centroid |
| `centroid_ra_cosdec_err_arcsec`, `centroid_dec_err_arcsec` | 1-sigma along ξ = ΔRA·cos(dec) and along η = ΔDec |
| `centroid_ra_dec_cov_arcsec2` | ξ–η covariance |
| `centroid_flag` (+ `_edge`, `_near_edge`, `_no_second_derivative`, `_almost_no_second_derivative`, `_not_at_maximum`, `_reset_to_peak`, `_bad_error`) | 0/1. Use only rows with `centroid_flag == 0` |

The columns stop at the per-exposure catalogs. `search/catalog.py` still
passes only `ra`, `dec`, `flux`, `mag` and `mask` to find-asteroids, and the
search still uses the peak positions.

## Validation

### 1. Monte Carlo through the reference algorithm

The test ran [`sdss_centroid_monte_carlo.py`](../src/deep_asteroids/util/detect_engine/validation/sdss_centroid_monte_carlo.py)
on the LSST Python plugin. Each configuration has 2,000 simulated sources with
a Gaussian PSF, sky variance 100 per pixel and random sub-pixel true
positions. Each run starts from the brightest raw pixel. "Spread" is the
robust (MAD) spread of measured − true. "Pull" is the MAD width of
(measured − true)/reported error, which would be 1.0 if the errors were
correct.

Sky noise only:

| σ_PSF (px) | SNR | CR bound √2σ/SNR | spread | reported (median) | reported/spread | pull | failed |
|---|---|---|---|---|---|---|---|
| 1.5 | 5 | 0.424 | 0.485 | 0.536 | 1.10 | 0.79 | 102 |
| 1.5 | 10 | 0.212 | 0.241 | 0.274 | 1.14 | 0.82 | 23 |
| 1.5 | 20 | 0.106 | 0.116 | 0.135 | 1.16 | 0.84 | 0 |
| 1.5 | 50 | 0.042 | 0.044 | 0.053 | 1.22 | 0.82 | 0 |
| 2.0 | 5 | 0.566 | 0.613 | 0.757 | 1.23 | 0.68 | 132 |
| 2.0 | 10 | 0.283 | 0.310 | 0.371 | 1.20 | 0.76 | 50 |
| 2.0 | 20 | 0.141 | 0.149 | 0.179 | 1.20 | 0.78 | 19 |
| 2.0 | 50 | 0.057 | 0.059 | 0.070 | 1.18 | 0.85 | 2 |
| 3.0 | 10 | 0.424 | 0.461 | 0.562 | 1.22 | 0.75 | 229* |
| 3.0 | 50 | 0.085 | 0.093 | 0.104 | 1.12 | 0.87 | 202* |

What the Monte Carlo shows:
- **Positions are near-optimal:** the spread is 1.03–1.14× the Cramér–Rao bound.
- **Errors are about 1.2× too large:** pulls are about 0.8.
- **Bias is negligible:** at most 0.035 px.
- **SNR 5 is worse:** pulls widen to 0.65–0.8, there are tails from the
  starting peak or the 3×3 curvature being moved by noise, and 5–7% of
  centroids fail.
- **Source photon noise raises the spread:** with the source's own Poisson
  noise in the variance plane, the spread at SNR 50 rises to 1.2–1.4× the
  sky-only bound. That is real extra noise, not inefficiency. Reported/spread
  becomes 1.14–1.40.

\* An artifact of the test layout: sources sit on a 40 px grid, and with a
37 px kernel the border sources get `flag_near_edge`. At σ = 3 and SNR 50,
every failure is `flag_near_edge`.

### 2. Engine vs. LSST's own Python plugin

[`compare_python_plugin.py`](../src/deep_asteroids/util/detect_engine/validation/compare_python_plugin.py)
ran on visit 845580 N11 (night 20190402, A0b). It runs the same 125 positive
peaks through `SingleFrameMeasurementTask` with only `base_SdssCentroid`.
Results:
- **Flags:** identical on all 125 peaks (3 flagged `not_at_maximum`).
- **Positions and errors:** equal to within 7×10⁻⁷ px, the CSV's print
  precision.

That holds with the task's `doReplaceWithNoise` turned off. With it on (the
task's default), 7 peaks in close pairs differ by up to 0.5 px. That step
replaces neighbouring footprints with random noise before measuring each
source, and the engine does not.

### 3. WCS Jacobian

[`wcs_jacobian_check.py`](../src/deep_asteroids/util/detect_engine/validation/wcs_jacobian_check.py)
ran on the same exposure for 230 good centroids, both polarities. It compares
the engine's 1 px central-difference Jacobian against afw's
`linearizePixelToSky` (1 px forward differences) and a 0.01 px central
difference used as the reference:
- **Engine Jacobian:** within 3×10⁻⁸ (relative) of the reference. afw's is
  within 2×10⁻⁶.
- **Propagated sky errors:** the engine's and afw's agree to 1×10⁻⁴
  (relative), and both are within 8×10⁻⁷″ of the reference.
- **Covariance:** within 5×10⁻⁷ arcsec² of the reference. On this CCD the
  pixel grid is rotated almost exactly 90° from RA/Dec, so the covariance is
  tiny, about 0.1% of σ_ξ·σ_η.
- **Plate scale:** an example J has off-diagonal entries of 0.2635 and 0.2637″/px,
  DECam's plate scale.

### 4. No change to existing output

On the same exposure:
- **Existing columns:** the first 17 CSV columns and the metadata are
  byte-identical to the previous build's, for positive polarity and for both
  polarities.
- **Typical values:** the median sky error is about 0.065″ per axis.
  Centroids are a median 0.11″ (at most 0.49″) from the peak positions.
- **Cost:** about 2.3 s and 284 MB per image.

## Pitfall found while building it

afw's table allocator hands a freed record's memory to the next record
*without clearing its flag bits*. `measure()` only ever sets flags and never
clears them. So the first version, which used a throwaway
`table->makeRecord()` per peak, leaked any failure flag into every later peak:
117 of 125 peaks flagged, against 3 for the Python plugin. Records now stay
alive in a `SourceCatalog`, as in the LSST task.
