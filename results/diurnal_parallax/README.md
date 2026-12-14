# Diurnal parallax curves a night-long asteroid track

The example ADES result is `deep-decam-A0b-ccd41-20190402-VR` result 24 (`result_id` 278872; see
`docs/examples/viz/result_20190402_ccd41_24/`). Its 103 exposures span 4.2 h on 2019-04-03 UTC, and
over that span its track is measurably **not** a straight line. The deviation is the reflex of Earth's
rotation, i.e. topocentric or diurnal parallax. A straight line plus CTIO's diurnal parallax, with one
distance shared by RA and Dec, fits the data and gives **D = 1.98 AU** (1σ range 1.72–2.33 AU).

References:
- Heinze & Metchev 2015, AJ 150, 124, "Precise distances for main-belt asteroids in only two nights".
  Its §5.2–5.3 measure exactly this within-night track curvature, quoting under 0.1″ rms for an
  asteroid at 2 AU.
- Fernandes et al. 2026, PSJ 7, 76, "Measuring the distances to asteroids from one observatory in one
  night". It uses the same topocentric-parallax signal to get single-night NEO distances.

![Centroid residuals vs. time about a straight line and about a line + diurnal parallax](deep-decam-A0b-ccd41-20190402-VR_24_line_deviation.png)

## Data

`deep-decam-A0b-ccd41-20190402-VR_24.csv` holds every exposure the result's tracklet touches,
re-measured with the detection engine's SdssCentroid columns from #46/#54. Each row is the detection
nearest the tracklet's predicted position. PR #52's `results/publishing_uncertainty/remeasure.py`
produced it.
- **Coverage:** all 103 exposures have an unflagged centroid.
- **Brightness:** per-exposure SNR 8–15.
- **Errors:** about 0.09″ per axis.

## Method (`plot_line_deviation.py`)

- **Positions.** Centroids become tangent-plane offsets in arcsec about the mean position. The RA
  offset includes cos(dec).
- **The 4 measurements.** The sequence is split into quarters of 26/26/26/25 exposures. Each quarter
  is fitted with a weighted straight line, evaluated at the quarter's inverse-variance-weighted mean
  time. At that time the fitted position equals the quarter's weighted-mean position, independent of
  the fitted rate, and its error is that of a weighted mean (about 0.015″). These are the per-quarter
  measurements PR #52 proposes to report (its option B).
- **Straight line.** A weighted line is fitted to the 4 measurements. It is the same as a line fitted
  to all 103 exposures, to within 0.0002″.
- **Line + diurnal parallax.** A ground-based observer at geocentric position **r_obs** sees an object
  at distance D displaced by −(**r_obs**·**ê**)/D east and −(**r_obs**·**n̂**)/D north. Here **ê**
  and **n̂** are the sky's east and north unit vectors at the field. **r_obs** is astropy's GCRS
  position of the Blanco telescope (−70.80653°, −30.16967°, 2207 m) at each exposure's TAI
  mid-time. The model is a per-axis offset and rate plus k·P(t), where P is that displacement for
  D = 1 AU and k = 1/D is shared by RA and Dec. That is 5 parameters for both axes, fitted to all 103
  exposures by weighted least squares.

## Results

| | RA·cos(dec) | Dec |
|---|---|---|
| exposures about a straight line, χ²/dof | 1.01 | 1.06 |
| exposures about line + parallax, χ²/dof | 0.83 | 0.80 |
| the 4 measurements about a straight line, χ² (2 dof) | 6.6 (p = 0.04) | 19.7 (p = 5×10⁻⁵) |
| the 4 measurements about line + parallax, χ² | 2.4 | 0.2 |

- **The 4 measurements jointly** have χ² = 2.6 for 3 dof (8 values, 5 parameters) about line +
  parallax.
- **Fitted distance:** 1/D = 0.505 ± 0.075 AU⁻¹, i.e. D = 1.98 AU. That is a main-belt distance,
  consistent with the object's motion of about 0.17°/day roughly 25° from opposition.
- **Size of the deviation:** relative to the straight line, the parallax model ranges over −0.05 to
  +0.14″ in RA and −0.04 to +0.10″ in Dec. The field transits 1.2 h into the 4.2 h sequence.
- **Comparison with a quadratic.** Line + parallax fits about as well as an independent quadratic per
  axis (total χ² 163.8 vs 167.9) with one fewer parameter. Its curvature is fixed by Earth's rotation
  and has a physical meaning.

Not checked:
- **No ephemeris comparison.** The object has no known identification.
- **Orbital acceleration isn't modelled.** Only Earth's rotation is. The fit leaves no significant
  residual structure (χ² above), so any other curvature is below what this data can detect.

## Consequences

- **A straight line is biased over a night.** Interpolating the find-asteroids straight-line tracklet
  (`vra`, `vdec`, `ra_0`, `dec_0`) is off by up to about 0.1″ for this object, more than 5× the
  ~0.015″ error of a per-quarter measurement, and more for nearer objects (the effect scales as 1/D).
  An export should report measured positions, not points on the fitted line.
- **Per-quarter measurements are unaffected.** Over a ~1 h quarter the curvature is about 0.01″.
- **The curvature is signal, not error.** The MPC fits orbits from the reporting station's position
  (W84), so diurnal parallax is modelled there. A line through the reported points is not expected to
  fit.
- **It gives a distance from one night.** For objects with enough SNR, line + parallax yields a
  single-night distance estimate, as in the references.

## Reproduce

```bash
python plot_line_deviation.py deep-decam-A0b-ccd41-20190402-VR_24.csv
```

This needs astropy, matplotlib and scipy, all in the project's `.venv`. IERS auto-download is
disabled because 2019 is covered by astropy's bundled IERS-B table.
