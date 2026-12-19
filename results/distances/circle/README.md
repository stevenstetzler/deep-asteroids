# Circular-orbit distances (Ivezić et al. 2001) compared with diurnal parallax (`circular_orbit.py`)

*The write-up with the equations and a summary of every test is [`EXPLAIN.md`](EXPLAIN.md); this file is the
detailed record. The seven results, their re-measured centroids and the 2-body model are in
[`../parallax/`](../parallax/README.md).*

SDSS saw each object for only ~5 minutes, which is far too short for parallax. Ivezić et al. (2001, AJ 122,
2749, App. A–B, after Jedicke 1996) instead get a distance by assuming the orbit is circular.

## Method

From the position and angular rates alone, find the distance Δ along the line of sight at which some
radial velocity dΔ/dt makes the heliocentric velocity exactly circular: v ⊥ r and |v|² = GM☉/R.
- **Implementation:** that gives 2 equations in (Δ, dΔ/dt). It is the exact-geometry form of the paper's
  4-equation system in (R, i, Ω, dΔ/dt), which the paper solves iteratively; i and Ω follow from r × v.
  - **Inputs:** the position and rates at t₀ from our night fit (`../parallax/shortarc.py`). They are relative to CTIO's own velocity,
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

## Results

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

## What it means

- **The circular method is a rough main-belt prior** that needs no parallax. Even inside its
  calibration range (φ ≈ 1°), it was off by −27% and +22% for our two objects with truth.
- **It is wrong exactly for the objects where a single-night distance matters most:** nearby, eccentric
  NEOs.
- **Diurnal parallax makes no orbital assumption** and was right in all four cases with truth. Its
  precision depends on the geometry, so it can be weak, as for 2019 LP27.
- **They can be combined.** Where parallax is weak (beyond ~1.5 AU or at low SNR; see the reach section of `../parallax/README.md`),
  the circular solution is a reasonable fallback or prior. Where the two disagree by much more than
  parallax's error, as for 2019 GP3, that flags a non-main-belt orbit.

## Reproduce

```bash
# circular-orbit comparison (about 2 min; reads ../parallax/*.csv; printed output saved as circular_orbit.txt)
python circular_orbit.py > circular_orbit.txt
# angle from opposition of every night/field in deep-db (output field_opposition.csv / .txt)
python field_opposition.py > field_opposition.txt
```

The catalogue of circular distances for every putative-real tracklet, with its error model, is in `catalog/`
(branch `catalog-circular-distance`).
