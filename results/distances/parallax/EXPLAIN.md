# Single-night distances from diurnal parallax: how they work, and how well

This is the write-up. `README.md` is the lab notebook: it has every per-object table, the figures and the
commands to reproduce them. The circular-orbit method, which needs no parallax, is in `../circle/EXPLAIN.md`.

## 1. The idea

CTIO rides on the rotating Earth, so over a night it moves ~±0.86 Earth radii east–west relative to Earth's
centre. An asteroid at distance $D$ shifts against the stars by the reflex of that motion, the diurnal (or
topocentric) parallax. Its amplitude is $\pm 7.6''/D$ (with $D$ in AU), and it varies with hour angle. A straight
line through one night's positions absorbs most of it, but not all. **The curvature left over is proportional
to $1/D$**, so fitting a model that includes the observer's motion gives the distance from one night of
astrometry.

Heinze & Metchev (2015, AJ 150, 124, §5.2–5.3) measured this curvature within one night. Fernandes et al. (2026,
PSJ 7, 76) use the same signal for single-night NEO distances.

## 2. Model (`shortarc.py`)

**Observer.** $\mathbf O(t)$ is CTIO's barycentric position: Earth's barycentric position plus CTIO's GCRS
position (astropy; Blanco telescope at lon −70.80653°, lat −30.16967°, height 2207 m). It includes both Earth's
orbit and its rotation. For the parametrization only, a quadratic in $t$ fitted to $\mathbf O(t)$ over the
night gives $\mathbf O_0 = \mathbf O(t_0)$ and $\dot{\mathbf O}_0$.

**Object.** Six parameters at the mean exposure time $t_0$:

$$\mathbf p = (\alpha_0,\ \delta_0,\ D,\ \mu_E,\ \mu_N,\ \dot D)$$

These are the direction, the distance from CTIO, the angular rates along east and north (rad/day), and the radial
velocity. With $\hat{\mathbf u}_0$ the unit vector towards $(\alpha_0, \delta_0)$, and $\hat{\mathbf e}_0$,
$\hat{\mathbf n}_0$ the local east and north unit vectors, the state is

$$\mathbf X_0 = \mathbf O_0 + D\,\hat{\mathbf u}_0, \qquad
\mathbf V = \dot{\mathbf O}_0 + \dot D\,\hat{\mathbf u}_0 + D\,(\mu_E\,\hat{\mathbf e}_0 + \mu_N\,\hat{\mathbf n}_0)$$

It moves under the Sun's gravity, to second order in $\Delta t = t - t_0$:

$$\mathbf X(t) = \mathbf X_0 + \mathbf V\,\Delta t + \tfrac12\,\mathbf a\,\Delta t^2, \qquad
\mathbf a = -\frac{GM_\odot\,\mathbf r}{|\mathbf r|^3}, \quad \mathbf r = \mathbf X_0 - \mathbf S(t_0)$$

where $\mathbf S$ is the Sun's barycentric position. The change in acceleration (jerk) over a night moves the
object by ~50 m, which is ignored. Light-time is nearly constant over a night, so it only re-labels $t_0$.

**Prediction.** The direction $\mathbf d(t) = \mathbf X(t) - \mathbf O(t)$ is projected gnomonically about the
track's mean direction $\hat{\mathbf c}$, which has local east and north vectors $\hat{\mathbf e}_c$,
$\hat{\mathbf n}_c$:

$$\xi(t) = \frac{\mathbf d\cdot\hat{\mathbf e}_c}{\mathbf d\cdot\hat{\mathbf c}}, \qquad
\eta(t) = \frac{\mathbf d\cdot\hat{\mathbf n}_c}{\mathbf d\cdot\hat{\mathbf c}}$$

A great circle is a straight line in $(\xi, \eta)$. An earlier version used $\Delta\alpha\cos\delta_0$ offsets,
which bend a fast track by up to ~0.1″.

## 3. Fit

- **Data.** Per-exposure SdssCentroid positions re-measured by PR #52's `remeasure.py`, with their errors
  $\sigma_{\xi,i}, \sigma_{\eta,i}$. Flagged centroids are dropped.
- **Objective.** Weighted least squares, minimised with Levenberg–Marquardt:

  $$\chi^2(\mathbf p) = \sum_i \left[\frac{\xi_i - \xi(t_i;\mathbf p)}{\sigma_{\xi,i}}\right]^2 +
  \left[\frac{\eta_i - \eta(t_i;\mathbf p)}{\sigma_{\eta,i}}\right]^2$$

  The fit starts from $D \in \{0.05, 0.1, 0.2, 0.4, 0.7, 1, 1.5, 2.5, 4, 8\}$ AU, and keeps the best solution
  with $D > 0$.
- **Outliers.** An exposure is dropped if its residual is more than 5 times the robust scatter
  ($1.4826\times$ the median absolute normalised residual). They are dropped one at a time, refitting after
  each.
- **Errors.** $\mathrm{Cov}(\mathbf p) = (J^\top J)^{-1}\max(1, \chi^2/\nu)$, where $J$ is the Jacobian of the
  normalised residuals and $\nu = 2N - 6$.
- **Is there parallax at all?** Hold the distance at 100 AU (essentially no parallax), refit the other five
  parameters, and compare: $\Delta\chi^2 = \chi^2(D{=}100) - \chi^2_{\min}$. $\sqrt{\Delta\chi^2}$ is roughly
  the significance of $1/D > 0$.
  - This replaced a comparison with a geocentric observer at free $D$. That comparison can fall into spurious
    near-Earth solutions (e.g. 0.023 AU), where the object's own perspective acceleration mimics the curvature.
- **Elements.** The fitted state gives the heliocentric $(\mathbf r, \mathbf v)$, and from them the osculating
  $a, e, i$.

**Validation on noise-free tracks:**
- JPL Horizons' track of 2019 GP3 at the 104 exposure times gives $D = 0.4947$ AU vs Horizons' 0.4946, with
  residuals of 0.005 mas.
- Tracks rebuilt from deep-db's synthetic state vectors give $D$ to ≤ 0.0005 AU.
- In the ephemeris survey (§6), fits to 25 deep-db mpchecker tracks match Horizons' distance to ≤ 0.07% within
  5 AU.

## 4. How big the signal is

At geocentric latitude $\varphi'$ and distance $\rho$ from Earth's centre (in Earth radii), an object at hour
angle $H$ and declination $\delta$ is displaced by

$$\Delta_E = -\frac{\pi_\oplus}{D}\,\rho\cos\varphi'\,\sin H, \qquad
\Delta_N = -\frac{\pi_\oplus}{D}\left(\rho\sin\varphi'\cos\delta - \rho\cos\varphi'\sin\delta\cos H\right)$$

Here $\pi_\oplus = 8.794''$. At CTIO $\rho\cos\varphi' = 0.865$, so the full swing is $\pm 7.6''/D$.

A line removes the offset and the linear term. Expanding about the night's central hour angle $H_0$, over a span
$\Delta H$ in radians:
- the quadratic residual is $\approx (7.6''/D)\,0.037\,\Delta H^2\,|\sin H_0|$ east, and the same factor times
  $|\sin\delta\cos H_0|$ north;
- the cubic residual is smaller: $\approx (7.6''/D)\,0.0032\,\Delta H^3\,|\cos H_0|$ east.

**A 4 h night keeps only ~1% of the swing, about $0.1''/D$.** That is measured on the example night: 0.083″ vs
0.079″ predicted.

**Only the cross-track part measures distance.** A changing distance makes the object speed up or slow down along
its own track (the $\dot D$ term). That is a quadratic along the direction of motion, so the fit absorbs the
along-track part of the curvature.

## 5. Sensitivity: Fisher matrix and $S_\text{eff}$ (`reach.py`)

The model is nearly linear in $k = 1/D$. With $J$ the Jacobian of the normalised model with respect to
$(\alpha_0, \delta_0, k, \mu_E, \mu_N, \dot D)$,

$$\sigma(1/D) = \sqrt{\left[(J^\top J)^{-1}\right]_{kk}} = \frac{\sigma}{S_\text{eff}\sqrt N}, \qquad
\frac{\sigma_D}{D} = D\,\sigma(1/D), \qquad D_\text{max}(n\sigma) = \frac{S_\text{eff}\sqrt N}{n\,\sigma}$$

Here $\sigma$ is the per-axis error per exposure. **$S_\text{eff}$ (arcsec at 1 AU) is the rms of the parallax
signal $\partial\text{model}/\partial k$ after projecting out everything the other five parameters can absorb.**

$S_\text{eff}$ depends only on the night's geometry: the span, the hour angles, the declination and the axis of
motion. It is independent of $D$ (0.098 → 0.095″ from 0.3 to 3 AU).

Simulating each measured night reproduces its $S_\text{eff}$: 0.108/0.108, 0.115/0.109, 0.024/0.023 and
0.174/0.183″ (measured/simulated).

| per-exposure σ | σ(1/D) | 10% distance out to | 3σ detection out to |
|---|---|---|---|
| 0.03″ | 0.031 AU⁻¹ | 3.2 AU | 10.7 AU |
| 0.065″ (SNR 70 plus a 0.05″ floor) | 0.068 AU⁻¹ | 1.5 AU | 4.9 AU |
| 0.09″ (SNR ~12) | 0.094 AU⁻¹ | 1.1 AU | 3.6 AU |
| 0.2″ | 0.21 AU⁻¹ | 0.48 AU | 1.6 AU |
| 0.4″ (SNR 2–3) | 0.42 AU⁻¹ | 0.24 AU | 0.8 AU |

The table is for a reference night of 4.2 h, $N = 100$, $H_0 = +0.9$ h, δ = −12° and motion axis 160°, which
has $S_\text{eff} = 0.096''$.

**How the geometry matters:**
- **Nights centred on transit:** 0.04–0.09″ for any axis of motion.
- **Nights well off transit:** up to ~0.3″ for motion with a north–south component, ~0.05″ for east–west
  motion.
- **Night length:** $S_\text{eff}$ grows roughly as span² to span³ (0.069″ at 4 h, 0.32″ at 8 h, at δ = −15°).
- **Declination:** southern fields do better at transit (0.034″ at δ = 0° vs 0.124″ at δ = −30°, 4 h).

## 6. Results

### Seven re-measured results

| object | truth | fitted D | Δχ² (D = 100 AU) |
|---|---|---|---|
| ADES example #24 (SNR 12) | – | 1.95 ± 0.30 AU | 40 |
| 2019 GP3 (SNR 71, φ +24°) | 0.4946 (Horizons) | 0.502 ± 0.015 (+1.5%) | 3,061 |
| synthetic 4478565 (SNR 1012) | 0.870 (injected track) | 0.858 ± 0.007 (−1.4%) | 41,387 |
| snr_3 ccd42 #0 (SNR 15) | – | 1.79 ± 0.26 | 48 |
| snr_3 ccd41 #49 (SNR 7) | – | 1.89 ± 0.45 | 17 |
| 2019 LP27 (SNR 35, φ +0.4°) | 1.0714 (Horizons) | 1.19 ± 0.32 (+0.4σ) | 14 |
| synthetic 2221093 (SNR 315, φ +0.4°) | 1.1706 (injected track) | 1.1737 ± 0.0024 (+0.3%) | 228,893 |

- **The curvature is detected in all seven,** and **the distances are right** for all four with truth.
- **The direction of motion can make a bright object weak.** 2019 LP27 and synthetic 2221093 share the night,
  field and hour angles. But 2019 LP27's motion axis (143° from east toward north) puts most of its 0.4″
  curvature along-track, so $S_\text{eff}$ is 0.03″ against 0.17″, and its distance is good only to 27%.
- **High SNR reveals a per-exposure floor.** For 2019 GP3 the exposures scatter about the truth track as much as
  about the fit, with χ²/ν ≈ 3. About 0.05″ in quadrature accounts for that: the SdssCentroid errors are ~1.7×
  too small at SNR ~70 for a trailed object.
- **One night's state gives inclination well** (8.94 ± 0.32° vs 8.85°; 15.20 vs 15.23°). a and e are biased by
  ~1.5–2σ, because $\dot D$ is constrained only through the small perspective acceleration.

### Ephemeris survey: 1,980 objects on 5 nights (`ephemeris_survey.py`)

This predicts the error distribution without re-measuring anything.

**Method:**
1. **Objects:** every mpchecker or synthetic object matched (< 1″) to a search result on five nights. Together
   they span the angle from opposition φ from 0.4° to 25°, and night lengths of 2.5–4.2 h.
2. **Truth:** a noise-free fit (§3) to the object's deep-db ephemeris positions at the night's exposures. Every
   fit has rms < 1 mas.
3. **Per-exposure error model,** calibrated on the seven re-measured objects (scatter ~0.25 dex):

   $$\text{SNR} = 5\times10^{-0.4(m - 24.35)}, \qquad \sigma = k/\text{SNR}$$

   - $k = 0.85''$ for synthetics, which are injected untrailed;
   - $k = \max(0.85,\ 0.3 + 0.75 L)''$ for real objects, where $L$ is the trail length in a 120 s exposure;
   - a second scenario adds a 0.05″ floor in quadrature.
4. **Errors:** the Fisher $\sigma(1/D)$ at the true geometry, and 10 noisy realisations through the full fit.

**Horizons check:** 25 mpchecker objects, 5 per night at the minimum, quartiles and maximum of D.
- Within 5 AU, the fitted D matches Horizons to ≤ 0.07%, and a, e, i to ~0.001.
- Distant objects keep the right D but get wrong one-night elements.

Median σ_D/D for objects within 10 AU:

| night | φ | span | median S_eff | mpchecker | + 0.05″ floor | synthetic | + floor |
|---|---|---|---|---|---|---|---|
| 20190602 A1a | +0.4° | 4.0 h | 0.080″ | 2.7% | 12.2% | 32.5% | 42.6% |
| 20210903 B1f | +12° | 2.5 h | 0.027″ | 8.2% | 40.9% | 46.2% | 91.5% |
| 20190507 A0b | −9° | 3.5 h | 0.035″ | 8.3% | 30.4% | 34.1% | 78.2% |
| 20190928 B1c | −14° | 3.9 h | 0.063″ | 3.1% | 14.4% | 43.2% | 55.5% |
| 20190402 A0b | +25° | 4.2 h | 0.103″ | 3.2% | 10.8% | 19.2% | 27.8% |
| **all** | | | 0.056″ | **4.6%** | **18.5%** | **30.0%** | **48.2%** |

By true distance, all objects:

| D | < 1 AU | 1–2 AU | 2–3.5 AU | 3.5–10 AU | > 10 AU |
|---|---|---|---|---|---|
| median σ_D/D | 2.2% | 4.4% | 13.4% | 44% | > 100% |
| detected at > 3σ | 100% | 95% | 73% | 40% | 0% |

- **The noisy fits confirm the Fisher errors:** pull rms 0.93–1.07, and no bias, wherever the distance is
  detected.
- **Brightness and distance dominate.**
  - Bright mpchecker objects get a median 4.6% (74% better than 10%).
  - Fainter synthetics (σ ≈ 0.03–0.07″) get 30%.
- **Night length is the next biggest factor.** The 2.5 h night has a third of the usable curvature, and ~3×
  the error, of the 4 h nights.
- **The per-exposure floor is the main unknown.** A 0.05″ floor turns the mpchecker median from 4.6% into 18.5%.
- **Eccentricity doesn't matter** (5.7–10% for e < 0.3), except through brightness and distance.

## 7. What it means

- **For bright objects, a single DEEP night gives distances good to ~5–15% out to ~2 AU, and to ~2% within
  1 AU.** It assumes nothing about the orbit, so it works for eccentric NEOs, where the circular method fails
  (`../circle/EXPLAIN.md`).
- **At the faint end (SNR 2–3, σ ≈ 0.3–0.5″) it is an NEO tool:** a detection within ~1 AU, and a 10% distance
  only within ~0.25 AU. Stacking can't help, since √N is already in the formula.
- **Geometry matters as much as SNR.** A night that straddles transit, or motion across the curvature, is worth
  several times an unlucky one.
- **For publishing (#51/#52):**
  - Interpolating a straight-line tracklet is biased: by up to 0.1″ at 2 AU and 0.5–0.6″ within 1 AU.
  - Per-quarter straight lines need a curvature term for near or bright objects.
  - The curvature is signal: the MPC fits orbits from the station's position.

**Not established:**
- the size and dependence of the per-exposure floor (from 2019 GP3 alone);
- the error model's 0.25 dex scatter;
- the cause of the missing exposures (31 of 2019 GP3's 104).
