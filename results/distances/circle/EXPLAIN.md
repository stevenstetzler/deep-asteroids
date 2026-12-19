# Single-night distances from the circular-orbit assumption: how they work, and how well

This is the write-up. `README.md` is the lab notebook, with the per-object tables and figure. The method was
tested three times:
- on seven re-measured results (`circular_orbit.py`, here);
- on 1,980 objects from their ephemerides, side by side with diurnal parallax (`../parallax/ephemeris_survey.py`);
- on all 66,302 putative-real VR tracklets, with an error model from 29,811 matched ones (`catalog/`, on branch
  `catalog-circular-distance`).

Diurnal parallax, which needs no orbital assumption, is in `../parallax/EXPLAIN.md`.

## 1. The idea

A position and two angular rates fix the object's direction and its velocity across the line of sight, at any
trial distance Δ. They don't fix Δ or the radial velocity $\dot\Delta$. **Assume the heliocentric orbit is
circular at this moment.** That adds two conditions, enough to solve for both. This is Ivezić et al. (2001,
AJ 122, 2749, App. A–B, after Jedicke 1996), who used it for SDSS's 5-minute arcs, which are far too short for
parallax.

## 2. Equations

Inputs at the reference time $t_m$:
- the direction $\hat{\mathbf u}$ to $(\alpha, \delta)$, with east and north unit vectors $\hat{\mathbf e}$,
  $\hat{\mathbf n}$;
- the angular rates $\mu_E = \dot\alpha\cos\delta$ and $\mu_N = \dot\delta$ (rad/day), giving
  $\mathbf w = \mu_E\hat{\mathbf e} + \mu_N\hat{\mathbf n}$;
- the observer's barycentric position and velocity $\mathbf O$, $\dot{\mathbf O}$, and the Sun's $\mathbf S$,
  $\dot{\mathbf S}$.

At trial distance Δ the heliocentric state is

$$\mathbf r(\Delta) = \mathbf O - \mathbf S + \Delta\,\hat{\mathbf u}, \qquad
\mathbf v(\Delta) = (\dot{\mathbf O} - \dot{\mathbf S}) + \dot\Delta\,\hat{\mathbf u} + \Delta\,\mathbf w$$

A circular orbit needs $\mathbf v \perp \mathbf r$ and $|\mathbf v|^2 = GM_\odot/|\mathbf r|$. The first condition
fixes the radial velocity:

$$\dot\Delta(\Delta) = -\frac{\left[(\dot{\mathbf O} - \dot{\mathbf S}) + \Delta\,\mathbf w\right]\cdot\mathbf r}
{\hat{\mathbf u}\cdot\mathbf r}$$

The distance is then a root of

$$f(\Delta) = |\mathbf v(\Delta)|^2 - \frac{GM_\odot}{|\mathbf r(\Delta)|} = 0$$

This is the exact-geometry form of the paper's four equations in $(R, i, \Omega, \dot\Delta)$, which the paper
solves iteratively. Roots are found by scanning $f$ on a log grid and polishing each sign change with Brent's
method:
- 3,000 points over 0.01–10 AU in `circular_orbit.py` and the ephemeris survey;
- 2,500 points over 0.01–300 AU in the catalogue.

At each root, the inclination comes from $\mathbf h = \mathbf r\times\mathbf v$ in ecliptic coordinates, and
$R = |\mathbf r|$, which equals $a$ for a circular orbit.

**The observer must be CTIO, not Earth's centre.** The rates are seen from a site moving at ~0.4 km/s because
of Earth's rotation, 10–20% of a main-belt rate at 1–2 AU. Leaving it out moves the roots a lot. For example
1.93 → 1.75 AU; for synthetic 4478565, 0.65 → 0.21/0.35 AU; for 2019 GP3 the near root disappears.
- **From a 2-body fit** (§4.1–4.2), $\mathbf O$ and $\dot{\mathbf O}$ are CTIO's instantaneous position and
  velocity at $t_0$.
- **From a linear tracklet** (§4.3), the rates are the least-squares slope of the apparent motion. So
  $(\mathbf O, \dot{\mathbf O})$ and $(\mathbf S, \dot{\mathbf S})$ are the least-squares lines through CTIO's
  and the Sun's barycentric positions, at the search's exposure times inside the tracklet's span. The reference
  time $t_m$ is the mean of those times.
- **Check:** on 20190602, the circular distances from the two kinds of input differ by a median of 2×10⁻⁵.

**Root choice.** There are usually 2–3 roots.
- Ivezić et al. keep the lowest inclination.
- In the catalogue I keep the root whose $R$ is nearest 2.7 AU, among those with $i < 40°$ (all, if none).
  That is a main-belt prior.
- Within 30° of opposition the two rules pick the same root. At 30–35° the main-belt rule picks the root nearest
  the truth almost as often as an oracle does (`catalog/root_choice.txt`):

  | | lowest inclination | R nearest 2.7 AU | oracle |
  |---|---|---|---|
  | mpchecker within 25% of truth | 19% | 35% | 35% |
  | synthetic within 25% of truth | 27% | 42% | 49% |

- Beyond 35° no root lies near the truth, even for the oracle.

**Debias** (the paper's App. B, calibrated on main-belt objects at |φ| < 15°):

$$R_\text{best} = R_\text{app}\,(1.16 - 0.03\,R_\text{app}), \qquad \sigma_R = 0.28\ \text{AU}$$

$\Delta_\text{best}$ is the far intersection of the line of sight with the sphere $|\mathbf r| = R_\text{best}$:

$$\Delta_\text{best} = -b + \sqrt{b^2 - (|\mathbf O - \mathbf S|^2 - R_\text{best}^2)}, \qquad
b = (\mathbf O - \mathbf S)\cdot\hat{\mathbf u}$$

In the catalogue it is applied only for $R_\text{app} \le 5$ AU, the range it was calibrated on.

**Angle from opposition** (`field_opposition.py`): φ is the ecliptic longitude of the line of sight minus that of
the anti-Sun direction. β is the ecliptic latitude.

## 3. Why it fails

The method is exact only for an object that is on a circular orbit, or moving at circular speed perpendicular to
$\mathbf r$, at that moment. **A few percent of eccentricity moves the root by tens of percent,** because $f(\Delta)$
often crosses zero at a shallow angle: the implied and circular speeds run nearly parallel. Speed ratios at the
true distance:
- 2019 GP3, an eccentric NEO: 0.867;
- 2019 LP27, near aphelion: 0.93;
- synthetic 4478565: 0.983;
- synthetic 2221093: 1.003.

Far from opposition, the observer's own velocity dominates the apparent motion. Then the roots separate from the
truth, or a spurious near-Earth root (~0.18 AU) is the only one.

## 4. Results

### 4.1 Seven re-measured results (`circular_orbit.py`)

Inputs are the position and rates from each result's 2-body fit, with lowest-inclination roots. Errors are from
1,000 draws of the fit covariance.

| object | φ | parallax | circular raw | circular debiased | truth |
|---|---|---|---|---|---|
| example #24 | +25° | 1.94 ± 0.30 | 1.925 | 2.14 | – |
| 2019 GP3 (e 0.46) | +24° | 0.502 ± 0.015 | 0.023 | 0.17 | 0.4946 |
| synthetic 4478565 | +16° | 0.858 ± 0.007 | 0.645 | 0.83 | 0.869 |
| snr_3 ccd42 #0 | +25° | 1.79 ± 0.26 | 2.433 | 2.63 | – |
| snr_3 ccd41 #49 | +25° | 1.89 ± 0.45 | 2.246 | 2.45 | – |
| 2019 LP27 (near aphelion) | +0.4° | 1.19 ± 0.32 | 0.600 | 0.78 (−27%) | 1.0714 |
| synthetic 2221093 | +0.4° | 1.1737 ± 0.0024 | 1.225 | 1.43 (+22%) | 1.1706 |

- **The methods agree for main-belt-like orbits.**
- **The circular method fails for the eccentric NEO,** and misses by 20–30% even at opposition whenever the orbit
  isn't nearly circular at that moment.
- **Debiasing is a population average.** It made the near-circular synthetic worse: +4.7% raw, +22% debiased.

### 4.2 Ephemeris survey: 1,980 objects on 5 nights (`../parallax/ephemeris_survey.py`)

Inputs are the noise-free rates from fits to deep-db ephemerides (lowest-inclination root, grid to 10 AU).
Median |error| after debiasing, for objects within 10 AU:

| night | φ | mpchecker | synthetic |
|---|---|---|---|
| 20190602 A1a | +0.4° | 11.3% | 12.4% |
| 20210903 B1f | +12° | 18.6% | 10.8% |
| 20190507 A0b | −9° | 8.7% | 10.3% |
| 20190928 B1c | −14° | 14.4% | 11.0% |
| 20190402 A0b | +25° | 16.2% | 12.1% |
| **all** | | **13.3%** | **11.4%** |

By true distance, compared with parallax (all objects):

| D | < 1 AU | 1–2 AU | 2–3.5 AU | 3.5–10 AU |
|---|---|---|---|---|
| circular, debiased | 106% | 16.8% | 8.4% | 9.4% |
| parallax σ_D/D | 2.2% | 4.4% | 13.4% | 44% |

- **By eccentricity:** 9.2% for e < 0.1 (raw 6.3%: debiasing hurts circular orbits), 11.4% for e 0.1–0.2,
  15.6% for 0.2–0.3, and 16.8% above 0.3.
- **The angle from opposition matters little over 0–25°:** 12% at 0.4°, 15.5% at 25°.
- **No root:** 13% of objects within 10 AU.
- **A caveat on distant objects.** The survey found "no root for 99% beyond 10 AU", but that is partly an
  artifact: the grid stopped at 10 AU. The catalogue's grid goes to 300 AU.

### 4.3 The catalogue: 66,302 putative-real tracklets (`catalog/`, branch `catalog-circular-distance`)

**Inputs:**
- **Sample:** authoritative band='VR' results passing sigma_v < 0.00025 deg/day, with speed inside the search's
  range.
- **Rates:** each result's own linear tracklet, with the CTIO line observer of §2.
- **Truth** for the 29,811 tracklets matched (< 2″) to mpchecker or synthetic objects: noise-free 2-body fits to
  their ephemerides, at the same exposures.

**The measurement noise in the tracklet rates is irrelevant.** The tracklet rates and the known objects' exact
rates give the same error distribution (median |error| 17.8% vs 17.8% for mpchecker, 14.2% vs 14.1% for
synthetics). All of the error is the circular assumption.

Median |error| by angle from opposition (mpchecker / synthetic):

| \|φ\| | 0–5° | 10–15° | 20–25° | 25–30° | 30–35° | 35–40° |
|---|---|---|---|---|---|---|
| mpchecker | 12% | 14% | 16% | 21% | 43% | 86% |
| synthetic | 10% | 11% | 12.5% | 17.5% | 24% | 42% |

One sixth of the catalogue is at 30–45°: the B1 fields in October 2020, and the B0 fields in September 2021.

**Error model.** The ratio of estimated to true distance, binned by quantities we can observe: the estimate and
|φ| (0–15, 15–25, 25–35, ≥ 35°). It is applied as

$$D_\text{cal} = \frac{D_\text{est}}{\operatorname{median}(D_\text{est}/D_\text{true})}$$

with a 16–84% range. Quality classes:

| quality | tracklets | of which no match | within 25% (mpchecker / synthetic) | median abs. error |
|---|---|---|---|---|
| good: \|φ\| < 35° and 1 ≤ D_est < 6 AU | 55,613 | 31,508 | 76% / 78% | 13% / 12% |
| poor | 7,180 | 3,435 | 50% / 37% | 25% / 35% |
| no root | 3,509 | 1,529 | – | – |

- **Failure modes, all flagged poor:**
  - a spurious ~0.18 AU root when the true root is missing;
  - a wrong far root (6–10 AU) for objects really ~4.5× closer;
  - NEOs within 1 AU, which come out ~2× too far.
- **The main systematic is the calibration population.** At the same estimate and angle, mpchecker and synthetic
  objects need different corrections: for example 1.10 vs 0.91 at 1.5–2 AU, |φ| < 15°. For the unmatched
  good-quality tracklets, the two corrections give distances that differ by 20% (median ratio 0.80). The
  catalogue carries both, plus the combined one. Which applies to faint unmatched objects is still open.
  - Their estimated-distance distribution resembles mpchecker's.
  - But they are 2.5 mag fainter.

## 5. What it means

- **The circular method is a cheap, population-level distance.** It needs no re-measurement and no parallax:
  ~10–15% for main-belt-like objects within ~30° of opposition.
- **It is wrong exactly where a single-night distance matters most:** nearby, eccentric objects. Beyond ~35° from
  opposition it fails outright.
- **It complements diurnal parallax.** Parallax wins within ~2 AU and for bright objects. The circular method wins
  for faint and distant (2–10 AU) main-belt objects. A disagreement much larger than parallax's error flags a
  non-main-belt orbit.
