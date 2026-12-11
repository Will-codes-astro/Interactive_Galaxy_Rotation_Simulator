# Physics reference

This file lists the equations the code uses, what each symbol means, its units,
and the function that implements it. Read it before changing any calculation.
Data columns and file formats are covered in [DATA_DICTIONARY.md](DATA_DICTIONARY.md).

Where it says "page JS", the code is inside `HTML_TEMPLATE` in
`generate_interactive_html.py`. To find a function there, search for `function <name>`.

## Units and constants

The code works in astronomical units: **kpc, km/s, M☉, Myr**. It only
converts to SI for MOND.

| Symbol | Value | Units | Where |
|---|---|---|---|
| G | 4.30091 × 10⁻⁶ | kpc (km/s)² M☉⁻¹ | `G_KPC_KMS2_PER_MSUN` (generator), `G` (page JS) |
| H₀ | 0.07 (= 70 km/s/Mpc) | km/s/kpc | `H0_KMS_PER_KPC`, `H0` |
| ρ_crit = 3H₀²/(8πG) | ≈ 136 | M☉/kpc³ | computed inline (`_nfw_velocity`, `nfwVelocityModel`) |
| 1 km/s | 1.0227121650537077 × 10⁻³ | kpc/Myr | `KM_S_TO_KPC_MYR` |
| 1 kpc/Myr | 977.8 | km/s | `KPC_PER_MYR_TO_KMS` |
| 1 kpc | 3.08567758 × 10¹⁹ | m | `M_PER_KPC` |
| a₀ (MOND) | 1.2 × 10⁻¹⁰ (default) | m/s² | `MOND_A0_DEFAULT` (Milgrom 1983; value as in Famaey & McGaugh 2012) |

The analysis scripts use the same G-free conversions. `simulate_baryonic_orbits.py`
rounds km/s→kpc/Myr to 0.00102271.

## Observations versus models

| Quantity | Kind | Meaning |
|---|---|---|
| V_obs ± σ | **Observation** (SPARC) | measured circular speed and its 1σ error |
| V_gas, V_disk, V_bulge | **Derived from observations** (SPARC mass models) | speed each component would produce alone; V_disk and V_bulge are for M/L = 1 |
| Υ_disk = 0.5, Υ_bulge = 0.7 | **Assumption** (3.6 μm averages; Lelli, McGaugh & Schombert 2016; McGaugh & Schombert 2014) | mass-to-light ratios. They are fixed, not fitted, except in the MOND best-fit search |
| V_bar | **Model** (from the above) | total visible-matter speed |
| V_halo, V_MOND, V_model | **Model prediction** | dark-matter or modified-gravity speed |

Every curve or column whose name has no `obs` in it is a model.

## Baryonic (visible-matter) speed

V_bar² = V_gas·|V_gas| + Υ_disk·V_disk² + Υ_bulge·V_bulge²

- **Keep the sign of V_gas.** A negative SPARC V_gas is real: at small radii the
  gas pulls outwards. Never use V_gas². The physics checks scan all Python for this.
- If the sum is negative, V_bar is set to 0 (`max(0, …)`).
- Implemented in: `_chi_squared` (generator); `sparcBaryons` / `baryonsFor` / `applyBaryonState`
  (page JS); `analyse_galaxy` (`analysis/baryonic_baseline.py`);
  `simulate_baryonic_orbits.py`; `_load_sparc_profile` (Blender).
- Between SPARC radii the page interpolates linearly (`baryonicVelocity`).
  Inside the first radius V rises linearly from 0 (solid-body assumption).
  Beyond the last radius V_bar ∝ r^(−1/2) (Keplerian: all visible mass enclosed).
  The offline orbit script uses PCHIP interpolation with the same two edge rules.

## NFW dark-matter halo (Navarro, Frenk & White 1996)

Parameters: M₂₀₀ (M☉), the mass inside r₂₀₀, and the scale radius r_s (kpc).

- r₂₀₀ = [3M₂₀₀ / (4π · 200 ρ_crit)]^(1/3), the radius where the mean density is 200 ρ_crit
- c = r₂₀₀ / r_s (concentration)
- f(x) = ln(1 + x) − x/(1 + x)
- M(<r) = M₂₀₀ f(r/r_s) / f(c) for r < r₂₀₀; **M(<r) = M₂₀₀ for r ≥ r₂₀₀**.
  This is a truncation assumption: the halo is treated as ending at r₂₀₀.
- V_halo² = G M(<r) / r
- V_model² = V_bar² + V_halo² (the contributions add in quadrature)

Implemented in: `_nfw_shape`, `_nfw_velocity` (generator) and `nfwVelocityModel` (page JS).

## Standard values and best realistic fits (the "Best realistic fits" switch)

Will's choice (15 Nov 2026, later the same day): every model uses the same
settings. With the switch **off** (the default), visible matter only, the NFW
halo and MOND all use SPARC's standard Υ_disk = 0.50, Υ_bulge = 0.70, distance
and inclination, so the visible-matter curve is identical in every mode. The
halo fit then tunes only M₂₀₀ and r_s (`best_fit.nfw_standard`, from `fit_nfw`
with `_standard_settings`, paying for its concentration as below), and
MOND tunes nothing. With the switch **on**, the NFW and MOND best fits below
also tune Υ, D and i under the same rules; MOND keeps a₀ at 1.20 × 10⁻¹⁰. This replaced
a set-up where NFW opened at its best fit but MOND at its plain prediction,
which compared NFW's best case with MOND's untuned one.

### Best realistic fits

Will's choice (15 Nov 2026): each best fit is the closest fit a model can reach
using only physically realistic values. It replaced the old starting fit (fixed
Υ, a 1 km/s error floor) and the page's MOND grid search (Υ_disk up to 1.5,
a₀ from 0.3 to 4 × 10⁻¹⁰).

**The published method (Will's choice, 10 Dec 2026).** Until then every value
had a hard limit at 2σ and a₀ could move within 1.20 ± 2 × 0.02. A fairness
check across all 175 galaxies (open question 10) found that hard walls held MOND
back more than the halo, so both models now follow the method Li et al. use for
SPARC (2018 for the RAR/MOND, 2020 for halos): each uncertain value x has a
Gaussian prior about its typical value x₀, and the fit minimises χ² + P, with

P = Σ ((x − x₀) / σₓ)²

over the values it tunes (in dex for Υ and c; `_prior_penalty`, plus the
concentration term in `fit_nfw`). One σ away costs 1, two cost 4, three cost 9.
Hard walls at `FIT_LIMIT_SIGMA` = 3σ keep every value realistic: Li et al. use
the priors alone, so the walls are this site's addition. P is stored as each
fit's `penalty` and counted in AIC (Model comparison: AIC).

| Value | Prior (1σ) | Walls (3σ) | Source |
|---|---|---|---|
| Υ_disk | 0.50, 0.1 dex | 0.25 to 1.00 | 0.5 at 3.6 μm (McGaugh & Schombert 2014); 0.1 dex, the prior width in Li et al. (2018, §2) |
| Υ_bulge (only galaxies with a bulge) | 0.70, 0.1 dex | 0.35 to 1.40 | as above |
| Distance D | D_SPARC ± e_D | D_SPARC ± 3 e_D | SPARC Table 1 (`table1.mrt`); Li et al. (2018) |
| Inclination i | i_SPARC ± e_i | i_SPARC ± 3 e_i, at most 90° | SPARC Table 1; Li et al. (2018) |
| NFW concentration c = r₂₀₀/r_s | c(M₂₀₀), 0.11 dex | c(M₂₀₀) × 10^(±0.33): 0.47 to 2.1 × | Dutton & Macciò (2014), eq. 8, intrinsic scatter 0.11 dex (§4.1); Li et al. (2020) use 0.11 dex about Macciò et al. (2008) |
| NFW M₂₀₀ | none (flat) | presets: 10¹⁰ to 10¹³ M☉ with r_s in the slider's 5 to 60 kpc; all 175: V₂₀₀ 10 to 500 km/s (3 × 10⁸ to 4 × 10¹³ M☉) | Li et al. (2020), flat prior 10 < V₂₀₀ < 500 km/s |
| MOND a₀ | fixed at 1.20 × 10⁻¹⁰ m/s² | – | McGaugh, Lelli & Schombert (2016, §III); Li et al. (2018) fix g† = 1.20 in their main fits: "Allowing g† to vary from galaxy to galaxy does not improve the fits." (§5) |

Not adopted (Will chose the plain priors, 10 Dec 2026): Li et al. (2020)'s
stricter ΛCDM test, which also ties a halo's mass to its stars (Moster et al.
2013, 0.15 dex). In the fairness check it moved the count to 95 halo, 55 MOND.

- **Distance and tilt.** A distance D scales every radius by f = D/D_SPARC and
  every squared visible-matter speed by f (mass ∝ D², radius ∝ D). An
  inclination i scales the measured speeds and their errors by
  s = sin i_SPARC / sin i (Li et al. 2018, eq. 5). Dividing the model by s
  instead gives the same χ², so the page leaves SPARC's points where they are
  and draws the model as V_model(r·f)/s (`frameOf`, `fitFrame`, `mondModelVelocity`).
- **Search** (`_minimise_in_box`, on χ² + P): a grid of 5 values per parameter,
  then a pattern search from the 4 best grid points. On 15 Nov 2026 this matched a
  25⁴ brute-force grid for the MOND fits of UGC 128, NGC 3198 and NGC 2403 to
  within 0.1 in χ². On 10 Dec 2026, against the global minimum of χ² + P that
  `analysis/fit_uncertainties.py` finds with differential evolution: the MOND
  fits are within 0.05 except UGC 128 (1.3); the NFW fits, snapped to the
  sliders, are up to 5.3 above (NGC 2403's best fit). NGC 3109's NFW best fit,
  on two walls, came out 0.5 below the global search, so its ranges are slightly
  wide. None of this changes a winner. D and i are partly degenerate, so their
  fitted values are less certain than the χ².
- **Snapping (presets only).** The NFW halo is snapped to the slider steps (10¹⁰ M☉, 0.5 kpc)
  and Υ, D and i are then refitted with the halo fixed, so the page shows the
  fit exactly. The physics checks confirm that the page's χ² matches the
  generator's (`chi2` in `galaxies.js`). The all-SPARC scores use
  `fit_nfw(display=False)`: no snapping and the wider mass range.
- **On the page.** Fit halo to data (and loading a preset) applies the halo
  fit for the switch's state (`nfwFitOf`): the standard-values halo, or the NFW
  best fit's halo, Υ, D and i. They stay while the halo sliders move, until
  Visible matter only returns to SPARC's standard values. Turning the switch on
  in MOND mode applies the MOND best fit. Visible matter only always uses
  SPARC's values.
- **At a wall.** A fitted value within `LIMIT_TOLERANCE` (0.1 %) of its range
  from a wall is recorded in the fit's `at_limit` (`_limits_hit`), and the
  Scorecard marks it "at limit". The NFW halo is checked after snapping, which
  can move it a little past a limit (NGC 2403's concentration is 0.004 dex over).
- Implemented in: `fit_nfw`, `fit_mond`, `_realistic_settings`, `_prior_penalty`,
  `_chi_squared` (generator; `FIT_METHOD` records the rules in both results files); `activeFit`, `applyBaryonState`, `scoreGalaxy` (page JS).

### Uncertainty of the fitted values

Will's choice (27 Nov 2026): each value a best fit tunes (M₂₀₀, c, Υ, D, i; a₀ too
until 10 Dec 2026) gets a 1σ range from the **profile χ²**, since 10 Dec 2026 of
χ² + P. The value is held at a trial value and every other tuned value is
refitted; the range is where the refitted total has risen by
Δχ² = max(1, χ²_ν) above the minimum (χ²_ν = χ²_min/(N − k), k as below). Δχ² = 1 is
the textbook 1σ range for one value (Avni 1976, ApJ 210, 642); multiplying by χ²_ν is the same as scaling
every error bar by √χ²_ν, the usual correction when a model does not fit to within
the errors, which otherwise gives misleadingly narrow ranges. A range that reaches
a wall stops there (`uncertainty_cut`), so it is the range within the
walls, not the full statistical one. The halo is profiled in log M₂₀₀ and log c.
Its limits (c within 3× the scatter of the Dutton & Macciò value for its mass, and
r_s within the slider's range) tie M₂₀₀ and c together, so they are not ends of
either value's own range: a halo end where the fully refitted halo sits within 1 %
of one of them is recorded in `uncertainty_halo_limit` (added 27 Nov 2026, after a
check found NGC 2403's and UGC 128's NFW ends on the c limit and NGC 7331's standard
halo held at r_s = 60 kpc, unlabelled). The number is unchanged; the tooltip says
the range could reach further without that limit.
- **Poor fits:** scaling the errors by √χ²_ν assumes the model's shape is right and
  only the error bars are too small. For a poor fit (χ²_ν ≥ 10, the red badge) that is
  doubtful (e.g. UGC 128 in MOND, χ²_ν ≈ 59), so the tooltip warns that the range
  should be treated with caution.

- **Computed offline** by `analysis/fit_uncertainties.py` with SciPy's differential
  evolution (a global optimiser) for every refit, into `results/fit_uncertainties.json`.
  Each end is bisected to 1 % of its distance from the best value. A local search was tried first in the generator
  (its pattern search, then Powell's method): checked against differential
  evolution on 27 Nov 2026, both missed fits along the curved valleys where D, i and
  Υ trade off, so some ranges came out too narrow. The global search takes minutes,
  so the generator only reads the file (`with_uncertainties`) and stops if a fit's
  χ² no longer matches the one the ranges were measured on.
- The minimum is the global one, so for the NFW fits it can be a little below the
  page's χ², whose halo is snapped to the slider steps; the snapped value can then
  sit slightly off-centre in its range.
- **Shown** in the Scorecard's full table as value +up/−down (`withRange`, page
  JS). The tooltip gives only the range, any limit and the poor-fit note; the method is
  explained once in the "What the small ± numbers mean" fold under the full table.
- Assumes Gaussian, independent errors, like χ² itself; D and i are partly
  degenerate, so their ranges are wide and correlated (a range is for one value
  with the others free, not a joint region).
- **Checked** on 27 Nov 2026 by a separate script (not committed): at 3 % of each
  range inside and outside every end not at a limit, a fresh global search (or an
  exhaustive scan when one value is left free) found a fit within Δχ² inside and
  none outside, for all 54 ends.

### Every SPARC galaxy (Scorecard, "Does it hold for all 175 SPARC galaxies?")

Added 3 Dec 2026 at Will's request. `analysis/fit_all_sparc.py` runs the generator's own
`fit_nfw`, `fit_mond` and `_chi_squared`, unchanged, on all 175 SPARC galaxies: visible
matter only and plain MOND (k = 0), the standard-values halo fit (k = 2) and both best
realistic fits (k as above). It changes no model or constant. Since 10 Dec 2026 its halo
fits use the wider, unsnapped search (`fit_nfw(display=False)`, as Li et al. 2020), so a
preset's halo χ² there can be a little lower than the site's; its MOND fits are the site's
own, and the generator stops if they or `FIT_METHOD` no longer match. χ²_ν is left out
when N ≤ k (10 galaxies for the NFW best fit). These galaxies are scored
only; none is in the simulator or the 3D view.

- **Summary statistic: the median** χ²_ν per model, with counts of close / rough / poor
  (the site's own cut-offs). The mean is also recorded and quoted on the page: χ²_ν runs
  from below 0.1 to over 1000, so a mean is set by the few worst galaxies (presentation choice).
- **Groups** (presentation choices, not published classes): Hubble type T 0–3, 4–7, 8–11;
  stellar mass 0.5 × L[3.6] (the profile card's rough estimate) cut at 0.5, 5 and 50 × 10⁹ M☉.
- **Quality**: the summary is repeated without SPARC's 12 Q = 3 galaxies. McGaugh, Lelli &
  Schombert (2016) also drop i < 30° for their 153-galaxy sample; that cut is not applied here.
- Results (10 Dec 2026, published method), median χ²_ν, all 175: visible 85.2, plain MOND
  10.5, NFW standard 1.66, NFW best 1.82, MOND best 2.18. Close fits: 5, 20, 94, 89 (of 165),
  84. A value at a wall: 36 NFW standard fits (mostly c), 38 NFW best, 56 MOND best (Υ_disk in 39).
- Before (3 Dec 2026, hard 2σ limits): NFW standard 2.19, NFW best 1.59, MOND best 2.65;
  close fits 81, 93 (of 165), 70 (of 171).

**Halo stability band**: in the sandbox, a warning shows when c is outside 3–25
(`STABLE_CONCENTRATION`). This range is a rule of thumb, not a published cut.

## Typical halo for a stellar mass (sandbox)

- **Stellar-to-halo mass relation** (Moster et al. 2013, z = 0):
  M*/M_h = 2N [(M_h/M₁)^(−β) + (M_h/M₁)^γ]⁻¹, with log M₁ = 11.59, N = 0.0351,
  β = 1.376, γ = 0.608. The code inverts it by bisection to get M₂₀₀ from M*.
  Page JS: `stellarMassOfHalo`, `haloMassFromStellar`.
- **Mass–concentration relation** (Dutton & Macciò 2014):
  log₁₀ c₂₀₀ = 0.905 − 0.101 log₁₀[M₂₀₀ / (10¹² h⁻¹ M☉)], with h = 0.7.
  Then r_s = r₂₀₀ / c. Page JS: `concentrationOf`, `baselineHalo`.

## MOND (Milgrom 1983)

g = g_N / (1 − e^(−√(g_N/a₀))),  where g_N = V_bar²/r (SI), and V_MOND = √(g r)

This is the radial acceleration relation's interpolating function (McGaugh, Lelli &
Schombert 2016, eq. 4). **Will's choice (17 Nov 2026)**, replacing the "standard"
μ(x) = x/√(1 + x²) (Famaey & McGaugh 2012), because a₀ = 1.20 ± 0.02 was measured
with this function on the same SPARC data, and Li et al. (2018), whose realistic
fitting method the site follows, fit with it too. In the transition it is close to the
"simple" μ(x) = x/(1 + x) (Famaey & Binney 2005), and at high g_N its boost dies away
exponentially, like the standard μ. The code uses −expm1(−x) for 1 − e^(−x) so tiny
g_N keeps full precision. Method shows plain MOND's χ²_ν with both functions
(`mond_formula_table`; `_mond_boost_standard` exists only for that table). On
17 Nov 2026 (standard → RAR): NGC 3198 21.3 → 13.4, NGC 2403 338 → 75.6,
NGC 7331 4.70 → 35.8, UGC 128 115 → 97.0; across all 175 SPARC galaxies the
median χ²/N barely moves (9.9 → 10.5).

- No halo is used in MOND mode (M₂₀₀ = 0).
- The limits are checked by the physics checks: g → g_N when g_N ≫ a₀, and
  V⁴ → G M a₀ when g_N ≪ a₀.
- **MOND best fit** (Best realistic fits on): `fit_mond` (generator), a₀ fixed at 1.20 × 10⁻¹⁰ and Υ, D, i under the priors and walls above.
- Implemented in `mondVelocity`, `mondModelVelocity` and `extraVelocityModel`
  (page JS), and `_mond_velocity` (generator, used only by the fit).
- **MOND boost shading (display only):** with MOND on, for every galaxy (preset
  or sandbox), the rotation curve's speed panel is shaded gold with opacity
  proportional to MOND's speed boost V_MOND/V_bar − 1 at each radius:
  `MOND_ZONE_ALPHA_PER_BOOST` × boost (0.2, so a 1% boost gives opacity 0.002,
  all but invisible), capped at `MOND_ZONE_ALPHA_MAX` (0.4, a 200% boost). The
  boost uses `mondVelocity`, so the same interpolating function as the MOND curve,
  with g_N = V_bar²/r in the same distance and tilt frame and the same a₀ (so it
  follows the best fit when that is on); ln g_N is interpolated linearly between
  radii. There is no line or ring (Will's choice, 22 Nov): MOND has no switch-on
  point. a₀ is where the boost changes from dying away (roughly as e^(−√(g_N/a₀))
  above it) to growing without limit (V_MOND/V_bar → (a₀/g_N)^¼ far below it).
  Speed boost: ≈2.2% at g_N = 10a₀, 10% at 3a₀, 26% at a₀, 92% at a₀/10, 224% at
  a₀/100; a 1% boost needs g_N ≈ 15a₀. At SPARC's standard values (M/L 0.5 disk,
  0.7 bulge) every measured radius of all five galaxies is boosted at least 4%
  (smallest: NGC 7331 at 2.7 kpc, g_N ≈ 6.4a₀, +11 km/s against a ±20 km/s error;
  NGC 3198 17%, NGC 2403 26%, UGC 128 95%, NGC 3109 144%), so the gold covers every graph, faint
  at the centre. Checked from SPARC Table 2 via `analysis/sparc_data.py`, 22 Nov 2026.
  This is a visual choice, not a model result. The 3D view's gold plane
  (`setMondZone3D`, "Where MOND acts" switch) uses the same shade (`mondZoneLevel`)
  at each radius, holds the last shade beyond the data and fades out by 1.6 × the
  last radius. `mondZoneLayout` (page JS); it changes no model numbers.

**a₀ slider (25 Nov 2026).** In MOND mode the simulator has a slider for a₀
(0.1 to 10 × 10⁻¹⁰ m/s², log scale; `#mondA0Slider`, `a0Manual` in page JS) so a
visitor can see what the constant does: a smaller a₀ shrinks the boost, so the
outer speeds fall (far out, v⁴ = G M a₀). It changes only the page's live model
and orbits, never the Scorecard or the best fits, which keep the measured a₀ or
their fitted one. The physics check "MOND a0 slider moves the stars" guards it
(a₀ ÷ 10 for NGC 3198: outer model speed × 0.61, stars move 13.5 kpc on average).

## Goodness of fit

χ² = Σᵢ [(V_obs,i − V_model,i) / σᵢ]²,  χ²_ν = χ² / (N − k)

k is the number of values tuned to the galaxy (`MODEL_TUNED_VALUES` in the
generator, read by `tunedCount` and `reducedChi` in page JS, and by
`tuned_count_text` for the k values quoted on the page): 2 for the NFW halo (M₂₀₀, r_s) or 0 for the MOND best fit (a₀ is fixed since 10 Dec 2026), plus
the galaxy settings a best fit tunes (`tuned_settings`: Υ_disk, D, i, and
Υ_bulge where there is a bulge). Visible matter only and MOND at the default a₀
use SPARC's values, so k = 0, and the standard-values halo fit k = 2. MOND with a₀ set by hand on
the simulator's slider (`mondTuned`, 25 Nov 2026) has k = 1, as the halo's two sliders count 2; with
Best realistic fits on, a hand-set a₀ adds 1 to the MOND best fit's k (`updateChi`). So the NFW best fit has k = 5 (6 with a bulge) and
the MOND best fit k = 3 (4). Υ, D and i count fully here even though their priors
hold them near SPARC's values; both best fits are counted the same way. Will chose this rule on 14 Nov 2026 so that the two
models are compared fairly; before that the page used N − 2 in every mode. A
halo set by hand with the sliders still counts its 2, plus the fit's settings
while they are applied.

This is calculated only at measured SPARC radii and only for preset galaxies
(`updateChi` for the fit badge, `scoreGalaxy` for the scorecard).

### Model comparison: AIC

AIC = χ² + P + 2k (Akaike 1974; the Gaussian-likelihood form, dropping a constant
that is the same for every model on a galaxy, with P the prior points above as part
of the fit's cost). Here k counts only the values an idea tunes for itself
(`AIC_OWN_VALUES`): 2 for the halo (M₂₀₀, c) and 0 for MOND. The inputs both ideas
share (Υ, D, i) are charged through P instead; counting them in k as well would charge
them twice, and that costs MOND more, because MOND has no halo to adjust and needs
its best fit more often (Will's choice of method, 10 Dec 2026: the counting of the
fairness test he chose from; open question 13).
The Scorecard's "Which idea wins on each galaxy?" table (`aicOf`,
`aicRowHtml`; Will's decision, 3 Dec 2026, in answer to open question 9) takes,
for each idea, the lower AIC of its standard values and best realistic fit
(`AIC_IDEA_FITS`), and names the winner by the gap ΔAIC = AIC_MOND − AIC_halo
(`aicWinner`): under `AIC_TIE_GAP` = 2 too close to call, under `AIC_STRONG_GAP`
= 10 "narrowly", following Burnham & Anderson (2004). The same rule over all 175
SPARC galaxies (`all_sparc_scores`, from `results/sparc_all_fits.json`'s χ² and P)
gives the Scorecard's overall verdict: halo favoured in 97, MOND in 51, 27 too
close (decisively 69 and 13); with SPARC's quality-3 curves left out, 91, 48 and 24.
Under the hard 2σ limits before 10 Dec 2026 it was 127, 29 and 19 (decisively 79
and 10).
χ²ᵣ is still the "how close" score everywhere else.
AIC assumes the error bars are right and Gaussian and that each tuned value is
free; a value stopped at a wall is not fully free, and the small-sample AICc
(+2k(k+1)/(N−k−1)) would charge the halo a little more (12/(N − 3), under 1 point
once N > 15). Plain AIC was Will's choice, and on 11 Dec 2026 he decided against
AICc (question 11).
`analysis/baryonic_baseline.py` also uses dof = N for its baryonic-only model.

**Fit verdict**: the words "Close fit" (χ²_ν < 2), "Rough fit" (2–10) and "Poor
fit" (> 10) come from `fitVerdict`. The cut-offs are a rule of thumb for this
site, not a published standard, and the page says so.

## Test-star orbits (website)

- **Massless test particles.** They feel the galaxy's gravity but not each other.
  The count is 800 for NGC 3198, and other galaxies scale it by
  (visible mass / template)^0.5, kept within 200–2400. Random numbers are
  seeded (`mulberry32(3198)`), so runs are repeatable.
- **Force:** spherical, a = −V_total²(r)/r² · **r** (r = 3D radius). Although the
  disk and bulge are not spherical, their combined pull is treated as a spherical
  approximation. The force is tabulated on 2048 radii out to 160 kpc
  (`fillForceTable`, `accelFactor`). Beyond 160 kpc, a ∝ r⁻².
- **Softening:** a cubic-spline kernel (`softeningFactor`), with
  ε = 0.5–1.0 kpc (`SOFTENING_RANGE_KPC`). It is exactly Newtonian beyond
  2.8 ε. The kernel is in the standard GADGET form; it is cited on the page as
  Springel (2005).
- **Integrator:** velocity-Verlet (symplectic), 2 substeps per 1 Myr frame,
  over 1000 Myr (`integrateTrajectories`). A star counts as ejected beyond
  1.5 × R_max (`EJECTION_RADIUS_FACTOR`). When a slider moves or a preset
  galaxy is picked, the orbits are recalculated in a background worker
  (`requestOrbits`; a new galaxy's stars appear together with their orbits), which
  runs the page's own `integrateStars` and `accelFactor`, so its numbers are
  identical to the main-thread path that start-up, the physics checks and
  browsers without workers use.
- **Orbit blend (visual choice, not physics):** each new set of orbits eases in
  over 0.25 s from where the stars and orbit lines were drawn
  (`ORBIT_BLEND_MS`, `swapOrbits`), matched star by star through each star's
  seed number. During the blend a star is between its old and new computed
  paths; once it ends, every star is exactly on its computed orbit.
- **Initial conditions:** disk stars start on circular orbits in the *reference*
  gravity (the observed V_obs for a preset). Bulge stars are drawn from a Hernquist
  profile, with an isotropic velocity dispersion from the Jeans equation plus
  a mean rotation of 0.3 σ (`BULGE_ROTATION`). Changing the halo or MOND changes the gravity but not these
  starting speeds, so stars can drift or escape.
- **Star positions:** exponential disk with Gaussian heights (σ_z = 0.15 kpc); Hernquist
  bulge. The anatomy comes from the SPARC speeds (`anatomyFromRotation`): the
  disk scale length R_d = R_peak/2.16 and V²_peak = 0.3872 G M/R_d
  (Freeman 1970). These positions and the star colours are visual choices and
  do not affect the rotation curve.

## Offline orbit model (`analysis/simulate_baryonic_orbits.py`)

200 test particles in 2D (z = 0) move under **baryons only**, starting at
V_obs, for 300 Myr (301 frames). It uses `scipy.integrate.solve_ivp`. The script
shows that visible matter alone cannot hold stars moving at the observed speeds.
The output is `results/star_trajectories_baryonic.csv`, which is used by the
plotting scripts and the Blender model, **not** by the website.

## Open questions and known differences

These are documented here, not changed. Any change needs Will's decision.
MOND numbers in 7 and 8 were found with the standard μ, before the switch to the
RAR function on 17 Nov 2026; the current values are in `galaxies.js` (`best_fit.mond`).

1. Resolved 15 Nov 2026: the NFW fit no longer uses a 1 km/s error floor or
   fixed Υ (see Best realistic fits). The presets' halo fits still stay inside the
   scale-radius slider's range; the all-SPARC fits do not (10 Dec 2026).
2. The halo mass is truncated at r₂₀₀ (see NFW above).
3. Resolved 27 Nov 2026: in MOND mode the site's CSV export names the MOND
   boost column `V_mond_boost` (it was labelled `V_nfw_halo`).
4. `anatomyFromRotation` estimates the gas mass from V_gas(last)²·r/G, which
   ignores the sign. This is visual only and does not affect the rotation curve.
5. Resolved 17 Nov 2026: the softening kernel is cited on the page as the
   GADGET-2 spline softening (Springel 2005), with the spherical-force
   simplification stated beside it.
6. The same baryonic and NFW formulas exist in five places: the generator
   Python, page JS, two analysis scripts and Blender. The website is the
   reference version. If you change one, change all of them, or record the
   difference here.
7. UGC 128 (added 15 Nov 2026, Will's choice from a shortlist). Resolved the
   same day: the old MOND best fit stopped at the top of its search range
   (Υ_disk = 1.5), with distance fixed. An unlimited search reaches χ²_ν ≈ 5.6,
   but only with Υ_disk = 2.7 and a₀ = 0.38 × 10⁻¹⁰, which are not realistic.
   The realistic MOND fit (above) varies distance and tilt too, and still
   scores χ²_ν ≈ 71 (a₀ within 1.20 ± 2 × 0.02), with Υ_disk, a₀ and the tilt
   all at their limits: within
   realistic values MOND cannot match this galaxy here. The NFW fit scores
   χ²_ν ≈ 3.5, with its distance at the lower limit (45 Mpc). Plain MOND
   scores χ²_ν ≈ 115. Checked independently on 15 Nov 2026 (a separate script reading
   table2.dat directly, with SciPy's bounded optimiser): the same χ² for plain
   MOND (2530) and the MOND best fit (1264), so this is not a code error. The
   cause is the curve's shape: MOND is too slow between 6 and 21 kpc and about
   6 % too fast beyond 26 kpc, and SPARC's errors there are only 0.55 to 1 km/s,
   so each of those points adds about 25 to 480 to χ². Raising M/L lifts the inner curve but
   also the outer one, so the fit lowers a₀ to compensate and both stop at
   their limits. NGC 2403's plain MOND χ²_ν ≈ 338 was checked the same way. "Low surface brightness" is cited on the page to de Blok
   & McGaugh (1996), who use 60 Mpc for it. With the published method (10 Dec
   2026; a₀ fixed, priors, walls at 3σ): MOND best fit χ² 701.1 + P 10.9, Υ_disk at
   its wall (1.00); NFW best fit χ² 60.8 + P 1.1. The conclusion is unchanged.
8. Several best fits sit at a limit (17 values on 15 Nov 2026, listed in each
   fit's `at_limit` and marked on the Scorecard), including the MOND a₀ for
   all four presets (NGC 2403 and NGC 7331 at the top, NGC 3198 and UGC 128 at
   the bottom).
   **a₀'s limit (decided 15 Nov 2026).** McGaugh, Lelli & Schombert (2016,
   §III, after eq. 4) give g† = 1.20 ± 0.02 (random) ± 0.24 (systematic) and
   say the systematic "represents the 20% normalization uncertainty in Υ⋆".
   Li et al. (2018, §5) note that "changes in g† can be compensated for by
   changes in the mass-to-light ratio", fix g† = 1.20 in their main fits, and
   when they let it vary per galaxy use a prior of 1.20 ± 0.02. The best fits
   already vary Υ, so a limit built on the ±0.24 counted the M/L uncertainty
   twice; Will chose ±2 × 0.02. MOND best-fit χ² (NGC 3198, NGC 2403,
   NGC 7331, UGC 128): ±2 × 0.02 (adopted) 198.8, 920.8, 40.4, 1277.1;
   ±2 × 0.24 (live briefly) 131.7, 813.7, 34.5, 1239.3; ±1 × 0.24 (before)
   158.7, 864.7, 37.2, 1264.2; a₀ fixed at 1.20 207.0, 934.0, 41.6, 1279.2.
   Superseded 10 Dec 2026: a₀ is fixed at 1.20, as in Li et al. (2018)'s main
   fits, and the hard limits became priors with walls at 3σ (open question 10).
9. **χ²_ν as the score (Will's decision, 3 Dec 2026: keep it, discuss it as a
   limitation in the report).** Andrae, Schulze-Hartung & Melchior (2010,
   arXiv:1012.3754, abstract; a preprint) argue that reduced χ² "must not be
   used for nonlinear models at all", because the degrees of freedom N − k are
   only defined for linear models, and that its value is itself noisy for small
   data sets. NFW and MOND are both non-linear and each galaxy has tens of
   points, so small differences (NGC 3198 NFW: 1.40 standard vs 1.47 best fit)
   cannot pick a winner alone. The site still shows χ²_ν; on 3 Dec 2026 Will
   added AIC to the Scorecard for choosing between models (Model comparison:
   AIC). BIC was not added.
10. **Limits that bind across all of SPARC (found 3 Dec 2026, for Will to decide).**
   Scoring all 175 galaxies (`analysis/fit_all_sparc.py`) shows how often the limits,
   not the data, stop a fit: MOND's a₀ sits at an end of 1.16–1.24 in 166 of 175 best
   fits, and 173 of 175 best fits of each model have some value at a limit. The halo
   fits also keep the simulator's slider ranges (M₂₀₀ 10¹⁰–10¹³ M☉, r_s 5–60 kpc): in
   the standard-values fit, M₂₀₀ stops at a limit in 21 galaxies and r_s in 19
   (concentration in 39). The slider ranges were chosen for the four presets; small
   dwarfs may want r_s < 5 kpc. Widening them for the all-galaxy fits only, or using
   Gaussian priors as Li et al. (2018) do, would change the scores, so it is Will's call.
   **Decided 10 Dec 2026 (Will: "use the published method").** Asked whether the
   comparison was fair, Claude refitted all 175 galaxies in a scratch script that first
   reproduced the site's 127 / 29 / 19. Halo / MOND / too close (decisive in brackets):
   hard 2σ walls 127 (79) / 29 (10) / 19; Li et al.'s priors with a₀ fixed 95 (66) /
   51 (16) / 29; the same with 3σ walls 97 (68) / 50 (15) / 28 (chosen); also tying the
   halo mass to the stars (Moster et al. 2013) 95 (59) / 55 (22) / 25. Under the hard
   walls 27 of the halo's wins but only 12 of MOND's needed a value beyond 2σ, and the
   halo can reshape itself where MOND cannot, which is why the walls favoured the halo.
   The site now gives 97 (69) / 51 (13) / 27. MOND does relatively well in small
   galaxies and badly in giants. Li et al. (2020) also find cored halos fit SPARC better
   than NFW, so "the NFW halo beats MOND" is not the same as "dark matter beats MOND".
11. **AIC or AICc (closed 11 Dec 2026: Will kept plain AIC).** The Scorecard uses plain
   AIC. With tens of points per galaxy, Burnham & Anderson (2004) recommend the
   small-sample AICc, which adds 2k(k+1)/(N−k−1). Since 10 Dec 2026 k in AIC is
   only 2 (halo) or 0 (MOND), so the change would be under 1 point for N > 15.
   Switching would change the AIC gaps, not χ²ᵣ. Will decided against it: with the
   Li et al. priors carrying the galaxy values, the correction is too small to matter.
12. **NGC 3109 (added 10 Dec 2026, Will's choice from a shortlist).** The four
   earlier presets all favour the halo on AIC, so Will added a galaxy where MOND
   wins, picked from the SPARC galaxies with Q = 1 where `analysis/fit_all_sparc.py`
   gives MOND the lower AIC (shortlist: NGC 3109, UGC 1281, DDO 154, F568-3). It is a
   Magellanic dwarf (T = 9), 1.33 Mpc away, 25 radii out to 6.45 kpc, its visible
   mass mostly gas. Fits (the same χ² as its row in `results/sparc_all_fits.json`):
   NFW standard values χ² 416.1 (χ²_ν 18.1), with the concentration at its low limit;
   NFW best fit 330.1 (16.5), with c, Υ_disk, distance and tilt all at their low
   limits; plain MOND 134 (5.4); MOND best fit 99.0 (4.7), with a₀ and Υ_disk at
   their low limits and the tilt at its high limit. AIC favours MOND by 233. With
   the published method (10 Dec 2026): NFW standard χ² 309.8 + P 8.9 (χ²_ν 13.5,
   c 3σ low); NFW best fit 245.8 + P 27.2 (χ²_ν 12.3), with c and the tilt on their
   low walls and M₂₀₀ = 1.1 × 10¹² M☉, a big halo for a dwarf; MOND best fit
   89.3 + P 13.0 (χ²_ν 4.1), Υ_disk on its low wall (0.25). AIC favours MOND by 175.
   The halo fit wants a less concentrated halo than the Dutton & Macciò (2014) range
   allows. This is Claude's reading, not a published result for this fit: it is
   the pattern the cusp–core problem describes in dwarfs (de Blok 2010), a centre
   flatter than NFW's. A cored halo would test it; that would be a model change, so
   it is Will's call.
13. **How AIC counts inputs held by priors (10 Dec 2026, for Will to note).** AIC
   charges 2 per value only for each idea's own values (halo 2, MOND 0); Υ, D and i
   pay through P. Counting them in k as well (halo 5, MOND 3, as χ²_ν does) gives
   117 / 39 / 19 (decisive 82 / 12) instead of 97 / 51 / 27. A value held by a prior
   is neither fully free nor fixed: its effective cost lies between 0 and 1 parameter
   (the idea behind the effective number of parameters, p_D, in Spiegelhalter et al.
   2002). The halo leads under both counts.
