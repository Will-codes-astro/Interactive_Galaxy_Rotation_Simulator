# Data dictionary

This file covers every dataset in the repo: where it came from, what each
column means, and which code reads or writes it. The equations are in
[PHYSICS.md](PHYSICS.md).

## Rules

1. **Raw data is read-only.** Never edit, re-save, reformat or replace
   `data/sparc/table2.dat` or `data/sparc/table1.mrt`. `analysis/sparc_data.py`
   stops with an error if either checksum changes.
2. **Everything else is generated** from the raw data by a script listed below,
   so it can be rebuilt at any time.
3. **One copy of each dataset.** Don't add a second copy of a SPARC table. Read
   through `analysis/sparc_data.py` instead.
4. **Never invent measurements.** If a value is missing, leave it missing and
   say so.
5. **Keep observations and models apart.** Only `V_obs` and `e_V_obs` are
   measurements. Anything called V_bar, V_halo, V_model, V_nfw_halo or
   V_total_model is a model prediction.

## Raw: `data/sparc/table2.dat`

| | |
|---|---|
| Source | SPARC mass models, Lelli, McGaugh & Schombert (2016), AJ 152, 157. CDS catalogue J/AJ/152/157, table2 ("Mass models") |
| Downloaded | 2026-09-25, from VizieR (vizier.cds.unistra.fr), as the tab-separated export. The date is in the file header |
| Format | VizieR TSV: `#` comment lines, then a column-name line, a units line, a dashed line and the data rows. Tab-separated, with mixed CRLF/LF line endings |
| Size | 3391 rows, 175 galaxies |
| Checksum | SHA-256 (line endings normalised to LF) `40144d85…8995`, stored in full in `SPARC_SHA256` in `analysis/sparc_data.py` |
| Loader | `analysis/sparc_data.py` (`load_table`, `galaxy_rows`) checks the checksum, header, column count and the value ranges VizieR publishes |

Each row is one radius of one galaxy.

| Column | Field in `SparcRow` | Units | Meaning |
|---|---|---|---|
| Name | `name` | – | Galaxy identifier, e.g. `NGC3198` |
| Dist | `dist_mpc` | Mpc | Distance SPARC assumes for the galaxy. All its radii and masses depend on it |
| Rad | `rad_kpc` | kpc | Galactocentric radius |
| Vobs | `v_obs_kms` | km/s | **Observed** circular speed |
| e_Vobs | `e_v_obs_kms` | km/s | 1σ uncertainty of Vobs |
| Vgas | `v_gas_kms` | km/s | Speed the gas alone would give. **Can be negative** (range −17 to 87). Use V_gas·\|V_gas\| |
| Vdisk | `v_disk_kms` | km/s | Speed the stellar disk alone would give for **M/L = 1** at 3.6 μm. Multiply its square by Υ_disk |
| Vbulge | `v_bulge_kms` | km/s | Same for the bulge (M/L = 1). Multiply its square by Υ_bulge. It is 0 for bulgeless galaxies |
| SBdisk | `sb_disk` | L☉/pc² | Disk surface brightness (not used by the physics) |
| SBbulge | `sb_bulge` | L☉/pc² | Bulge surface brightness (not used) |

**Galaxies used:** NGC 3198 (43 radii, 6 with small negative V_gas),
NGC 2403 (73 radii), NGC 7331 (36 radii, 7 with negative V_gas) and UGC 128
(SPARC id `UGC00128`; 22 radii from 1.25 to 53.75 kpc, no negative V_gas, no
bulge, assumed distance 64.5 Mpc), the one low-surface-brightness galaxy, and NGC 3109
(25 radii from 0.26 to 6.45 kpc, no negative V_gas, no bulge), the one dwarf, added
10 Dec 2026 as a galaxy where MOND fits better. The site's
presets are listed in `GALAXY_PRESETS` in `generate_interactive_html.py`.

## Raw: `data/sparc/table1.mrt`

| | |
|---|---|
| Source | SPARC galaxy sample, Table 1 of Lelli, McGaugh & Schombert (2016), AJ 152, 157 |
| Downloaded | 2026-11-15 from the SPARC website, astroweb.case.edu/SPARC/SPARC_Lelli2016c.mrt (server date 28 Mar 2016), with Will's approval. 28,259 bytes |
| Format | Machine-readable text: a header with a byte-by-byte description and notes, then one line per galaxy. The data lines are offset by a couple of characters from that description, so the loader splits them on whitespace (19 fields; no field used contains a space) |
| Size | 175 galaxies |
| Checksum | SHA-256 (line endings normalised to LF) `5aa0501f…8243`, in full in `TABLE1_SHA256` in `analysis/sparc_data.py` |
| Loader | `analysis/sparc_data.py` (`load_galaxy_info`) checks the checksum, the field count, the galaxy count and that distance and inclination are physical |

Fields used (`GalaxyInfo`): `dist_mpc` (D, Mpc; the same as table2's Dist, which
the generator checks), `e_dist_mpc` (e_D, mean error), `inc_deg` (Inc, degrees)
and `e_inc_deg` (e_Inc), used by the fits; and, for the galaxy profile card only,
`hubble_type` (T, 0 = S0 … 11 = BCD, Table 1 note 1), `lum_36_1e9_lsun`
(L[3.6], 10⁹ L☉), `hi_mass_1e9_msun` (MHI,
10⁹ M☉) and `v_flat_kms` (Vflat, km/s). These reach the page as `catalogue`
fields in `galaxies.js`. `quality_flag` (Q: 1 high, 2 medium, 3 low rotation-curve quality, Table 1 note 3)
is used only by `analysis/fit_all_sparc.py`, as are T and L[3.6] for its groups. The other columns (surface
brightnesses, Reff, Rdisk, RHI, errors on L and Vflat, references) are not used. For the presets: NGC 3198 13.8 ± 1.4 Mpc,
73 ± 3°; NGC 2403 3.16 ± 0.16 Mpc, 63 ± 3°; NGC 7331 14.7 ± 1.5 Mpc, 75 ± 2°;
UGC 128 64.5 ± 9.7 Mpc, 57 ± 10°; NGC 3109 1.33 ± 0.07 Mpc, 70 ± 5°.

**If the file is ever lost:** restore it with `git checkout -- data/sparc/table2.dat`.
Downloading a fresh copy from CDS gives a different layout and checksum, so
record the new provenance here and update `SPARC_SHA256` only after checking
that the numbers match.

## Generated by the website generator

`python generate_interactive_html.py` reads `table2.dat` and `table1.mrt`.

| File | Contents |
|---|---|
| `galaxies.js` | `window.GALAXIES`: for each preset, `radius_kpc`, `v_obs_kms`, `v_obs_err_kms`, `v_gas_kms` (signed), `v_disk_kms`, `v_bulge_kms` (copied from SPARC; Vobs, e_Vobs, Vdisk and Vbulge are taken as absolute values) plus `catalogue` (Table 1's distance and inclination with their errors) and `best_fit.nfw` / `best_fit.mond` (**model**: the best realistic fits, with their Υ, distance, inclination, halo or a₀, `tuned_settings`, `at_limit` (which fitted values reached their wall, `low` or `high`), `penalty` (points paid for moving values from their typical ones, added to AIC), `uncertainty`, `uncertainty_cut`, `uncertainty_halo_limit` and `uncertainty_chi2_rise` (1σ ranges, from `results/fit_uncertainties.json`) and `chi2`; see PHYSICS.md) |
| `index.html` | The whole site, with the `galaxies.js` code and settings inlined. This is the only file deployed, together with the QR images |

**Site CSV export** (the download button; file `<galaxy>_rotation_curve_model.csv`).
The values are on a 1 kpc grid and linearly interpolated between SPARC radii,
so they are **not** the raw measurements.

| Column | Kind | Meaning |
|---|---|---|
| Radius_kpc | – | grid radius |
| V_obs, V_obs_err | observation (interpolated) | omitted for sandbox galaxies |
| V_gas | data (interpolated) | signed gas speed |
| V_stars | model | √(Υ_d V_disk² + Υ_b V_bulge²) |
| V_bar | model | √(V_gas\|V_gas\| + V_stars²) |
| V_nfw_halo | model | NFW halo speed (halo mode) |
| V_mond_boost | model | replaces V_nfw_halo in MOND mode: MOND's boost √(V_MOND² − V_bar²) |
| V_total_model | model | √(V_bar² + V_nfw_halo²), or √(V_bar² + V_mond_boost²) = V_MOND |
| Residual_V_obs_minus_V_bar | derived | V_obs − V_bar |

## Generated by the analysis scripts (`results/`, `plots/`)

| File | Made by | Contents |
|---|---|---|
| `results/fit_uncertainties.json` | `analysis/fit_uncertainties.py` | **Model**: for each preset and fit (`nfw_standard`, `nfw`, `mond`): `fit_chi2` (the generator's fit it was measured on), `chi2_min` (the global minimum of χ² plus the points paid), `chi2_rise`, `uncertainty` (each tuned value's 1σ range [low, high], in the fit record's units) `uncertainty_cut` (ends that stopped at a wall) and `uncertainty_halo_limit` (halo ends where the refitted halo sits on its concentration limit or the scale radius slider's end: `concentration_band` or `scale_radius`, by end). `fit_method` records the fitting rules (the generator's `FIT_METHOD`). The generator copies these into `best_fit` and stops if `fit_chi2` or `fit_method` no longer matches. See PHYSICS.md |
| `results/sparc_all_fits.json` | `analysis/fit_all_sparc.py` | **Model**: every one of SPARC's 175 galaxies scored with the generator's own fits. `settings` (`method`: the fitting rules, the generator's `FIT_METHOD`, and the verdict cut-offs); `galaxies`: `name` (SPARC id), `hubble_type`, `stellar_mass_msun` (0.5 × L[3.6], rough), `quality` (Q), `n_points`, and `scores` for `visible`, `mond_plain`, `nfw_standard`, `nfw`, `mond`: `chi2`, `penalty` (points paid for moving values from their typical ones), `k`, `chi2_r` (null when N ≤ k) and `at_limit` (names of values at a wall); `summary`: for `all`, `without_low_quality` (Q ≠ 3) and each group (`type`, `mass`), per model `scored`, `median_chi2_r`, `mean_chi2_r`, `counts` (close / rough / poor), `any_at_limit` and `at_limit_by_value`. The halo fits use the wider, unsnapped search (`fit_nfw(display=False)`). The generator inlines it as `DATA.all_sparc` and stops if `method` or the presets' MOND χ² no longer match its fits. See PHYSICS.md |
| `results/rotation_curve_summary.csv` / `.txt` | `analysis/baryonic_baseline.py` | NGC 3198 baryonic-only fit: distance, N, Υ, χ²_ν (dof = N), peak and outer speeds, outer deficit V_obs − V_bar (km/s) |
| `plots/ngc3198_baryonic_baseline.png` / `.pdf` | `analysis/baryonic_baseline.py` | V_obs ± σ, components, V_bar and residuals |
| `results/star_trajectories_baryonic.csv` | `analysis/simulate_baryonic_orbits.py` | **Model**: 200 stars × 301 frames (1 Myr steps), baryons only. Columns: `frame`, `time_myr`, `star_id`, `initial_r_kpc`, `v_obs_kms` (starting speed = observed speed at that radius), `current_v_kms`, `x_kpc`, `y_kpc`, `z_kpc` (always 0) |
| `plots/ngc3198_baryonic_orbits_2d.gif` | `analysis/plot_orbits_2d.py` | animation of the CSV |
| `plots/ngc3198_baryonic_orbits_3d.png` / `.gif` | `analysis/plot_orbits_3d.py` | snapshot and animation of the CSV |
| `plots/ngc3198_baryonic_baseline_graph.pdf`, `plots/ngc3198_baryonic_only_galaxy_model.png` | unknown (no script in the repo makes them) | kept because the report may use them |

The trajectory CSV is not used by the website. The website computes its own
orbits in the browser.
