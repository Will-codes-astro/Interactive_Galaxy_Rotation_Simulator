"""Create a standalone Plotly dashboard from the local SPARC galaxy data."""

from __future__ import annotations

import base64
import io
import csv
import itertools
import json
import math
import re
from html import escape
from pathlib import Path
from typing import Any, NamedTuple

from analysis.sparc_data import SPARC_PATH, GalaxyInfo, galaxy_rows, load_galaxy_info
from PIL import Image

from site_text import SNAPSHOT_PATH, write_snapshot


BASE_DIR = Path(__file__).resolve().parent
OUTPUT_PATH = BASE_DIR / "index.html"
GALAXIES_JS_PATH = BASE_DIR / "galaxies.js"
# Real photos of the preset galaxies for the profile card: SDSS colour cutouts (CC BY 4.0) from the
# Legacy Surveys viewer, saved as <sparc_id>.jpg. Inlined, since the deployed site is index.html alone.
GALAXY_IMAGE_DIR = BASE_DIR / "assets" / "galaxy_images"
GALAXY_PHOTO_PX = 240  # twice the 118 px the galaxy card shows
GALAXY_PHOTO_QUALITY = 82  # WebP quality: no visible loss at that size
PLOTLY_URL = "https://cdn.plot.ly/plotly-basic-2.35.2.min.js"
# 1-sigma ranges of the best fits' values, from analysis/fit_uncertainties.py (it takes minutes, so it is run separately).
FIT_UNCERTAINTY_PATH = BASE_DIR / "results" / "fit_uncertainties.json"
# Every SPARC galaxy scored with these same fits (analysis/fit_all_sparc.py): the Scorecard's all-galaxy panel.
ALL_SPARC_FITS_PATH = BASE_DIR / "results" / "sparc_all_fits.json"
ALL_SPARC_MODELS = ("visible", "nfw_standard", "mond_plain", "nfw", "mond")  # the order of each galaxy's scores on the page
SPARC_NAME_SPACING = re.compile(r"^(NGC|UGCA|UGC|IC|DDO)0*(\d)")  # "UGC00128" -> "UGC 128" for display
# AIC = chi2 + P + 2k (Akaike 1974), with P and k as in AIC_OWN_VALUES below. Gaps between two models on one galaxy:
# under AIC_TIE_GAP too close to call, over AIC_STRONG_GAP strong evidence (Burnham & Anderson 2004). The page reads
# both from DATA.aic_gaps.
AIC_TIE_GAP = 2
AIC_STRONG_GAP = 10
# Each idea's two fits on the Scorecard: AIC takes whichever is lower.
AIC_IDEA_FITS = {"halo": ("nfw_standard", "nfw"), "mond": ("mond_plain", "mond")}

G_KPC_KMS2_PER_MSUN = 4.30091e-6
H0_KMS_PER_KPC = 0.07
UPSILON_DISK = 0.50
UPSILON_BULGE = 0.70
M_PER_KPC = 3.08567758e19

# Best fits follow the published method for SPARC galaxies, the same for both ideas (Will's choice, 10 Dec 2026,
# replacing hard limits at 2 uncertainties; Li et al. 2018 for MOND, Li et al. 2020 for dark matter halos). A galaxy
# setting may move from its typical value, but every step costs points: ((value - typical) / uncertainty)^2 is added
# to chi-squared (a Gaussian prior; M/L and concentration in dex), so a value only moves if the data pay for it. A hard
# wall at FIT_LIMIT_SIGMA uncertainties keeps every fitted value realistic. The uncertainties:
# - disk and bulge M/L: stellar-population models predict 0.5 and 0.7 at 3.6 um with about 0.1 dex scatter
#   (McGaugh & Schombert 2014; the prior width used by Li et al. 2018, 2020);
# - distance and inclination: SPARC Table 1's own errors (Lelli, McGaugh & Schombert 2016);
# - NFW concentration: the Dutton & Maccio (2014) relation, whose scatter is 0.11 dex (Li et al. 2020 use the same
#   scatter about Maccio et al. 2008);
# - MOND a0: fixed at the measured 1.20 x 10^-10 m/s^2 (McGaugh, Lelli & Schombert 2016, sec. III), as in Li et al.'s
#   (2018) main fits: MOND says it is the same in every galaxy, and letting it vary per galaxy did not improve their
#   fits (sec. 5). Its +/-0.02 random error is kept for the Method text.
FIT_LIMIT_SIGMA = 3.0
UPSILON_SCATTER_DEX = 0.1
HALO_CONCENTRATION_SCATTER_DEX = 0.11
MOND_A0_MEASURED_MS2 = 1.20e-10
MOND_A0_RANDOM_ERROR_MS2 = 0.02e-10
HALO_MASS_RANGE_MSUN = (1e10, 1e13)
HALO_SCALE_RANGE_KPC = (5.0, 60.0)  # the scale-radius slider's range
# The scores of all 175 SPARC galaxies are never shown on the sliders, so their halo search is wider: V200 from 10 to
# 500 km/s, the range Li et al. (2020, sec. 2.3) search, with M200 = V200^3 / (10 G H0) and no scale-radius limit.
HALO_FIT_V200_RANGE_KMS = (10.0, 500.0)
# Written into results/sparc_all_fits.json and fit_uncertainties.json by the analysis scripts: the build stops if a
# file was made with different fitting rules.
FIT_METHOD = (f"priors: M/L {UPSILON_SCATTER_DEX} dex, D and i SPARC errors, c {HALO_CONCENTRATION_SCATTER_DEX} dex; "
              f"walls {FIT_LIMIT_SIGMA:g} sigma; a0 fixed {MOND_A0_MEASURED_MS2:.3g}; V200 {HALO_FIT_V200_RANGE_KMS}")
# Fit search: a grid of FIT_GRID_POINTS per value, then a pattern search from the best FIT_STARTS grid points,
# stopping when every step is below FIT_TOLERANCE of its range.
FIT_GRID_POINTS = 5
FIT_STARTS = 4
FIT_TOLERANCE = 1e-4
# A fitted value within LIMIT_TOLERANCE of its range from a limit is recorded as "at the limit" (the Scorecard marks it).
LIMIT_TOLERANCE = 1e-3
SETTING_NAMES = ("upsilon_disk", "upsilon_bulge", "distance_mpc", "inclination_deg")
# Values each model tunes to a galaxy, before the galaxy settings a best fit also tunes (its fit record's
# tuned_settings). k in chi2_r = chi2 / (N - k) and in AIC. The page's chi2_r and the Method text both come from this.
# The MOND best fit keeps a0 at the measured value, so it tunes only the settings.
MODEL_TUNED_VALUES = {"visible": 0, "nfw": 2, "mond": 0, "mondTuned": 1, "mondBest": 0}  # mondTuned: a0 set by hand
# k in AIC counts only the values an idea tunes for itself: the halo's mass and concentration, none for MOND. The
# inputs both ideas share (M/L, distance, tilt) are charged through P, the points a fit pays for moving them from
# their typical values; counting them in k as well would charge them twice, which costs MOND more, as it has no halo
# to adjust. This is the counting of the 10 Dec 2026 fairness test Will chose the method from (PHYSICS.md, question 13).
AIC_OWN_VALUES = {"nfw_standard": MODEL_TUNED_VALUES["nfw"], "nfw": MODEL_TUNED_VALUES["nfw"],
                  "mond_plain": MODEL_TUNED_VALUES["mond"], "mond": MODEL_TUNED_VALUES["mondBest"]}


class GalaxyPreset(NamedTuple):
    """One entry of the galaxy dropdown."""

    sparc_id: str  # must match the Name column of data/sparc/table2.dat
    name: str
    summary: str
    # Where its photo (GALAXY_IMAGE_DIR/<sparc_id>.jpg) comes from: "sdss", or "legacy" (Legacy Surveys DR10) for a
    # southern galaxy outside SDSS's images. Picks the credit under the photo.
    photo_survey: str = "sdss"


# The first preset is selected when the page opens. To offer another SPARC galaxy,
# add a preset here and run this script again.
GALAXY_PRESETS = (
    GalaxyPreset("NGC3198", "NGC 3198", "The classic test case: a calm spiral measured far beyond its stars"),
    GalaxyPreset("NGC2403", "NGC 2403", "A nearby, gas-rich spiral, measured in fine detail"),
    GalaxyPreset("NGC7331", "NGC 7331", "A big, bright spiral with a large central bulge"),
    GalaxyPreset("UGC00128", "UGC 128", "A faint, spread-out low-surface-brightness galaxy (de Blok & McGaugh 1996)"),
    GalaxyPreset("NGC3109", "NGC 3109", "The nearest galaxy here: a small dwarf whose visible mass is mostly gas", "legacy"),
)
DEFAULT_PRESET = GALAXY_PRESETS[0]
ROTATION_COLUMNS = (
    "radius_kpc",
    "v_obs_kms",
    "v_obs_err_kms",
    "v_gas_kms",
    "v_disk_kms",
    "v_bulge_kms",
)
HALO_MASS_STEP_MSUN = 1e10  # resolution of the halo mass slider (0.01 x 10^12 Msun)
HALO_SCALE_STEP_KPC = 0.5  # resolution of the scale radius slider
# Concentrations c = r200 / rs of stable NFW halos; outside this range the sandbox shows its warning.
STABLE_CONCENTRATION = (3.0, 25.0)
# Test-star model. The default preset (NGC 3198) and the default sandbox galaxy are the BASE_STAR_COUNT
# template; other galaxies scale it by (visible mass / template mass) ** STAR_COUNT_EXPONENT, within the limits.
BASE_STAR_COUNT = 800
MIN_STAR_COUNT = 200
MAX_STAR_COUNT = 2400
STAR_COUNT_EXPONENT = 0.5
# A star is "ejected" once it is farther than EJECTION_RADIUS_FACTOR x R_max from the galactic centre.
EJECTION_RADIUS_FACTOR = 1.5
# Gravitational softening of the orbit integrator (kpc): the low end for pure disks; with a bulge it follows the
# bulge's scale radius within this range.
SOFTENING_RANGE_KPC = (0.5, 1.0)


def load_sparc_galaxy(sparc_id: str) -> dict[str, Any]:
    """One galaxy's rotation curve from the validated SPARC table (see analysis/sparc_data.py)."""
    rows = galaxy_rows(sparc_id, SPARC_PATH)
    rotation = {
        "radius_kpc": [row.rad_kpc for row in rows],
        "v_obs_kms": [abs(row.v_obs_kms) for row in rows],
        "v_obs_err_kms": [abs(row.e_v_obs_kms) for row in rows],
        # Vgas keeps its sign: the gas term is squared with its sign preserved.
        "v_gas_kms": [row.v_gas_kms for row in rows],
        "v_disk_kms": [abs(row.v_disk_kms) for row in rows],
        "v_bulge_kms": [abs(row.v_bulge_kms) for row in rows],
    }
    return {"distance_mpc": rows[-1].dist_mpc, "rotation": rotation}


def _nfw_shape(x: float) -> float:
    if x <= 0.0:
        return 0.0
    return math.log1p(x) - x / (1.0 + x)


def _nfw_velocity(radius_kpc: float, halo_mass_msun: float, scale_radius_kpc: float) -> float:
    critical_density = (
        3.0 * H0_KMS_PER_KPC**2 / (8.0 * math.pi * G_KPC_KMS2_PER_MSUN)
    )
    r200 = (
        3.0 * halo_mass_msun / (4.0 * math.pi * 200.0 * critical_density)
    ) ** (1.0 / 3.0)
    concentration = max(r200 / scale_radius_kpc, 1e-8)
    enclosed_mass = halo_mass_msun * _nfw_shape(radius_kpc / scale_radius_kpc)
    enclosed_mass /= max(_nfw_shape(concentration), 1e-12)
    if radius_kpc >= r200:
        enclosed_mass = halo_mass_msun
    return math.sqrt(G_KPC_KMS2_PER_MSUN * enclosed_mass / radius_kpc)


def _halo_concentration(m200_msun: float) -> float:
    """Typical NFW concentration for this halo mass at z = 0 (Dutton & Maccio 2014). Same as concentrationOf."""
    return 10 ** (0.905 - 0.101 * math.log10(m200_msun / (1e12 / 0.7)))


def _r200_kpc(m200_msun: float) -> float:
    critical_density = 3.0 * H0_KMS_PER_KPC**2 / (8.0 * math.pi * G_KPC_KMS2_PER_MSUN)
    return (3.0 * m200_msun / (4.0 * math.pi * 200.0 * critical_density)) ** (1.0 / 3.0)


def _mond_boost_rar(y: float) -> float:
    """g / g_N for y = g_N / a0: the radial acceleration relation, g = g_N / (1 - e^-sqrt(y)) (McGaugh, Lelli & Schombert 2016, eq. 4)."""
    return 1.0 / -math.expm1(-math.sqrt(y))


def _mond_boost_standard(y: float) -> float:
    """g / g_N for y = g_N / a0 with the "standard" mu(x) = x / sqrt(1 + x^2) (Famaey & McGaugh 2012). Only for the Method comparison."""
    return math.sqrt((1.0 + math.sqrt(1.0 + 4.0 / (y * y))) / 2.0)


def _mond_velocity(v_bar_kms: float, radius_kpc: float, a0_ms2: float, boost=_mond_boost_rar) -> float:
    """MOND speed, by default with the RAR interpolating function (Will's choice, 17 Nov 2026). Same as mondVelocity (page JS)."""
    r_m, v_ms = radius_kpc * M_PER_KPC, v_bar_kms * 1000.0
    if r_m <= 0.0 or v_ms <= 0.0:
        return 0.0
    g_n = v_ms * v_ms / r_m
    return math.sqrt(g_n * boost(g_n / a0_ms2) * r_m) / 1000.0


def mond_formula_table(galaxies: list[dict[str, Any]], galaxy_info: dict[str, GalaxyInfo]) -> str:
    """Method's table rows: plain MOND's reduced chi-squared (standard values, k = 0) with each interpolating function."""
    rows = []
    for galaxy in galaxies:
        info, n = galaxy_info[galaxy["id"].upper()], len(galaxy["rotation"]["radius_kpc"])
        standard = [lo for lo, _ in _standard_settings(info)]
        chi = [_chi_squared(galaxy["rotation"], info, standard, lambda v, r, b=boost: _mond_velocity(v, r, MOND_A0_MEASURED_MS2, b)) / n
               for boost in (_mond_boost_standard, _mond_boost_rar)]
        rows.append(f"<tr><td>{escape(galaxy['name'])}</td><td>{chi[0]:.3g}</td><td>{chi[1]:.3g}</td></tr>")
    return "".join(rows)


def _pattern_search(cost, x: list[float], fx: float, bounds, step: list[float]) -> tuple[float, list[float]]:
    """Move one value at a time while the cost falls, halving the steps when nothing helps."""
    while any(s > (hi - lo) * FIT_TOLERANCE for s, (lo, hi) in zip(step, bounds)):
        improved = False
        for d, (lo, hi) in enumerate(bounds):
            for sign in (1.0, -1.0):
                trial = x.copy()
                trial[d] = min(hi, max(lo, x[d] + sign * step[d]))
                f_trial = cost(trial)
                if f_trial < fx:
                    x, fx, improved = trial, f_trial, True
                    break
        if not improved:
            step = [s / 2.0 for s in step]
    return fx, x


def _minimise_in_box(cost, bounds) -> tuple[float, list[float]]:
    """Lowest cost with every value inside its limits: a coarse grid, then a pattern search from its best points."""
    axes = [
        [lo + (hi - lo) * k / (FIT_GRID_POINTS - 1) for k in range(FIT_GRID_POINTS)] if hi > lo else [lo]
        for lo, hi in bounds
    ]
    starts = sorted((cost(list(p)), list(p)) for p in itertools.product(*axes))[:FIT_STARTS]
    step = [(hi - lo) / (FIT_GRID_POINTS - 1) / 2.0 for lo, hi in bounds]
    return min(_pattern_search(cost, x, fx, bounds, step) for fx, x in starts)


def _realistic_settings(rotation: dict[str, list[float]], info: GalaxyInfo) -> list[tuple[float, float]]:
    """Walls for the galaxy's own settings: disk M/L, bulge M/L (only with a bulge), distance and inclination."""
    def ml_limits(typical: float) -> tuple[float, float]:
        spread = 10 ** (FIT_LIMIT_SIGMA * UPSILON_SCATTER_DEX)
        return typical / spread, typical * spread

    has_bulge = any(v > 0 for v in rotation["v_bulge_kms"])
    return [
        ml_limits(UPSILON_DISK),
        ml_limits(UPSILON_BULGE) if has_bulge else (UPSILON_BULGE, UPSILON_BULGE),
        (max(0.1, info.dist_mpc - FIT_LIMIT_SIGMA * info.e_dist_mpc), info.dist_mpc + FIT_LIMIT_SIGMA * info.e_dist_mpc),
        (max(5.0, info.inc_deg - FIT_LIMIT_SIGMA * info.e_inc_deg), min(90.0, info.inc_deg + FIT_LIMIT_SIGMA * info.e_inc_deg)),
    ]


def _chi_squared(rotation: dict[str, list[float]], info: GalaxyInfo, settings: list[float], model) -> float:
    """Chi-squared of a model at the given settings [disk M/L, bulge M/L, distance, inclination].

    A different distance D scales every radius by f = D / D_SPARC and every squared visible-matter speed by f
    (mass ~ D^2, radius ~ D). A different inclination i scales the measured speeds and their errors by
    s = sin(i_SPARC) / sin(i). Dividing the model by s instead leaves the same chi-squared, which is how the
    page draws the fitted model against SPARC's own points. model(v_bar, r) returns the model speed in km/s.
    """
    disk_ml, bulge_ml, distance_mpc, inclination_deg = settings
    f = distance_mpc / info.dist_mpc
    s = math.sin(math.radians(info.inc_deg)) / math.sin(math.radians(inclination_deg))
    total = 0.0
    for radius, observed, error, gas, disk, bulge in zip(*(rotation[name] for name in ROTATION_COLUMNS)):
        v_bar_sq = f * (gas * abs(gas) + disk_ml * disk**2 + bulge_ml * bulge**2)
        v_model = model(math.sqrt(max(0.0, v_bar_sq)), radius * f) / s
        total += ((observed - v_model) / error) ** 2
    return total


def _prior_penalty(info: GalaxyInfo, settings: list[float], bounds) -> float:
    """Points a fit pays for moving the galaxy's settings from SPARC's typical values: the sum of
    ((value - typical) / uncertainty)^2, M/L in dex (Gaussian priors, as in Li et al. 2018, 2020). A value held fixed
    (no range) costs nothing."""
    disk_ml, bulge_ml, distance_mpc, inclination_deg = settings
    steps = (
        lambda: math.log10(disk_ml / UPSILON_DISK) / UPSILON_SCATTER_DEX,
        lambda: math.log10(bulge_ml / UPSILON_BULGE) / UPSILON_SCATTER_DEX,
        lambda: (distance_mpc - info.dist_mpc) / info.e_dist_mpc,
        lambda: (inclination_deg - info.inc_deg) / info.e_inc_deg,
    )
    return sum(step() ** 2 for step, (lo, hi) in zip(steps, bounds) if hi > lo)


def _limits_hit(names, values, bounds) -> dict[str, str]:
    """Which fitted values stopped at a limit: {name: "low" or "high"}. Fixed values (no range) are skipped."""
    hits = {}
    for name, x, (lo, hi) in zip(names, values, bounds):
        if hi <= lo:
            continue
        tolerance = LIMIT_TOLERANCE * (hi - lo)
        if x <= lo + tolerance:
            hits[name] = "low"
        elif x >= hi - tolerance:
            hits[name] = "high"
    return hits


def _settings_record(settings: list[float], bounds) -> dict[str, Any]:
    disk_ml, bulge_ml, distance_mpc, inclination_deg = settings
    return {
        "upsilon_disk": round(disk_ml, 4),
        "upsilon_bulge": round(bulge_ml, 4),
        "distance_mpc": round(distance_mpc, 3),
        "inclination_deg": round(inclination_deg, 2),
        # Values tuned to the galaxy (a fixed bulge M/L is not tuned), counted in N - k.
        "tuned_settings": sum(hi > lo for lo, hi in bounds),
        "at_limit": _limits_hit(SETTING_NAMES, settings, bounds),
    }


def _standard_settings(info: GalaxyInfo) -> list[tuple[float, float]]:
    """SPARC's standard values held fixed (no range): disk and bulge M/L, distance and inclination."""
    return [(v, v) for v in (UPSILON_DISK, UPSILON_BULGE, info.dist_mpc, info.inc_deg)]


def fit_nfw(rotation: dict[str, list[float]], info: GalaxyInfo, settings_bounds=None, display: bool = True) -> dict[str, Any]:
    """Best NFW halo: Fit halo to data and the scorecard's halo columns.

    Fitted: log M200, the concentration's offset from the typical value, and the galaxy's settings within
    settings_bounds (realistic walls by default; _standard_settings fixes them at SPARC's values, so only the halo is
    tuned). The cost is chi-squared plus the points paid for moving the concentration and the settings from their
    typical values (_prior_penalty). For the page (display) the halo stays within the sliders' ranges and is snapped to
    their resolution, and the settings are refitted, so the page shows the result exactly. Without display (the scores
    of all 175 SPARC galaxies) the halo search is HALO_FIT_V200_RANGE_KMS wide and nothing is snapped.
    """
    settings_bounds = settings_bounds or _realistic_settings(rotation, info)
    log_c_limit = FIT_LIMIT_SIGMA * HALO_CONCENTRATION_SCATTER_DEX
    if display:
        mass_range, scale_range = HALO_MASS_RANGE_MSUN, HALO_SCALE_RANGE_KPC
    else:
        mass_range = tuple(v**3 / (10.0 * G_KPC_KMS2_PER_MSUN * H0_KMS_PER_KPC) for v in HALO_FIT_V200_RANGE_KMS)
        scale_range = (0.0, math.inf)

    def halo_model(m200_msun: float, scale_radius_kpc: float):
        return lambda v_bar, radius: math.hypot(v_bar, _nfw_velocity(radius, m200_msun, scale_radius_kpc))

    def scale_radius(log_m200: float, log_c_offset: float) -> float:
        m200 = 10**log_m200
        return _r200_kpc(m200) / (_halo_concentration(m200) * 10**log_c_offset)

    def concentration_cost(log_c_offset: float) -> float:
        return (log_c_offset / HALO_CONCENTRATION_SCATTER_DEX) ** 2

    def cost(p: list[float]) -> float:
        rs = scale_radius(p[0], p[1])
        if not scale_range[0] <= rs <= scale_range[1]:
            return math.inf
        return (_chi_squared(rotation, info, p[2:], halo_model(10 ** p[0], rs)) + concentration_cost(p[1])
                + _prior_penalty(info, p[2:], settings_bounds))

    bounds = [tuple(math.log10(m) for m in mass_range), (-log_c_limit, log_c_limit), *settings_bounds]
    total, best = _minimise_in_box(cost, bounds)
    settings = best[2:]
    if display:
        m200 = round(10 ** best[0] / HALO_MASS_STEP_MSUN) * HALO_MASS_STEP_MSUN
        rs = round(scale_radius(best[0], best[1]) / HALO_SCALE_STEP_KPC) * HALO_SCALE_STEP_KPC
        log_c_offset = math.log10(_r200_kpc(m200) / rs / _halo_concentration(m200))
        snapped = halo_model(m200, rs)

        def settings_cost(p: list[float]) -> float:
            return _chi_squared(rotation, info, p, snapped) + _prior_penalty(info, p, settings_bounds)

        total, settings = _pattern_search(settings_cost, settings, settings_cost(settings), settings_bounds,
                                          [(hi - lo) / 8.0 for lo, hi in settings_bounds])
        total += concentration_cost(log_c_offset)
    else:
        m200, log_c_offset = 10 ** best[0], best[1]
        rs = scale_radius(best[0], best[1])
    chi = _chi_squared(rotation, info, settings, halo_model(m200, rs))
    record = _settings_record(settings, settings_bounds)
    # The halo is checked as shown, after snapping (which can move it slightly past a limit).
    halo_names, halo_values, halo_bounds = ("m200_msun", "concentration"), [math.log10(m200), log_c_offset], bounds[:2]
    if display:
        halo_names, halo_values, halo_bounds = (*halo_names, "scale_radius_kpc"), [*halo_values, rs], [*halo_bounds, scale_range]
    record["at_limit"] = {**_limits_hit(halo_names, halo_values, halo_bounds), **record["at_limit"]}
    return {
        "m200_msun": m200 if display else float(f"{m200:.4g}"),
        "scale_radius_kpc": rs if display else round(rs, 3),
        "concentration": round(_r200_kpc(m200) / rs, 3),
        **record,
        "chi2": round(chi, 3),
        # Points paid for moving the concentration and the settings from their typical values (added to AIC).
        "penalty": round(total - chi, 3),
    }


def fit_mond(rotation: dict[str, list[float]], info: GalaxyInfo) -> dict[str, Any]:
    """Best MOND fit, the Best realistic fits switch: a0 stays at the measured value, and the galaxy's settings move
    within their walls at a cost (_prior_penalty), minimising chi-squared plus that cost."""
    settings_bounds = _realistic_settings(rotation, info)

    def model(v_bar: float, radius: float) -> float:
        return _mond_velocity(v_bar, radius, MOND_A0_MEASURED_MS2)

    total, best = _minimise_in_box(
        lambda p: _chi_squared(rotation, info, p, model) + _prior_penalty(info, p, settings_bounds), settings_bounds)
    chi = _chi_squared(rotation, info, best, model)
    return {"a0_ms2": MOND_A0_MEASURED_MS2, **_settings_record(best, settings_bounds), "chi2": round(chi, 3),
            "penalty": round(total - chi, 3)}


def build_galaxy_record(preset: GalaxyPreset, galaxy_info: dict[str, GalaxyInfo]) -> dict[str, Any]:
    """Collect everything the page needs to model one preset galaxy."""
    galaxy = load_sparc_galaxy(preset.sparc_id)
    info = galaxy_info[preset.sparc_id.upper()]
    if abs(info.dist_mpc - galaxy["distance_mpc"]) > 1e-6:
        raise ValueError(f"{preset.sparc_id}: Table 1 and table2 distances differ")
    return {
        "id": preset.sparc_id,
        "name": preset.name,
        "summary": preset.summary,
        "catalogue": {
            "distance_mpc": info.dist_mpc,
            "distance_err_mpc": info.e_dist_mpc,
            "inclination_deg": info.inc_deg,
            "inclination_err_deg": info.e_inc_deg,
            "hubble_type": int(info.hubble_type),
            "luminosity_36_1e9_lsun": info.lum_36_1e9_lsun,
            "hi_mass_1e9_msun": info.hi_mass_1e9_msun,
            "v_flat_kms": info.v_flat_kms,
        },
        "best_fit": with_uncertainties(preset.sparc_id, {
            "nfw_standard": fit_nfw(galaxy["rotation"], info, _standard_settings(info)),
            "nfw": fit_nfw(galaxy["rotation"], info),
            "mond": fit_mond(galaxy["rotation"], info),
        }),
        "rotation": galaxy["rotation"],
    }


def with_uncertainties(sparc_id: str, fits: dict[str, dict[str, Any]]) -> dict[str, dict[str, Any]]:
    """Add each fit's 1-sigma ranges from FIT_UNCERTAINTY_PATH (made by analysis/fit_uncertainties.py, Will's choice of
    method, 27 Nov 2026). They are only valid for the fits they were measured on, so a file that no longer matches a
    fit's chi-squared stops the build."""
    stored_file = json.loads(FIT_UNCERTAINTY_PATH.read_text(encoding="utf-8"))
    stored = stored_file["galaxies"].get(sparc_id, {})
    for kind, fit in fits.items():
        record = stored.get(kind)
        if record is None or record["fit_chi2"] != fit["chi2"] or stored_file.get("fit_method") != FIT_METHOD:
            raise RuntimeError(f"{FIT_UNCERTAINTY_PATH.name} does not match the {sparc_id} {kind} fit: "
                               "run python analysis/fit_uncertainties.py, then this script again")
        fit.update(uncertainty=record["uncertainty"], uncertainty_cut=record["uncertainty_cut"],
                   uncertainty_halo_limit=record["uncertainty_halo_limit"], uncertainty_chi2_rise=record["chi2_rise"])
    return fits


def all_sparc_scores(galaxies: list[dict[str, Any]]) -> dict[str, Any]:
    """The Scorecard's all-SPARC panel from ALL_SPARC_FITS_PATH (made by analysis/fit_all_sparc.py with this file's own
    fits). The file is only valid for the fits it was made with, so if it does not give the presets' own chi-squared the
    build stops. Each galaxy is sent as [display name, SPARC id, chi2_r for each of ALL_SPARC_MODELS (null: N <= k)]."""
    stored = json.loads(ALL_SPARC_FITS_PATH.read_text(encoding="utf-8"))
    by_id = {g["name"].upper(): g for g in stored["galaxies"]}
    # The halo fits there use the wider, unsnapped search (fit_nfw without display), so only the MOND fits can match the
    # presets exactly; the method fingerprint covers the rest.
    stale = stored["settings"].get("method") != FIT_METHOD or any(
        by_id[g["id"].upper()]["scores"]["mond"]["chi2"] != g["best_fit"]["mond"]["chi2"] for g in galaxies)
    if stale:
        raise RuntimeError(f"{ALL_SPARC_FITS_PATH.name} was made with other fits: "
                           "run python analysis/fit_all_sparc.py, then this script again")
    # Halo vs MOND by AIC on every galaxy: each idea's lower AIC of its two fits (a fit with N <= k is skipped), with
    # AIC = chi-squared + the points paid for moving values from their typical ones + 2 per value the idea tunes itself.
    def idea_aic(scores: dict[str, Any], idea: str) -> float | None:
        options = [scores[m]["chi2"] + scores[m]["penalty"] + 2 * AIC_OWN_VALUES[m] for m in AIC_IDEA_FITS[idea] if scores[m]["chi2_r"] is not None]
        return min(options) if options else None
    gaps = []  # MOND's AIC minus the halo's: positive favours the halo
    for g in stored["galaxies"]:
        halo, mond = idea_aic(g["scores"], "halo"), idea_aic(g["scores"], "mond")
        if halo is not None and mond is not None:
            gaps.append(mond - halo)
    aic = {"scored": len(gaps),
           "halo": sum(gap >= AIC_TIE_GAP for gap in gaps), "mond": sum(gap <= -AIC_TIE_GAP for gap in gaps),
           "tie": sum(abs(gap) < AIC_TIE_GAP for gap in gaps),
           "halo_strong": sum(gap > AIC_STRONG_GAP for gap in gaps), "mond_strong": sum(gap < -AIC_STRONG_GAP for gap in gaps)}
    return {
        "aic": aic,
        "models": list(ALL_SPARC_MODELS),
        "galaxies": [[SPARC_NAME_SPACING.sub(lambda m: f"{m[1]} {m[2]}", g["name"]), g["name"], [g["scores"][m]["chi2_r"] for m in ALL_SPARC_MODELS]]
                     for g in stored["galaxies"]],
        "low_quality": sum(g["quality"] == 3 for g in stored["galaxies"]),
        "summary": stored["summary"],
    }


GALAXIES_JS_HEADER = """/*
 * galaxies.js - SPARC rotation-curve presets for Simulating the Invisible, the galaxy rotation simulator.
 *
 * Generated by generate_interactive_html.py from data/sparc/table2.dat and table1.mrt (SPARC mass
 * models and galaxy sample: Lelli, McGaugh & Schombert 2016, AJ 152, 157). Do not edit by hand: add or change presets in
 * GALAXY_PRESETS in the generator and run it again. The generator also inlines this code
 * into index.html, so the published page does not load this file separately.
 *
 * Radii are in kpc and velocities in km/s. v_gas_kms keeps SPARC's sign (the gas term can be
 * negative). catalogue holds SPARC Table 1's distance and inclination with their errors.
 * best_fit holds the generator's fits. nfw_standard tunes only the halo, with SPARC's standard
 * mass-to-light ratios, distance and inclination (the page's default). nfw and mond also tune those
 * settings, searched only over physically realistic values (and the halo concentration or a0): the
 * Best realistic fits switch. See fit_nfw and fit_mond. These are model results, not measurements.
 */
"""


def render_galaxies_js(galaxies: list[dict[str, Any]]) -> str:
    """Render the galaxies.js registry: a JavaScript lookup keyed by SPARC id."""

    def dump(value: Any) -> str:
        return json.dumps(value, allow_nan=False)

    lines = [GALAXIES_JS_HEADER.rstrip("\n"), "window.GALAXIES = {"]
    for galaxy in galaxies:
        lines += [
            f"  {dump(galaxy['id'])}: {{",
            f"    id: {dump(galaxy['id'])},",
            f"    name: {dump(galaxy['name'])},",
            f"    summary: {dump(galaxy['summary'])},",
            f"    catalogue: {dump(galaxy['catalogue'])},",
            "    best_fit: {",
            *(f"      {model}: {dump(fit)}," for model, fit in galaxy["best_fit"].items()),
            "    },",
            "    rotation: {",
            *(f"      {name}: {dump(galaxy['rotation'][name])}," for name in ROTATION_COLUMNS),
            "    },",
            "  },",
        ]
    lines.append("};")
    return "\n".join(lines) + "\n"


HTML_TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <meta name="description" content="Simulating the Invisible: an interactive galaxy rotation simulator testing dark matter and MOND against real SPARC rotation curves of __GALAXY_NAMES__">
  <title>Simulating the Invisible · Galaxy rotation, dark matter and MOND</title>
  <!-- Link previews (WhatsApp, Teams, etc.): social_card.png is a 1200 x 630 screenshot of the homepage, published beside index.html. -->
  <meta property="og:type" content="website">
  <meta property="og:title" content="Simulating the Invisible">
  <meta property="og:description" content="An interactive galaxy rotation simulator testing dark matter and MOND against real SPARC rotation curves.">
  <meta property="og:url" content="https://will-codes-astro.github.io/Interactive_Galaxy_Rotation_Simulator/">
  <meta property="og:image" content="https://will-codes-astro.github.io/Interactive_Galaxy_Rotation_Simulator/social_card.png">
  <meta property="og:image:width" content="1200"><meta property="og:image:height" content="630">
  <meta name="twitter:card" content="summary_large_image">
  <link rel="icon" type="image/svg+xml" href="data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 32 32'%3E%3ClinearGradient id='g' x1='0' y1='0' x2='1' y2='0'%3E%3Cstop offset='0' stop-color='%23b39ae8'/%3E%3Cstop offset='1' stop-color='%23f2c879'/%3E%3C/linearGradient%3E%3Crect width='32' height='32' rx='7' fill='%230c1322'/%3E%3Cpath d='M4 27C6.5 14 9 10.5 12 10.5S20 15 29 19.5' fill='none' stroke='%235fd0e0' stroke-width='2' stroke-dasharray='2.5 2.2' stroke-linecap='round'/%3E%3Cpath d='M4 27C6.5 14 9 10 12 9.5S20 9 29 9' fill='none' stroke='url(%23g)' stroke-width='3.2' stroke-linecap='round'/%3E%3Ccircle cx='17' cy='9.2' r='1.9' fill='%23f4f7fb'/%3E%3Ccircle cx='24' cy='9' r='1.9' fill='%23f4f7fb'/%3E%3C/svg%3E">
  <link rel="preconnect" href="https://fonts.googleapis.com">
  <link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
  <link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600&family=JetBrains+Mono:wght@400;500&family=Source+Serif+4:opsz,wght@8..60,500;8..60,600&display=swap" rel="stylesheet">
  <!-- The graph and 3D libraries load at the end of the body (see there), so the homepage shows before they arrive. -->
  <link rel="preconnect" href="https://cdn.plot.ly"><link rel="preconnect" href="https://cdnjs.cloudflare.com"><link rel="preconnect" href="https://cdn.jsdelivr.net">
  <link rel="preload" as="script" href="__PLOTLY_URL__"><link rel="preload" as="script" href="https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js">
  <link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.css">
  <style>
    :root { color-scheme: dark; --bg:#050910; --panel:#0a111b; --line:#1b2a3a; --ink:#dbe7f4; --muted:#91a4b8; --cyan:#8ab4f8; --gold:#f2c879; }
    * { box-sizing:border-box; }
    sub, sup { line-height:0; } /* a subscript never makes its line taller than its neighbours */
    body { margin:0; background:var(--bg); color:var(--ink); font:14px/1.45 "Segoe UI",sans-serif; }
    header { display:flex; align-items:flex-end; justify-content:space-between; gap:20px; padding:22px 26px 16px; border-bottom:1px solid var(--line); background:#070d15; }
    .eyebrow { color:var(--cyan); text-transform:uppercase; letter-spacing:.12em; font-size:11px; }
    h1 { font-size:22px; line-height:1.15; margin:5px 0 0; font-weight:600; }
    .header-stats { display:flex; flex-wrap:nowrap; justify-content:flex-end; gap:8px; flex:0 0 auto; align-items:flex-start; }
    .stat { min-width:0; padding:7px 12px 8px; border:1px solid var(--line); border-radius:8px; background:linear-gradient(160deg,rgba(138,180,248,0.09),rgba(138,180,248,0.015)); white-space:nowrap; }
    .stat.ml { background:linear-gradient(160deg,rgba(242,200,121,0.12),rgba(242,200,121,0.02)); border-color:rgba(242,200,121,0.28); }
    .stat-label { color:var(--muted); font-size:9px; letter-spacing:.1em; text-transform:uppercase; }
    .stat-value { margin-top:1px; font-size:18px; font-weight:600; line-height:1.15; color:var(--cyan); font-variant-numeric:tabular-nums; }
    .stat-value small { font-size:12px; font-weight:400; color:var(--muted); margin-left:3px; }
    .stat.ml .stat-value { color:var(--gold); }
    .ml-col { display:flex; flex-direction:column; align-items:stretch; gap:6px; }
    .fit-toggle { display:flex; align-items:center; justify-content:space-between; gap:10px; padding:5px 10px; border:1px solid rgba(138,180,248,0.28); border-radius:8px; background:rgba(138,180,248,0.05); font-size:11px; color:var(--muted); cursor:pointer; user-select:none; white-space:nowrap; }
    .fit-toggle[hidden] { display:none; }
    .fit-toggle input { position:absolute; opacity:0; width:0; height:0; }
    .fit-toggle .track { position:relative; width:30px; height:16px; border-radius:999px; background:#16222f; border:1px solid rgba(120,150,180,0.4); transition:background .2s,border-color .2s; flex:none; }
    .fit-toggle .track::after { content:""; position:absolute; top:2px; left:2px; width:10px; height:10px; border-radius:50%; background:#dbe7f4; transition:transform .2s; }
    .fit-toggle input:checked ~ .track { background:rgba(138,180,248,0.25); border-color:rgba(138,180,248,0.7); }
    .fit-toggle input:checked ~ .track::after { transform:translateX(14px); background:#8ab4f8; }
    .fit-toggle input:focus-visible ~ .track { outline:2px solid var(--cyan); outline-offset:2px; }
    .fit-toggle input:checked ~ .fit-label { color:var(--ink); }
    .ml-pair { display:flex; gap:16px; }
    .ml-source { display:block; margin-top:2px; color:var(--muted); font-size:10px; letter-spacing:.02em; }
    .ml-pair span { display:block; font-size:10px; font-weight:400; color:var(--muted); letter-spacing:.06em; }
    .ml-col { position:relative; }
    .ml-row { display:flex; gap:8px; }
    .ml-row .stat.ml { flex:1 1 auto; }
    .ml-col > .stat, .ml-col > .ml-row { flex:1 1 auto; } /* tiles fill the row's height, so they all match */
    @media (min-width:901px) { #tiltStat { min-width:166px; } } /* room for its longest source line, so the switch beside it stays put when it is flipped */
    .stat.ml .stat-label { display:flex; align-items:center; justify-content:space-between; gap:8px; }
    .ml-info { padding:0 6px; border:1px solid rgba(242,200,121,0.45); border-radius:999px; background:transparent; color:var(--gold); font:600 10px/1.5 "Segoe UI",sans-serif; letter-spacing:0; text-transform:none; cursor:pointer; }
    .ml-info:hover, .ml-info[aria-expanded="true"] { background:rgba(242,200,121,0.16); }
    .ml-info:focus-visible { outline:2px solid var(--cyan); outline-offset:2px; }
    .stat.ml.off { display:none; }
    [data-preset-only][hidden], .stability[hidden] { display:none !important; }
    .ml-explainer { position:absolute; top:calc(100% + 8px); right:0; z-index:40; width:340px; max-width:calc(100vw - 32px); padding:14px 16px; border:1px solid rgba(242,200,121,0.35); border-radius:8px; background:#0c1520; box-shadow:0 12px 32px rgba(0,0,0,0.55); font-size:12.5px; line-height:1.5; color:var(--ink); white-space:normal; }
    /* While the explainer is open, lift its section above the slider bar below it so the bar can't cover it. */
    .stats-row:has(.ml-explainer.open) { position:relative; z-index:160; }
    .stats-row { margin-bottom:14px; }
    .stats-row .header-stats { justify-content:flex-start; flex-wrap:wrap; }
    .stats-row .fit-toggle { align-self:center; padding:9px 14px; font-size:12px; }
    /* Wide screens: the tiles share the full row (the M/L + tilt pair takes two shares) instead of leaving it a third empty. */
    @media (min-width:1100px) { .stats-row .header-stats { flex-wrap:nowrap; } .stats-row .header-stats > :is(.ml-col,.stat) { flex:1 1 0; min-width:0; } .stats-row .header-stats > .ml-col:has(.ml-row) { flex-grow:2; } }
    .sim-head .tutorial-launch { justify-self:end; }
    @media (max-width:900px) { .sim-head .tutorial-launch { justify-self:start; } }
    .ml-explainer h3 { margin:0 0 6px; font-size:13px; color:var(--gold); }
    .ml-explainer p { margin:0 0 8px; }
    .ml-explainer ul { margin:0 0 8px; padding-left:18px; }
    .ml-explainer .ml-source { font-size:11px; color:var(--muted); margin:0; }
    .ml-explainer .ml-close { position:absolute; top:8px; right:10px; border:0; background:none; color:var(--muted); font-size:16px; cursor:pointer; }
    main { padding:16px; max-width:1800px; margin:auto; }
    .controls { display:grid; grid-template-columns:minmax(230px,1fr) minmax(230px,1fr) minmax(280px,1.4fr); gap:14px; padding:13px 16px; border:1px solid var(--line); background:var(--panel); border-radius:5px; margin-bottom:14px; }
    .control label { display:flex; justify-content:space-between; gap:12px; color:var(--muted); font-size:12px; margin-bottom:7px; }
    .control output { color:var(--ink); font-variant-numeric:tabular-nums; }
    .control-help { color:var(--muted); font-size:11px; margin:6px 0 0; min-height:32px; }
    .fit-actions { display:flex; flex-wrap:wrap; gap:7px; margin-top:7px; }
    .fit-button { font-size:11px; }
    #visibleMatterOnly.tutorial-reveal { animation:tutorial-reveal .3s ease-out; }
    @keyframes tutorial-reveal { from { opacity:0; } to { opacity:1; } }
    .model-bar { display:flex; align-items:center; gap:16px; flex-wrap:wrap; padding:10px 16px; border:1px solid var(--line); background:var(--panel); border-radius:5px; margin-bottom:14px; }
    .model-bar .model-label { color:var(--muted); font-size:11px; letter-spacing:.08em; text-transform:uppercase; }
    .switch { display:inline-flex; align-items:center; gap:10px; cursor:pointer; user-select:none; }
    .switch input { position:absolute; opacity:0; width:0; height:0; }
    .switch .track { position:relative; width:44px; height:24px; border-radius:999px; background:#16222f; border:1px solid rgba(120,150,180,0.4); transition:background .2s,border-color .2s; flex:none; }
    .switch .track::after { content:""; position:absolute; top:2px; left:2px; width:18px; height:18px; border-radius:50%; background:#dbe7f4; transition:transform .2s; }
    .switch input:checked ~ .track { background:rgba(255,174,92,0.25); border-color:rgba(255,174,92,0.7); }
    .switch input:checked ~ .track::after { transform:translateX(20px); background:#ffae5c; }
    .switch input:focus-visible ~ .track { outline:2px solid var(--cyan); outline-offset:2px; }
    .switch .opt { color:var(--muted); font-size:13px; transition:color .2s; }
    .switch .opt.active { color:var(--ink); font-weight:600; }
    .control.disabled { opacity:.35; pointer-events:none; }
    .control.disabled input, .control.disabled button { cursor:not-allowed; }
    .mond-note { color:var(--c-mond-ink); font-size:12px; }
    .preset-picker { display:flex; align-items:center; gap:16px; flex-wrap:wrap; }
    .preset-picker[hidden], .sandbox[hidden], .stability-chip[hidden] { display:none; }
    /* Galaxy source: two big choice cards (real data or build your own), the first decision on the Simulator. Visual only. */
    .source-toggle { flex:1 1 100%; display:grid; grid-template-columns:1fr 1fr; gap:12px; }
    .source-toggle label { position:relative; display:flex; cursor:pointer; border-radius:12px; }
    .source-toggle input { position:absolute; inset:0; width:100%; height:100%; margin:0; opacity:0; cursor:pointer; }
    .source-card { flex:1; display:flex; align-items:flex-start; gap:14px; padding:14px 16px; border:1px solid var(--line-strong); border-radius:12px; background:rgba(255,255,255,.025); color:var(--muted); transition:background .2s,border-color .2s,box-shadow .2s,color .2s; }
    .source-icon { flex:none; width:40px; height:40px; padding:6px; border-radius:10px; background:rgba(138,180,248,.08); color:var(--muted); transition:color .2s,background .2s; }
    .source-text { display:flex; flex-direction:column; gap:2px; min-width:0; }
    .source-text small { font:500 10.5px var(--f-mono); letter-spacing:.14em; text-transform:uppercase; color:var(--muted); }
    .source-text b { font-size:17px; font-weight:600; color:var(--ink); }
    .source-text > span { font-size:12.5px; line-height:1.45; }
    .source-toggle label:hover input:not(:checked) + .source-card { border-color:rgba(138,180,248,.5); background:rgba(138,180,248,.05); color:var(--ink-2); }
    .source-toggle input:checked + .source-card { border-color:rgba(138,180,248,.75); background:linear-gradient(180deg,rgba(138,180,248,.16),rgba(138,180,248,.06)); color:var(--ink); box-shadow:0 0 0 1px rgba(138,180,248,.35), 0 0 22px rgba(120,170,255,.22); }
    .source-toggle input:checked + .source-card .source-icon { color:#cfe0ff; background:rgba(138,180,248,.22); }
    .source-toggle input:checked + .source-card .source-text small { color:var(--cyan); }
    .source-toggle input:focus-visible + .source-card { outline:2px solid var(--cyan); outline-offset:2px; }
    @media (max-width:640px) { .source-toggle { grid-template-columns:1fr; gap:8px; } .source-card { padding:11px 13px; gap:11px; } .source-icon { width:34px; height:34px; } .source-text b { font-size:15.5px; } }
    .sandbox { margin-bottom:14px; padding:13px 16px 14px; border:1px solid var(--line); background:var(--panel); border-radius:5px; }
    .galaxy-type { margin:0 0 12px; padding:10px 14px 11px; border:1px solid var(--line-strong); border-left:3px solid var(--accent); border-radius:6px; background:linear-gradient(160deg,rgba(138,180,248,.08),rgba(138,180,248,.01)); }
    .galaxy-type-kicker { margin:0; color:var(--muted); font-size:10px; letter-spacing:.1em; text-transform:uppercase; }
    .galaxy-type h3 { margin:2px 0 4px; color:var(--ink); font-size:16px; }
    .galaxy-type p { margin:0 0 5px; font-size:12.5px; line-height:1.45; }
    .galaxy-type .galaxy-type-example { color:var(--muted); font-size:12px; }
    .galaxy-type-tags { display:flex; flex-wrap:wrap; gap:6px; margin:6px 0; padding:0; list-style:none; }
    .galaxy-type-tags li { padding:2px 9px; border:1px solid var(--line); border-radius:999px; color:var(--cyan); font-size:11px; }
    .galaxy-type .galaxy-type-note { margin:0; color:var(--muted); font-size:10.5px; }
    .sandbox-head { display:flex; align-items:baseline; justify-content:space-between; gap:6px 16px; flex-wrap:wrap; margin-bottom:12px; }
    .sandbox-head p { margin:0; color:var(--muted); font-size:12px; }
    .sandbox-groups { display:grid; grid-template-columns:repeat(3,minmax(0,1fr)); gap:14px 22px; }
    .sandbox-group { display:flex; flex-direction:column; gap:10px; min-width:0; }
    .sandbox-group h3 { margin:0; color:var(--cyan); font-size:11px; font-weight:600; letter-spacing:.1em; text-transform:uppercase; }
    .sandbox .control-help { min-height:0; }
    .sandbox-summary { margin:0; display:grid; grid-template-columns:1fr auto; gap:3px 12px; padding:9px 11px; border:1px solid rgba(120,150,180,0.2); border-radius:8px; background:rgba(120,150,180,0.05); font-size:12px; }
    .sandbox-stats-title { margin:10px 0 5px; }
    .sandbox-summary dt { color:var(--muted); white-space:nowrap; }
    .stat-q { position:relative; display:inline-grid; place-items:center; margin-left:5px; vertical-align:1px; width:14px; height:14px; flex:none; border:1px solid rgba(138,180,248,0.45); border-radius:3px; color:var(--cyan); font-size:9px; font-weight:600; line-height:1; cursor:help; }
    .stat-q::after { content:attr(data-tip); position:absolute; left:-4px; bottom:calc(100% + 6px); z-index:20; width:210px; padding:7px 9px; border:1px solid var(--line); border-radius:6px; background:#0d1825; color:var(--ink); font-size:11px; font-weight:400; line-height:1.4; text-align:left; white-space:normal; box-shadow:0 6px 18px rgba(0,0,0,0.5); pointer-events:none; }
    .sandbox-summary dd { margin:0; color:var(--ink); text-align:right; font-variant-numeric:tabular-nums; }
    .sandbox-footer { display:flex; align-items:center; justify-content:space-between; gap:10px 16px; flex-wrap:wrap; margin-top:12px; color:var(--muted); font-size:11px; }
    .sandbox-footer p { margin:0; }
    .stability { margin-top:14px; padding:12px 14px; border:1px solid rgba(95,208,224,0.3); border-radius:8px; background:rgba(95,208,224,0.05); }
    .stability[data-state=diffuse], .stability[data-state=dense] { border-color:rgba(255,138,128,0.55); background:rgba(255,138,128,0.07); }
    .stability[data-state=none] { border-color:rgba(120,150,180,0.25); background:rgba(120,150,180,0.05); }
    .stability-head { display:flex; align-items:center; justify-content:space-between; gap:8px 14px; flex-wrap:wrap; }
    .stability-title { color:#c3cfdb; font-size:11px; letter-spacing:.08em; text-transform:uppercase; }
    .stability-badge { padding:3px 11px; border-radius:999px; border:1px solid rgba(95,208,224,0.55); background:rgba(95,208,224,0.1); color:#8fe3ee; font-size:12px; font-weight:600; }
    .stability[data-state=diffuse] .stability-badge, .stability[data-state=dense] .stability-badge { border-color:rgba(255,138,128,0.7); background:rgba(255,138,128,0.14); color:#ffb4ac; }
    .stability[data-state=none] .stability-badge { border-color:rgba(120,150,180,0.35); background:rgba(120,150,180,0.08); color:var(--muted); font-weight:400; }
    .stability-reading { display:flex; align-items:baseline; flex-wrap:wrap; gap:4px 14px; margin:10px 0 2px; }
    .stability-c { font-size:20px; font-weight:600; color:var(--ink); font-variant-numeric:tabular-nums; }
    .stability-detail { color:var(--muted); font-size:12px; font-variant-numeric:tabular-nums; }
    .c-gauge { position:relative; height:8px; margin:12px 6px 0; border-radius:999px; background:rgba(255,138,128,0.28); }
    .c-band { position:absolute; top:0; bottom:0; border-radius:999px; background:rgba(95,208,224,0.55); }
    .c-marker { position:absolute; top:-4px; width:4px; height:16px; margin-left:-2px; border-radius:2px; background:#f4f7fb; box-shadow:0 0 0 2px rgba(5,9,16,0.8); transition:left .12s; }
    .stability[data-state=none] .c-marker { opacity:0; }
    .c-ticks { position:relative; height:16px; margin:5px 6px 0; color:var(--muted); font-size:10px; font-variant-numeric:tabular-nums; }
    .c-ticks span { position:absolute; transform:translateX(-50%); }
    .stability-message { margin:8px 0 0; color:#9fb0c2; font-size:12px; }
    .telemetry { position:absolute; top:8px; left:8px; z-index:100; padding:2px 6px; border:1px solid rgba(255,255,255,.07); border-radius:5px; background:rgba(8,14,24,.28); color:rgba(255,255,255,.5); font:9px/1.45 ui-monospace,Consolas,monospace; letter-spacing:.2px; pointer-events:none; }
    .tm-row[hidden], .halo-info[hidden] { display:none; }
    .tm-row { display:flex; justify-content:space-between; gap:9px; }
    .tm-row b { color:rgba(255,255,255,.78); font-weight:600; font-variant-numeric:tabular-nums; }
    /* χ² readout: fullscreen only (the curve panel shows it otherwise), and only for SPARC presets. */
    .tm-chi { display:none; }
    #orbitPlot:fullscreen .tm-chi:not([hidden]), #orbitPlot:-webkit-full-screen .tm-chi:not([hidden]), #orbitPlot.fullscreen-active .tm-chi:not([hidden]) { display:flex; }
    .tm-chi b.good { color:#93e3a0; } .tm-chi b.ok { color:#f2d675; } .tm-chi b.poor { color:#ff9d94; }
    .stability-chip { position:absolute; top:44px; left:12px; z-index:100; max-width:min(300px,calc(100% - 190px)); padding:5px 10px; border-radius:8px; border:1px solid rgba(255,138,128,0.6); background:rgba(40,10,10,0.6); -webkit-backdrop-filter:blur(10px); backdrop-filter:blur(10px); color:#ffb4ac; font-size:11px; font-weight:600; line-height:1.35; pointer-events:none; }
    html.calm .c-marker { transition:none; }
    @media (max-width:960px) { .sandbox-groups { grid-template-columns:1fr 1fr; } }
    @media (max-width:560px) { .sandbox-groups { grid-template-columns:1fr; } .preset-picker { gap:10px; } }
    .learn { margin-top:14px; display:grid; grid-template-columns:1fr 1fr; gap:14px; }
    .learn article { background:var(--panel); border:1px solid var(--line); border-radius:5px; padding:0 16px 6px; min-width:0; }
    .learn h3 { margin:0; padding:12px 0; font-size:14px; font-weight:600; }
    .learn article.nfw h3 { color:var(--c-dm); } .learn article.mond h3 { color:var(--c-mond); }
    .learn p { color:#9fb0c2; font-size:13px; margin:0 0 10px; }
    .learn p.tldr { color:#dbe7f4; }
    @media (max-width:900px) { .learn { grid-template-columns:1fr; } }
    input[type=range] { width:100%; accent-color:var(--cyan); }
    .panel-grid { display:grid; grid-template-columns:1.12fr 1fr; gap:14px; }
    .panel { min-width:0; background:var(--panel); border:1px solid var(--line); border-radius:5px; overflow:hidden; }
    .panel-heading { display:flex; align-items:baseline; justify-content:space-between; gap:12px; padding:13px 16px 0; }
    h2 { margin:0; font-size:14px; font-weight:600; }
    .panel-heading span { color:var(--muted); font-size:11px; }
    .key { margin:0 16px 14px; padding:0 14px; border:1px solid rgba(120,150,180,0.2); border-radius:8px; background:rgba(120,150,180,0.05); font-size:12px; color:#9fb0c2; }
    .key summary { cursor:pointer; padding:11px 0; color:#c3cfdb; font-size:11px; letter-spacing:.06em; text-transform:uppercase; }
    .key h3 { margin:14px 0 6px; color:#c3cfdb; font-size:12px; }
    .key p { margin:0 0 10px; }
    .key-content { padding-bottom:4px; }
    .key ul { list-style:none; margin:0; padding:0; display:grid; grid-template-columns:repeat(auto-fit,minmax(260px,1fr)); gap:5px 18px; }
    .key b { color:#e6edf5; font-weight:600; }
    .sw { display:inline-block; width:16px; height:3px; border-radius:2px; margin-right:7px; vertical-align:middle; }
    .sw.dot { width:8px; height:8px; border-radius:50%; margin:0 11px 0 4px; }
    .sw.dash { background:none; height:0; border-top:3px dotted; }
    .sw.bar { width:6px; height:10px; margin-right:2px; }
    .key .g { color:#93e3a0; } .key .o { color:#f2d675; } .key .r { color:#ff9d94; }
    #chiBadge { font-variant-numeric:tabular-nums; padding:3px 10px; border-radius:999px; border:1px solid rgba(120,150,180,0.3); background:rgba(120,150,180,0.08); color:#c3cfdb; font-size:12px; }
    #chiBadge.good { border-color:rgba(120,214,140,0.55); color:#93e3a0; } #chiBadge.ok { border-color:rgba(236,204,96,0.55); color:#f2d675; } #chiBadge.poor { border-color:rgba(255,138,128,0.6); color:#ff9d94; }
    .plot { width:100%; height:min(68vh,700px); min-height:420px; }
    /* Rotation-curve readout: a custom box, guide line and dots that glide between SPARC radii (visual only). */
    .curve-wrap { position:relative; }
    #curvePlot { touch-action:pan-y; -webkit-tap-highlight-color:transparent; }
    .curve-hover { position:absolute; inset:0; z-index:5; pointer-events:none; opacity:0; transition:opacity .18s ease; }
    .curve-hover.on { opacity:1; }
    .curve-hover .ch-line { position:absolute; left:0; top:0; width:0; border-left:1px dashed rgba(200,215,230,.45); will-change:transform; }
    .curve-hover .ch-dot { position:absolute; left:-5px; top:-5px; width:10px; height:10px; box-sizing:border-box; border-radius:50%; border:2px solid #070b14; box-shadow:0 0 0 1px rgba(255,255,255,.3),0 0 8px currentColor; background:currentColor; will-change:transform; }
    .curve-hover .ch-box { position:absolute; left:0; top:0; padding:4px 7px 5px; border:1px solid rgba(148,170,200,.25); border-radius:6px; background:rgba(10,15,26,.8); -webkit-backdrop-filter:blur(4px); backdrop-filter:blur(4px); color:#eef2f8; font:10.5px/1.4 Inter,"Segoe UI",system-ui,sans-serif; white-space:nowrap; box-shadow:0 4px 12px rgba(0,0,0,.35); will-change:transform; }
    .ch-box .ch-r { margin-bottom:1px; color:#8e9db3; font:500 10px "JetBrains Mono",ui-monospace,Consolas,monospace; }
    .ch-row { display:flex; align-items:center; gap:5px; }
    .ch-row i { flex:none; width:7px; height:2px; border-radius:1px; }
    .ch-row span { flex:1; margin-right:6px; color:#b8c4d6; }
    .ch-row b { font-weight:600; font-variant-numeric:tabular-nums; }
    .ch-row.ch-res { margin-top:2px; padding-top:2px; border-top:1px solid rgba(148,170,200,.16); }
    .curve-hint { display:none; margin:2px 16px 10px; color:var(--muted); font-size:12px; }
    .on-touch { display:none; }
    @media (hover:none) and (pointer:coarse) {
      .curve-hint { display:block; }
      .on-touch { display:inline; } .on-mouse { display:none; }
      .curve-hover .ch-box { padding:4px 7px 5px; font-size:11px; }
      .ch-box .ch-r { font-size:10.5px; }
      .stat-q { width:22px; height:22px; font-size:11px; }
      .stat-q:hover::after, .stat-q:focus-visible::after { opacity:0; visibility:hidden; }
      .stat-q.open::after { opacity:1; visibility:visible; width:min(210px,62vw); }
      .telemetry { padding:3px 7px; font-size:11px; }
      input[type=range] { height:34px; }
      input[type=range]::-webkit-slider-thumb { width:24px; height:24px; margin-top:-10px; }
      input[type=range]::-moz-range-thumb { width:20px; height:20px; }
      .fs-sliders input[type=range] { height:30px; }
      .fs-play { width:36px; height:36px; }
    }
    /* isolation: the readout, warning chip and star rings stack inside the 3D view, so they never show through the top menu. */
    #orbitPlot { position:relative; isolation:isolate; touch-action:none; overscroll-behavior:contain; user-select:none; -webkit-user-select:none; cursor:grab; }
    #orbitPlot.dragging { cursor:grabbing; }
    #orbitPlot canvas { display:block; width:100% !important; height:100% !important; touch-action:none; }
    #orbitPlot:fullscreen, #orbit-plot-container:fullscreen { width:100vw; height:100vh; max-height:none; border:0; border-radius:0; background:#020206; }
    #orbitPlot:-webkit-full-screen, #orbit-plot-container:-webkit-full-screen { width:100vw; height:100vh; max-height:none; border:0; border-radius:0; background:#020206; }
    .timeline-row { display:flex; align-items:center; gap:12px; }
    .timeline-row input[type=range] { flex:1; min-width:0; }
    .play-btn { display:inline-flex; align-items:center; justify-content:center; gap:6px; min-width:44px; min-height:44px; padding:0 14px; flex:none; font-size:13px; border-radius:22px; background:rgba(138,180,248,.12); border-color:var(--cyan); touch-action:manipulation; }
    .play-btn[aria-pressed=true] { background:rgba(138,180,248,.28); }
    @media(max-width:560px) { .play-btn .play-text { display:none; } .play-btn { width:44px; padding:0; } }
    .fullscreen-active { position:fixed !important; inset:0; z-index:9999; width:100vw !important; height:100dvh !important; max-height:none !important; min-height:0 !important; border:0 !important; border-radius:0 !important; background:#020206; }
    body.fullscreen-lock { overflow:hidden; }
    .fs-sliders { display:none; position:absolute; left:12px; bottom:12px; z-index:3; width:min(280px,calc(100% - 24px)); padding:8px 10px; gap:4px; flex-direction:column; border-radius:10px; border:1px solid rgba(255,255,255,.14); background:rgba(14,24,38,.55); -webkit-backdrop-filter:blur(14px); backdrop-filter:blur(14px); color:var(--ink); font-size:11px; cursor:default; }
    #orbitPlot:fullscreen .fs-sliders, #orbitPlot:-webkit-full-screen .fs-sliders, #orbitPlot.fullscreen-active .fs-sliders { display:flex; }
    /* Outside fullscreen (laptops and tablets), the same box docks in the 3D view once the slider bar is off screen. */
    @media (min-width:641px) { body:not(.tutorial-active) #orbitPlot.slider-dock .fs-sliders { display:flex; } }
    .fs-sliders .fs-row { display:flex; flex-direction:column; gap:4px; }
    .fs-sliders .fs-row[hidden] { display:none; }
    .fs-sliders label { display:flex; justify-content:space-between; gap:8px; color:var(--muted); }
    .fs-sliders output { color:var(--ink); font-variant-numeric:tabular-nums; }
    .fs-sliders input[type=range] { width:100%; height:16px; margin:0; }
    .control[hidden] { display:none; }
    @media (min-width:961px) { .sim-stage .controls:has(#massControl[hidden]) { grid-template-columns:auto minmax(0,1.35fr) repeat(2,minmax(0,1fr)); } }
    .gravity-label { display:block; margin-bottom:9px; color:var(--ink-2); font-size:12.5px; font-weight:500; }
    /* Gravity model: two colour-coded cards. Purple = dark matter (the halo line and 3D halo), gold = MOND (its zone). */
    .model-cards { display:grid; grid-template-columns:minmax(0,1fr) minmax(0,1fr); gap:8px; margin:2px 0 0; }
    .model-card { position:relative; display:flex; cursor:pointer; border-radius:10px; }
    .model-card input { position:absolute; inset:0; width:100%; height:100%; margin:0; opacity:0; cursor:pointer; }
    .sim-stage .model-cards .model-card > span { flex:1 1 0; min-width:0; display:flex; flex-direction:column; gap:1px; padding:8px 11px 8px 26px; border:1px solid var(--line-strong); border-radius:10px; background:rgba(255,255,255,.025); color:var(--muted); transition:background .2s,border-color .2s,box-shadow .2s; }
    .model-card > span::before { content:''; position:absolute; left:10px; top:13px; width:9px; height:9px; border-radius:50%; border:1.5px solid currentColor; transition:background .2s; }
    .model-card b { font-size:14px; font-weight:600; color:var(--ink-2); }
    .model-card small { font-size:11.5px; line-height:1.3; }
    .model-card.is-dm { --mc:179,154,232; } .model-card.is-mond { --mc:242,200,121; }
    .model-card:hover input:not(:checked) + span { border-color:rgba(var(--mc),.55); }
    .model-card input:checked + span { border-color:rgba(var(--mc),.85); background:linear-gradient(180deg,rgba(var(--mc),.18),rgba(var(--mc),.06)); color:rgb(var(--mc)); box-shadow:0 0 0 1px rgba(var(--mc),.35), 0 0 18px rgba(var(--mc),.22); }
    .model-card input:checked + span::before { background:rgb(var(--mc)); }
    .model-card input:checked + span b { color:var(--ink); }
    .model-card input:focus-visible + span { outline:2px solid var(--cyan); outline-offset:2px; }
    .gravity-control .control-help { max-width:300px; }
    @media (max-width:960px) { .gravity-control { grid-column:1/-1; } }
    .fs-time { display:flex; align-items:center; justify-content:space-between; gap:8px; margin-bottom:4px; }
    .fs-play { flex:none; width:28px; height:28px; min-height:0; padding:0; border-radius:50%; display:inline-flex; align-items:center; justify-content:center; font-size:12px; line-height:1; }
    .fs-time output { margin-left:auto; }
    .track-input { width:100%; box-sizing:border-box; padding:6px 9px; border-radius:8px; border:1px solid rgba(255,255,255,.18); background:rgba(8,14,22,.6); color:var(--ink); font:inherit; font-size:13px; }
    .fs-time .track-input { width:58px; padding:3px 6px; font-size:11px; }
    .star-mark.track { color:#b8f58c; }
    .fs-time output { color:var(--muted); font-variant-numeric:tabular-nums; }
    /* Tutorial star marks: rings that follow chosen test stars, with a live label. Tutorial aids only. */
    .star-mark { position:absolute; left:0; top:0; z-index:4; width:0; height:0; color:#8ab4f8; pointer-events:none; }
    .star-mark.warm { color:#ffb27a; }
    .star-mark.edge::before { border-style:dashed; animation:none; }
    .star-mark.flip span { left:auto; right:17px; }
    .star-mark[hidden] { display:none; }
    .star-mark::before { content:''; position:absolute; left:-13px; top:-13px; width:22px; height:22px; border:2px solid currentColor; border-radius:50%; box-shadow:0 0 12px currentColor; animation:star-mark-pulse 1.6s ease-in-out infinite; }
    .star-mark span { position:absolute; left:17px; top:-10px; white-space:nowrap; padding:2px 7px; border-radius:6px; background:rgba(8,14,22,.8); color:#eef8ff; border:1px solid currentColor; font-size:11px; font-weight:600; font-variant-numeric:tabular-nums; }
    @keyframes star-mark-pulse { 0%,100% { transform:scale(1); opacity:1; } 50% { transform:scale(1.3); opacity:.6; } }
    html.calm .star-mark::before { animation:none; }
    /* Inside fullscreen the tutorial card stays bottom-right, clear of the corner controls. */
    #orbitPlot .tutorial-card, #orbitPlot .tutorial-card.on-left { left:auto; right:16px; bottom:16px; width:min(340px,calc(100% - 32px)); max-height:min(52vh,430px); }
    @media (max-width:700px) {
      #orbitPlot .tutorial-card, #orbitPlot .tutorial-card.on-left { right:10px; bottom:10px; width:calc(100% - 20px); max-height:38vh; padding:12px; }
      body.tutorial-active #orbitPlot .fs-sliders { bottom:calc(38vh + 20px); }
    }
    .view-panel { position:absolute; top:12px; right:12px; z-index:2; display:flex; flex-direction:column; gap:0; padding:10px; min-width:136px; border-radius:12px; border:1px solid rgba(255,255,255,.14); background:rgba(14,24,38,.45); -webkit-backdrop-filter:blur(14px) saturate(140%); backdrop-filter:blur(14px) saturate(140%); box-shadow:0 8px 28px rgba(0,0,0,.35), inset 0 1px 0 rgba(255,255,255,.08); cursor:default; }
    .view-panel-title { color:var(--muted); font-size:10px; letter-spacing:.12em; text-transform:uppercase; padding:0 2px 2px; }
    .view-panel button { width:100%; padding:6px 10px; font-size:12px; text-align:left; background:rgba(255,255,255,.06); border:1px solid rgba(255,255,255,.12); border-radius:8px; transition:background .15s,border-color .15s; }
    .view-panel button:hover, .view-panel button:focus-visible { background:rgba(138,180,248,.16); border-color:var(--cyan); outline:none; }
    .view-panel button:active { background:rgba(138,180,248,.28); border-color:var(--cyan); }
    .view-panel button[aria-pressed=true] { background:rgba(138,180,248,.22); border-color:var(--cyan); color:var(--ink); }
    .view-panel .view-row { display:grid; grid-template-columns:1fr 1fr; gap:6px; }
    .view-panel .view-row button { text-align:center; }
    .view-panel { min-width:188px; }
    .view-panel .view-primary button { font-weight:600; }
    .view-panel .view-label { color:var(--muted); font-size:9.5px; letter-spacing:.12em; text-transform:uppercase; padding:4px 2px 0; opacity:.8; }
    .view-panel [hidden] { display:none !important; }
    .view-panel .view-seg { display:grid; grid-auto-flow:column; grid-auto-columns:1fr; padding:2px; border-radius:999px; background:rgba(0,0,0,.28); border:1px solid rgba(255,255,255,.1); }
    .view-panel .view-seg button { padding:4px 2px; font-size:11px; text-align:center; border:0; border-radius:999px; background:transparent; color:var(--muted); }
    .view-panel .view-seg button:hover, .view-panel .view-seg button:focus-visible { color:var(--ink); background:rgba(138,180,248,.16); }
    .view-panel .view-switches { display:grid; grid-template-columns:1fr 1fr; gap:2px 8px; }
    .view-panel .view-switches button { display:flex; align-items:center; gap:7px; padding:4px 2px; font-size:11px; white-space:nowrap; border:0; background:transparent; color:var(--muted); }
    .view-panel .view-switches button:hover, .view-panel .view-switches button:focus-visible { background:transparent; color:var(--ink); }
    .view-panel .view-switches button[aria-checked=true] { background:transparent; color:var(--ink); }
    .view-panel .sw { position:relative; flex:none; width:24px; height:13px; border-radius:999px; background:rgba(255,255,255,.14); border:1px solid rgba(255,255,255,.18); transition:background .15s,border-color .15s; }
    .view-panel .sw::after { content:""; position:absolute; top:1px; left:1px; width:9px; height:9px; border-radius:50%; background:#cfd8e3; transition:transform .15s; }
    .view-panel [aria-checked=true] .sw { background:rgba(138,180,248,.45); border-color:var(--cyan); }
    .view-panel [aria-checked=true] .sw::after { transform:translateX(11px); background:#fff; }
    .view-panel .sw-eject[aria-checked=true] .sw { background:rgba(255,138,128,.45); border-color:#ff8a80; }
    .view-panel .view-switches .sw-mond { grid-column:1 / -1; } /* its longer label gets its own row, so the columns keep their width */
    .view-panel .sw-mond[aria-checked=true] .sw { background:rgba(242,200,121,.45); border-color:#f2c879; }
    /* With the 3D MOND zone on, the panels over the view go solid, so the gold behind never tints them or their text. */
    .mond-zone-on .view-panel, .mond-zone-on .fs-sliders, .mond-zone-on .telemetry, .mond-zone-on .stability-chip, .mond-zone-on .star-mark span { background:rgba(9,14,24,.94); -webkit-backdrop-filter:none; backdrop-filter:none; }
    /* Outside fullscreen the panel sits over a small plot, so it drops the section labels and tightens up. */
    #orbitPlot:not(.fullscreen-active):not(:fullscreen) .view-panel { min-width:0; width:172px; padding:7px; top:8px; right:8px; }
    #orbitPlot:not(.fullscreen-active):not(:fullscreen) .view-panel .view-label { display:none; }
    #orbitPlot:not(.fullscreen-active):not(:fullscreen) .view-panel > :not(.view-head) { margin-top:5px; }
    #orbitPlot:not(.fullscreen-active):not(:fullscreen) .view-panel .view-row { gap:5px; }
    #orbitPlot:not(.fullscreen-active):not(:fullscreen) .view-panel .view-row button { padding:4px 4px; font-size:11px; white-space:nowrap; }
    #orbitPlot:not(.fullscreen-active):not(:fullscreen) .view-panel :is(.view-seg,.speed-toggle,.mode-toggle) button { padding:3px 2px; font-size:10.5px; }
    #orbitPlot:not(.fullscreen-active):not(:fullscreen) .view-panel .view-switches { grid-template-columns:auto auto; justify-content:space-between; gap:0 2px; }
    #orbitPlot:not(.fullscreen-active):not(:fullscreen) .view-panel .view-switches button { width:auto; gap:5px; padding:2px 0; font-size:10.5px; }
    #orbitPlot:not(.fullscreen-active):not(:fullscreen) .view-panel .sw { width:20px; height:11px; }
    #orbitPlot:not(.fullscreen-active):not(:fullscreen) .view-panel .sw::after { width:7px; height:7px; }
    #orbitPlot:not(.fullscreen-active):not(:fullscreen) .view-panel [aria-checked=true] .sw::after { transform:translateX(9px); }
    .view-panel .mode-toggle { display:grid; grid-template-columns:1fr 1fr; padding:2px; margin-top:2px; border-radius:999px; background:rgba(0,0,0,.28); border:1px solid rgba(255,255,255,.1); }
    .view-panel .mode-toggle button { padding:4px 8px; font-size:11px; text-align:center; border:0; border-radius:999px; background:transparent; color:var(--muted); }
    .view-panel .mode-toggle button[aria-checked=true] { background:rgba(138,180,248,.22); color:var(--ink); box-shadow:inset 0 0 0 1px rgba(138,180,248,.5); }
    .view-panel .speed-toggle { display:grid; grid-template-columns:repeat(4,1fr); padding:2px; margin-top:2px; border-radius:999px; background:rgba(0,0,0,.28); border:1px solid rgba(255,255,255,.1); }
    .view-panel .speed-toggle button { padding:4px 2px; font-size:11px; text-align:center; border:0; border-radius:999px; background:transparent; color:var(--muted); transition:background .15s,color .15s; }
    .view-panel .speed-toggle button:hover, .view-panel .speed-toggle button:focus-visible { color:var(--ink); outline:none; }
    .view-panel .speed-toggle button[aria-checked=true] { background:rgba(138,180,248,.22); color:var(--ink); box-shadow:inset 0 0 0 1px rgba(138,180,248,.5); }
    #orbitPlot.pan-mode { cursor:move; }
    #orbitPlot.pan-mode.dragging { cursor:grabbing; }
    .view-panel .view-head { display:flex; align-items:center; justify-content:flex-end; margin-left:auto; gap:10px; padding:0 2px 2px; background:transparent; border:0; border-radius:6px; color:var(--muted); font-size:10px; letter-spacing:.12em; text-transform:uppercase; }
    .view-panel .view-head:hover, .view-panel .view-head:focus-visible { background:transparent; color:var(--ink); }
    .view-panel .chev { display:inline-block; font-size:12px; transition:transform .2s; }
    .view-panel > :not(.view-head) { margin-top:6px; }
    .view-panel.collapsed .chev { transform:rotate(90deg); }
    @media (hover:none) and (pointer:coarse) { .view-panel .mode-toggle { display:none; } .view-panel button { padding:9px 12px; font-size:13px; } .view-panel .speed-toggle button { padding:7px 4px; font-size:12px; } }
    button { background:#102130; color:var(--ink); border:1px solid #294255; border-radius:4px; padding:7px 12px; cursor:pointer; }
    button:hover { border-color:var(--cyan); }
    .halo-info { margin:0 16px 16px; padding:14px; border:1px solid rgba(179,154,232,.22); border-radius:8px; background:rgba(179,154,232,.05); }
    .halo-info h3 { margin:0; color:#d5c6f4; font-size:13px; }
    .halo-info-intro, .halo-empty { margin:5px 0 0; color:var(--muted); font-size:12px; }
    .halo-metrics { display:grid; grid-template-columns:repeat(auto-fit,minmax(150px,1fr)); gap:10px; margin:12px 0 0; }
    .halo-metrics[hidden] { display:none; }
    .halo-info:has(.halo-metrics[hidden]) .halo-info-intro { display:none; } /* zero halo mass: no values to hover over */
    .halo-metric { padding:10px; border:1px solid rgba(179,154,232,.14); border-radius:6px; background:rgba(5,9,16,.4); }
    .halo-metric button { display:block; width:100%; padding:0; border:0; background:none; text-align:left; color:#c3cfdb; font-size:11px; }
    .halo-metric button:focus-visible { outline:2px solid var(--cyan); outline-offset:3px; border-radius:2px; }
    .halo-metric .info-icon { color:#b39ae8; margin-left:3px; }
    .halo-metric .metric-value { display:block; margin-top:5px; color:#e6ddfa; font-size:18px; font-weight:600; font-variant-numeric:tabular-nums; }
    html.calm .view-panel .sw, html.calm .view-panel .sw::after { transition:none; }
    .tutorial-launch { margin-left:auto; padding:7px 14px; border-color:rgba(138,180,248,.4); border-radius:999px; background:rgba(138,180,248,.08); color:#dbe7ff; font-size:12px; }
    .tutorial-launch::before { content:'\25B8\00a0'; color:var(--accent); }
    .tutorial-launch:hover, .tutorial-launch:focus-visible { border-color:rgba(160,195,255,.8); background:rgba(138,180,248,.18); color:#f4f7ff; }
    .tutorial-welcome { width:min(460px,calc(100% - 32px)); max-height:calc(100% - 32px); padding:28px; border:1px solid rgba(138,180,248,.22); border-radius:18px; background:linear-gradient(145deg,#132739,#0b1522 65%); color:var(--ink); box-shadow:0 24px 80px rgba(0,0,0,.6); }
    .tutorial-welcome::backdrop { background:rgba(2,6,12,.8); }
    /* End of a tour: a short celebration (visual only). Three stars orbit a green tick, then the box settles. */
    .tutorial-done { position:fixed; inset:0; z-index:10002; display:grid; place-items:center; padding:16px; background:rgba(2,6,12,.6); animation:tutorial-done-in .45s ease both; }
    .tutorial-done[hidden] { display:none; }
    .tutorial-done.is-leaving { animation:tutorial-done-out .4s ease forwards; }
    .tutorial-done-box { width:min(400px,100%); padding:26px 24px 22px; text-align:center; border:1px solid rgba(165,227,194,.35); border-radius:18px; background:linear-gradient(145deg,#132739,#0b1522 65%); color:var(--ink); box-shadow:0 24px 80px rgba(0,0,0,.6),0 0 40px rgba(165,227,194,.12); animation:tutorial-done-pop .6s cubic-bezier(.2,1.4,.4,1) both; }
    .tutorial-done-box h2 { margin:14px 0 6px; font-size:22px; }
    .tutorial-done-box p { margin:0 0 18px; color:#b5c5d5; }
    .tutorial-done-orbit { position:relative; width:84px; height:84px; margin:0 auto; border:1px dashed rgba(165,227,194,.35); border-radius:50%; }
    .tutorial-done-orbit b { position:absolute; inset:22px; display:grid; place-items:center; border-radius:50%; background:#a5e3c2; color:#06131f; font-size:22px; box-shadow:0 0 22px rgba(165,227,194,.7); animation:tutorial-done-pop .6s .15s cubic-bezier(.2,1.4,.4,1) both; }
    .tutorial-done-orbit i { position:absolute; left:50%; top:50%; width:7px; height:7px; margin:-3.5px; border-radius:50%; background:#f4f7fb; box-shadow:0 0 8px #8ab4f8; animation:tutorial-done-spin 3s linear infinite; }
    .tutorial-done-orbit i:nth-child(2) { animation-delay:-1s; background:#f2c879; }
    .tutorial-done-orbit i:nth-child(3) { animation-delay:-2s; background:#a8ddff; }
    @keyframes tutorial-done-spin { from { transform:rotate(0) translateX(42px); } to { transform:rotate(360deg) translateX(42px); } }
    @keyframes tutorial-done-pop { from { opacity:0; transform:scale(.6); } }
    @keyframes tutorial-done-in { from { opacity:0; } }
    @keyframes tutorial-done-out { to { opacity:0; } }
    html.calm .tutorial-done, html.calm .tutorial-done-box, html.calm .tutorial-done-orbit b, html.calm .tutorial-done-orbit i { animation:none; } html.calm .tutorial-done-orbit i { transform:rotate(calc(var(--k,0)*120deg)) translateX(42px); } html.calm .tutorial-done-orbit i:nth-child(2) { --k:1; } html.calm .tutorial-done-orbit i:nth-child(3) { --k:2; }
    .tutorial-eyebrow { color:var(--cyan); text-transform:uppercase; letter-spacing:.1em; font-size:10px; font-weight:600; }
    .tutorial-welcome h2 { margin:8px 0; font-size:22px; }
    .tutorial-welcome p { color:#b5c5d5; margin:0 0 18px; }
    .tutorial-welcome-actions { display:flex; flex-wrap:wrap; gap:9px; }
    .tutorial-primary { background:rgba(138,180,248,.16); border-color:var(--cyan); color:#e4fbff; font-weight:600; }
    .tutorial-card { position:fixed; z-index:10000; right:16px; bottom:16px; display:flex; flex-direction:column; width:min(380px,calc(100% - 32px)); max-height:calc(100vh - 88px); overflow:hidden; padding:18px; border:1px solid rgba(138,180,248,.24); border-radius:16px; background:linear-gradient(155deg,#142838,#0b1623 70%); box-shadow:0 16px 48px rgba(0,0,0,.58); cursor:default; user-select:text; }
    .tutorial-card.on-left { left:16px; right:auto; }
    .tutorial-card[hidden] { display:none; }
    .tutorial-top { display:flex; flex:none; align-items:center; justify-content:space-between; gap:12px; }
    .tutorial-content { min-height:0; overflow-x:hidden; overflow-y:auto; overscroll-behavior:contain; }
    /* Hide the scrollbar while a step slides in or out, so it doesn't flash on Next. */
    .tutorial-card.is-switching .tutorial-content { overflow-y:hidden; }
    .tutorial-skip { border:0; padding:4px; background:transparent; color:var(--muted); font-size:11px; text-decoration:underline; text-underline-offset:3px; }
    .tutorial-skip:hover, .tutorial-skip:focus-visible { color:var(--ink); }
    .tutorial-progress-track { flex:none; height:3px; margin:10px 0 4px; background:rgba(138,180,248,.13); border-radius:4px; }
    .tutorial-progress-fill { height:100%; width:0; border-radius:inherit; background:var(--cyan); transition:width .25s ease; }
    .tutorial-card h2 { margin:10px 0 7px; font-size:18px; line-height:1.25; }
    .tutorial-card p { margin:0 0 10px; color:#c3d0de; font-size:13px; line-height:1.5; }
    .tutorial-card .tutorial-try { position:sticky; bottom:0; margin:2px 0 0; padding:10px 12px; border-left:2px solid var(--cyan); border-radius:0 7px 7px 0; background:#15283a; box-shadow:0 -10px 14px -6px #0f1e2d; color:#c7f5fa; }
    /* The task stays pinned in view at the bottom of the card while the explanation above it scrolls. */
    .tutorial-feedback { flex:none; display:flex; align-items:center; gap:10px; margin:9px 0 0; color:#a5e3c2; font-size:12px; animation:tutorial-pop .7s cubic-bezier(.2,.8,.2,1) both; }
    #tutorialFeedbackText { flex:1; min-width:0; }
    .tutorial-auto { flex:none; display:inline-flex; align-items:center; gap:6px; padding:3px 4px 3px 10px; border:1px solid rgba(165,227,194,.35); border-radius:999px; background:rgba(165,227,194,.08); color:#a5e3c2; font-size:11px; font-weight:600; cursor:pointer; transition:background .15s ease, opacity .2s ease; }
    .tutorial-auto[hidden] { display:none; }
    .tutorial-auto:hover, .tutorial-auto:focus-visible { background:rgba(165,227,194,.17); }
    .tutorial-auto.is-paused { opacity:.55; }
    .tutorial-clock { position:relative; width:20px; height:20px; }
    .tutorial-clock svg { display:block; width:100%; height:100%; transform:rotate(-90deg); }
    .tutorial-clock circle { fill:none; stroke-width:2; }
    .tutorial-clock .track { stroke:rgba(165,227,194,.2); }
    .tutorial-clock .ring { stroke:#a5e3c2; stroke-linecap:round; stroke-dasharray:43.98; }
    .tutorial-clock b { position:absolute; inset:0; display:grid; place-items:center; font-size:10px; font-variant-numeric:tabular-nums; }
    /* Moving between cards: the old text slides out the way you are going, the new text follows in, line by line. */
    .tutorial-card { transition:opacity .38s ease, transform .38s ease; }
    .tutorial-content, .tutorial-feedback { transition:opacity .42s ease, transform .42s ease, filter .42s ease; }
    /* Fades and settles in place: sliding up from below briefly overflowed the text box and flashed its scrollbar. */
    .tutorial-try.part-in { animation:tutorial-part-in .5s ease both; }
    @keyframes tutorial-part-in { from { opacity:0; transform:scale(.98); } }
    .tutorial-card.leave :is(.tutorial-content,.tutorial-feedback) { opacity:0; transform:translateX(calc(var(--dir,1) * -12px)); }
    /* The title takes focus only so screen readers read the new card; it is not a control, so no focus box. */
    #tutorialTitle:focus { outline:none; }
    .tutorial-card.enter :is(#tutorialTitle,#tutorialText,#tutorialTry) { animation:tutorial-in .7s cubic-bezier(.2,.8,.2,1) both; }
    .tutorial-card.enter #tutorialText { animation-delay:.08s; }
    .tutorial-card.enter #tutorialTry { animation-delay:.16s; }
    /* When the card swaps sides of the page it fades out and rises back in, rather than jumping across. */
    .tutorial-card.leave-side { opacity:0; transform:translateY(10px) scale(.98); }
    .tutorial-card.enter-side { animation:tutorial-card-in .55s cubic-bezier(.2,.8,.2,1); }
    @keyframes tutorial-in { from { opacity:0; transform:translateX(calc(var(--dir,1) * 16px)); } }
    @keyframes tutorial-card-in { from { opacity:0; transform:translateY(10px) scale(.98); } }
    @keyframes tutorial-pop { from { opacity:0; transform:translateY(4px); } }
    /* The highlight settles onto each new control instead of appearing there. */
    .tutorial-spotlight.is-arriving { animation:tutorial-pulse 2.2s ease-in-out infinite, tutorial-arrive .7s cubic-bezier(.2,.8,.2,1); }
    @keyframes tutorial-arrive { from { opacity:0; transform:scale(1.06); } }
    .tutorial-feedback[hidden] { display:none; }
    .tutorial-actions { display:flex; flex:none; flex-wrap:wrap; justify-content:flex-end; gap:8px; margin-top:12px; }
    .tutorial-keys { align-self:center; margin-right:auto; color:var(--muted); font-size:11px; }
    @media (hover:none) and (pointer:coarse) { .tutorial-keys { display:none; } }
    .tutorial-actions button { min-height:36px; }
    .tutorial-actions button:disabled { opacity:.45; cursor:not-allowed; }
    .tutorial-spotlight { position:absolute; z-index:9998; box-sizing:border-box; pointer-events:none; border:3px solid #a8ddff; border-radius:9px; box-shadow:0 0 14px 4px rgba(120,210,255,.75), inset 0 0 12px rgba(120,210,255,.35); transition:opacity .45s ease; animation:tutorial-pulse 2.2s ease-in-out infinite; }
    /* Gentle pulse on the highlight ring (visual only). */
    @keyframes tutorial-pulse { 0%,100% { border-color:#a8ddff; box-shadow:0 0 14px 4px rgba(120,210,255,.75), inset 0 0 12px rgba(120,210,255,.35); } 50% { border-color:#ffffff; box-shadow:0 0 26px 9px rgba(120,210,255,.95), inset 0 0 16px rgba(120,210,255,.5); } }
    .tutorial-spotlight[hidden] { display:none; }
    /* One dim layer over the page with a hole for every highlighted control (main ring and the blue/yellow rings),
       so the things to use or watch stay at full brightness. No dim in full screen. */
    /* Rings and the dim layer are placed in page coordinates, so the browser scrolls them with the page and they stay
       locked to their controls (re-placing screen-fixed rings after each scroll made them jitter). A ring on something
       that does not scroll with the page (the top menu, the tour card, fullscreen) is fixed to the screen instead. */
    .tutorial-spotlight.is-fixed, .tutorial-also.is-fixed { position:fixed; }
    .tutorial-dim { position:absolute; top:0; left:0; z-index:9997; width:100%; height:100vh; pointer-events:none; fill:rgba(2,7,14,.42); opacity:0; transition:opacity .45s ease; }
    .tutorial-dim.is-on { opacity:1; }
    /* Between cards the rings and dim fade out with the old text and come back once the page has scrolled to the new
       control (is-kept: the ring stays when the next card uses the same control). */
    body.tutorial-swapping :is(.tutorial-also,.tutorial-dim,.tutorial-spotlight:not(.is-kept)) { opacity:0 !important; transition:opacity .25s ease !important; }
    /* Every finished highlight (main ring, part rings, dim) holds green for 1.4 s then fades over 1.2 s. */
    .tutorial-dim.is-on.is-done { opacity:0; transition:opacity 1.2s ease-in-out 1.4s; }
    .tutorial-also { position:absolute; z-index:9998; box-sizing:border-box; pointer-events:none; border:2px solid #a8ddff; border-radius:9px; box-shadow:0 0 12px 3px rgba(120,210,255,.6); animation:tutorial-also-pulse 2.2s ease-in-out infinite; transition:opacity .3s ease; }
    .tutorial-also[hidden] { display:none; }
    /* Controls the current tour card does not use are locked (inert) and dimmed. */
    .tutorial-locked { opacity:.38; filter:saturate(.4); transition:opacity .25s ease; }
    /* Blue boxes = controls to use; yellow dashed boxes = things to watch. */
    /* Live copies of watched values that are off screen or under the card, boxed like the yellow watch rings. */
    .tutorial-readout { display:flex; flex-wrap:wrap; gap:6px; margin-top:8px; }
    .tutorial-readout span { padding:4px 9px; border:1.5px dashed #ffcf7a; border-radius:8px; color:var(--ink); font-size:12px; font-variant-numeric:tabular-nums; }
    .tutorial-readout b { margin-right:5px; color:#ffcf7a; font-weight:600; }
    .tutorial-also.is-watch { border:2px dashed #ffcf7a; box-shadow:0 0 12px 3px rgba(255,207,122,.45); }
    /* A small numbered dot on the corner of each ring when a task has several steps (matches the card's list). */
    .tutorial-tag { position:absolute; left:-11px; top:-11px; display:grid; place-items:center; width:20px; height:20px; border-radius:50%; background:#a8ddff; color:#06131f; font-size:11px; font-weight:700; line-height:1; box-shadow:0 0 0 2px #06131f, 0 0 10px rgba(120,210,255,.8); pointer-events:none; }
    .tutorial-tag:empty { display:none; }
    .tutorial-try ol { margin:5px 0 0; padding-left:20px; }
    .tutorial-slider { margin-top:10px; padding:9px 12px 6px; border:1px solid rgba(138,180,248,.24); border-radius:7px; background:rgba(120,150,180,.06); }
    .tutorial-slider label { display:flex; justify-content:space-between; gap:10px; font-size:12px; color:var(--ink); }
    .tutorial-slider output { font-variant-numeric:tabular-nums; color:var(--cyan); }
    .tutorial-slider input { width:100%; margin:6px 0 0; }
    .tutorial-sliders { flex:none; }
    .tutorial-sliders[hidden] { display:none; }
    .tutorial-spotlight.in-card, .tutorial-also.in-card { z-index:10001; }
    .tutorial-try li { margin:2px 0; }
    .tutorial-try .tutorial-more-parts { display:block; margin-top:3px; color:var(--muted); font-size:11px; font-weight:400; }
    .tutorial-try .tutorial-first { display:block; margin-bottom:4px; color:#ffcf7a; }
    /* The predict question and its answers, ringed together: a little room so the ring and its number clear the text. */
    #tutorialChoices { margin:2px -6px 0; padding:8px 6px 6px; border-radius:10px; }
    /* The three answers share one row; they only wrap on a very narrow card. */
    .tutorial-choices { display:flex; flex-wrap:wrap; gap:6px; margin-top:8px; }
    .tutorial-choices button { flex:1 1 auto; min-height:34px; padding:6px 8px; border-radius:999px; font-size:12px; white-space:nowrap; }
    .tutorial-try .tutorial-prediction { display:block; margin-bottom:4px; color:var(--muted); font-size:11px; }
    /* The current task's ring is the brightest; the other rings sit a little dimmer. */
    @keyframes tutorial-also-pulse { 0%,100% { opacity:.5; } 50% { opacity:.68; } }
    /* A finished part's ring turns green and fades away instead of vanishing (visual only). */
    .tutorial-also.is-leaving { animation:tutorial-ring-done 2.6s ease-in-out forwards; }
    /* The next part's ring hands over to the main ring with a short cross-fade instead of vanishing. */
    .tutorial-also.is-handover { animation:tutorial-handover .7s ease forwards; }
    @keyframes tutorial-handover { to { opacity:0; } }
    .tutorial-also.is-leaving .tutorial-tag { background:#a5e3c2; }
    /* After a wrong prediction nothing on that card turns green: finished parts fade in orange (body.tutorial-missed). */
    body.tutorial-missed .tutorial-also.is-leaving { animation-name:tutorial-ring-missed; }
    body.tutorial-missed .tutorial-also.is-leaving .tutorial-tag { background:#ffb36b; }
    @keyframes tutorial-ring-missed { 0%,54% { opacity:1; border-color:#ffb36b; box-shadow:0 0 12px 3px rgba(255,179,107,.45); } 100% { opacity:0; border-color:#ffb36b; box-shadow:0 0 6px 1px rgba(255,179,107,0); } }
    @keyframes tutorial-ring-done { 0% { opacity:1; border-color:#a5e3c2; box-shadow:0 0 14px 4px rgba(165,227,194,.7); } 54% { opacity:1; border-color:#a5e3c2; box-shadow:0 0 18px 6px rgba(165,227,194,.6); } 100% { opacity:0; border-color:#a5e3c2; box-shadow:0 0 6px 1px rgba(165,227,194,0); } }
    .tutorial-pointer { position:absolute; left:0; top:0; width:25px; height:30px; filter:drop-shadow(0 2px 3px #000); animation:tutorial-gesture 2.8s ease-in-out infinite; will-change:transform; transition:opacity .5s ease; }
    .tutorial-spotlight.is-interacting .tutorial-pointer { opacity:.15; }
    .tutorial-spotlight.is-reached .tutorial-pointer { opacity:0; animation-play-state:paused; }
    /* When the task is done the highlight turns green with a soft glow and one small ripple, holds, then fades (visual only). */
    .tutorial-spotlight.is-complete { opacity:0; border-color:#a5e3c2; animation:tutorial-done-glow .7s ease-out; box-shadow:0 0 12px 3px rgba(165,227,194,.5); transition:opacity 1.2s ease-in-out 1.4s, border-color .5s ease, box-shadow .5s ease; }
    @keyframes tutorial-done-glow { 0% { box-shadow:0 0 18px 5px rgba(165,227,194,.7); } }
    /* A wrong prediction: the same fade, in orange instead of green, with no ripple. */
    .tutorial-feedback.is-missed { color:#ffb36b; }
    .tutorial-spotlight.is-complete.is-missed { border-color:#ffb36b; box-shadow:0 0 12px 3px rgba(255,179,107,.45); animation:none; }
    .tutorial-spotlight.is-complete.is-missed::after { content:none; }
    /* The ripple grows by a fixed distance, so it looks the same on a small button and on the whole graph. */
    .tutorial-spotlight.is-complete::after { content:''; position:absolute; inset:-3px; border:1.5px solid #a5e3c2; border-radius:11px; animation:tutorial-ripple .7s ease-out both; }
    .tutorial-spotlight.is-revisit, .tutorial-spotlight.is-revisit::after { animation:none; transition:none; opacity:0; }
    @keyframes tutorial-ripple { from { opacity:.5; } to { opacity:0; inset:-11px; border-radius:16px; } }
    /* The card's border tints green for a moment when a task is done. */
    .tutorial-card.is-celebrating { animation:tutorial-card-glow 1.2s ease-out; }
    @keyframes tutorial-card-glow { 0% { border-color:rgba(165,227,194,.45); } }
    #tutorialFeedbackText b { display:inline-block; font-weight:600; animation:tutorial-tick-pop .35s ease-out both; }
    @keyframes tutorial-tick-pop { from { opacity:0; transform:scale(.85); } }
    .tutorial-spotlight.is-complete .tutorial-pointer { opacity:0; animation-play-state:paused; }
    .tutorial-spotlight.is-click .tutorial-pointer { animation-name:tutorial-click; }
    .tutorial-trim { display:none !important; }
    /* look: a card that only asks you to read something gets the box but no pointer, since nothing needs hovering. */
    .tutorial-spotlight.is-look .tutorial-pointer { display:none; }
    /* groups: the pointer rests on each group's heading in turn (no drag), then pops back to the first. */
    @keyframes tutorial-gesture { 0%,15% { transform:translate(var(--from-x),var(--from-y)); } 65%,85% { transform:translate(var(--to-x),var(--to-y)); } 100% { transform:translate(var(--from-x),var(--from-y)); } }
    @keyframes tutorial-click { 0%,35%,100% { transform:translate(var(--to-x),var(--to-y)) scale(1); } 50%,65% { transform:translate(var(--to-x),var(--to-y)) scale(.8); } }
    html.calm .tutorial-pointer, html.calm .tutorial-spotlight.is-click .tutorial-pointer, html.calm #visibleMatterOnly.tutorial-reveal { animation:none; } html.calm .tutorial-pointer { transform:translate(var(--to-x),var(--to-y)); } html.calm .tutorial-progress-fill, html.calm .tutorial-spotlight, html.calm .tutorial-card, html.calm .tutorial-content, html.calm .tutorial-feedback { transition:none; } html.calm .tutorial-spotlight, html.calm .tutorial-spotlight.is-arriving, html.calm .tutorial-spotlight.is-complete, html.calm .tutorial-card.is-celebrating, html.calm #tutorialFeedbackText b, html.calm .tutorial-also, html.calm .tutorial-feedback, html.calm .tutorial-card.enter :is(#tutorialTitle,#tutorialText,#tutorialTry), html.calm .tutorial-card.enter-side { animation:none; } html.calm .tutorial-spotlight.is-complete::after { display:none; }
    #orbitPlot:fullscreen { touch-action:auto; }
    #orbitPlot:-webkit-full-screen { touch-action:auto; }
    #orbitPlot.fullscreen-active { touch-action:auto; }
    body.tutorial-active main { padding-bottom:calc(65vh + 32px); }
    @media(max-width:600px) {
      .tutorial-launch { margin-left:0; }
      .tutorial-card { right:10px; bottom:10px; width:calc(100% - 20px); max-height:45vh; padding:12px; }
      .tutorial-card.on-left { left:auto; right:10px; }
      .tutorial-card h2 { margin:5px 0; }
      .tutorial-card p { font-size:12px; margin-bottom:5px; }
      .tutorial-actions { margin-top:7px; }
      body.tutorial-active main { padding-bottom:calc(45vh + 20px); }
    }
    @media(max-width:960px) { .panel-grid { grid-template-columns:1fr; } .plot { height:62vh; } .controls { grid-template-columns:1fr 1fr; } .control:last-child { grid-column:1/-1; } }
    @media(max-width:560px) { header { align-items:flex-start; flex-direction:column; padding:17px; } .header-stats { justify-content:flex-start; flex-wrap:wrap; } main { padding:10px; } .controls { grid-template-columns:1fr; } .control:last-child { grid-column:auto; } .plot { min-height:360px; height:56vh; } }
    /* ===== Design system: tokens and component layer (visual only; no physics). ===== */
    :root { --bg:#060a12; --panel:#0c1322; --panel-2:#101929; --line:rgba(148,170,200,.14); --line-strong:rgba(148,170,200,.28); --ink:#e7edf6; --ink-2:#b8c4d6; --muted:#8392a8; --accent:#8ab4f8; --cyan:var(--accent); --gold:#e9c88a; --c-data:#f4f7fb; --c-visible:#5fd0e0; --c-dm:#b39ae8; --c-dm-ink:#c9b8f0; --c-mond:#f2c879; --c-mond-ink:#f7dba6; --c-model:#ffae5c;
      --r:10px; --r-lg:14px; --f-ui:Inter,"Segoe UI",system-ui,sans-serif; --f-serif:"Source Serif 4",Georgia,serif; --f-mono:"JetBrains Mono",ui-monospace,Consolas,monospace; --shadow:inset 0 1px 0 rgba(255,255,255,.03),0 12px 32px rgba(0,0,0,.28); }
    html:not(.calm) { scroll-behavior:smooth; }
    body { font:14px/1.55 var(--f-ui); -webkit-font-smoothing:antialiased; background:radial-gradient(1100px 520px at 80% -8%,rgba(70,100,170,.16),transparent 62%),radial-gradient(800px 460px at -8% 6%,rgba(120,90,180,.08),transparent 60%),var(--bg); background-repeat:no-repeat; min-height:100vh; }
    .section-head[id], #curvePanel, #theoryGuide, #scoreNotes, #references { scroll-margin-top:72px; }
    .topbar { position:sticky; top:0; z-index:60; display:flex; align-items:center; justify-content:space-between; gap:16px; height:56px; padding:0 28px; border-bottom:1px solid var(--line); background:rgba(6,10,18,.74); -webkit-backdrop-filter:blur(14px) saturate(140%); backdrop-filter:blur(14px) saturate(140%); }
    .brand { display:inline-flex; align-items:center; gap:10px; color:var(--ink); font-weight:600; font-size:14px; letter-spacing:.01em; text-decoration:none; white-space:nowrap; }
    .brand svg { width:26px; height:26px; color:var(--accent); flex:none; overflow:visible; }
    /* The site's mark: a rotation curve that rises and stays flat through measured points (white), while the
       expected curve (cyan, dashed) falls away; violet to gold for the two ideas that try to explain the gap. */
    html:not(.calm):not(.lite) .brand .mk-obs { stroke-dasharray:1; animation:mark-draw 1.1s cubic-bezier(.45,0,.2,1) .2s both; }
    html:not(.calm):not(.lite) .brand .mk-exp { animation:mark-fade .8s ease-out 1.1s both; }
    html:not(.calm):not(.lite) .brand .mk-pt { transform-box:fill-box; transform-origin:center; animation:mark-pop .45s cubic-bezier(.2,.9,.3,1.4) calc(.75s + var(--d,0) * .14s) both; }
    @keyframes mark-draw { from { stroke-dashoffset:1; } to { stroke-dashoffset:0; } }
    @keyframes mark-fade { from { opacity:0; } }
    @keyframes mark-pop { from { transform:scale(0); opacity:0; } }
    /* The same curve, small, under every page title; it draws itself when the page opens. */
    .section-head h2::after { content:''; display:block; width:64px; height:12px; margin-top:7px; background:url("data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 64 12'%3E%3ClinearGradient id='g' x1='0' y1='0' x2='1' y2='0'%3E%3Cstop offset='0' stop-color='%23b39ae8'/%3E%3Cstop offset='1' stop-color='%23f2c879'/%3E%3C/linearGradient%3E%3Cpath d='M1.5 11C4 4 6.5 3 10 3S22 6 62 10' fill='none' stroke='%235fd0e0' stroke-width='1.2' stroke-dasharray='2 2' opacity='.7'/%3E%3Cpath d='M1.5 11C4 4 6.5 2 10 2L62 2' fill='none' stroke='url(%23g)' stroke-width='2' stroke-linecap='round'/%3E%3C/svg%3E") no-repeat left center / contain; }
    html:not(.calm):not(.lite) .page.active .section-head h2::after { animation:mark-wipe .9s cubic-bezier(.45,0,.2,1) .25s both; }
    @keyframes mark-wipe { from { clip-path:inset(0 100% 0 0); } to { clip-path:inset(0 0 0 0); } }
    .topnav { display:flex; gap:2px; overflow-x:auto; scrollbar-width:none; }
    .topnav a { padding:6px 11px; border-radius:7px; color:var(--muted); font-size:13px; font-weight:500; text-decoration:none; white-space:nowrap; transition:color .15s,background .15s; }
    .topnav .nav-short { display:none; }
    @media (max-width:900px) { .topnav .nav-long { display:none; } .topnav .nav-short { display:inline; } } /* tablets: room for the menu and the gear */
    /* Phones: short labels, and the menu wraps onto a second row rather than running off the screen. */
    @media (max-width:640px) {
      .topbar { height:auto; min-height:56px; }
      .topnav { flex-wrap:wrap; justify-content:flex-end; row-gap:2px; overflow:visible; }
      .topnav .nav-long { display:none; } .topnav .nav-short { display:inline; }
    }
    @media (max-width:420px) { .topbar .brand { display:none; } .topbar { justify-content:center; } .topnav { margin-right:auto; } }
    .topnav a:hover, .topnav a:focus-visible { color:var(--ink); background:rgba(255,255,255,.05); outline:none; }
    /* Settings: a small gear at the far right of the top bar opens a panel of display choices. */
    .topnav { margin-left:auto; }
    .settings { position:relative; flex:none; margin-right:-10px; }
    .settings-btn { display:grid; place-items:center; width:32px; height:32px; padding:0; border:0; border-radius:8px; background:none; color:var(--muted); cursor:pointer; transition:color .15s,background .15s; }
    .settings-btn svg { width:18px; height:18px; transition:transform .4s ease; }
    .settings-btn:hover, .settings-btn:focus-visible, .settings-btn[aria-expanded=true] { color:var(--ink); background:rgba(255,255,255,.06); outline:none; }
    .settings-btn:focus-visible { box-shadow:0 0 0 2px var(--accent); }
    .settings-btn[aria-expanded=true] svg { transform:rotate(60deg); }
    .settings-panel { position:absolute; top:calc(100% + 10px); right:0; z-index:70; width:min(300px,calc(100vw - 24px)); padding:12px; border:1px solid var(--line-strong); border-radius:var(--r); background:#0d1625; box-shadow:0 14px 36px rgba(0,0,0,.5); }
    .settings-panel h2 { margin:0 2px 8px; color:var(--muted); font:500 10.5px var(--f-mono); letter-spacing:.14em; text-transform:uppercase; }
    .settings-row { display:flex; align-items:flex-start; gap:11px; padding:9px 10px; border-radius:8px; cursor:pointer; user-select:none; transition:background .15s; }
    .settings-row:hover { background:rgba(255,255,255,.045); }
    .settings-row input { appearance:none; -webkit-appearance:none; flex:none; display:grid; place-items:center; width:18px; height:18px; margin:1px 0 0; border:1.5px solid var(--line-strong); border-radius:5px; background:rgba(255,255,255,.03); cursor:pointer; transition:background .15s,border-color .15s; }
    .settings-row input::after { content:""; width:9px; height:5px; margin-top:-2px; border:solid #06101e; border-width:0 0 2px 2px; transform:rotate(-45deg) scale(0); transition:transform .15s ease; }
    .settings-row input:checked { background:var(--accent); border-color:var(--accent); }
    .settings-row input:checked::after { transform:rotate(-45deg) scale(1); }
    .settings-row input:focus-visible { outline:2px solid var(--accent); outline-offset:2px; }
    .settings-row input:disabled, .settings-row:has(input:disabled) { cursor:default; opacity:.55; }
    .settings-row b { display:block; color:var(--ink); font-size:13px; font-weight:500; }
    .settings-row small { display:block; margin-top:2px; color:var(--muted); font-size:11.5px; line-height:1.45; }
    .settings-note { display:flex; align-items:center; justify-content:space-between; gap:8px; margin:6px 10px 0; color:var(--muted); font-size:11px; }
    .settings-note button { padding:0; border:0; background:none; color:var(--accent); font:inherit; cursor:pointer; white-space:nowrap; }
    .settings-reset { justify-content:flex-end; margin-top:10px; padding-top:9px; border-top:1px solid var(--line); }
    .settings-note button:hover, .settings-note button:focus-visible { text-decoration:underline; outline:none; }
    @media (max-width:640px) { .settings { margin-right:-4px; } }
    html.calm .settings-btn svg, html.calm .settings-row input, html.calm .settings-row input::after { transition:none; }
    /* Lite visuals (html.lite, see the first script): no animation, blur or glow anywhere, and no transition when chosen. Animations jump
       straight to their end state (after any delay, so a ring still shows green before it goes), so anything that fades
       out still ends hidden. Panels that relied on blur over the
       3D view get a near-solid background so their text stays readable. */
    html.lite { scroll-behavior:auto; }
    html.lite *, html.lite *::before, html.lite *::after { animation-duration:.01ms !important; animation-iteration-count:1 !important; -webkit-backdrop-filter:none !important; backdrop-filter:none !important; }
    /* Transitions (boxes opening, buttons) cost almost nothing, so lite visuals that came on by themselves (html.lite-auto,
       a slow 3D view) keep them; only lite visuals the visitor chose in Settings make them instant too. */
    html.lite:not(.lite-auto) *, html.lite:not(.lite-auto) *::before, html.lite:not(.lite-auto) *::after { transition-duration:.01ms !important; }
    html.lite .tutorial-spotlight, html.lite .tutorial-also, html.lite .tutorial-spotlight.is-complete { box-shadow:none; }
    html.lite .tutorial-pointer { animation:none; transform:translate(var(--to-x),var(--to-y)); } /* as with reduce-motion: the pointer rests where to act */
    html.lite .tutorial-spotlight.is-complete::after { display:none; }
    html.lite .topbar { background:rgba(6,10,18,.97); }
    /* Open Settings sits above everything, the tour's rings, dim layer and card included (they are z-index 9997-10001). */
    .topbar.settings-open { z-index:10010; }
    html.lite .view-panel, html.lite .fs-sliders, html.lite .telemetry, html.lite .stability-chip, html.lite .star-mark span, html.lite .curve-hover .ch-box { background:rgba(9,14,24,.94); }
    a:focus-visible { outline:2px solid var(--accent); outline-offset:2px; }
    header { display:grid; grid-template-columns:minmax(0,1fr) auto; align-items:end; gap:28px 40px; max-width:1800px; margin:auto; padding:48px 28px 8px; border-bottom:0; background:none; }
    .eyebrow { color:var(--accent); font:500 11px/1.4 var(--f-mono); letter-spacing:.14em; }
    h1 { margin:12px 0; font:600 clamp(28px,3.4vw,40px)/1.08 var(--f-serif); letter-spacing:-.012em; color:var(--ink); }
    .lead { max-width:62ch; margin:0; color:var(--ink-2); font-size:15px; line-height:1.6; }
    .header-stats { gap:10px; align-items:stretch; }
    .stat, .stat.ml { padding:10px 14px 11px; border:1px solid var(--line); border-radius:var(--r); background:var(--panel); }
    .stat-label { font-size:10px; letter-spacing:.13em; color:var(--muted); }
    .stat-value, .stat.ml .stat-value { margin-top:4px; font:500 19px/1.15 var(--f-mono); color:var(--ink); }
    .stat-value small { font:400 11px var(--f-ui); }
    .ml-pair span { font-family:var(--f-ui); }
    .ml-info { border-color:var(--line-strong); color:var(--ink-2); font-family:var(--f-ui); }
    .ml-info:hover, .ml-info[aria-expanded="true"] { background:rgba(138,180,248,.14); color:var(--ink); }
    .ml-explainer { border-color:var(--line-strong); border-radius:var(--r); background:var(--panel-2); }
    .ml-explainer h3 { color:var(--ink); font-family:var(--f-serif); font-size:15px; }
    .fit-toggle { border-radius:var(--r); background:var(--panel); }
    main { padding:8px 28px 48px; }
    .section-head { display:grid; grid-template-columns:auto minmax(0,1fr); column-gap:14px; align-items:baseline; margin:36px 0 14px; padding-top:20px; border-top:1px solid var(--line); }
    main > .section-head:first-child { margin-top:20px; }
    .section-head .kicker { grid-row:span 2; color:var(--accent); font:500 12px var(--f-mono); letter-spacing:.06em; }
    .section-head h2 { font:600 22px/1.2 var(--f-serif); letter-spacing:-.005em; }
    .section-head p { grid-column:2; margin:3px 0 0; color:var(--muted); font-size:13px; }
    .model-bar, .controls, .sandbox, .panel, .learn article { border:1px solid var(--line); border-radius:var(--r-lg); background:linear-gradient(180deg,var(--panel-2),var(--panel)); box-shadow:var(--shadow); }
    .model-bar { padding:12px 18px; margin-bottom:12px; gap:14px 20px; }
    .model-bar .model-label { font:500 10.5px var(--f-mono); letter-spacing:.14em; }
    .controls { gap:22px 30px; padding:20px 22px; margin-bottom:0; }
    .control label { color:var(--ink-2); font-size:12.5px; font-weight:500; }
    .control output, .fs-sliders output { font-family:var(--f-mono); font-size:12px; color:var(--ink); white-space:nowrap; flex:none; }
    .control-help { font-size:12px; line-height:1.5; }
    /* Layout: the halo sliders sit directly above the plots they change (layout choice only). */
    .sim-stage .controls { grid-template-columns:auto minmax(0,1.35fr) repeat(3,minmax(0,1fr)); gap:14px 26px; padding:14px 20px; margin-bottom:14px; }
    .sim-stage .control-help { font-size:11.5px; line-height:1.45; min-height:0; margin-top:4px; }
    .sim-stage .control label { flex-wrap:wrap; row-gap:2px; } .sim-stage .control label > span { flex:1 0 auto; }
    @media (min-width:961px) and (max-width:1280px) { .sim-stage .play-btn .play-text { display:none; } .sim-stage .play-btn { width:44px; padding:0; } } /* room for the time slider in narrow columns */
    /* Phones: 3D view, then the rotation curve pinned under the menu, then the sliders, so a slider's effect on the
       curve stays in view while dragging (layout choice only). Unpinned during the tutorial, whose card needs the room. */
    @media (max-width:640px) {
      .sim-stage { display:flex; flex-direction:column; gap:14px; }
      .sim-stage .panel-grid { display:contents; }
      .sim-stage .panel-grid > .panel:first-child { order:1; }
      .sim-stage > .sandbox, #controlsAnchor { order:3; }
      .sim-stage > .controls { order:4; margin-bottom:0; }
      #curvePanel { order:2; position:sticky; top:56px; z-index:40; max-height:calc(100dvh - 56px - 180px); overflow-y:auto; overscroll-behavior:contain; box-shadow:0 12px 24px rgba(0,0,0,.6); }
      #curvePlot.plot { height:34dvh; min-height:220px; }
      body.tutorial-active #curvePanel { position:relative; max-height:none; overflow:hidden; }
    }
    /* Laptops and projectors: the slider bar scrolls with the page (not pinned), and each figure fits the screen below the
       menu, so both figures can be seen whole at once. Once the bar is scrolled away, the slider box (.fs-sliders) appears
       in the corner of the 3D view, so a slider can always be moved while watching both figures (layout choice only). */
    @media (min-width:961px) {
      .sim-stage .plot { height:clamp(360px, calc(100vh - 56px - 96px), 700px); min-height:0; }
    }
    /* Narrower laptops: the gravity model takes its own row, so the four slider columns have room for their values. */
    @media (min-width:961px) and (max-width:1279px) {
      .sim-stage .controls { grid-template-columns:repeat(4,minmax(0,1fr)); }
      .sim-stage .controls:has(#massControl[hidden]) { grid-template-columns:repeat(3,minmax(0,1fr)); }
      .sim-stage .gravity-control { grid-column:1/-1; display:flex; align-items:center; flex-wrap:wrap; gap:8px 18px; }
      .sim-stage .gravity-control .model-cards { flex:0 1 460px; }
      .sim-stage .gravity-control .control-help { flex:1 1 240px; margin:0; }
    }
    @media (max-width:960px) { .sim-stage .controls { grid-template-columns:1fr 1fr; } .sim-stage .control:last-child { grid-column:auto; } }
    @media (max-width:560px) { .sim-stage .controls { grid-template-columns:1fr; } }
    input[type=range] { -webkit-appearance:none; appearance:none; height:22px; margin:0; background:transparent; cursor:pointer; }
    input[type=range]::-webkit-slider-runnable-track { height:4px; border-radius:999px; background:rgba(148,170,200,.22); }
    input[type=range]::-moz-range-track { height:4px; border-radius:999px; background:rgba(148,170,200,.22); }
    input[type=range]::-moz-range-progress { height:4px; border-radius:999px; background:var(--accent); }
    input[type=range]::-webkit-slider-thumb { -webkit-appearance:none; width:16px; height:16px; margin-top:-6px; border-radius:50%; background:#eef3fa; border:2px solid var(--accent); box-shadow:0 1px 4px rgba(0,0,0,.5); transition:box-shadow .15s; }
    input[type=range]::-moz-range-thumb { width:12px; height:12px; border-radius:50%; background:#eef3fa; border:2px solid var(--accent); box-shadow:0 1px 4px rgba(0,0,0,.5); }
    input[type=range]:hover::-webkit-slider-thumb, input[type=range]:focus-visible::-webkit-slider-thumb { box-shadow:0 0 0 5px rgba(138,180,248,.2); }
    input[type=range]:focus-visible { outline:none; }
    input[type=range]:focus-visible::-moz-range-thumb { box-shadow:0 0 0 5px rgba(138,180,248,.25); }
    input[type=range]:disabled { cursor:not-allowed; }
    button { padding:7px 13px; border:1px solid var(--line-strong); border-radius:8px; background:rgba(255,255,255,.035); color:var(--ink); font:500 12.5px/1.2 var(--f-ui); transition:background .15s,border-color .15s,color .15s; }
    button:hover { border-color:rgba(138,180,248,.6); background:rgba(138,180,248,.08); }
    button:focus-visible { outline:2px solid var(--accent); outline-offset:2px; }
    #applyObservedFit { background:rgba(138,180,248,.16); border-color:rgba(138,180,248,.6); color:#eef4ff; }
    #applyObservedFit:hover { background:rgba(138,180,248,.26); }
    /* The buttons that move the tour on are filled like the guided tour button, so the way forward stands out. */
    .tutorial-primary { padding-inline:16px; border-color:rgba(170,200,255,.6); background:linear-gradient(135deg,#3561b0,#1d3566 75%); box-shadow:inset 0 1px 0 rgba(255,255,255,.14),0 6px 18px rgba(70,120,235,.28); color:#f4f7ff; font-weight:600; }
    .tutorial-primary:hover, .tutorial-primary:focus-visible { border-color:#cfe0ff; background:linear-gradient(135deg,#3d6cc2,#213c72 75%); box-shadow:inset 0 1px 0 rgba(255,255,255,.18),0 8px 24px rgba(80,135,245,.42); }
    .tutorial-primary:disabled { box-shadow:none; }
    .preset-picker { flex:1 1 420px; min-width:0; gap:12px 14px; }
    .galaxy-menu { position:relative; }
    .galaxy-menu-btn { display:flex; align-items:center; gap:10px; min-width:200px; padding:6px 36px 6px 7px; background-color:var(--panel-2); background-image:linear-gradient(45deg,transparent 50%,var(--muted) 50%),linear-gradient(135deg,var(--muted) 50%,transparent 50%); background-position:calc(100% - 19px) 52%,calc(100% - 14px) 52%; background-size:5px 5px,5px 5px; background-repeat:no-repeat; font:600 14px var(--f-ui); text-align:left; }
    .galaxy-menu-btn[aria-expanded="true"] { border-color:var(--accent); }
    .gm-code { display:inline-grid; place-items:center; flex:none; min-width:36px; height:24px; padding:0 6px; border:1px solid rgba(138,180,248,.42); border-radius:6px; background:rgba(138,180,248,.08); color:var(--accent); font:600 11.5px var(--f-mono); }
    .galaxy-menu-list { position:absolute; top:calc(100% + 6px); left:0; z-index:60; width:min(400px,calc(100vw - 32px)); margin:0; padding:6px; list-style:none; border:1px solid var(--line-strong); border-radius:var(--r); background:var(--panel-2); box-shadow:0 18px 44px rgba(0,0,0,.55); }
    .galaxy-menu-list[hidden] { display:none; }
    .galaxy-menu-list:focus { outline:none; }
    .galaxy-menu-list li { display:flex; align-items:flex-start; gap:11px; padding:9px 10px; border-radius:8px; cursor:pointer; }
    .galaxy-menu-list li.active { background:rgba(138,180,248,.12); }
    .galaxy-menu-list li[aria-selected="true"] .gm-text b::after { content:" ✓"; color:var(--accent); }
    .gm-text { display:flex; flex-direction:column; gap:2px; min-width:0; }
    .gm-text b { color:var(--ink); font:600 13.5px var(--f-ui); }
    .gm-text small { color:var(--muted); font-size:12px; line-height:1.4; }
    .galaxy-profile { flex:1 1 100%; display:grid; grid-template-columns:auto minmax(0,1fr); gap:4px 18px; padding:14px 18px 13px; border:1px solid var(--line-strong); border-left:3px solid var(--accent); border-radius:var(--r); background:linear-gradient(160deg,rgba(138,180,248,.07),rgba(138,180,248,.01)); }
    /* Neutral blue, not gold: gold is MOND's colour across the site. The photo is a real SDSS image of the galaxy (credited under it). */
    .gp-photo { position:relative; width:118px; margin:2px 0 0; }
    .gp-photo img { display:block; width:118px; height:118px; border:1px solid var(--line-strong); border-radius:12px; object-fit:cover; background:#000; box-shadow:0 8px 22px rgba(0,0,0,.4); }
    .gp-photo img[hidden] + .gp-badge { position:static; width:66px; height:66px; border-radius:50%; font-size:20px; }
    .gp-badge { position:absolute; left:6px; top:6px; display:grid; place-items:center; min-width:30px; height:24px; padding:0 7px; border:1px solid rgba(138,180,248,.45); border-radius:999px; background:rgba(6,10,18,.82); color:var(--accent); font:600 13px var(--f-serif); }
    .gp-photo figcaption { margin-top:5px; color:var(--muted); font-size:10.5px; line-height:1.3; }
    .gp-photo figcaption a { color:var(--ink-2); }
    .galaxy-profile h3 { margin:2px 0 3px; color:var(--ink); font:600 18px/1.25 var(--f-serif); }
    .gp-summary { margin:0 0 11px; color:var(--ink-2); font-size:13px; line-height:1.45; }
    .gp-stats { display:grid; grid-template-columns:repeat(3,minmax(0,1fr)); gap:10px 16px; margin:0 0 12px; }
    .gp-stats dt { color:var(--muted); font:500 10px var(--f-mono); letter-spacing:.12em; text-transform:uppercase; }
    .gp-stats dd { margin:3px 0 0; }
    .gp-stats b { display:block; color:var(--ink); font:500 17px/1.2 var(--f-mono); }
    .gp-stats small { color:var(--muted); font-size:11.5px; }
    .gp-mass-head { display:flex; justify-content:space-between; flex-wrap:wrap; gap:3px 14px; margin-bottom:6px; color:var(--ink-2); font-size:12px; }
    .gp-mass-head b { color:var(--ink); font-family:var(--f-mono); font-weight:500; }
    .gp-dot { display:inline-block; width:8px; height:8px; margin-right:5px; border-radius:50%; }
    .gp-dot.stars { background:var(--gold); } .gp-dot.gas { background:rgba(138,180,248,.75); }
    .gp-bar { display:flex; height:8px; overflow:hidden; border-radius:999px; background:rgba(138,180,248,.75); }
    .gp-bar span { background:var(--gold); transition:flex-basis .45s ease; }
    .gp-note { margin:8px 0 0; color:var(--muted); font-size:10.5px; line-height:1.4; }
    html.calm .gp-bar span { transition:none; }
    @media (min-width:1000px) { .gp-body { display:grid; grid-template-columns:minmax(0,1fr) minmax(0,1.45fr); gap:0 30px; align-items:start; } .gp-summary { margin-bottom:0; } }
    @media (max-width:560px) { .galaxy-profile { grid-template-columns:1fr; } .gp-photo, .gp-photo img { width:88px; height:auto; } .gp-photo img { height:88px; } .gp-stats { grid-template-columns:1fr 1fr; } }
    .switch .opt { font-size:13px; }
    .track-input { border-color:var(--line-strong); background:rgba(0,0,0,.25); font-family:var(--f-mono); }
    .sandbox-group h3 { font:500 10.5px var(--f-mono); letter-spacing:.14em; color:var(--accent); }
    .sandbox-summary, .key, .halo-info, .stability, .galaxy-type { border-radius:var(--r); }
    .sandbox-summary dd { font-family:var(--f-mono); }
    .galaxy-type h3 { font:600 18px var(--f-serif); }
    .panel-grid { gap:16px; }
    .panel-heading { align-items:center; flex-wrap:wrap; row-gap:6px; padding:16px 18px 8px; }
    .panel-heading h2 { font:600 15px var(--f-ui); color:var(--ink); }
    .panel-heading .fig { margin-right:10px; color:var(--accent); font:500 11px var(--f-mono); letter-spacing:.08em; text-transform:uppercase; }
    .panel-heading > span:not(#chiBadge) { color:var(--muted); font-size:12px; }
    #chiBadge { font:500 11.5px var(--f-mono); white-space:nowrap; }
    .key { background:rgba(148,170,200,.035); }
    .key summary { font:500 10.5px var(--f-mono); letter-spacing:.12em; color:var(--ink-2); }
    .sw.ldash { background:none; height:0; border-top:2.5px dashed; }
    .halo-info h3 { font:600 14px var(--f-ui); }
    .halo-metric .metric-value { font:500 17px var(--f-mono); }
    .halo-metric button, .halo-metric button:hover { background:none; border:0; cursor:default; }
    .stability-c { font-family:var(--f-mono); }
    .learn { gap:16px; margin-top:0; }
    .learn article { padding:0 22px 8px; }
    .learn h3 { padding:16px 0; font:600 18px var(--f-serif); }
    .learn p { color:var(--ink-2); font-size:13.5px; line-height:1.65; }
    .learn p.tldr { color:var(--ink); font-size:14px; }
    .schematic { margin:4px 0 16px; padding:12px 14px 10px; border:1px solid var(--line); border-radius:var(--r); background:rgba(0,0,0,.22); color:var(--muted); }
    .schematic svg { display:block; width:100%; max-width:440px; height:auto; margin:auto; font:10.5px var(--f-ui); }
    .schematic text:not([fill]) { fill:currentColor; }
    .schematic figcaption { margin-top:6px; font-size:11.5px; line-height:1.5; }
    .eq { display:block; margin:8px 0 12px; padding:10px 12px; border-left:2px solid var(--line-strong); border-radius:var(--r); background:rgba(0,0,0,.22); overflow-x:auto; color:var(--ink); }
    /* Equations are written in LaTeX, \( \) inline and \[ \] on their own line, and typeset by KaTeX once the page loads. */
    .katex { font-size:1.08em; } .eq .katex { font-size:1.15em; }
    .katex-display { margin:.35em 0; overflow-x:auto; overflow-y:hidden; padding:2px 0; } .eq .katex-display { margin:0; }
    .mini-table { border-collapse:collapse; margin:6px 0 12px; font-size:.92em; font-variant-numeric:tabular-nums; }
    .mini-table th, .mini-table td { padding:3px 12px 3px 0; text-align:left; border-bottom:1px solid var(--line); }
    .mini-table th { color:var(--muted); font-weight:500; }
    /* Method & sources: a five-step flow, then one card per step with the words on the left and the maths on the
       right; extra depth folds away. */
    .method { display:grid; gap:16px; }
    .method-flow { display:grid; grid-template-columns:repeat(5,minmax(0,1fr)) repeat(2,minmax(0,.85fr)); gap:12px; margin:0 0 2px; padding:0; list-style:none; scroll-margin-top:72px; }
    .method-flow li { position:relative; min-width:0; }
    .method-flow li:nth-child(-n+4)::after { content:"→"; position:absolute; top:50%; right:-6px; transform:translate(50%,-50%); color:var(--muted); font-size:12px; }
    .method-flow button { width:100%; text-align:left; cursor:pointer; }
    .method-flow :is(a,button) { display:flex; flex-direction:column; gap:2px; height:100%; padding:11px 14px 12px; border:1px solid var(--line); border-radius:var(--r); background:var(--panel); color:var(--ink-2); font-size:12.5px; line-height:1.4; text-decoration:none; transition:border-color .2s ease, background .2s ease; }
    .method-flow .mf-extra:nth-child(6) { margin-left:8px; }
    .method-flow [aria-selected="true"] { border-color:rgba(138,180,248,.6); background:rgba(138,180,248,.1); box-shadow:inset 0 -2px 0 var(--accent); }
    .method-flow [aria-selected="true"] b { color:#dbe7ff; }
    .method-panel { min-width:0; }
    .method-panel .refs { margin-top:0; padding-top:0; border-top:0; }
    .ms-next { display:inline-flex; align-items:center; gap:6px; margin:16px 0 0; padding:9px 16px; border:1px solid rgba(138,180,248,.5); border-radius:999px; background:rgba(138,180,248,.08); color:#dbe7ff; font:500 13.5px var(--f-ui); cursor:pointer; }
    .ms-next:hover, .ms-next:focus-visible { background:rgba(138,180,248,.16); outline:none; }
    .method-step .score-notes-title { margin-top:18px; }
    @media (min-width:901px) { .method-step > :is(.score-notes-title, .score-notes) { margin-left:44px; } }
    .method-flow :is(a,button):hover, .method-flow :is(a,button):focus-visible { border-color:rgba(138,180,248,.5); background:rgba(138,180,248,.06); }
    .method-flow b { color:var(--ink); font:600 15px/1.3 var(--f-serif); }
    .mf-n { color:var(--accent); font:500 11px var(--f-mono); }
    .method-step { min-width:0; padding:18px 22px 16px; border:1px solid var(--line); border-radius:var(--r-lg); background:linear-gradient(180deg,var(--panel-2),var(--panel)); box-shadow:var(--shadow); scroll-margin-top:72px; }
    .ms-head { display:grid; grid-template-columns:30px minmax(0,1fr); gap:14px; align-items:start; margin-bottom:14px; }
    .ms-n { width:30px; height:30px; border:1px solid var(--line-strong); border-radius:50%; color:var(--accent); font:500 13px/28px var(--f-mono); text-align:center; }
    .ms-head h3 { margin:2px 0 4px; color:var(--ink); font:600 18px/1.3 var(--f-serif); }
    .ms-head p { max-width:80ch; margin:0; color:var(--ink); font-size:14px; line-height:1.6; }
    .ms-body { display:grid; grid-template-columns:repeat(2,minmax(0,1fr)); gap:14px 28px; padding-left:44px; }
    .ms-body[hidden] { display:none; }
    .ms-body p, .ms-body li, .limits-grid li { color:var(--ink-2); font-size:13.5px; line-height:1.65; }
    .ms-body p { margin:0 0 10px; }
    .ms-body ul, .ms-body ol { margin:0 0 10px; padding-left:18px; } .ms-body li { margin:0 0 6px; }
    .ms-body b, .limits-grid b { color:var(--ink); font-weight:600; }
    .ms-words { min-width:0; }
    .ms-maths, .ms-option { min-width:0; padding:14px 16px 4px; border:1px solid var(--line); border-radius:var(--r); background:rgba(0,0,0,.18); }
    .ms-maths h4, .ms-option h4 { margin:0 0 8px; color:var(--ink); font:600 14.5px/1.3 var(--f-serif); }
    .ms-maths h4:not(:first-child) { margin-top:16px; }
    .ms-option { border-top:2px solid; }
    .ms-option.nfw { border-top-color:#b39ae8; } .ms-option.nfw h4 { color:#b39ae8; }
    .ms-option.mond { border-top-color:var(--c-mond); } .ms-option.mond h4 { color:var(--c-mond); }
    .method .eq { margin:6px 0 10px; padding:6px 10px; } .method .eq .katex { font-size:1.05em; }
    .ms-steps .eq { margin-bottom:4px; }
    .limits-table th { color:var(--ink-2); padding-right:16px; }
    .limits-grid { display:grid; grid-template-columns:repeat(2,minmax(0,1fr)); gap:12px 28px; margin:0; padding:0 0 4px 44px; list-style:none; }
    .limits-grid b { display:block; margin-bottom:2px; font:600 14px var(--f-serif); }
    .ms-limits .ms-n { border-color:rgba(236,204,96,.55); color:#f2d675; }
    .refs-intro { margin:-6px 0 14px !important; }
    .method-data { display:flex; align-items:center; justify-content:space-between; gap:12px 24px; flex-wrap:wrap; margin:16px 0 0; padding:16px 22px; border:1px solid var(--line); border-radius:var(--r-lg); background:var(--panel); }
    .method-data p { max-width:70ch; margin:0; color:var(--ink-2); font-size:13px; line-height:1.6; }
    .method-data b { display:block; color:var(--ink); font:600 15px/1.4 var(--f-serif); }
    .export-btn { padding:9px 16px; border:1px solid rgba(138,180,248,.5); border-radius:8px; background:rgba(138,180,248,.08); color:#dbe7ff; font:500 13px/1.2 var(--f-ui); white-space:nowrap; cursor:pointer; }
    .export-btn:hover, .export-btn:focus-visible { background:rgba(138,180,248,.16); }
    @media (max-width:900px) {
      .method-flow { grid-template-columns:repeat(2,minmax(0,1fr)); gap:6px; } .method-flow li::after { display:none; } .method-flow .mf-extra:nth-child(6) { margin-left:0; }
      .method-flow :is(a,button) { flex-direction:row; align-items:baseline; gap:10px; padding:9px 14px; } .method-flow :is(a,button) > span:last-child { display:none; }
      .ms-body, .limits-grid { grid-template-columns:1fr; padding-left:0; }
    }
    @media (max-width:640px) { .method-step { padding:16px 14px 12px; } .ms-head h3 { font-size:17px; } .method-data { padding:16px; } }
    .tutorial-welcome, .tutorial-card { border-color:rgba(138,180,248,.24); background:linear-gradient(155deg,#121b2e,#0a101c 70%); }
    .tutorial-welcome h2, .tutorial-card h2 { font-family:var(--f-serif); }
    .tutorial-eyebrow { font-family:var(--f-mono); }
    .stat-q::after { background:var(--panel-2); border-color:var(--line-strong); }
    .telemetry { font-family:var(--f-mono); }
    @media (max-width:900px) { header { grid-template-columns:1fr; padding-top:36px; } .header-stats { justify-content:flex-start; flex-wrap:wrap; } }
    @media (max-width:640px) { .topbar { padding:6px 12px; gap:8px; } .brand span { display:none; } .topnav a { padding:6px 6px; font-size:12px; } header { padding:28px 16px 4px; } main { padding:0 12px 32px; } .section-head { margin-top:28px; } .section-head h2 { font-size:19px; } .controls { padding:16px; } .learn article { padding:0 16px 6px; } .stat { flex:1 1 140px; } .panel-heading > span:not(#chiBadge) { display:none; } }
    .key summary::before { content:""; display:inline-block; width:4px; }
    /* Small text: sizes and contrast raised for readability (visual only). */
    :root { --muted:#96a5ba; }
    .stat-label { font-size:10.5px; }
    .sim-stage .control-help { font-size:12px; }
    .schematic figcaption { font-size:12px; }
    /* The puzzle: the story before the controls. */
    .puzzle, .scorecard { border:1px solid var(--line); border-radius:var(--r-lg); background:linear-gradient(180deg,var(--panel-2),var(--panel)); box-shadow:var(--shadow); }
    .puzzle { display:grid; grid-template-columns:minmax(0,1fr) minmax(0,1.05fr); gap:8px 36px; align-items:start; padding:22px 24px; }
    .puzzle-steps { margin:0; padding:0; list-style:none; counter-reset:puzzle; }
    .puzzle-steps li { position:relative; padding:0 0 14px 40px; counter-increment:puzzle; }
    .puzzle-steps li:last-child { padding-bottom:0; }
    .puzzle-steps li::before { content:counter(puzzle); position:absolute; left:0; top:0; width:26px; height:26px; border:1px solid var(--line-strong); border-radius:50%; color:var(--accent); font:500 12px/24px var(--f-mono); text-align:center; }
    .puzzle-steps li:not(:last-child)::after { content:""; position:absolute; left:13px; top:32px; bottom:4px; width:1px; background:var(--line-strong); }
    .puzzle-steps h3 { margin:0 0 3px; padding-top:2px; color:var(--ink); font:600 16px/1.3 var(--f-serif); }
    .puzzle-steps p { margin:0; color:var(--ink-2); font-size:13.5px; line-height:1.6; }
    .puzzle-steps b { color:var(--ink); font-weight:600; }
    .puzzle-steps .fold { margin:10px 0 0; } .puzzle-steps .fold p { margin-bottom:10px; }
    /* On wide screens the figure stays beside the steps as they are read, and builds up with them (stagePuzzleFigure). */
    .puzzle-fig { margin:0; position:sticky; top:76px; }
    .puzzle-fig svg { display:block; width:100%; max-width:520px; height:auto; margin:auto; font:13px var(--f-ui); }
    .puzzle-fig figcaption { margin-top:8px; color:var(--muted); font-size:12px; line-height:1.5; }
    .puzzle-cta { grid-column:1/-1; display:flex; flex-wrap:wrap; align-items:center; gap:10px 18px; margin-top:10px; padding-top:16px; border-top:1px solid var(--line); }
    .refs a, .evidence-source a, .score-notes a { color:var(--accent); text-underline-offset:3px; }
    @media (max-width:900px) { .puzzle { grid-template-columns:1fr; gap:18px; padding:18px 16px; } .puzzle-fig { position:static; } }
    /* Fit badge: a plain-language verdict in front of the numbers. */
    #chiBadge sub { font-size:.82em; }
    .chi-wrap { display:flex; align-items:center; flex-wrap:wrap; justify-content:flex-end; gap:4px 8px; }
    .chi-fit { color:var(--muted); font-size:11.5px; cursor:help; }
    #chiBadge b { margin-right:4px; font:600 11.5px var(--f-ui); letter-spacing:.01em; }
    /* Room for the longest verdict ('Rough fit') and a χ²ᵣ up to 99.99, so the badge (and the tour's ring on it)
       keeps one width while a slider changes the fit, instead of twitching with every new number. */
    #chiVerdict { display:inline-block; min-width:4.5em; }
    #chiNumbers { display:inline-block; min-width:5.35em; text-align:right; }
    /* Wide screens: a long fit label wraps inside its own space and both figure headings keep one fixed height,
       so the graph never jumps down when the label grows (e.g. "Visible matter only · 0 tuned · about 28 error bars off"). */
    @media (min-width:1200px) {
      .sim-stage .panel-heading { flex-wrap:nowrap; min-height:58px; }
      .sim-stage .panel-heading h2, #chiBadge { flex:none; }
      .chi-wrap { flex:1 1 0; min-width:0; flex-wrap:nowrap; }
      .chi-fit { min-width:0; text-align:right; line-height:1.3; }
    }
    @media (min-width:1200px) { .sim-stage .plot { height:clamp(360px, calc(100vh - 56px - 106px), 700px); } }
    /* Scorecard: every preset galaxy scored under each model. */
    .scorecard { padding:18px 22px 16px; }
    .scorecard > p { max-width:88ch; margin:0 0 14px; color:var(--ink-2); font-size:13.5px; line-height:1.65; }
    .score-scroll { overflow-x:auto; margin:0 -6px; padding:0 6px; }
    .score-table { width:100%; min-width:640px; border-collapse:collapse; font-size:13px; }
    .score-table th, .score-table td { padding:10px 12px; border-bottom:1px solid var(--line); text-align:left; vertical-align:top; }
    .score-table thead th { color:var(--ink); font-weight:600; vertical-align:bottom; }
    .score-table thead th.score-group { color:var(--accent); border-bottom:1px solid var(--line-strong); }
    .score-table small { display:block; margin-top:2px; color:var(--muted); font-size:11.5px; font-weight:400; line-height:1.4; }
    .score-table tbody th { color:var(--ink); font-weight:600; white-space:nowrap; }
    .score-table tbody tr:last-child th, .score-table tbody tr:last-child td { border-bottom:0; }
    /* Phones: one stacked card per galaxy, each score labelled with its column, so nothing is off-screen. */
    @media (max-width:640px) {
      .score-table { min-width:0; }
      .score-table thead { display:none; }
      .score-table tbody, .score-table tr, .score-table tbody th, .score-table td { display:block; }
      .score-table tr { margin-bottom:14px; border:1px solid var(--line); border-radius:10px; }
      .score-table tbody tr:last-child th, .score-table tbody tr:last-child td { border-bottom:1px solid var(--line); }
      .score-table tr > :last-child, .score-table tbody tr:last-child td:last-child { border-bottom:0; }
      .score-table tbody th { white-space:normal; background:rgba(138,180,248,.06); }
      .score-table td[data-label]::before { content:attr(data-label); display:block; margin-bottom:4px; color:var(--ink); font-size:12px; font-weight:600; }
    }
    .score { display:inline-block; min-width:58px; padding:2px 9px; border:1px solid rgba(120,150,180,.3); border-radius:999px; font:500 13px var(--f-mono); font-variant-numeric:tabular-nums; text-align:center; }
    .score.good { border-color:rgba(120,214,140,.55); color:#93e3a0; } .score.ok { border-color:rgba(236,204,96,.55); color:#f2d675; } .score.poor { border-color:rgba(255,138,128,.6); color:#ff9d94; }
    .fit-range { margin-left:2px; font-size:10.5px; color:var(--muted); cursor:help; white-space:nowrap; }
    .at-limit { padding:0 4px; border:1px solid rgba(255,174,92,.5); border-radius:4px; color:#ffc48a; font-size:10.5px; text-decoration:none; cursor:help; white-space:nowrap; }
    .score-show { margin-top:6px; padding:3px 9px; font-size:11.5px; }
    .glance-table td, .glance-table th { vertical-align:middle; }
    .glance-name { margin:0; font-weight:600; color:var(--ink); }
    .glance-table .score { min-width:54px; }
    .glance-note { margin:6px 0 0; color:var(--muted); font-size:12px; }
    .aic-intro { max-width:88ch; margin:8px 0 12px; color:var(--ink-2); font-size:13.5px; line-height:1.65; }
    .score-answer { max-width:88ch; margin:0 0 14px; padding:12px 16px; border-left:3px solid var(--c-dm); border-radius:0 var(--r) var(--r) 0; background:rgba(0,0,0,.22); color:var(--ink-2); font-size:15px; line-height:1.6; } .score-answer b { color:var(--ink); }
    .aic-value { color:var(--ink); font:600 15px var(--f-mono); font-variant-numeric:tabular-nums; cursor:help; }
    .score.aic-halo { border-color:var(--c-dm); color:var(--c-dm); } .score.aic-mond { border-color:var(--c-mond); color:var(--c-mond); } .score.aic-tie { color:var(--muted); }
    .as-verdict { max-width:88ch; margin:8px 0 10px; color:var(--ink-2); font-size:14.5px; line-height:1.6; } .as-verdict b { color:var(--ink); }
    .as-aic { height:34px; margin-bottom:6px; }
    .as-seg.halo { background:var(--c-dm); } .as-seg.tie { background:rgba(150,165,185,.45); } .as-seg.mond { background:var(--c-mond); }
    .as-subtitle { margin:22px 0 8px; color:var(--ink); font-size:13.5px; font-weight:600; }
    /* Scorecard chart: χ²ᵣ on a log scale, one row per galaxy, one lane per model (renderScoreChart). On arrival the
       halo and MOND dots slide in from where visible matter alone sits (visual only). */
    .score-chart { margin:6px 0 22px; }
    .sc-visible { --c:var(--c-visible); } .sc-nfw { --c:var(--c-dm); } .sc-mond { --c:var(--c-mond); }
    .sc-key { display:flex; flex-wrap:wrap; gap:6px 16px; margin:8px 0 12px; padding:0; list-style:none; color:var(--ink-2); font-size:12px; }
    .sc-key li { display:inline-flex; align-items:center; gap:7px; } .sc-key .sc-key-gap { margin-left:10px; }
    .sc-dot { display:inline-block; width:11px; height:11px; border:2px solid var(--c,#cfd8e6); border-radius:50%; background:var(--c,#cfd8e6); box-sizing:border-box; }
    .sc-dot.ring { background:transparent; }
    .sc-row { display:grid; grid-template-columns:88px minmax(0,1fr) 92px; align-items:center; gap:12px; }
    /* "Fits best": the AIC winner at the end of each row; it appears once the dots have slid in */
    .sc-win { display:grid; justify-items:start; gap:2px; transition:opacity .5s ease 1.2s, transform .5s ease 1.2s; }
    .sc-win .score { min-width:0; padding:2px 10px; font-size:12px; }
    .sc-win small { color:var(--muted); font:500 11px var(--f-mono); white-space:nowrap; }
    .sc-win-head { align-self:end; padding-bottom:3px; color:var(--muted); font-size:11.5px; font-weight:600; }
    .score-chart:not(.sc-shown) .sc-win { opacity:0; transform:translateX(-6px); }
    :is(.calm, .lite) .sc-win { transition:none; }
    .score-caveat { display:block; margin-top:8px; color:var(--muted); font-size:13.5px; }
    .score-intro { max-width:88ch; margin:6px 0 4px; color:var(--ink-2); font-size:13.5px; line-height:1.6; }
    .all-sparc .as-verdict { max-width:88ch; margin:8px 0 10px; color:var(--ink-2); font-size:14px; line-height:1.6; }
    .score-more { padding:4px 0 6px; }
    .score-more .as-subtitle:first-child { margin-top:12px; }
    .sc-row .sc-name { justify-self:start; }
    .sc-track { position:relative; height:48px; border-top:1px solid var(--line); }
    .sc-head .sc-track, .sc-axis .sc-track { height:22px; border-top:0; }
    .sc-axis .sc-track { border-top:1px solid var(--line-strong); }
    .sc-band { position:absolute; top:0; bottom:0; left:var(--a); width:var(--w); }
    .sc-row:not(.sc-head):not(.sc-axis) .sc-band.good { background:rgba(120,214,140,.075); }
    .sc-row:not(.sc-head):not(.sc-axis) .sc-band.ok { background:rgba(236,204,96,.06); }
    .sc-row:not(.sc-head):not(.sc-axis) .sc-band.poor { background:rgba(255,138,128,.05); }
    .sc-head .sc-band { display:grid; place-items:end center; padding-bottom:3px; font:500 11px var(--f-mono); }
    .sc-head .sc-band.good { color:#93e3a0; } .sc-head .sc-band.ok { color:#f2d675; } .sc-head .sc-band.poor { color:#ff9d94; }
    .sc-grid { position:absolute; top:0; bottom:0; left:var(--x); border-left:1px dashed rgba(148,170,200,.16); }
    .sc-tick { position:absolute; top:5px; left:var(--x); transform:translateX(-50%); color:var(--muted); font:500 11px var(--f-mono); white-space:nowrap; }
    .sc-tick.end { transform:translateX(-100%); }
    .sc-short { display:none; }
    .sc-axis .sc-name { color:var(--muted); font-size:11.5px; }
    .sc-pt { position:absolute; z-index:1; top:var(--y); left:var(--x); width:12px; height:12px; margin:-6px 0 0 -6px; border:2px solid var(--c); border-radius:50%; background:var(--c); box-sizing:border-box; cursor:help;
      transition:left 1.2s cubic-bezier(.2,.8,.2,1) var(--d,0s); }
    .sc-pt.ring { background:var(--panel); }
    .sc-link { position:absolute; top:var(--y); left:var(--a); width:var(--w); height:2px; margin-top:-1px; background:var(--c); opacity:.5;
      transition:left 1.2s cubic-bezier(.2,.8,.2,1) var(--d,0s), width 1.2s cubic-bezier(.2,.8,.2,1) var(--d,0s); }
    .score-chart:not(.sc-shown) .sc-pt:not(.sc-visible) { left:var(--x0); }
    .score-chart:not(.sc-shown) .sc-link { left:var(--x0); width:0; }
    :is(.calm, .lite) :is(.sc-pt, .sc-link) { transition:none; }
    .score-chart figcaption { margin:8px 0 0 100px; color:var(--muted); font-size:12px; }
    /* Scorecard: every SPARC galaxy, numbers only ("Every SPARC galaxy" script block). Reuses the chart's bands, grid and ticks. */
    .all-sparc { margin:28px 0 24px; padding-top:20px; border-top:1px solid var(--line); }
    .as-switch { display:inline-flex; padding:3px; border:1px solid var(--line-strong); border-radius:999px; background:rgba(12,19,34,.72); }
    .as-switch button { padding:7px 14px; border:0; border-radius:999px; background:none; color:var(--muted); font:500 13px var(--f-ui); cursor:pointer; transition:color .15s,background .15s; }
    .as-switch button:hover { color:var(--ink); }
    .as-switch button[aria-pressed="true"] { color:var(--ink); background:rgba(138,180,248,.16); }
    .as-switch button:focus-visible { outline:2px solid var(--accent); outline-offset:2px; }
    .as-row { display:grid; grid-template-columns:150px minmax(0,1fr); gap:6px 12px; align-items:center; }
    .as-label { display:grid; gap:1px; color:var(--c); font-size:13px; line-height:1.35; } .as-label b { font-weight:600; }
    .as-label span { color:var(--muted); font-size:12px; } .as-label strong { color:var(--ink); font:500 12.5px var(--f-mono); }
    .as-bar { display:flex; height:30px; overflow:hidden; border-radius:6px; background:rgba(255,255,255,.04); }
    .as-seg { display:flex; align-items:center; justify-content:center; width:var(--w); color:#0b1320; font:600 12px var(--f-mono); cursor:help; }
    .as-seg.good { background:#93e3a0; } .as-seg.ok { background:#f2d675; } .as-seg.poor { background:#ff9d94; }
    .as-seg + .as-seg { border-left:2px solid var(--panel); }
    .as-counts { grid-column:2; display:flex; flex-wrap:wrap; align-items:center; gap:6px; margin:0 0 14px; color:var(--muted); font-size:12px; }
    .as-counts .score { min-width:0; padding:1px 8px; font-size:11.5px; }
    .as-caption { margin:2px 0 18px 162px; color:var(--muted); font-size:12px; }
    .as-groups { display:grid; grid-template-columns:repeat(2,minmax(0,1fr)); gap:14px 22px; }
    .as-group-title { margin:0 0 4px; color:var(--ink); font-size:13px; font-weight:600; }
    .score-table.as-table { min-width:0; }
    .as-table th, .as-table td { padding:7px 10px; vertical-align:middle; }
    .as-table .score { min-width:50px; }
    .as-table tbody th { white-space:normal; }
    .as-notes { display:grid; gap:6px; max-width:100ch; margin:16px 0 0; padding-left:18px; color:var(--ink-2); font-size:12.5px; line-height:1.6; }
    .as-notes b { color:var(--ink); font-weight:600; }
    @media (max-width:900px) { .as-groups { grid-template-columns:1fr; } }
    @media (max-width:640px) { .as-row { grid-template-columns:minmax(0,1fr); } .as-counts { grid-column:1; } .as-caption { margin-left:0; } }
    /* Phones: "Fits best" moves under each galaxy's name, so the track keeps its width */
    @media (max-width:640px) { .sc-row { grid-template-columns:64px minmax(0,1fr); gap:2px 8px; } .sc-row .sc-track { grid-row:span 2; align-self:stretch; height:auto; min-height:48px; } .sc-head .sc-track, .sc-axis .sc-track { min-height:22px; } .sc-win-head, .sc-axis > span:last-child { display:none; } .sc-win small { display:none; } .sc-win .score { padding:1px 7px; font-size:11px; } .score-chart figcaption { margin-left:0; } .sc-long { display:none; } .sc-short { display:inline; } }
    .score-details { margin-top:16px; }
    .score-details > summary { display:inline-block; padding:8px 16px; border:1px solid rgba(138,180,248,.45); border-radius:999px; background:rgba(138,180,248,.06); color:#dbe7ff; font-size:13.5px; font-weight:500; cursor:pointer; }
    .score-details > summary:hover, .score-details > summary:focus-visible { background:rgba(138,180,248,.14); outline:none; }
    .score-details > summary::after { content:"▾"; margin-left:8px; color:var(--muted); } .score-details[open] > summary::after { content:"▴"; }
    .score-details[open] > summary { margin-bottom:10px; }
    #rangeFold { margin:12px 0 0; } #rangeFold .fold-body p { margin:0 0 8px; max-width:96ch; color:var(--ink-2); font-size:12.5px; line-height:1.55; }
    .score-notes { margin:14px 0 0; padding:14px 0 0 18px; border-top:1px solid var(--line); color:var(--ink-2); font-size:13px; line-height:1.6; }
    .score-notes li { margin-bottom:6px; max-width:96ch; }
    .score-notes b { color:var(--ink); font-weight:600; }
    .score-notes-title { margin:24px 0 0; color:var(--accent); font:500 10.5px var(--f-mono); letter-spacing:.14em; text-transform:uppercase; }
    .score-notes-title + .score-notes { margin-top:8px; padding-top:0; border-top:0; }
    /* Wider evidence: a full-width box under the two theory boxes. */
    .learn article.evidence { grid-column:1/-1; }
    .learn.wider-evidence { margin-top:6px; } /* the Wider evidence page */

    /* History timeline (The two ideas): a row of years on wide screens with the chosen year's story under it, and a
       vertical list on phones with each story under its own year. Colours follow the site: blue for the clues to the
       problem, purple dark matter, orange MOND, grey data and open questions. */
    .learn article.history { grid-column:1/-1; padding-bottom:18px; }
    #history, #ideaHalo, #ideaMond, #dmWhat, .evidence-card[id], #evOpen, #mMeasure, #evidence { scroll-margin-top:72px; }
    .timeline { display:grid; grid-template-columns:repeat(9,minmax(0,1fr)); margin:2px 0 0; padding:0; list-style:none; }
    .timeline > li { display:contents; --tl:#8ab4f8; }
    .timeline > li.tl-dm, .tl-key .tl-dm { --tl:var(--c-dm); } .timeline > li.tl-mond, .tl-key .tl-mond { --tl:var(--c-mond); } .timeline > li.tl-data, .tl-key .tl-data { --tl:#aab8cc; }
    .tl-pick { grid-row:1; display:flex; flex-direction:column; align-items:center; gap:5px; min-width:0; padding:6px 0 8px; border:0; border-radius:var(--r); background:none; color:var(--ink-2); font:inherit; text-align:center; cursor:pointer; }
    .tl-pick:focus-visible { outline:2px solid var(--accent); outline-offset:-2px; }
    .tl-year { font:500 12px var(--f-mono); color:var(--muted); transition:color .25s; }
    .tl-title { padding:0 4px; font-size:12.5px; line-height:1.3; transition:color .25s; }
    .tl-pick:hover .tl-year, .tl-pick[aria-expanded=true] .tl-year { color:var(--tl); }
    .tl-pick:hover .tl-title, .tl-pick[aria-expanded=true] .tl-title { color:var(--ink); }
    .tl-pick[aria-expanded=true] .tl-title { font-weight:600; }
    /* The axis is drawn a piece at a time, one per year, so it always meets the dots whatever the widths. */
    .tl-dot { position:relative; align-self:stretch; height:14px; }
    .tl-dot::before { content:''; position:absolute; left:0; right:0; top:50%; height:1px; background:var(--line-strong); }
    .timeline > li:first-child .tl-dot::before { left:50%; } .timeline > li:last-child .tl-dot::before { right:50%; }
    .tl-dot::after { content:''; position:absolute; left:50%; top:50%; width:11px; height:11px; margin:-5.5px 0 0 -5.5px; border:2px solid var(--tl); border-radius:50%; background:var(--panel); transition:background .25s, box-shadow .25s, transform .25s; }
    .tl-pick:hover .tl-dot::after { background:color-mix(in srgb,var(--tl) 45%,var(--panel)); }
    .tl-pick[aria-expanded=true] .tl-dot::after { background:var(--tl); box-shadow:0 0 0 5px color-mix(in srgb,var(--tl) 22%,transparent); transform:scale(1.15); }
    .tl-detail { grid-row:2; grid-column:1/-1; display:none; margin-top:8px; padding:12px 16px; border:1px solid var(--line); border-left:3px solid var(--tl); border-radius:var(--r); background:rgba(0,0,0,.22); }
    .tl-detail.open { display:block; }
    .learn .tl-detail p { margin:0; max-width:92ch; }
    .tl-more { display:inline-block; margin-top:6px; color:var(--accent); font-size:12.5px; text-decoration:none; }
    .tl-more:hover { text-decoration:underline; }
    .learn p.tl-key { display:flex; flex-wrap:wrap; gap:4px 16px; margin:12px 0 0; color:var(--muted); font-size:11.5px; }
    .tl-key span::before { content:''; display:inline-block; width:8px; height:8px; margin-right:6px; border-radius:50%; background:var(--tl); vertical-align:0; }
    .tl-key .tl-clue { --tl:#8ab4f8; }
    html:not(.calm):not(.lite) .tl-detail.open { animation:tl-in .35s cubic-bezier(.16,1,.3,1) both; }
    html:not(.calm):not(.lite) .history.in .tl-dot::after { animation:tl-pop .5s cubic-bezier(.16,1,.3,1) both; animation-delay:calc(.15s + var(--i) * 70ms); }
    @keyframes tl-in { from { opacity:0; transform:translateY(4px); } }
    @keyframes tl-pop { from { opacity:0; transform:scale(.3); } }
    @media (max-width:700px) {
      .timeline { grid-template-columns:minmax(0,1fr); }
      .tl-pick { grid-row:auto; flex-direction:row; align-items:stretch; gap:10px; padding:0; text-align:left; }
      .tl-year { flex:0 0 3.4em; padding:7px 0; text-align:right; }
      .tl-title { padding:7px 0; }
      .tl-dot { flex:0 0 14px; height:auto; }
      .tl-dot::before { left:50%; right:auto; top:0; bottom:0; width:1px; height:auto; }
      .timeline > li:first-child .tl-dot::before { left:50%; top:50%; } .timeline > li:last-child .tl-dot::before { right:auto; bottom:50%; }
      .tl-detail { position:relative; grid-row:auto; margin:2px 0 8px calc(3.4em + 34px); }
      /* The axis carries on past an open story: the dots' column sits 17 px left of the box (20 px past its 3 px edge). */
      .tl-detail::before { content:''; position:absolute; left:-20.5px; top:-3px; bottom:-9px; width:1px; background:var(--line-strong); }
      .timeline > li:last-child .tl-detail::before { display:none; }
    }
    .evidence-grid { display:grid; grid-template-columns:repeat(4,minmax(0,1fr)); gap:14px; margin:6px 0 14px; }
    .evidence-card { padding:12px 14px; border:1px solid var(--line); border-radius:var(--r); background:rgba(0,0,0,.22); }
    .evidence-card h4 { margin:6px 0 6px; color:var(--ink); font:600 14.5px/1.3 var(--f-serif); }
    .learn .evidence-card p { margin:0 0 8px; font-size:13px; line-height:1.6; }
    .learn .evidence-card p.evidence-source { margin:0; color:var(--muted); font-size:11.5px; }
    .evidence-tag { display:inline-block; padding:2px 8px; border-radius:999px; font:500 10.5px var(--f-mono); letter-spacing:.06em; }
    .evidence-tag.dm { border:1px solid rgba(179,154,232,.5); color:var(--c-dm-ink); } .evidence-tag.mond { border:1px solid rgba(242,200,121,.5); color:var(--c-mond-ink); }
    @media (max-width:1100px) { .evidence-grid { grid-template-columns:1fr 1fr; } } @media (max-width:560px) { .evidence-grid { grid-template-columns:1fr; } }
    /* Reference list. */
    .refs { margin:56px 0 18px; padding-top:28px; border-top:1px solid var(--line-strong); }
    .refs h3 { margin:0 0 14px; color:var(--accent); font:500 10.5px var(--f-mono); letter-spacing:.14em; text-transform:uppercase; }
    .refs ul { margin:0; padding:0; list-style:none; display:grid; grid-template-columns:repeat(2,minmax(0,1fr)); gap:12px; }
    .refs li { margin:0; padding:12px 14px; border:1px solid var(--line); border-left:2px solid var(--line-strong); border-radius:var(--r); background:rgba(0,0,0,.16); color:var(--ink-2); font-size:12.5px; line-height:1.6; overflow-wrap:anywhere; }
    .refs li a { display:block; width:fit-content; margin-top:6px; font:500 11px var(--f-mono); }
    .refs p { margin:8px 0 0; color:var(--muted); font-size:12px; }
    @media (max-width:900px) { .refs ul { grid-template-columns:1fr; } }
    @media (max-width:640px) { .scorecard { padding:16px; } }
    /* Pages: one .page shows at a time. A hidden page keeps its width (height 0, not display:none) so its plots stay sized. */
    .page:not(.active) { height:0; overflow:hidden; visibility:hidden; }
    .load-failed { margin:16px 0; padding:14px 16px; border:1px solid rgba(255,138,128,.6); border-radius:10px; background:rgba(255,138,128,.08); color:var(--ink); line-height:1.5; }
    body.sim-unavailable .page:not(.active) { height:auto; overflow:visible; visibility:visible; }
    body.sim-unavailable :is(.page[data-page="simulator"], .page[data-page="scorecard"], .page-next, .topnav a[href="#simulator"], .topnav a[href="#scorecard"], .method-flow, .ms-next) { display:none; }
    body.sim-unavailable :is(.method-step, .method-panel)[hidden] { display:block !important; } /* Method shows every tab in the long scroll */
    .topnav a[aria-current="page"] { color:var(--ink); background:rgba(138,180,248,.16); }
    .nav-beat { margin-left:5px; padding:1px 6px; border:1px solid rgba(233,200,138,.55); border-radius:999px; color:var(--gold); font:600 10.5px/1.3 var(--f-mono); vertical-align:1px; }
    @media (max-width:640px) { .nav-beat { display:none; } }
    .page header { max-width:none; margin:0; padding:36px 0 4px; display:block; }
    /* Opening hero: the title beside a face-on galaxy turning at the default galaxy's real speeds (startHeroGalaxy). */
    .page header.hero { display:grid; grid-template-columns:minmax(0,1fr) minmax(0,min(44vw,540px)); align-items:center; gap:20px 56px; padding:20px 0 4px; }
    .hero .eyebrow { color:var(--accent); font:500 13px/1.4 var(--f-ui); letter-spacing:.01em; text-transform:none; }
    .hero h1 { max-width:15ch; margin:14px 0 18px; font-size:clamp(34px,4vw,54px); line-height:1.02; letter-spacing:-.024em; text-wrap:balance; }
    .hero .lead { max-width:50ch; font-size:16.5px; }
    /* The project in brief, laid out like a paper's structured abstract. */
    .abstract { display:grid; grid-template-columns:1fr 1fr; gap:0 28px; max-width:620px; margin:28px 0 0; }
    .abstract div { padding:12px 0 14px; border-top:1px solid var(--line-strong); }
    .abstract dt { margin-bottom:3px; color:var(--accent); font:600 12.5px var(--f-ui); }
    .abstract dd { margin:0; color:var(--ink-2); font-size:13px; line-height:1.55; }
    .abstract a { color:var(--accent); text-underline-offset:3px; white-space:nowrap; }
    .abstract a::after { content:" →"; }
    @media (max-width:560px) { .abstract { grid-template-columns:1fr; } }
    /* Tappable terms (8 Dec 2026): a word a beginner may not know opens a short plain definition, with a link to where
       the site explains it in full. One open at a time; Esc or a tap elsewhere closes it. */
    .term { position:relative; display:inline; }
    .term-btn { padding:0; border:0; background:none; color:inherit; font:inherit; cursor:help; text-decoration:underline dotted color-mix(in srgb,var(--accent) 75%,transparent); text-decoration-thickness:1.5px; text-underline-offset:3px; }
    .term-btn:hover, .term-btn[aria-expanded="true"] { color:var(--ink); text-decoration-style:solid; }
    .term-btn:focus-visible { outline:2px solid var(--accent); outline-offset:2px; border-radius:3px; }
    .term-def { position:absolute; z-index:40; top:calc(100% + 8px); left:var(--term-left,0px); width:min(300px,calc(100vw - 24px)); padding:11px 13px 12px; border:1px solid var(--line-strong); border-radius:12px; background:#111a2c; box-shadow:0 14px 34px rgba(0,0,0,.5); color:var(--ink-2); font:13px/1.55 var(--f-ui); text-align:left; white-space:normal; }
    .term-def[hidden] { display:none; }
    :has(> dd .term-btn[aria-expanded="true"]), :has(> .term-btn[aria-expanded="true"]) { position:relative; z-index:41; } /* lift the open term's card above its neighbours */
    .term-def a { display:inline-block; margin-top:4px; white-space:normal !important; }
    html:not(.calm):not(.lite) .term-def:not([hidden]) { animation:fade-in .18s ease both; }
    /* "Test yourself first": the before/after quiz's way in from the homepage. */
    .quiz-first { max-width:620px; margin:18px 0 0; }
    .quiz-first a { display:flex; align-items:center; gap:14px; padding:11px 10px 11px 14px; border:1px solid rgba(233,200,138,.35); border-radius:var(--r); background:linear-gradient(135deg,rgba(233,200,138,.08),rgba(138,180,248,.05)); color:var(--ink); text-decoration:none; transition:border-color .2s,background .2s; }
    .quiz-first a:hover, .quiz-first a:focus-visible { border-color:rgba(233,200,138,.7); outline:none; }
    .quiz-first-icon { display:grid; place-items:center; flex:none; width:30px; height:30px; border:1px solid rgba(233,200,138,.6); border-radius:50%; color:var(--gold); font:600 15px/1 var(--f-serif); }
    .quiz-first b { display:block; font:600 14px/1.35 var(--f-ui); }
    .quiz-first small { display:block; margin-top:2px; color:var(--ink-2); font-size:12.5px; line-height:1.45; }
    .quiz-first .next-arrow { margin-left:auto; flex:none; }
    .step-tag { display:block; color:var(--accent); font:500 12px/1.6 var(--f-ui); }
    .hero-galaxy { display:flex; flex-direction:column; align-items:center; gap:12px; margin:0; }
    .hero-galaxy canvas { display:block; width:100%; aspect-ratio:1; }
    .hero-switch { display:inline-flex; padding:3px; border:1px solid var(--line-strong); border-radius:999px; background:rgba(12,19,34,.72); }
    .hero-switch button { display:inline-flex; align-items:center; gap:8px; padding:7px 14px; border:0; border-radius:999px; background:none; color:var(--muted); font:500 13px var(--f-ui); cursor:pointer; transition:color .15s,background .15s; }
    .hero-switch button::before { content:""; width:8px; height:8px; border-radius:50%; background:currentColor; opacity:.45; }
    .hero-switch button:hover { color:var(--ink); }
    .hero-switch button[data-speeds="observed"][aria-pressed="true"] { color:#f4f7fb; background:rgba(244,247,251,.1); }
    .hero-switch button[data-speeds="visible"][aria-pressed="true"] { color:#5fd0e0; background:rgba(95,208,224,.13); }
    .hero-switch button[aria-pressed="true"]::before { opacity:1; }
    .hero-switch button:focus-visible { outline:2px solid var(--accent); outline-offset:2px; }
    .hero-galaxy figcaption { max-width:46ch; min-height:6.4em; color:var(--ink-2); font-size:13.5px; line-height:1.55; text-align:center; }
    .hero-galaxy figcaption small { display:block; margin-top:6px; color:var(--muted); font-size:11.5px; }
    @media (max-width:900px) { .page header.hero { grid-template-columns:1fr; } .hero-galaxy canvas { max-width:460px; } }
    .page > .section-head:first-child, .sim-head > .section-head { margin-top:20px; padding-top:8px; border-top:0; }
    .sim-head { display:grid; grid-template-columns:minmax(0,1fr) auto; align-items:end; gap:8px 40px; margin-bottom:14px; }
    .sim-head > .section-head { margin-bottom:0; }
    @media (max-width:900px) { .sim-head { grid-template-columns:1fr; } }
    .page-next { display:flex; justify-content:flex-end; margin-top:22px; }
    .next-link { display:inline-flex; align-items:center; gap:10px; padding:8px 8px 8px 18px; border:1px solid rgba(138,180,248,.45); border-radius:999px; background:linear-gradient(180deg,rgba(138,180,248,.13),rgba(138,180,248,.05)); box-shadow:inset 0 1px 0 rgba(255,255,255,.06); color:#e4ecff; font:500 13.5px/1.2 var(--f-ui); text-decoration:none; transition:background .15s,border-color .15s; }
    .next-link:hover, .next-link:focus-visible { background:linear-gradient(180deg,rgba(138,180,248,.24),rgba(138,180,248,.1)); border-color:rgba(160,195,255,.85); }
    /* The arrow sits in its own small disc and nudges the way it points on hover. */
    .next-arrow { display:inline-grid; place-items:center; width:26px; height:26px; border-radius:50%; background:rgba(138,180,248,.22); color:#f2f6ff; font-size:13px; transition:transform .3s cubic-bezier(.16,1,.3,1),background .15s; }
    .next-link:hover .next-arrow, .next-link:focus-visible .next-arrow { background:rgba(138,180,248,.4); transform:translateX(3px); }
    .next-link:hover .next-arrow.up, .next-link:focus-visible .next-arrow.up { transform:translateY(-3px); }
    /* End of The two ideas: the invitation to take the full guided tour, or to explore alone. */
    .tour-cta { display:grid; grid-template-columns:minmax(0,1fr) auto; align-items:center; gap:18px 36px; margin-top:34px; padding:24px 28px; border:1px solid rgba(138,180,248,.24); border-radius:var(--r-lg); background:radial-gradient(90% 160% at 100% 0%,rgba(110,150,240,.16),transparent 60%),var(--panel); box-shadow:var(--shadow); }
    .tour-cta-eyebrow { color:var(--accent); font:600 11px/1 var(--f-ui); letter-spacing:.12em; text-transform:uppercase; }
    .tour-cta-text p { max-width:46ch; margin:8px 0 0; color:var(--ink); font:400 18px/1.45 var(--f-serif); }
    .tour-cta-actions { display:flex; flex-wrap:wrap; align-items:center; gap:14px 18px; }
    .tour-go { position:relative; display:inline-flex; align-items:center; gap:13px; overflow:hidden; padding:10px 18px 10px 10px; border:1px solid rgba(170,200,255,.6); border-radius:14px; background:linear-gradient(135deg,#3561b0,#1d3566 70%); box-shadow:inset 0 1px 0 rgba(255,255,255,.14),0 10px 30px rgba(70,120,235,.32); color:#f4f7ff; text-align:left; cursor:pointer; transition:transform .3s cubic-bezier(.16,1,.3,1),box-shadow .3s,border-color .15s; }
    .tour-go:hover, .tour-go:focus-visible { border-color:#cfe0ff; background:linear-gradient(135deg,#3d6cc2,#213c72 70%); box-shadow:inset 0 1px 0 rgba(255,255,255,.18),0 14px 38px rgba(80,135,245,.45); }
    .tour-go-icon { display:grid; place-items:center; flex:none; width:42px; height:42px; border-radius:11px; background:rgba(255,255,255,.1); box-shadow:inset 0 0 0 1px rgba(255,255,255,.12); }
    .tour-go-icon svg { width:30px; height:30px; overflow:visible; }
    .tour-go-icon ellipse { fill:none; stroke:rgba(220,232,255,.55); stroke-width:1.4; }
    .tour-go-core { fill:#ffe6a8; filter:drop-shadow(0 0 3px rgba(255,214,140,.9)); }
    .tour-go-orbit circle { fill:#bfe0ff; filter:drop-shadow(0 0 3px rgba(150,200,255,.9)); }
    .tour-go-text b { display:block; font:600 15px/1.25 var(--f-ui); }
    .tour-go-text small { display:block; margin-top:3px; color:#c2d3f2; font-size:12px; }
    .tour-go-arrow { margin-left:4px; font-size:17px; transition:transform .3s cubic-bezier(.16,1,.3,1); }
    .tour-go:hover .tour-go-arrow, .tour-go:focus-visible .tour-go-arrow { transform:translateX(4px); }
    @media (max-width:760px) { .tour-cta { grid-template-columns:1fr; padding:20px 18px; } .tour-go { width:100%; } }
    .puzzle-cta span { color:var(--ink-2); font-size:13.5px; }
    .answers { display:grid; grid-template-columns:1fr 1fr; gap:10px; margin-top:8px; }
    .answer { padding:10px 12px; border:1px solid var(--line); border-left-width:3px; border-radius:var(--r); background:rgba(0,0,0,.22); }
    .answer b { display:block; margin-bottom:2px; font:600 14px var(--f-ui); }
    .answer span { color:var(--ink-2); font-size:13px; line-height:1.5; }
    .answer.dm { border-left-color:#b39ae8; } .answer.dm b { color:#c9b8f0; }
    .answer.mond { border-left-color:var(--c-mond); } .answer.mond b { color:var(--c-mond-ink); }
    @media (max-width:560px) { .answers { grid-template-columns:1fr; } }
    .score-notes-title + .score-notes { display:grid; grid-template-columns:repeat(3,1fr); gap:12px; padding:0; list-style:none; }
    /* Six cards: 3 + 3 on wide screens, 2 + 2 + 2 on tablets, one column on phones, so no row is left half empty. */
    @media (max-width:1000px) { .score-notes-title + .score-notes { grid-template-columns:repeat(2,1fr); } }
    @media (max-width:640px) { .score-notes-title + .score-notes { grid-template-columns:1fr; } }
    .score-notes-title + .score-notes li { max-width:none; margin:0; padding:12px 14px; border:1px solid var(--line); border-radius:var(--r); background:rgba(0,0,0,.22); font-size:12.5px; line-height:1.55; }
    .score-notes-title + .score-notes b { display:block; margin-bottom:4px; font:600 13.5px var(--f-serif); }
    .evidence-grid.two { grid-template-columns:1fr 1fr; margin-bottom:6px; }
    @media (max-width:700px) { .evidence-grid.two { grid-template-columns:1fr; } }
    .learn .evidence-card p { margin:0; } .learn .evidence-card p + p { margin-top:8px; }
    /* Small labels and minor headings: sentence case in the UI font, not tracked-out monospace capitals (visual only). */
    :is(.eyebrow, .stat-label, .model-bar .model-label, .source-text small, .galaxy-type-kicker, .stability-title, .view-panel-title, .view-panel .view-label, .view-panel .view-head, .tutorial-eyebrow, .gp-stats dt, .panel-heading .fig) { font-family:var(--f-ui) !important; font-size:12px; font-weight:500; letter-spacing:.005em; text-transform:none; }
    :is(.sandbox-group h3, .settings-panel h2, .score-notes-title, .refs h3, .key summary) { font-family:var(--f-ui) !important; font-size:13.5px; font-weight:600; letter-spacing:0; text-transform:none; }
    .maths, .fold { margin:0 0 12px; border:1px solid var(--line); border-radius:var(--r); background:rgba(0,0,0,.16); }
    .maths summary, .fold summary { padding:9px 12px; color:var(--accent); font:500 12.5px var(--f-ui); cursor:pointer; }
    :is(.maths,.fold)[open] { padding:0 12px 2px; } :is(.maths,.fold)[open] summary { padding:9px 0; }
    /* The two ideas: a side-by-side table first, then one card per idea with its picture before its words. */
    .learn { align-items:start; }
    .learn article.compare { grid-column:1/-1; padding-bottom:16px; }
    .sr-only { position:absolute; width:1px; height:1px; overflow:hidden; clip:rect(0 0 0 0); white-space:nowrap; }
    .compare-table { width:100%; border-collapse:collapse; font-size:13.5px; line-height:1.5; }
    .compare-table th, .compare-table td { padding:10px 14px; border-bottom:1px solid var(--line); text-align:left; vertical-align:top; }
    .compare-table tbody tr:last-child :is(th,td) { border-bottom:0; }
    .compare-table thead th { padding-top:0; font:600 15px var(--f-serif); }
    .compare-table thead th.nfw { color:var(--c-dm-ink); box-shadow:inset 0 -2px var(--c-dm); } .compare-table thead th.mond { color:var(--c-mond-ink); box-shadow:inset 0 -2px var(--c-mond); }
    .compare-table tbody th { width:22%; padding-left:0; color:var(--muted); font:500 12.5px var(--f-ui); }
    .compare-table td { width:39%; color:var(--ink-2); }
    .compare-table td b { color:var(--ink); font:600 15px var(--f-mono); }
    .learn p.weakness { padding:10px 12px; border-left:3px solid rgba(179,154,232,.5); border-radius:0 var(--r) var(--r) 0; background:rgba(179,154,232,.06); }
    .learn .boost { display:grid; grid-template-columns:minmax(0,1fr) auto; gap:4px 20px; align-items:start; }
    .learn .boost .mini-table { margin-top:2px; }
    @media (max-width:640px) { .learn .boost { grid-template-columns:1fr; } .compare-table { min-width:520px; } }
    .learn article.a0-card { grid-column:1/-1; padding-bottom:16px; }
    .a0-layout { display:grid; grid-template-columns:minmax(0,1fr) minmax(0,520px); gap:4px 28px; align-items:start; }
    .a0-card .a0-graph { margin-top:0; } .a0-card .a0-facts { grid-template-columns:1fr; }
    @media (max-width:900px) { .a0-layout { grid-template-columns:1fr; } }
    .eq-key, .learn p.eq-key { margin:0 0 10px; padding:7px 10px; border-radius:var(--r); background:rgba(255,255,255,.035); color:var(--muted); font-size:12.5px; line-height:1.65; }
    .eq-key b { color:var(--ink-2); font-weight:600; }
    .ev-open { margin-top:16px; } .learn .ev-open-title { margin:0 0 10px; font:600 15px var(--f-serif); color:var(--ink); }
    .a0-graph { margin:8px 0 14px; padding:12px 14px 10px; border:1px solid var(--line); border-radius:var(--r); background:rgba(0,0,0,.22); color:var(--muted); }
    .a0-graph svg { display:block; width:100%; max-width:520px; height:auto; margin:auto; font:11px var(--f-ui); touch-action:pan-y; cursor:crosshair; }
    .a0-graph svg text { fill:currentColor; }
    .a0-graph svg .a0-newton { fill:#8ab4f8; } .a0-graph svg .a0-mark-text { fill:#ffe2c2; font-weight:600; }
    .a0-controls { display:flex; flex-wrap:wrap; align-items:center; gap:8px 14px; max-width:520px; margin:6px auto 0; }
    .a0-controls input[type=range] { flex:1; min-width:0; accent-color:var(--c-mond); }
    .a0-value { min-width:11.5em; color:var(--ink); font-size:12.5px; font-variant-numeric:tabular-nums; white-space:nowrap; }
    .a0-snap { padding:4px 10px; border:1px solid rgba(242,200,121,.5); border-radius:var(--r); background:rgba(242,200,121,.08); color:var(--c-mond-ink); font:12px var(--f-ui); white-space:nowrap; cursor:pointer; }
    .a0-snap:hover { background:rgba(242,200,121,.18); }
    .learn .a0-readout { max-width:520px; margin:8px auto 0; color:var(--ink); font-size:13.5px; line-height:1.5; }
    .learn .a0-readout b { color:var(--c-mond-ink); }
    .a0-graph figcaption { max-width:520px; margin:8px auto 0; font-size:11.5px; line-height:1.5; }
    .a0-facts { display:grid; grid-template-columns:repeat(auto-fit,minmax(220px,1fr)); gap:10px; }
    .a0-facts > p:last-child:nth-child(odd) { grid-column:1/-1; }
    .learn .a0-facts p { margin:0; padding:10px 12px; border-left:3px solid rgba(242,200,121,.5); border-radius:0 var(--r) var(--r) 0; background:rgba(242,200,121,.06); font-size:13.5px; }
    /* ---------- Pull-outs: one shared opening motion ----------
       Everything that opens from a control (the ? boxes and tips, the halo cards' notes, the View panel, Settings, the
       galaxy menu and the fold-out sections) grows out of the control that opened it: it fades in while easing from a
       little smaller and tucked towards that control, a soft sheen crosses it, and its contents follow a beat later, one
       after another. Closing is quicker and simpler. Only opacity, transform and clip-path move (layout never changes
       mid-animation), so it stays smooth while the 3D view is drawing. A visual choice only. */
    :root { --pop-ease:cubic-bezier(.16,1,.3,1); --pop-in:.5s; --pop-fade:.28s; --pop-out:.18s; }
    @keyframes pop-sheen { from { transform:translateX(-110%); } to { transform:translateX(110%); } }
    /* ? boxes */
    .ml-explainer { overflow:clip; transform-origin:top right; opacity:0; visibility:hidden; transform:translateY(-8px) scale(.95); pointer-events:none;
      transition:opacity var(--pop-out) ease, transform var(--pop-out) ease, visibility 0s linear var(--pop-out); }
    .ml-explainer.open { opacity:1; visibility:visible; transform:none; pointer-events:auto; box-shadow:0 18px 44px rgba(0,0,0,.6), 0 0 0 1px rgba(138,180,248,.08);
      transition:opacity var(--pop-fade) ease, transform var(--pop-in) var(--pop-ease), visibility 0s; }
    .ml-explainer::before, .settings-panel::before { content:""; position:absolute; inset:0; z-index:1; pointer-events:none; transform:translateX(-110%);
      background:linear-gradient(105deg,transparent 30%,rgba(190,215,255,.09) 50%,transparent 70%); }
    .ml-explainer.open::before { animation:pop-sheen .9s ease-out .08s both; }
    .ml-explainer > *, .settings-panel > * { opacity:0; transform:translateY(6px); transition:opacity .1s, transform .1s; }
    .ml-explainer.open > *, .settings-panel > * { opacity:1; transform:none; transition:opacity .35s ease, transform .55s var(--pop-ease); }
    .ml-explainer.open > :nth-child(2), .settings-panel > :nth-child(2) { transition-delay:.05s; }
    .ml-explainer.open > :nth-child(3), .settings-panel > :nth-child(3) { transition-delay:.09s; }
    .ml-explainer.open > :nth-child(4), .settings-panel > :nth-child(4) { transition-delay:.13s; }
    .ml-explainer.open > :nth-child(5), .settings-panel > :nth-child(5) { transition-delay:.17s; }
    .ml-explainer.open > :nth-child(n+6), .settings-panel > :nth-child(n+6) { transition-delay:.21s; }
    /* Small ? tips */
    .stat-q::after { opacity:0; visibility:hidden; transform-origin:10px 100%; transform:translateY(5px) scale(.94);
      transition:opacity .12s ease, transform .12s ease, visibility 0s linear .12s; }
    @media not ((hover:none) and (pointer:coarse)) { /* a touch screen opens tips by tap only (.open) */
      .stat-q:hover::after, .stat-q:focus-visible::after { opacity:1; visibility:visible; transform:none;
        transition:opacity var(--pop-fade) ease .35s, transform var(--pop-in) var(--pop-ease) .35s, visibility 0s .35s; }
    }
    .stat-q.open::after { opacity:1; visibility:visible; transform:none; transition:opacity var(--pop-fade) ease, transform var(--pop-in) var(--pop-ease), visibility 0s; }
    /* Settings and the galaxy menu use [hidden]: they animate in from their first frame (@starting-style), and out while
       display waits for them (allow-discrete). Browsers without these simply show and hide them. */
    .settings-panel { overflow:clip; transform-origin:top right; }
    .galaxy-menu-list { transform-origin:top left; }
    .settings-panel, .galaxy-menu-list { opacity:1; transform:none; transition:opacity var(--pop-fade) ease, transform var(--pop-in) var(--pop-ease), display var(--pop-in) allow-discrete; }
    .settings-panel:not([hidden])::before { animation:pop-sheen .9s ease-out .08s both; }
    .settings-panel[hidden], .galaxy-menu-list[hidden] { display:none; pointer-events:none; opacity:0; transform:translateY(-6px) scale(.97); transition-duration:var(--pop-out); }
    .galaxy-menu-list li { transition:opacity .3s ease, transform .5s var(--pop-ease); }
    .galaxy-menu-list li:nth-child(2) { transition-delay:.03s; } .galaxy-menu-list li:nth-child(3) { transition-delay:.06s; }
    .galaxy-menu-list li:nth-child(4) { transition-delay:.09s; } .galaxy-menu-list li:nth-child(5) { transition-delay:.12s; }
    .galaxy-menu-list li:nth-child(n+6) { transition-delay:.15s; }
    @starting-style {
      .settings-panel:not([hidden]), .galaxy-menu-list:not([hidden]) { opacity:0; transform:translateY(-8px) scale(.95); }
      .settings-panel:not([hidden]) > *, .galaxy-menu-list:not([hidden]) li { opacity:0; transform:translateY(6px); }
    }
    /* Halo cards: the note pulls out of the bottom of the card like a drawer, over whatever is below it, so the page
       never reflows. The card and drawer join into one box while it is open. */
    .halo-metric { position:relative; transition:border-color .3s ease, background-color .3s ease, border-radius .2s ease; }
    .halo-metric.expanded, .halo-metric.hovered { z-index:45; /* above the sticky rotation-curve panel (z 40) stacked below on narrow screens */ border-color:rgba(179,154,232,.42); background-color:#0e1424; border-bottom-left-radius:0; border-bottom-right-radius:0; }
    .panel:has(.halo-metric.expanded, .halo-metric.hovered) { overflow:visible; } /* the drawer may reach past the panel's edge */
    .halo-metric dd { position:absolute; top:100%; left:-1px; right:-1px; margin:0; padding:1px 10px 11px; border:1px solid rgba(179,154,232,.42); border-top:0;
      border-radius:0 0 6px 6px; background:#0e1424; box-shadow:0 22px 36px rgba(0,0,0,.5); color:var(--muted); font-size:11px; line-height:1.45;
      clip-path:inset(0 -40px 100% -40px); opacity:0; visibility:hidden; transform:translateY(-6px);
      transition:clip-path var(--pop-out) ease, opacity var(--pop-out) ease, transform var(--pop-out) ease, visibility 0s linear var(--pop-out); }
    .halo-metric.expanded dd, .halo-metric.hovered dd { clip-path:inset(0 -40px -60px -40px); opacity:1; visibility:visible; transform:none;
      transition:clip-path var(--pop-in) var(--pop-ease), opacity .2s ease, transform var(--pop-in) var(--pop-ease), visibility 0s; }
    .halo-metric dd > span > span { display:block; padding-top:5px; opacity:0; transform:translateY(-5px); transition:opacity .1s, transform .1s; }
    .halo-metric.expanded dd > span > span, .halo-metric.hovered dd > span > span { opacity:1; transform:none; transition:opacity .35s ease .1s, transform .55s var(--pop-ease) .06s; }
    /* View panel: it keeps its open size and, collapsed, is clipped down to the "View" pill in its corner, so opening
       grows the pill into the panel (pill size measured by fitViewPill). Its rows then slide in one after another. */
    .view-panel { clip-path:inset(0 round 12px); transition:clip-path .55s var(--pop-ease); }
    .view-panel.collapsed { pointer-events:none; clip-path:inset(0 0 calc(100% - var(--pill-h,32px)) calc(100% - var(--pill-w,84px)) round 999px);
      transition:clip-path .34s cubic-bezier(.5,0,.25,1) .06s; }
    .view-panel.collapsed .view-head { pointer-events:auto; }
    .view-panel::after { content:""; position:absolute; top:-1px; right:-1px; width:var(--pill-w,84px); height:var(--pill-h,32px); border:1px solid rgba(255,255,255,.16);
      border-radius:999px; pointer-events:none; opacity:0; transition:opacity .2s ease; }
    .view-panel.collapsed::after { opacity:1; transition:opacity .2s ease .25s; }
    .view-panel > :not(.view-head) { transform-origin:top right; transition:opacity .3s ease, transform .55s var(--pop-ease), visibility 0s; }
    .view-panel.collapsed > :not(.view-head) { opacity:0; visibility:hidden; transform:translateY(-8px) scale(.97);
      transition:opacity .12s ease, transform .2s ease, visibility 0s linear .4s; }
    .view-panel:not(.collapsed) > :nth-child(3) { transition-delay:.04s; } .view-panel:not(.collapsed) > :nth-child(4) { transition-delay:.08s; }
    .view-panel:not(.collapsed) > :nth-child(5) { transition-delay:.12s; } .view-panel:not(.collapsed) > :nth-child(6) { transition-delay:.16s; }
    .view-panel:not(.collapsed) > :nth-child(n+7) { transition-delay:.2s; }
    .view-panel .chev { transition:transform .45s var(--pop-ease); }
    /* Fold-out sections (<details>): the height eases open where the browser supports animating to auto. */
    details { interpolate-size:allow-keywords; }
    details::details-content { height:0; overflow:clip; opacity:0; transition:height .5s var(--pop-ease), opacity .3s ease, content-visibility .5s allow-discrete; }
    details[open]::details-content { height:auto; opacity:1; }
    /* Lite visuals already make every transition instant (html.lite); the contents should not then arrive one by one. */
    html.lite:not(.lite-auto) :is(.ml-explainer > *, .settings-panel > *, .galaxy-menu-list li, .halo-metric dd > span > span, .view-panel > :not(.view-head)) { transition-delay:0s !important; }
    html.calm .ml-explainer, html.calm .ml-explainer > *, html.calm .stat-q::after, html.calm .settings-panel, html.calm .settings-panel > *, html.calm .galaxy-menu-list, html.calm .galaxy-menu-list li, html.calm .halo-metric dd, html.calm .halo-metric dd > span > span, html.calm .view-panel > :not(.view-head) { transform:none !important; transition-property:opacity, visibility, display !important; transition-delay:0s !important; }
    html.calm .view-panel, html.calm .view-panel.collapsed, html.calm .halo-metric dd, html.calm details::details-content { transition:none !important; }
    html.calm .ml-explainer::before, html.calm .settings-panel::before { display:none; }
    /* ---------- Section titles line up with the content ----------
       The section number sits above its title, so every title starts at the same left edge as the cards under it. */
    .section-head { grid-template-columns:minmax(0,1fr); }
    .section-head .kicker { grid-row:auto; display:flex; align-items:center; gap:10px; margin-bottom:5px; font-size:11.5px; }
    .section-head .kicker::after { content:""; width:40px; height:1px; background:linear-gradient(90deg,var(--accent),transparent); }
    .section-head p { grid-column:1; }
    /* ---------- Motion (visual only) ----------
       Page changes cross-fade with a slide and blur (View Transitions, where the browser has them), the menu's
       highlight glides to the new entry, content rises into view as it scrolls in, the homepage title and galaxy
       arrive on load, and the homepage figure draws itself. Reduce motion and lite visuals turn all of it off. */
    .topnav { position:relative; }
    .topnav a { position:relative; z-index:1; }
    .nav-ink { position:absolute; left:0; top:0; width:0; height:0; border-radius:7px; background:rgba(138,180,248,.16); box-shadow:inset 0 0 0 1px rgba(138,180,248,.24),0 4px 18px rgba(110,150,240,.18); pointer-events:none; opacity:0; view-transition-name:nav-ink; transition:transform .55s cubic-bezier(.16,1,.3,1),width .55s cubic-bezier(.16,1,.3,1),height .3s,opacity .3s; }
    .topnav.has-ink .nav-ink { opacity:1; }
    .topnav.has-ink a[aria-current="page"] { background:none; }
    html:is(.calm,.lite) .nav-ink { transition:none; }
    .topbar { view-transition-name:topbar; }
    ::view-transition-group(topbar) { animation:none; }
    ::view-transition-old(topbar) { display:none; } ::view-transition-new(topbar) { animation:none; }
    ::view-transition-group(nav-ink) { animation-duration:.55s; animation-timing-function:cubic-bezier(.16,1,.3,1); }
    ::view-transition-old(root) { animation:page-out .3s cubic-bezier(.4,0,1,1) both; }
    ::view-transition-new(root) { animation:page-in .7s cubic-bezier(.16,1,.3,1) .06s both; }
    @keyframes page-out { to { opacity:0; transform:translateX(calc(var(--nav-dir,1) * -48px)) scale(.985); filter:blur(8px); } }
    @keyframes page-in { from { opacity:0; transform:translateX(calc(var(--nav-dir,1) * 72px)) scale(.99); filter:blur(12px); } }
    /* A faint starfield behind the whole site, drifting very slowly (two layers for depth). */
    body::before, body::after { content:""; position:fixed; inset:-20%; z-index:-1; pointer-events:none;
      background-image:radial-gradient(1px 1px at 12% 18%,rgba(255,255,255,.55),transparent),radial-gradient(1px 1px at 33% 72%,rgba(200,215,255,.45),transparent),radial-gradient(1.4px 1.4px at 61% 41%,rgba(255,255,255,.5),transparent),radial-gradient(1px 1px at 84% 12%,rgba(255,236,210,.45),transparent),radial-gradient(1px 1px at 72% 86%,rgba(255,255,255,.4),transparent),radial-gradient(1.2px 1.2px at 47% 9%,rgba(190,210,255,.5),transparent),radial-gradient(1px 1px at 6% 63%,rgba(255,255,255,.35),transparent),radial-gradient(1px 1px at 93% 55%,rgba(255,255,255,.4),transparent);
      background-size:540px 540px; opacity:.55; }
    body::after { background-size:310px 310px; opacity:.28; transform:rotate(17deg); }
    html:not(.calm):not(.lite) body::before { animation:star-drift 220s linear infinite; }
    html:not(.calm):not(.lite) body::after { animation:star-drift-near 140s linear infinite, star-twinkle 7s ease-in-out infinite alternate; }
    @keyframes star-drift { to { transform:translate3d(-540px,-180px,0); } }
    @keyframes star-drift-near { from { transform:rotate(17deg) translate3d(0,0,0); } to { transform:rotate(17deg) translate3d(-620px,-310px,0); } }
    @keyframes star-twinkle { from { opacity:.16; } to { opacity:.34; } }
    /* Homepage title: "missing mass" in a soft blue-to-gold gradient; on load the words rise in one after another. */
    .hero h1 .w { display:inline-block; }
    .hero h1 .hl { background:linear-gradient(100deg,#a9c4ff 5%,#d4c6ff 50%,#f0cf91 95%); background-size:200% 100%; -webkit-background-clip:text; background-clip:text; color:transparent; }
    html:not(.calm):not(.lite) .hero h1 .w { animation:word-in 1.05s cubic-bezier(.16,1,.3,1) both; animation-delay:calc(.12s + var(--i,0) * .075s); }
    html:not(.calm):not(.lite) .hero h1 .hl { animation:word-in 1.05s cubic-bezier(.16,1,.3,1) calc(.12s + var(--i,0) * .075s) both, hl-shift 9s ease-in-out 1.4s infinite alternate; }
    html:not(.calm):not(.lite) .quiz-first { animation:rise .9s 1.07s cubic-bezier(.16,1,.3,1) both; }
    html:not(.calm):not(.lite) :is(.hero .eyebrow,.hero .lead,.abstract > div,.hero-switch,.hero-galaxy figcaption) { animation:rise .9s cubic-bezier(.16,1,.3,1) both; }
    html:not(.calm):not(.lite) .hero .eyebrow { animation-delay:.02s; }
    html:not(.calm):not(.lite) .hero .lead { animation-delay:.6s; }
    html:not(.calm):not(.lite) .abstract > div:nth-child(1) { animation-delay:.75s; } html:not(.calm):not(.lite) .abstract > div:nth-child(2) { animation-delay:.83s; }
    html:not(.calm):not(.lite) .abstract > div:nth-child(3) { animation-delay:.91s; } html:not(.calm):not(.lite) .abstract > div:nth-child(4) { animation-delay:.99s; }
    html:not(.calm):not(.lite) .hero-galaxy canvas { animation:galaxy-in 1.8s cubic-bezier(.16,1,.3,1) .15s both; }
    html:not(.calm):not(.lite) .hero-switch { animation-delay:1s; } html:not(.calm):not(.lite) .hero-galaxy figcaption { animation-delay:1.15s; }
    @keyframes word-in { from { opacity:0; transform:translateY(.5em) rotate(2deg); filter:blur(10px); } }
    @keyframes hl-shift { to { background-position:100% 0; } }
    @keyframes rise { from { opacity:0; transform:translateY(16px); filter:blur(6px); } }
    @keyframes galaxy-in { from { opacity:0; transform:scale(.86) rotate(-14deg); filter:blur(14px) brightness(1.8); } }
    /* Scroll reveal: marked by revealOnScroll(); the class is removed once the element has arrived. */
    html:not(.calm):not(.lite) .reveal { opacity:0; transform:translateY(22px) scale(.985); filter:blur(5px); transition:opacity .6s ease,transform .8s cubic-bezier(.16,1,.3,1),filter .6s ease; transition-delay:calc(var(--i,0) * 60ms); }
    html:not(.calm):not(.lite) .reveal.in { opacity:1; transform:none; filter:none; }
    /* The homepage figure draws itself in the order of the story: the prediction line sweeps across (stage s-pred),
       then the measured points pop in left to right and the gap fills in (stage s-obs). */
    html:not(.calm):not(.lite) .puzzle-fig:not(.s-pred) :is(.pf-pred,.pf-l-pred), html:not(.calm):not(.lite) .puzzle-fig:not(.s-obs) :is(.pf-pt,.pf-gap,.pf-l-obs,.pf-l-gap) { opacity:0; }
    html:not(.calm):not(.lite) .puzzle-fig.s-pred .pf-pred { animation:draw-x .95s cubic-bezier(.65,0,.35,1) both; }
    html:not(.calm):not(.lite) .puzzle-fig.s-pred .pf-l-pred { animation:fade-in .5s ease .6s both; }
    html:not(.calm):not(.lite) .puzzle-fig.s-obs .pf-pt { transform-box:fill-box; transform-origin:center; animation:pt-in .45s cubic-bezier(.34,1.56,.64,1) both; animation-delay:calc(var(--i,0) * 14ms); }
    html:not(.calm):not(.lite) .puzzle-fig.s-obs .pf-l-obs { animation:fade-in .5s ease .5s both; }
    html:not(.calm):not(.lite) .puzzle-fig.s-obs .pf-gap { animation:fade-in .8s ease .65s both; }
    html:not(.calm):not(.lite) .puzzle-fig.s-obs .pf-l-gap { animation:fade-in .5s ease .9s both; }
    /* Hypotheses step (stage s-ideas): the neutral gap and its label give way to the violet-to-gold gap and the two answers. */
    .puzzle-fig:not(.s-ideas) :is(.pf-gap-ideas,.pf-l-ideas), .puzzle-fig.s-ideas :is(.pf-gap,.pf-l-gap) { opacity:0; }
    html:not(.calm):not(.lite) .puzzle-fig.s-obs :is(.pf-gap,.pf-l-gap,.pf-gap-ideas,.pf-l-ideas) { transition:opacity .9s ease; }
    /* While the figure sits beside the steps, the step being read is lit and the others dim, so it is clear which step
       the figure is showing; the rail between the numbers fills as the reader moves down. */
    html:not(.calm):not(.lite) .puzzle.tracking .puzzle-steps > li { transition:opacity .5s ease; }
    @media (min-width:901px) { html:not(.calm):not(.lite) .puzzle.tracking .puzzle-steps > li:not(.is-current) { opacity:.5; } }
    .puzzle.tracking .puzzle-steps > li::before { transition:background .4s, color .4s, border-color .4s, box-shadow .4s; }
    .puzzle.tracking .puzzle-steps > li.is-read::before { border-color:var(--accent); }
    .puzzle.tracking .puzzle-steps > li.is-current::before { border-color:var(--accent); background:var(--accent); color:#06131f; box-shadow:0 0 0 4px rgba(138,180,248,.16); }
    .puzzle.tracking .puzzle-steps > li.is-read::after { background:linear-gradient(var(--accent),rgba(138,180,248,.35)); }
    @keyframes pt-in { from { opacity:0; transform:translateY(-10px) scale(.2); } }
    @keyframes draw-x { from { clip-path:inset(0 100% 0 0); } to { clip-path:inset(0 0 0 0); } }
    @keyframes fade-in { from { opacity:0; } }
    /* Cards: a soft light follows the pointer, and small cards lift a little on hover. */
    .glow { position:relative; }
    .glow::after { content:""; position:absolute; inset:0; border-radius:inherit; pointer-events:none; background:radial-gradient(380px circle at var(--mx,50%) var(--my,50%),rgba(138,180,248,.12),transparent 48%); opacity:0; transition:opacity .35s; }
    .glow:hover::after { opacity:1; }
    :is(.evidence-card,.answer,.limits-grid > li,.score-notes > li,.method-flow :is(a,button)) { transition:transform .35s cubic-bezier(.16,1,.3,1),border-color .3s,box-shadow .35s; }
    :is(.evidence-card,.answer,.limits-grid > li,.score-notes > li,.method-flow :is(a,button)):hover { border-color:var(--line-strong); box-shadow:0 14px 34px rgba(0,0,0,.32); }
    html:not(.calm):not(.lite) :is(.evidence-card,.answer,.limits-grid > li,.score-notes > li,.method-flow :is(a,button)):hover { transform:translateY(-3px); }
    html:is(.calm,.lite) .glow::after { display:none; }
    .next-link { transition:background .15s,border-color .15s,transform .3s cubic-bezier(.16,1,.3,1),box-shadow .3s; }
    html:not(.calm):not(.lite) .next-link:hover { transform:translateY(-2px); box-shadow:0 10px 26px rgba(110,150,240,.22); }
    /* The tour button's icon is a tiny galaxy: a star circles its centre, and a light sweeps across on hover (visual only). */
    html:not(.calm):not(.lite) .tour-go:hover { transform:translateY(-2px); }
    html:not(.calm):not(.lite) .tour-go-orbit { transform:rotate(-24deg) scaleY(.5); transform-origin:16px 16px; }
    html:not(.calm):not(.lite) .tour-go-orbit circle { transform-origin:16px 16px; animation:tour-go-orbit 6s linear infinite; }
    @keyframes tour-go-orbit { to { transform:rotate(360deg); } }
    html:not(.calm):not(.lite) .tour-go::after { content:''; position:absolute; inset:0; background:linear-gradient(100deg,transparent 30%,rgba(255,255,255,.16) 50%,transparent 70%); transform:translateX(-110%); pointer-events:none; }
    html:not(.calm):not(.lite) .tour-go:hover::after { transform:translateX(110%); transition:transform .9s ease; }
    /* Tutorial cards: the new card's words slide in from the direction of travel with a short blur. */
    @keyframes tutorial-in { from { opacity:0; transform:translateX(calc(var(--dir,1) * 28px)); filter:blur(6px); } }
    html:not(.calm):not(.lite) .tutorial-card.leave :is(.tutorial-content,.tutorial-feedback) { filter:blur(4px); }
    .tutorial-progress-fill { box-shadow:0 0 10px rgba(138,180,248,.55); }
    /* ---------- Test your knowledge (quiz page) ----------
       One card that holds three views: the intro, a question, the results. Colours: green right, red wrong. */
    .quiz { position:relative; max-width:860px; margin:6px auto 0; padding:32px 36px 30px; border:1px solid rgba(138,180,248,.22); border-radius:var(--r-lg); background:radial-gradient(110% 90% at 100% 0%,rgba(110,150,240,.15),transparent 55%),radial-gradient(80% 70% at 0% 100%,rgba(233,200,138,.07),transparent 60%),var(--panel); box-shadow:var(--shadow); overflow:hidden; }
    .quiz::before { content:''; position:absolute; inset:0; background-image:radial-gradient(1px 1px at 12% 22%,rgba(255,255,255,.5),transparent),radial-gradient(1px 1px at 78% 14%,rgba(255,255,255,.35),transparent),radial-gradient(1.5px 1.5px at 64% 86%,rgba(255,255,255,.3),transparent),radial-gradient(1px 1px at 34% 72%,rgba(255,255,255,.25),transparent),radial-gradient(1px 1px at 92% 58%,rgba(255,255,255,.4),transparent),radial-gradient(1px 1px at 52% 8%,rgba(255,255,255,.3),transparent); pointer-events:none; }
    .quiz > * { position:relative; }
    .quiz [hidden] { display:none !important; }
    .quiz-eyebrow { margin:0; color:var(--accent); font:600 11px/1 var(--f-ui); letter-spacing:.12em; text-transform:uppercase; }
    .quiz-intro { display:grid; grid-template-columns:auto minmax(0,1fr); gap:22px 38px; align-items:center; }
    .quiz-intro h3 { margin:10px 0 8px; font:600 26px/1.2 var(--f-serif); color:var(--ink); letter-spacing:-.01em; }
    .quiz-intro p:not(.quiz-eyebrow) { margin:0; color:var(--ink-2); font-size:14.5px; line-height:1.6; max-width:56ch; }
    /* The emblem: two stars on circular orbits at the same speed (the outer lap takes 64/36 as long), the flat
       rotation curve in miniature, inside a faint violet halo. Visual only. */
    .quiz-emblem { display:block; width:168px; height:168px; }
    .qe-halo { fill:rgba(167,139,250,.07); stroke:rgba(167,139,250,.18); }
    .qe-ring { fill:none; stroke:rgba(138,180,248,.28); stroke-dasharray:2 5; }
    .qe-core { fill:url(#quizCoreGlow); }
    .qe-orbit { transform-origin:84px 84px; animation:quiz-orbit 6s linear infinite; }
    .qe-orbit.outer { animation-duration:10.67s; }
    .qe-orbit circle { fill:#f4f7fb; filter:drop-shadow(0 0 4px rgba(138,180,248,.95)); }
    .qe-orbit.outer circle { fill:var(--gold); filter:drop-shadow(0 0 5px rgba(233,200,138,.95)); }
    @keyframes quiz-orbit { to { transform:rotate(360deg); } }
    html.calm .qe-orbit, html.lite .qe-orbit { animation:none; }
    .quiz-chips { display:flex; flex-wrap:wrap; gap:8px; margin:16px 0 20px; padding:0; list-style:none; }
    .quiz-chips li { padding:4px 11px; border:1px solid var(--line-strong); border-radius:999px; background:rgba(255,255,255,.02); color:var(--ink-2); font:500 12px/1.4 var(--f-ui); }
    .quiz-btn { display:inline-flex; align-items:center; gap:10px; min-height:44px; padding:0 8px 0 20px; border:1px solid rgba(170,200,255,.6); border-radius:999px; background:linear-gradient(135deg,#3561b0,#1d3566 75%); box-shadow:inset 0 1px 0 rgba(255,255,255,.14),0 6px 18px rgba(70,120,235,.28); color:#f4f7ff; font:600 14px/1 var(--f-ui); cursor:pointer; transition:transform .25s cubic-bezier(.16,1,.3,1),box-shadow .25s,border-color .2s; }
    .quiz-btn .next-arrow { background:rgba(255,255,255,.16); }
    .quiz-btn.ghost { padding:0 20px; border-color:var(--line-strong); background:rgba(255,255,255,.03); box-shadow:none; color:var(--ink); }
    .quiz-btn.ghost:hover { border-color:rgba(138,180,248,.7); }
    .quiz-btn:disabled { opacity:.45; box-shadow:none; cursor:default; }
    html:not(.calm):not(.lite) .quiz-btn:hover:not(:disabled) { transform:translateY(-2px); box-shadow:inset 0 1px 0 rgba(255,255,255,.14),0 10px 26px rgba(70,120,235,.38); }
    .quiz-back { padding:0 20px 0 14px; }
    .quiz .quiz-back[hidden] { display:inline-flex !important; visibility:hidden; } /* keeps its space, so the Next button never jumps */
    html:not(.calm):not(.lite) .quiz-btn.ghost:hover { box-shadow:none; }
    .quiz-btn:focus-visible, .quiz-opt:focus-visible, .quiz-more:focus-visible, .quiz-review a:focus-visible { outline:2px solid var(--accent); outline-offset:3px; }
    .quiz-q:focus, .quiz-summary h3:focus { outline:none; }
    /* A question */
    .quiz-top { display:flex; align-items:center; justify-content:space-between; gap:12px; }
    .quiz-count { color:var(--muted); font:500 12px/1 var(--f-mono); letter-spacing:.04em; }
    .quiz-topic { padding:4px 11px; border:1px solid rgba(138,180,248,.4); border-radius:999px; background:rgba(138,180,248,.08); color:var(--accent); font:600 11px/1.3 var(--f-ui); letter-spacing:.08em; text-transform:uppercase; }
    .quiz-progress { display:grid; grid-template-columns:repeat(var(--n,10),minmax(0,1fr)); gap:5px; margin:14px 0 22px; padding:0; list-style:none; }
    .quiz-progress li { height:5px; border-radius:3px; background:rgba(148,170,200,.16); transition:background .3s,box-shadow .3s; }
    .quiz-progress li.now { background:rgba(138,180,248,.6); box-shadow:0 0 8px rgba(138,180,248,.55); }
    .quiz-progress li.ok { background:#6fd3a0; }
    .quiz-progress li.miss { background:#f08a8a; }
    .quiz-q { margin:0 0 18px; color:var(--ink); font:600 21px/1.4 var(--f-serif); }
    .quiz-options { display:grid; gap:10px; }
    .quiz-options.figures { grid-template-columns:repeat(2,minmax(0,1fr)); }
    .quiz-opt { display:flex; align-items:center; gap:14px; width:100%; min-height:54px; padding:12px 16px; border:1px solid var(--line-strong); border-radius:var(--r); background:linear-gradient(180deg,rgba(255,255,255,.035),rgba(255,255,255,.01)); color:var(--ink); font:500 14.5px/1.45 var(--f-ui); text-align:left; cursor:pointer; transition:border-color .2s,background .2s,transform .25s cubic-bezier(.16,1,.3,1),opacity .3s; }
    .quiz-opt:hover:not([aria-disabled=true]) { border-color:rgba(138,180,248,.7); background:rgba(138,180,248,.08); }
    html:not(.calm):not(.lite) .quiz-opt:not(.figure):hover:not([aria-disabled=true]) { transform:translateX(3px); }
    html:not(.calm):not(.lite) .quiz-opt.figure:hover:not([aria-disabled=true]) { transform:translateY(-2px); }
    .quiz-opt[aria-disabled=true] { cursor:default; }
    .quiz-letter { display:inline-grid; place-items:center; flex:none; width:28px; height:28px; border:1px solid var(--line-strong); border-radius:8px; color:var(--ink-2); font:600 12px/1 var(--f-mono); transition:background .2s,border-color .2s,color .2s; }
    .quiz-opt-text { min-width:0; }
    .quiz-tick { margin-left:auto; flex:none; font-size:15px; font-weight:700; }
    .quiz-opt.figure { display:grid; grid-template-columns:auto minmax(0,1fr) auto; align-items:center; gap:10px 12px; }
    .quiz-opt.figure svg { grid-column:1 / -1; width:100%; height:auto; max-height:96px; }
    .qc-axis { fill:none; stroke:rgba(148,170,200,.45); stroke-width:1.2; }
    .qc-line { fill:none; stroke:var(--accent); stroke-width:2.6; stroke-linecap:round; stroke-linejoin:round; }
    .quiz-opt.is-correct { border-color:rgba(111,211,160,.85); background:linear-gradient(180deg,rgba(111,211,160,.16),rgba(111,211,160,.05)); opacity:1; }
    .quiz-opt.is-correct .quiz-letter { border-color:#6fd3a0; background:#6fd3a0; color:#06140d; }
    .quiz-opt.is-correct .quiz-tick, .quiz-opt.is-correct .qc-line { color:#8fe3b8; stroke:#6fd3a0; }
    .quiz-opt.is-wrong { border-color:rgba(240,138,138,.85); background:linear-gradient(180deg,rgba(240,138,138,.14),rgba(240,138,138,.04)); }
    .quiz-opt.is-wrong .quiz-letter { border-color:#f08a8a; background:#f08a8a; color:#1a0707; }
    .quiz-opt.is-wrong .quiz-tick, .quiz-opt.is-wrong .qc-line { color:#f5a3a3; stroke:#f08a8a; }
    .quiz-opt.is-dim { opacity:.42; }
    .quiz-feedback { margin-top:16px; padding:14px 18px; border:1px solid var(--line-strong); border-left:3px solid var(--accent); border-radius:var(--r); background:rgba(138,180,248,.06); }
    .quiz-feedback.ok { border-left-color:#6fd3a0; background:rgba(111,211,160,.07); }
    .quiz-feedback.miss { border-left-color:#f08a8a; background:rgba(240,138,138,.06); }
    .quiz-verdict { margin:0 0 4px; color:var(--ink); font:600 15px/1.4 var(--f-ui); }
    .quiz-feedback.ok .quiz-verdict { color:#8fe3b8; }
    .quiz-feedback.miss .quiz-verdict { color:#f5a3a3; }
    .quiz-why { margin:0; color:var(--ink-2); font-size:14px; line-height:1.6; }
    .quiz-more { display:inline-block; margin-top:8px; color:var(--accent); font:500 13px/1.4 var(--f-ui); text-decoration:none; }
    .quiz-more:hover { text-decoration:underline; }
    .quiz-actions { display:flex; align-items:center; justify-content:space-between; gap:12px; min-height:44px; margin-top:20px; }
    .quiz-keys { color:var(--muted); font:500 11.5px/1.4 var(--f-mono); }
    @media (hover:none) { .quiz-keys { visibility:hidden; } }
    /* Motion: a new question's words rise in one after another; a right answer pops, a wrong one shakes. */
    @keyframes quiz-in { from { opacity:0; transform:translateY(10px); } }
    @keyframes quiz-pop { 40% { transform:scale(1.025); } }
    @keyframes quiz-shake { 20%,60% { transform:translateX(-5px); } 40%,80% { transform:translateX(5px); } }
    html:not(.calm):not(.lite) .quiz-view.enter :is(.quiz-q,.quiz-opt), html:not(.calm):not(.lite) .quiz-view.enter:is(.quiz-intro,.quiz-results) > * { animation:quiz-in .45s cubic-bezier(.16,1,.3,1) both; animation-delay:calc(var(--i,0) * 55ms); }
    html:not(.calm):not(.lite) .quiz-opt.is-correct { animation:quiz-pop .45s ease; }
    html:not(.calm):not(.lite) .quiz-opt.is-wrong { animation:quiz-shake .4s ease; }
    html:not(.calm):not(.lite) .quiz-feedback { animation:quiz-in .35s cubic-bezier(.16,1,.3,1); }
    /* Results */
    .quiz-results { display:grid; grid-template-columns:auto minmax(0,1fr); gap:20px 38px; align-items:center; }
    .quiz-score { position:relative; width:168px; height:168px; }
    .quiz-ring { display:block; width:100%; height:100%; transform:rotate(-90deg); }
    .qr-track { fill:none; stroke:rgba(148,170,200,.14); stroke-width:10; }
    .qr-fill { fill:none; stroke:url(#quizRingGrad); stroke-width:10; stroke-linecap:round; stroke-dasharray:364.4; stroke-dashoffset:364.4; filter:drop-shadow(0 0 6px rgba(138,180,248,.45)); transition:stroke-dashoffset 1.2s cubic-bezier(.16,1,.3,1); }
    html.calm .qr-fill, html.lite .qr-fill { transition:none; }
    .quiz-score-num { position:absolute; inset:0; display:grid; place-content:center; text-align:center; }
    .quiz-score-num b { color:var(--ink); font:600 46px/1 var(--f-serif); font-variant-numeric:tabular-nums; }
    .quiz-score-num > span { margin-top:4px; color:var(--muted); font:500 12px/1 var(--f-ui); }
    .quiz-summary h3 { margin:8px 0 6px; color:var(--ink); font:600 26px/1.2 var(--f-serif); }
    .quiz-summary p:not(.quiz-eyebrow) { margin:0; color:var(--ink-2); font-size:14.5px; line-height:1.6; }
    .quiz-result-actions { display:flex; flex-wrap:wrap; gap:10px; margin-top:18px; }
    .quiz-copy-note { margin:10px 0 0 !important; color:var(--muted) !important; font-size:13px !important; }
    .quiz-copy-text { display:block; width:100%; margin-top:8px; padding:10px 12px; border:1px solid var(--line-strong); border-radius:10px; background:rgba(255,255,255,.04); color:var(--ink); font:12.5px/1.5 var(--f-ui); resize:vertical; }
    .quiz-review { grid-column:1 / -1; display:grid; gap:4px; margin:6px 0 0; padding:18px 0 0; border-top:1px solid var(--line); list-style:none; }
    .quiz-review li { display:grid; grid-template-columns:22px 112px minmax(0,1fr) auto; align-items:center; gap:12px; padding:8px 10px; border-radius:8px; color:var(--ink-2); font-size:13.5px; line-height:1.4; }
    .quiz-review li:nth-child(odd) { background:rgba(255,255,255,.02); }
    .qr-mark { display:inline-grid; place-items:center; width:22px; height:22px; border-radius:50%; font-size:12px; font-weight:700; }
    .quiz-review .ok .qr-mark { background:rgba(111,211,160,.18); color:#8fe3b8; }
    .quiz-review .miss .qr-mark { background:rgba(240,138,138,.16); color:#f5a3a3; }
    .qr-topic { color:var(--accent); font:600 10.5px/1.3 var(--f-ui); letter-spacing:.08em; text-transform:uppercase; }
    .quiz-review a { color:var(--accent); font:500 12.5px/1.3 var(--f-ui); text-decoration:none; white-space:nowrap; }
    .quiz-review a:hover { text-decoration:underline; }
    /* A perfect score: sparks fly out from the ring once it has filled. Visual only. */
    /* Before/after: the first try sets a score to beat (no answers shown); the next shows both scores. */
    .quiz-to-beat { display:inline-flex; align-items:baseline; gap:10px; margin:0 0 12px; padding:6px 14px; border:1px solid rgba(233,200,138,.5); border-radius:999px; background:rgba(233,200,138,.07); }
    .quiz-to-beat span { color:var(--gold); font:600 11px/1 var(--f-ui); letter-spacing:.1em; text-transform:uppercase; white-space:nowrap; }
    @media (max-width:640px) { .quiz-to-beat { flex-wrap:wrap; row-gap:4px; border-radius:14px; } }
    .quiz-to-beat b { color:var(--ink); font:600 20px/1 var(--f-serif); font-variant-numeric:tabular-nums; }
    .quiz-to-beat small { color:var(--muted); font-size:12px; }
    .quiz-start-actions { display:flex; flex-wrap:wrap; gap:10px; }
    .quiz-forget { margin:12px 0 0; } .quiz-forget button { padding:0; border:0; background:none; color:var(--muted); font:500 12px var(--f-ui); text-decoration:underline; text-underline-offset:3px; cursor:pointer; }
    .quiz-forget button:hover { color:var(--ink); }
    .quiz-opt.is-picked { border-color:rgba(138,180,248,.85); background:rgba(138,180,248,.12); }
    .quiz-opt.is-picked .quiz-letter { border-color:var(--accent); background:var(--accent); color:#071022; }
    .quiz-progress li.done { background:rgba(138,180,248,.55); }
    /* Written questions: a text box, then a model answer and its key points to compare with. */
    .quiz-write { display:block; width:100%; min-height:118px; padding:12px 14px; border:1px solid var(--line-strong); border-radius:var(--r); background:rgba(255,255,255,.03); color:var(--ink); font:500 14.5px/1.55 var(--f-ui); resize:vertical; }
    .quiz-write:focus { outline:2px solid var(--accent); outline-offset:2px; border-color:transparent; }
    .quiz-write[readonly] { opacity:.8; }
    .quiz-write::placeholder { color:var(--muted); }
    .quiz-feedback.model { border-left-color:var(--gold); background:rgba(233,200,138,.06); }
    .quiz-feedback.model .quiz-verdict { color:var(--gold); }
    .quiz-points { margin:10px 0 0; padding-left:20px; color:var(--ink-2); font-size:13.5px; line-height:1.55; }
    .quiz-points li + li { margin-top:3px; }
    .quiz-review .written .qr-mark { background:rgba(233,200,138,.16); color:var(--gold); }
    .quiz-summary .quiz-mcq-note { margin-top:8px; color:var(--muted); font-size:12.5px; }
    .quiz-name { display:grid; gap:6px; max-width:360px; margin:0 0 14px; color:var(--ink-2); font:500 13px var(--f-ui); }
    .quiz-name small { color:var(--muted); font-weight:400; }
    .quiz-name input { min-height:40px; padding:0 12px; border:1px solid var(--line-strong); border-radius:10px; background:rgba(255,255,255,.03); color:var(--ink); font:500 14px var(--f-ui); }
    .quiz-name input:focus { outline:2px solid var(--accent); outline-offset:2px; }
    .quiz-who { margin:0 0 14px; color:var(--ink-2); font:500 13px var(--f-ui); }
    .quiz-intro p.quiz-saved { margin:12px 0 0; color:var(--muted); font-size:12px; }
    /* Quiz responses (Settings, password): Will's marking screen. */
    .settings-panel [hidden], .quiz-admin [hidden] { display:none !important; }
    .settings-admin { margin-top:8px; }
    .settings-admin-form { display:flex; gap:8px; margin:8px 10px 0; }
    .settings-admin-form input { flex:1; min-width:0; height:32px; padding:0 10px; border:1px solid var(--line-strong); border-radius:8px; background:rgba(255,255,255,.04); color:var(--ink); font:13px var(--f-ui); }
    .settings-admin-form button { padding:0 12px; border:1px solid var(--line-strong); border-radius:8px; background:rgba(138,180,248,.12); color:var(--ink); font:500 12.5px var(--f-ui); cursor:pointer; }
    .quiz-admin { width:min(880px,calc(100vw - 24px)); max-height:88vh; padding:22px 24px; border:1px solid var(--line-strong); border-radius:var(--r); background:#0b1322; color:var(--ink); box-shadow:0 24px 60px rgba(0,0,0,.6); }
    .quiz-admin::backdrop { background:rgba(3,6,12,.72); }
    .qa-head { display:flex; flex-wrap:wrap; align-items:center; justify-content:space-between; gap:12px; }
    .qa-head h2 { margin:0; font:600 22px var(--f-serif); }
    .qa-tools { display:flex; flex-wrap:wrap; gap:8px; }
    .qa-note { margin:10px 0 0; color:var(--muted); font-size:13px; line-height:1.5; }
    .qa-empty { margin:18px 0 0; color:var(--ink-2); }
    .qa-person { margin-top:18px; padding:16px 18px; border:1px solid var(--line-strong); border-radius:var(--r); background:rgba(255,255,255,.02); }
    .qa-person-head { display:flex; flex-wrap:wrap; align-items:baseline; gap:6px 12px; }
    .qa-person h3 { margin:0; font:600 17px var(--f-ui); }
    .qa-person h3 span { color:var(--accent); font-weight:500; }
    .qa-person-head small { color:var(--muted); font-size:12px; }
    .qa-delete { margin-left:auto; padding:4px 12px; border:1px solid rgba(240,138,138,.5); border-radius:999px; background:none; color:#f5a3a3; font:500 12.5px var(--f-ui); cursor:pointer; }
    .qa-delete:hover { background:rgba(240,138,138,.1); }
    .qa-attempt { margin-top:14px; padding-top:12px; border-top:1px solid var(--line); }
    .qa-attempt h4 { margin:0; font:600 14px var(--f-ui); }
    .qa-attempt h4 small { margin-left:6px; color:var(--muted); font-weight:400; }
    .qa-sum { margin:4px 0 8px; color:var(--ink-2); font-size:13.5px; }
    .qa-sum em { color:var(--gold); font-style:normal; }
    .qa-attempt details { margin:6px 0; color:var(--ink-2); font-size:13px; line-height:1.5; }
    .qa-attempt summary { color:var(--accent); cursor:pointer; }
    .qa-choices ol { margin:6px 0 0; padding-left:20px; }
    .qa-choices .ok span { color:#8fe3b8; } .qa-choices .miss span { color:#f5a3a3; }
    .qa-written { margin-top:12px; padding:12px 14px; border-radius:10px; background:rgba(255,255,255,.025); }
    .qa-q { margin:0; color:var(--ink); font:600 13.5px/1.45 var(--f-ui); }
    .qa-written blockquote { margin:8px 0; padding:8px 12px; border-left:3px solid var(--accent); color:var(--ink); font-size:14px; line-height:1.55; white-space:pre-wrap; overflow-wrap:anywhere; }
    .qa-written details ol { margin:6px 0; padding-left:20px; }
    .qa-written details p { margin:6px 0 0; }
    .qa-marks { display:flex; align-items:center; gap:6px; margin-top:8px; color:var(--muted); font-size:12.5px; }
    .qa-marks button { width:34px; height:30px; border:1px solid var(--line-strong); border-radius:8px; background:rgba(255,255,255,.03); color:var(--ink); font:600 13px var(--f-mono); cursor:pointer; }
    .qa-marks button[aria-pressed=true] { border-color:var(--gold); background:var(--gold); color:#1a1306; }
    .quiz-admin :is(button,summary):focus-visible { outline:2px solid var(--accent); outline-offset:2px; }
    .qr-before { fill:none; stroke:rgba(233,200,138,.55); stroke-width:4; stroke-linecap:round; stroke-dasharray:282.7; stroke-dashoffset:282.7; }
    .quiz-compare { display:flex; flex-wrap:wrap; align-items:center; gap:10px; margin:2px 0 8px !important; color:var(--ink-2); font-size:14px; }
    .quiz-compare b { color:var(--ink); font:600 18px var(--f-serif); font-variant-numeric:tabular-nums; }
    .quiz-compare .was b { color:var(--gold); }
    .quiz-delta { padding:2px 9px; border-radius:999px; font:600 12.5px var(--f-mono); }
    .quiz-delta.up { background:rgba(111,211,160,.15); color:#8fe3b8; } .quiz-delta.same { background:rgba(148,170,200,.14); color:var(--ink-2); } .quiz-delta.down { background:rgba(240,138,138,.14); color:#f5a3a3; }
    .quiz-sparks i { position:absolute; left:calc(50% - 3px); top:calc(50% - 3px); width:6px; height:6px; border-radius:50%; background:var(--gold); box-shadow:0 0 8px var(--gold); opacity:0; }
    @keyframes quiz-spark { from { opacity:1; transform:rotate(var(--a)) translateX(60px) scale(1); } to { opacity:0; transform:rotate(var(--a)) translateX(112px) scale(.3); } }
    html:not(.calm):not(.lite) .quiz-results.perfect .quiz-sparks i { animation:quiz-spark 1.1s 1s cubic-bezier(.16,1,.3,1) both; }
    @media (max-width:640px) {
      .quiz { padding:22px 16px 20px; }
      .quiz-intro, .quiz-results { grid-template-columns:1fr; gap:16px; }
      .quiz-emblem, .quiz-score { width:120px; height:120px; }
      .quiz-score-num b { font-size:36px; }
      .quiz-intro h3, .quiz-summary h3 { font-size:22px; }
      .quiz-q { font-size:18px; }
      .quiz-opt { padding:11px 12px; gap:12px; font-size:14px; }
      .quiz-review li { grid-template-columns:22px minmax(0,1fr) auto; }
      .qr-topic, .quiz-keys { display:none; }
      .quiz-opt.figure { padding:10px; gap:6px 8px; font-size:13px; }
      .quiz-opt.figure .quiz-letter { width:24px; height:24px; }
    }
  </style>
  <script>
    /* Reduce motion (Settings). Until the visitor chooses, it follows the computer's own setting (prefers-reduced-motion),
       live; a choice is remembered in this browser. It sets the html class "calm", which every motion rule in the CSS
       above keys on, so the page and the setting can never disagree. Set here, in the head, before anything is drawn. */
    (()=>{
      const KEY='galaxySimMotion',system=matchMedia('(prefers-reduced-motion: reduce)');
      const GLIDE_KEY='galaxySimGlide';
      let choice=null,glide=null; // choice: 'reduce', 'full' or null (follow the computer); glide: 'on', 'off' or null (on unless motion is reduced)
      try{const saved=localStorage.getItem(KEY);if(saved==='reduce'||saved==='full')choice=saved;}catch(e){}
      try{const saved=localStorage.getItem(GLIDE_KEY);if(saved==='on'||saved==='off')glide=saved;}catch(e){}
      const sync=()=>{document.documentElement.classList.toggle('calm',window.motionSetting.reduced());document.dispatchEvent(new Event('motionsettingchange'));};
      window.motionSetting={
        reduced:()=>choice==='reduce'||choice!=='full'&&system.matches,
        choice:()=>choice,
        set(next){choice=next;try{if(next)localStorage.setItem(KEY,next);else localStorage.removeItem(KEY);}catch(e){}sync();},
        // Camera glide: the 3D view coasting to a stop after a drag is let go.
        glide:()=>glide?glide==='on':!window.motionSetting.reduced(),
        glideChoice:()=>glide,
        setGlide(next){glide=next;try{if(next)localStorage.setItem(GLIDE_KEY,next);else localStorage.removeItem(GLIDE_KEY);}catch(e){}sync();}
      };
      if(system.addEventListener)system.addEventListener('change',sync);
      sync();
    })();
  </script>
</head>
<body>
  <nav class="topbar" aria-label="Page sections">
    <a class="brand" href="#puzzle"><svg class="mark" viewBox="0 0 32 32" aria-hidden="true"><defs><linearGradient id="markGrad" x1="0" y1="0" x2="1" y2="0"><stop offset="0" stop-color="#b39ae8"/><stop offset="1" stop-color="#f2c879"/></linearGradient></defs><path class="mk-exp" d="M4 27C6.5 14 9 10.5 12 10.5S20 15 29 19.5" fill="none" stroke="#5fd0e0" stroke-width="1.6" stroke-dasharray="2.2 2" stroke-linecap="round" opacity=".75"/><path class="mk-obs" d="M4 27C6.5 14 9 10 12 9.5S20 9 29 9" pathLength="1" fill="none" stroke="url(#markGrad)" stroke-width="2.4" stroke-linecap="round"/><circle class="mk-pt" cx="16.5" cy="9.15" r="1.5" fill="#f4f7fb"/><circle class="mk-pt" cx="22" cy="9.05" r="1.5" fill="#f4f7fb" style="--d:1"/><circle class="mk-pt" cx="27.5" cy="9" r="1.5" fill="#f4f7fb" style="--d:2"/></svg><span>Simulating the Invisible</span></a>
    <div class="topnav"><span class="nav-ink" aria-hidden="true"></span><a href="#puzzle" aria-current="page">Home</a><a href="#background"><span class="nav-long">The two ideas</span><span class="nav-short">Ideas</span></a><a href="#simulator">Simulator</a><a href="#scorecard">Scorecard</a><a href="#evidence"><span class="nav-long">Wider evidence</span><span class="nav-short">Evidence</span></a><a href="#quiz">Quiz<span class="nav-beat" id="navBeat" title="Your score to beat" hidden></span></a><a href="#method">Method<span class="nav-long"> &amp; sources</span></a></div>
    <div class="settings">
      <button class="settings-btn" id="settingsBtn" type="button" aria-label="Settings" title="Settings" aria-expanded="false" aria-controls="settingsPanel"><svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><circle cx="12" cy="12" r="3"/><path d="M19.4 15a1.65 1.65 0 0 0 .33 1.82l.06.06a2 2 0 1 1-2.83 2.83l-.06-.06a1.65 1.65 0 0 0-1.82-.33 1.65 1.65 0 0 0-1 1.51V21a2 2 0 1 1-4 0v-.09A1.65 1.65 0 0 0 9 19.4a1.65 1.65 0 0 0-1.82.33l-.06.06a2 2 0 1 1-2.83-2.83l.06-.06a1.65 1.65 0 0 0 .33-1.82 1.65 1.65 0 0 0-1.51-1H3a2 2 0 1 1 0-4h.09A1.65 1.65 0 0 0 4.6 9a1.65 1.65 0 0 0-.33-1.82l-.06-.06a2 2 0 1 1 2.83-2.83l.06.06a1.65 1.65 0 0 0 1.82.33H9a1.65 1.65 0 0 0 1-1.51V3a2 2 0 1 1 4 0v.09a1.65 1.65 0 0 0 1 1.51 1.65 1.65 0 0 0 1.82-.33l.06-.06a2 2 0 1 1 2.83 2.83l-.06.06a1.65 1.65 0 0 0-.33 1.82V9a1.65 1.65 0 0 0 1.51 1H21a2 2 0 1 1 0 4h-.09a1.65 1.65 0 0 0-1.51 1z"/></svg></button>
      <div class="settings-panel" id="settingsPanel" role="dialog" aria-label="Settings" tabindex="-1" hidden>
        <h2>Settings</h2>
        <label class="settings-row"><input type="checkbox" id="qualityToggle" disabled><span><b>High-quality visuals</b><small>Glow, pulsing highlights, blur and motion, and a sharper 3D galaxy view. Untick it on a slow computer: everything gets simpler and runs smoother.</small></span></label>
        <p class="settings-note"><span id="qualityNote" aria-live="polite">The 3D view hasn’t loaded.</span><button type="button" id="qualityAuto" hidden>Use automatic</button></p>
        <label class="settings-row"><input type="checkbox" id="motionToggle"><span><b>Reduce motion</b><small>Boxes open without sliding or growing, the tour's pointer rests where to act, and decorative animations stop. The galaxy still moves.</small></span></label>
        <p class="settings-note"><span id="motionNote" aria-live="polite"></span><button type="button" id="motionAuto" hidden>Follow my computer</button></p>
        <label class="settings-row"><input type="checkbox" id="glideToggle"><span><b>Camera glide</b><small>Let go mid-drag and the 3D view coasts to a smooth stop. Untick it to stop the view the moment you let go.</small></span></label>
        <p class="settings-note"><span id="glideNote" aria-live="polite"></span><button type="button" id="glideAuto" hidden>Use default</button></p>
        <p class="settings-note settings-reset"><button type="button" id="settingsReset">Reset all settings</button></p>
        <p class="settings-note settings-admin"><span>Quiz responses (for marking)</span><button type="button" id="adminShow">Open</button></p>
        <form class="settings-admin-form" id="adminForm" hidden><input type="password" id="adminPass" aria-label="Password for quiz responses" placeholder="Password" autocomplete="off"><button type="submit">Unlock</button></form>
        <p class="settings-note" id="adminMsg" role="alert" hidden>Wrong password.</p>
      </div>
    </div>
  </nav>
  <main>
    <div class="page active" data-page="puzzle">
    <header id="top" class="hero">
    <div class="intro"><div class="eyebrow">Galaxy rotation curves · real SPARC data</div><h1 aria-label="Galaxy rotation and the missing mass problem"><span class="w" style="--i:0">Galaxy</span> <span class="w" style="--i:1">rotation</span> <span class="w" style="--i:2">and</span> <span class="w" style="--i:3">the</span> <span class="w hl" style="--i:4">missing mass</span> <span class="w" style="--i:5">problem</span></h1><p class="lead">The outer stars and gas of a galaxy orbit faster than the gravity of its visible matter can explain. This site measures that gap in real galaxies and tests two explanations for it.</p>
      <dl class="abstract" aria-label="The project in brief">
        <div><dt>Question</dt><dd>How well do <span class="term"><button type="button" class="term-btn" aria-expanded="false" aria-controls="gl-halo">dark matter halos</button><span class="term-def" id="gl-halo" role="note" hidden>In the dark matter idea, each galaxy sits inside a huge, roughly round cloud of unseen matter that reaches far beyond its stars. It would give out no light, so only its gravity could give it away. No detection has been confirmed yet. One experiment saw a possible hint in 2026, but it could still be a fluke. <a href="#ideaHalo">More on dark matter halos</a></span></span> and <span class="term"><button type="button" class="term-btn" aria-expanded="false" aria-controls="gl-mond">MOND</button><span class="term-def" id="gl-mond" role="note" hidden>Short for Modified Newtonian Dynamics. It’s the idea that there’s no extra matter at all. Instead, gravity is stronger than Newton’s law says wherever it is very weak (Milgrom 1983). <a href="#ideaMond">More on MOND</a></span></span> reproduce the measured rotation curves of real galaxies, and can an interactive simulator help non-specialists understand the missing mass problem?</dd></div>
        <div><dt>Data</dt><dd>Measured orbit speeds of __GALAXY_NAMES__, from <span class="term"><button type="button" class="term-btn" aria-expanded="false" aria-controls="gl-sparc">SPARC</button><span class="term-def" id="gl-sparc" role="note" hidden>Short for Spitzer Photometry and Accurate Rotation Curves, a public catalogue of 175 disk galaxies. Each one has measured orbit speeds and maps of its stars and gas. <a href="#mMeasure">Where the data comes from</a></span></span>, a public catalogue of real galaxies (Lelli, McGaugh &amp; Schombert 2016).</dd></div>
        <div><dt>Models</dt><dd>Dark matter: an <span class="term"><button type="button" class="term-btn" aria-expanded="false" aria-controls="gl-nfw">NFW</button><span class="term-def" id="gl-nfw" role="note" hidden>The halo shape that computer simulations of dark matter predict, dense in the middle and thinning out away from the centre. It’s named after Navarro, Frenk and White, who found it in those simulations. <a href="#ideaHalo">More on the NFW shape</a></span></span> halo of unseen mass (Navarro, Frenk &amp; White 1996). MOND: gravity that’s stronger where it is very weak (Milgrom 1983). <a href="#background">The two ideas</a></dd></div>
        <div><dt>Test</dt><dd>Each idea is scored on how far its curve misses the measured speeds, counted in <span class="term"><button type="button" class="term-btn" aria-expanded="false" aria-controls="gl-err">error bars</button><span class="term-def" id="gl-err" role="note" hidden>How unsure each measurement is. The real speed is probably within one error bar of the measured one (about a 2 in 3 chance). <a href="#mMeasure">How the speeds are measured</a></span></span>. This is the <span class="term"><button type="button" class="term-btn" aria-expanded="false" aria-controls="gl-chi">reduced χ²</button><span class="term-def" id="gl-chi" role="note" hidden>The score for how far a model’s curve misses the measured speeds. It’s roughly the average squared miss, counted in error bars. About 1 means it misses by no more than the measurements scatter anyway; above 10 is a poor fit. <a href="#mScore">How the score works</a></span></span> score, where about 1 is as close as the data allow. To pick a winner, <span class="term"><button type="button" class="term-btn" aria-expanded="false" aria-controls="gl-aic">AIC</button><span class="term-def" id="gl-aic" role="note" hidden>Short for Akaike Information Criterion. It’s the miss (χ²) plus 2 points for every value a model adjusts to fit. The lower total wins, so a model can’t win just by having more dials to turn. <a href="#aicFold">How AIC picks a winner</a></span></span> (Akaike 1974) adds a penalty for every value an idea adjusts to fit, and the lower total wins. <a href="#scorecard">See the scores</a></dd></div>
      </dl>
      <p class="quiz-first"><a href="#quiz" id="quizFirstLink"><span class="quiz-first-icon" aria-hidden="true">?</span><span><b id="quizFirstTitle">Test yourself first</b><small id="quizFirstText">15 quick questions set a score to beat. Take them again at the end to see what you’ve learned.</small></span><span class="next-arrow" aria-hidden="true">→</span></a></p></div>
    <figure class="hero-galaxy">
      <canvas id="heroGalaxy" role="img" aria-label="__DEFAULT_GALAXY_NAME__ seen face-on, turning at its measured speeds"></canvas>
      <div class="hero-switch" role="group" aria-label="Speeds to show">
        <button type="button" data-speeds="observed" aria-pressed="true">Measured speeds</button>
        <button type="button" data-speeds="visible" aria-pressed="false">Visible matter only</button>
      </div>
      <figcaption><span id="heroCaption"></span><small id="heroNote"></small></figcaption>
    </figure>
    </header>
    <div class="section-head" id="puzzle"><span class="kicker">01</span><h2>Background: from prediction to problem</h2><p>What a rotation curve shows, what Newton’s gravity predicts, and what telescopes found.</p></div>
    <section class="puzzle" aria-label="The missing mass problem">
      <ol class="puzzle-steps">
        <li><span class="step-tag">Definition</span><h3>A rotation curve is a speed chart</h3><p>It plots how fast a galaxy’s stars and gas orbit against their distance from the centre. Orbit speed works like a weighing scale, because the faster something orbits at a given distance, the more mass there must be inside its orbit pulling on it.</p></li>
        <li><span class="step-tag">Prediction</span><h3>Outer stars should slow down</h3><p>Gravity weakens with distance, which is why Mercury orbits the Sun at 47 km/s but Neptune at only 5 km/s (Williams 2024). Most of a galaxy’s visible matter sits near its centre, so its outer stars should slow down in the same way. The dashed line on the graph shows this prediction.</p></li>
        <li><span class="step-tag">Observation</span><h3>They don’t</h3><p>By 1980 Vera Rubin and colleagues had shown that the speeds stay high, galaxy after galaxy (Rubin, Ford &amp; Thonnard 1980). At the edge of __DEFAULT_GALAXY_NAME__, gas orbits at <b id="puzzleObs">–</b>, but its visible matter could only hold it at about <b id="puzzleBar">–</b>. Keeping it in orbit takes about <b id="puzzleRatio">–</b> times the pull. <b>That gap is the missing mass problem.</b></p>
          <details class="fold"><summary>How are speeds that far out measured?</summary><p>Using the Doppler shift. Gas moving towards us looks slightly bluer and gas moving away looks slightly redder, and the size of the shift gives the speed. Cold hydrogen gas gives off a faint radio glow at a wavelength of 21 cm, and it reaches far beyond the stars, so speeds can be measured much further out than starlight allows (Lelli, McGaugh &amp; Schombert 2016).</p></details></li>
        <li><span class="step-tag">Hypotheses</span><h3>Two possible answers</h3><p>Either galaxies hold far more mass than we can see, or gravity stops following Newton’s law when it’s very weak. Neither is proven. Most astronomers favour dark matter, mainly because of evidence beyond single galaxies, but no direct detection has been confirmed yet (Bertone &amp; Hooper 2018). In September 2026 one detector saw a possible hint, but it’s too weak to rule out a fluke (LZ Collaboration 2026).</p>
          <div class="answers">
            <div class="answer dm"><b>Dark matter</b><span>The galaxy sits inside a huge halo of unseen mass.</span></div>
            <div class="answer mond"><b>MOND</b><span>Very weak gravity is stronger than Newton’s law predicts (Milgrom 1983).</span></div>
          </div>
        </li>
      </ol>
      <figure class="puzzle-fig">
        <div id="puzzleChart"></div>
        <figcaption>__DEFAULT_GALAXY_NAME__, measured by SPARC (Lelli, McGaugh &amp; Schombert 2016). Dashed: Newton’s prediction from its stars and gas. 1 kpc (kiloparsec) ≈ 3,260 light-years.</figcaption>
      </figure>
      <div class="puzzle-cta"><span>Next, see how each answer works:</span><a class="next-link" href="#background">Next: the two ideas <span class="next-arrow" aria-hidden="true">→</span></a></div>
    </section>
    </div>
    <div class="page" data-page="background">
    <div class="section-head" id="background"><span class="kicker">02</span><h2>The two ideas</h2><p>How dark matter and MOND each explain the fast orbits.</p></div>
    <section class="learn" id="theoryGuide" aria-label="Theory guide">
      <article class="history" id="history"><h3>How we got here</h3>
        <p class="tldr">Ninety years of clues, in the order they arrived. Select a year to see what it added.</p>
        <ol class="timeline" aria-label="Timeline of the missing mass problem">
          <li class="tl-clue" style="--i:0"><button type="button" class="tl-pick" aria-expanded="true" aria-controls="tl0"><span class="tl-year">1933</span><span class="tl-dot" aria-hidden="true"></span><span class="tl-title">The first hint</span></button><div class="tl-detail open" id="tl0"><p>Galaxies in the Coma cluster move too fast for the cluster’s visible mass to hold them together (Zwicky 1933).</p><a class="tl-more" href="#evClusters">Wider evidence: galaxy clusters →</a></div></li>
          <li class="tl-clue" style="--i:1"><button type="button" class="tl-pick" aria-expanded="false" aria-controls="tl1"><span class="tl-year">1980</span><span class="tl-dot" aria-hidden="true"></span><span class="tl-title">Flat rotation curves</span></button><div class="tl-detail" id="tl1"><p>Galaxy after galaxy, stars and gas far from the centre orbit as fast as those further in, not slower as Newton’s gravity predicts from the visible matter (Rubin, Ford &amp; Thonnard 1980).</p><a class="tl-more" href="#puzzle">The missing mass problem →</a></div></li>
          <li class="tl-mond" style="--i:2"><button type="button" class="tl-pick" aria-expanded="false" aria-controls="tl2"><span class="tl-year">1983</span><span class="tl-dot" aria-hidden="true"></span><span class="tl-title">MOND</span></button><div class="tl-detail" id="tl2"><p>Milgrom proposes that there’s no extra mass: gravity itself becomes stronger than Newton’s law once it’s very weak (Milgrom 1983).</p><a class="tl-more" href="#ideaMond">What is MOND? →</a></div></li>
          <li class="tl-dm" style="--i:3"><button type="button" class="tl-pick" aria-expanded="false" aria-controls="tl3"><span class="tl-year">1996</span><span class="tl-dot" aria-hidden="true"></span><span class="tl-title">The NFW halo</span></button><div class="tl-detail" id="tl3"><p>Computer simulations of dark matter clumping together give halos of every size the same density profile. This is the NFW shape this site tests (Navarro, Frenk &amp; White 1996).</p><a class="tl-more" href="#ideaHalo">What is a dark matter halo? →</a></div></li>
          <li class="tl-dm" style="--i:4"><button type="button" class="tl-pick" aria-expanded="false" aria-controls="tl4"><span class="tl-year">2006</span><span class="tl-dot" aria-hidden="true"></span><span class="tl-title">The Bullet Cluster</span></button><div class="tl-detail" id="tl4"><p>After two galaxy clusters collided, most of their mass ended up away from most of their visible matter (Clowe et al. 2006).</p><a class="tl-more" href="#evBullet">Wider evidence: the Bullet Cluster →</a></div></li>
          <li class="tl-data" style="--i:5"><button type="button" class="tl-pick" aria-expanded="false" aria-controls="tl5"><span class="tl-year">2016</span><span class="tl-dot" aria-hidden="true"></span><span class="tl-title">SPARC</span></button><div class="tl-detail" id="tl5"><p>A public catalogue of 175 disk galaxies, each with measured orbit speeds and a model of its stars and gas: the data this site uses (Lelli, McGaugh &amp; Schombert 2016).</p><a class="tl-more" href="#mMeasure">Method: start from real measurements →</a></div></li>
          <li class="tl-mond" style="--i:6"><button type="button" class="tl-pick" aria-expanded="false" aria-controls="tl6"><span class="tl-year">2016</span><span class="tl-dot" aria-hidden="true"></span><span class="tl-title">One curve</span></button><div class="tl-detail" id="tl6"><p>Across 153 SPARC galaxies, the pull worked out from the measured speeds follows one curve set by the visible matter alone, as MOND predicts (McGaugh, Lelli &amp; Schombert 2016).</p><a class="tl-more" href="#evRar">Wider evidence: visible matter predicts the pull →</a></div></li>
          <li class="tl-dm" style="--i:7"><button type="button" class="tl-pick" aria-expanded="false" aria-controls="tl7"><span class="tl-year">2020</span><span class="tl-dot" aria-hidden="true"></span><span class="tl-title">The oldest light</span></button><div class="tl-detail" id="tl7"><p>Planck’s map of the cosmic microwave background fits a universe with about five times as much dark matter as ordinary matter (Planck Collaboration 2020).</p><a class="tl-more" href="#evCmb">Wider evidence: the oldest light →</a></div></li>
          <li class="tl-data" style="--i:8"><button type="button" class="tl-pick" aria-expanded="false" aria-controls="tl8"><span class="tl-year">Today</span><span class="tl-dot" aria-hidden="true"></span><span class="tl-title">Still open</span></button><div class="tl-detail" id="tl8"><p>No dark matter particle has been confirmed, only a weak possible hint in 2026 (Bertone &amp; Hooper 2018; LZ Collaboration 2026), and MOND still needs unseen matter in galaxy clusters (Famaey &amp; McGaugh 2012).</p><a class="tl-more" href="#evOpen">Wider evidence: still open →</a></div></li>
        </ol>
        <p class="tl-key"><span class="tl-clue">The problem</span><span class="tl-dm">Dark matter</span><span class="tl-mond">MOND</span><span class="tl-data">Data and open questions</span></p>
      </article>
      <article class="nfw" id="ideaHalo"><h3>What is a dark matter halo?</h3>
        <div class="learn-content">
        <p class="tldr">Dark matter is a proposed kind of matter that gives out no light, so we could only ever detect it through its gravity. In this idea, every galaxy sits inside a halo, a huge and roughly round cloud of dark matter that reaches far beyond its stars.</p>
        <figure class="schematic">
          <svg viewBox="0 0 320 150" role="img" aria-label="Schematic: the speed from visible matter falls with radius, the halo’s share grows, and together they stay level">
            <path d="M36 14V124H308" fill="none" stroke="currentColor" stroke-opacity=".35"/>
            <path d="M36.0 124.0L42.8 96.8L49.6 76.9L56.4 65.8L63.2 60.9L70.0 59.7L76.8 60.2L83.6 61.6L90.4 63.4L97.2 65.3L104.0 67.2L110.8 69.0L117.6 70.7L124.4 72.4L131.2 73.9L138.0 75.3L144.8 76.6L151.6 77.8L158.4 79.0L165.2 80.0L172.0 81.0L178.8 82.0L185.6 82.9L192.4 83.7L199.2 84.5L206.0 85.2L212.8 86.0L219.6 86.6L226.4 87.3L233.2 87.9L240.0 88.5L246.8 89.0L253.6 89.5L260.4 90.0L267.2 90.5L274.0 91.0L280.8 91.4L287.6 91.9L294.4 92.3L301.2 92.7L308.0 93.1" fill="none" stroke="#5fd0e0" stroke-width="2" stroke-dasharray="5 4"/>
            <path d="M36.0 124.0L42.8 101.0L49.6 92.3L56.4 86.1L63.2 81.3L70.0 77.4L76.8 74.1L83.6 71.3L90.4 68.9L97.2 66.7L104.0 64.9L110.8 63.2L117.6 61.7L124.4 60.4L131.2 59.2L138.0 58.1L144.8 57.1L151.6 56.2L158.4 55.4L165.2 54.7L172.0 54.1L178.8 53.4L185.6 52.9L192.4 52.4L199.2 51.9L206.0 51.5L212.8 51.1L219.6 50.8L226.4 50.4L233.2 50.1L240.0 49.9L246.8 49.6L253.6 49.4L260.4 49.2L267.2 49.0L274.0 48.8L280.8 48.7L287.6 48.6L294.4 48.4L301.2 48.3L308.0 48.2" fill="none" stroke="#b39ae8" stroke-width="2" stroke-dasharray="2 3"/>
            <path d="M36.0 124.0L42.8 88.3L49.6 67.2L56.4 54.6L63.2 47.9L70.0 44.5L76.8 43.0L83.6 42.3L90.4 42.1L97.2 42.0L308.0 42.0" fill="none" stroke="#ffae5c" stroke-width="2.4"/>
            <g fill="#f4f7fb"><circle cx="55" cy="57" r="3"/><circle cx="74" cy="43" r="3"/><circle cx="101" cy="42" r="3"/><circle cx="131" cy="42" r="3"/><circle cx="161" cy="42" r="3"/><circle cx="191" cy="42" r="3"/><circle cx="221" cy="42" r="3"/><circle cx="251" cy="42" r="3"/><circle cx="281" cy="42" r="3"/></g>
            <text x="300" y="30" text-anchor="end" fill="#ffae5c">Together: stays level</text>
            <text x="300" y="66" text-anchor="end" fill="#b39ae8">Halo: grows</text>
            <text x="300" y="110" text-anchor="end" fill="#5fd0e0">Visible matter: falls</text>
            <text x="172" y="142" text-anchor="middle">radius →</text>
            <text x="14" y="70" text-anchor="middle" transform="rotate(-90 14 70)">speed →</text>
          </svg>
          <figcaption>Schematic, not real data. Further out, the visible matter’s share of the speed (cyan) falls, but the halo’s share (purple) keeps growing, so the total (orange) stays level.</figcaption>
        </figure>
        <p><b>How it keeps the outer stars fast.</b> Newton’s gravity stays exactly as it is. There’s just more mass than we can see. The halo’s mass keeps building up as you go outwards, so even a star near the edge has plenty of mass inside its orbit pulling on it, and it doesn’t slow down.</p>
        <p><b>The halo in the simulator.</b> The simulator uses an NFW halo, named after Navarro, Frenk and White (1996). They found its shape in computer simulations of dark matter clumping together as the Universe grew, not by fitting rotation curves. It’s dense in the middle and thins out the further you go from the centre. You control it with two sliders, its mass (M<sub>200</sub>) and its scale radius (r<sub>s</sub>), which sets how spread out it is.</p>
        <p><b>Not proven yet.</b> No dark matter particle has been confirmed. In September 2026 the LZ detector saw one event it couldn’t explain, which could be a first hint, but at 2.6σ it could easily be a fluke (LZ Collaboration 2026). So for now dark matter is a hypothesis that explains a lot of evidence, not a confirmed substance (Bertone &amp; Hooper 2018).</p>
        <details class="fold" id="dmWhat"><summary>What could dark matter be?</summary><div class="fold-body">
        <p><b>Probably not just dim ordinary matter.</b> Cold gas, dead stars or black holes would all show up in other ways. Searches for dark, star-sized objects, which briefly brighten a background star as they pass in front of it, found far too few of them (Bertone &amp; Hooper 2018). The cosmic microwave background (the oldest light in the Universe) also allows only about a sixth of all matter to be ordinary (Planck Collaboration 2020).</p>
        <p><b>So most ideas are a new kind of particle</b> that barely interacts with light or ordinary matter. Detectors deep underground have been looking for one for decades, but none has given a confirmed signal yet (Bertone &amp; Hooper 2018). The closest so far is LZ’s single unexplained event in 2026, still too weak to count as a discovery (LZ Collaboration 2026).</p>
        </div></details>
        <details class="fold"><summary>A known weakness: the cusp–core problem</summary><div class="fold-body">
        <p>In many small, faint galaxies the speeds near the centre rise more gently than an NFW halo’s steep, dense middle (its “cusp”) allows. They suggest a flatter middle, or “core”, instead (de Blok 2010). Some astronomers think exploding stars could stir the dark matter enough to flatten its centre, but that’s still debated.</p>
        </div></details>
        <details class="maths"><summary>Show the maths (A-level circular motion)</summary>
        <p class="eq-key"><b>Key:</b> \(v\) = a star’s orbit speed; \(r\) = its distance from the centre; \(m\) = the star’s mass; \(M(r)\) = the mass inside radius \(r\); \(G\) = the gravitational constant, \(6.67\times10^{-11}\ \text{N m}^2\,\text{kg}^{-2}\); \(\rho\) = density (mass per cubic metre); \(\Delta r\) = a thin step outwards, and \(\Delta M\) = the mass in it; \(\rho_s\) and \(r_s\) = the halo’s density scale and scale radius; \(\propto\) = “is proportional to”; \(\ll\) and \(\gg\) = “much smaller than” and “much bigger than”.</p>
        <p><b>1. Speed from the mass inside.</b> Gravity provides the centripetal force that keeps a star of mass \(m\) moving in a circle. For a round cloud of mass, only the mass inside the star’s orbit, \(M(r)\), pulls on it overall (Newton’s shell theorem). Set the two forces equal, then rearrange for \(v\):</p>
        <div class="eq">\[\begin{aligned}\frac{mv^2}{r}&=\frac{GM(r)\,m}{r^2}\\ v^2&=\frac{GM(r)}{r}\\ v&=\sqrt{\frac{GM(r)}{r}}\end{aligned}\]</div>
        <p>The star’s own mass cancels, so every star at the same radius orbits at the same speed.</p>
        <p><b>2. Visible matter alone.</b> Beyond most of the stars, \(M(r)\) hardly grows any more, so treat it as a constant \(M\). Then</p>
        <div class="eq">\[v=\sqrt{\frac{GM}{r}}\;\propto\;\frac{1}{\sqrt{r}}\]</div>
        <p>so the speed should fall as \(r\) grows, just like the planets’ speeds in the Solar System.</p>
        <p><b>3. What a flat curve needs.</b> Rearrange step 1 for the mass instead. If \(v\) is the same at every radius, then</p>
        <div class="eq">\[M(r)=\frac{v^2\,r}{G}\;\propto\;r\]</div>
        <p>so the mass inside each orbit has to grow in step with \(r\). A thin shell of radius \(r\) and thickness \(\Delta r\) holds a mass \(\Delta M = 4\pi r^2\rho\,\Delta r\). For every step outwards to add the same mass, the density \(\rho\) has to fall as \(1/r^2\):</p>
        <div class="eq">\[\frac{\Delta M}{\Delta r}=4\pi r^2\rho=\text{constant}\quad\Rightarrow\quad\rho\propto\frac{1}{r^2}\]</div>
        <p><b>4. The NFW density.</b> In an NFW halo the density at radius \(r\) is</p>
        <div class="eq">\[\rho(r)=\frac{\rho_s}{\dfrac{r}{r_s}\left(1+\dfrac{r}{r_s}\right)^{2}}\]</div>
        <p>where \(\rho_s\) sets how dense the halo is overall and \(r_s\) is its scale radius. Look at the two extremes. Close to the centre \(r/r_s\) is tiny, so the bracket is about 1. Far out \(r/r_s\) is large, so the bracket is about \(r/r_s\):</p>
        <div class="eq">\[r\ll r_s:\quad\rho\approx\frac{\rho_s\,r_s}{r}\;\propto\;\frac{1}{r}\]</div>
        <div class="eq">\[r\gg r_s:\quad\rho\approx\frac{\rho_s\,r_s^3}{r^3}\;\propto\;\frac{1}{r^3}\]</div>
        <p>In between, around \(r_s\), the density falls roughly as \(1/r^2\), which is just what step 3 needs. So over that range the halo’s speed stays nearly level. It peaks at about \(2.2\,r_s\), then falls only slowly (Navarro, Frenk &amp; White 1996). Adding up all the shells gives the halo’s mass formula, which the Method page works through.</p>
        </details>
        </div>
      </article>
      <article class="mond" id="ideaMond"><h3>What is MOND?</h3>
        <div class="learn-content">
        <p class="tldr">MOND (Modified Newtonian Dynamics) says there’s no dark matter at all. Instead, gravity itself behaves differently when it’s extremely weak (Milgrom 1983).</p>
        <figure class="schematic">
          <svg viewBox="0 0 320 150" role="img" aria-label="Schematic: Newtonian gravity from visible matter gives falling speeds, but MOND levels off where the acceleration drops below a0">
            <path d="M36 14V124H308" fill="none" stroke="currentColor" stroke-opacity=".35"/>
            <path d="M118 18V124" fill="none" stroke="currentColor" stroke-opacity=".45" stroke-dasharray="2 3"/>
            <path d="M36 124C58 52 78 38 108 42S196 78 302 98" fill="none" stroke="#5fd0e0" stroke-width="2" stroke-dasharray="5 4"/>
            <path d="M36 124C58 52 78 38 108 42S170 45 302 43" fill="none" stroke="#ffae5c" stroke-width="2.4"/>
            <g fill="#f4f7fb"><circle cx="58" cy="70" r="3"/><circle cx="84" cy="49" r="3"/><circle cx="110" cy="42" r="3"/><circle cx="140" cy="40" r="3"/><circle cx="170" cy="39" r="3"/><circle cx="200" cy="40" r="3"/><circle cx="230" cy="38" r="3"/><circle cx="260" cy="40" r="3"/><circle cx="290" cy="39" r="3"/></g>
            <text x="122" y="24">g ≈ a₀</text>
            <text x="300" y="30" text-anchor="end" fill="#ffae5c">MOND: levels off</text>
            <text x="300" y="114" text-anchor="end" fill="#5fd0e0">Newton, visible matter: falls</text>
            <text x="172" y="142" text-anchor="middle">radius →</text>
            <text x="14" y="70" text-anchor="middle" transform="rotate(-90 14 70)">speed →</text>
          </svg>
          <figcaption>Schematic, not real data. The dotted line marks where gravity has fallen to a₀. Beyond it MOND’s boost grows large, so the speed levels off instead of falling (Milgrom 1983).</figcaption>
        </figure>
        <p><b>How it keeps the outer stars fast.</b> Where gravity is strong, as it is near a galaxy’s centre, MOND gives almost exactly the same answer as Newton. Where gravity is very weak, MOND makes it stronger than Newton’s law says, and the weaker it is, the bigger the boost. Far out in a galaxy gravity is that weak, so the outer stars are pulled harder than the visible matter alone could manage, and they keep moving fast.</p>
        <p><b>One number for every galaxy.</b> What counts as “very weak” is set by MOND’s constant, a<sub>0</sub> = 1.2 × 10⁻¹⁰ m/s². That’s a strength of gravity, measured in the same units as the 9.8 m/s² we feel on Earth, but about 80 billion times weaker. Every galaxy uses the same a<sub>0</sub>, so unlike the halo, MOND has nothing to tune to each one.</p>
        <p><b>Not the whole story either.</b> MOND works well inside galaxies, but it still needs some unseen matter to explain galaxy clusters (Famaey &amp; McGaugh 2012).</p>
        <details class="fold"><summary>How big does MOND’s boost get?</summary><div class="fold-body">
        <div class="boost">
        <p>The boost grows smoothly, with no sudden switch. With the simulator’s formula, this is how much faster a star orbits than Newton’s gravity alone would make it, for different strengths of Newton’s pull, g<sub>N</sub>:</p>
        <table class="mini-table boost-table"><thead><tr><th scope="col">Newtonian pull, g<sub>N</sub></th><th scope="col">Speed boost</th></tr></thead><tbody><tr><td>10 × a<sub>0</sub></td><td>+2%</td></tr><tr><td>3 × a<sub>0</sub></td><td>+10%</td></tr><tr><td>a<sub>0</sub></td><td>+26%</td></tr><tr><td>a<sub>0</sub> ÷ 10</td><td>+92%</td></tr><tr><td>a<sub>0</sub> ÷ 100</td><td>+224%</td></tr></tbody></table>
        </div>
        <p><b>Why is there already a boost at a<sub>0</sub>?</b> MOND has two rules. For strong gravity, leave it alone (×1). For weak gravity, multiply it by \(\sqrt{a_0/g_N}\). The two rules give the same answer right at a<sub>0</sub>, and MOND’s formula blends them smoothly instead of switching sharply. So a<sub>0</sub> marks the middle of the change, where gravity is already 1.6 times Newton’s. That’s the +26% speed in the table, since √1.6 ≈ 1.26. Other blending formulas give 1.3 to 1.6 times (Famaey &amp; McGaugh 2012).</p>
        </div></details>
        <details class="maths"><summary>Show the maths (A-level circular motion)</summary>
        <p class="eq-key"><b>Key:</b> \(v\) = a star’s orbit speed; \(r\) = its distance from the centre; \(M\) = the visible mass inside its orbit; \(G\) = the gravitational constant; \(g\) = the actual pull on the star, as an acceleration in m/s²; \(g_N\) = the pull Newton’s law gives from the visible matter alone; \(a_0\) = MOND’s constant, \(1.2\times10^{-10}\ \text{m/s}^2\).</p>
        <p><b>1. Two accelerations.</b> A star in a circular orbit has a centripetal acceleration \(g\). Newton’s law of gravity gives the pull \(g_N\) of the visible mass \(M\):</p>
        <div class="eq">\[g=\frac{v^2}{r}\qquad\qquad g_N=\frac{GM}{r^2}\]</div>
        <p><b>2. MOND’s rule.</b> Strong gravity is left almost alone, and weak gravity is boosted:</p>
        <div class="eq">\[g\approx g_N\quad\text{when } g_N\gg a_0\]</div>
        <div class="eq">\[g\approx\sqrt{g_N\,a_0}\quad\text{when } g_N\ll a_0\]</div>
        <p><b>3. Far out,</b> gravity is weak, so use the second rule and put in both parts of step 1:</p>
        <div class="eq">\[\frac{v^2}{r}=\sqrt{\frac{GM}{r^2}\,a_0}=\frac{\sqrt{GMa_0}}{r}\]</div>
        <p>Multiply both sides by \(r\), then square both sides:</p>
        <div class="eq">\[v^2=\sqrt{GMa_0}\quad\Rightarrow\quad v^4=GMa_0\]</div>
        <p>The \(r\) has cancelled, so the speed no longer depends on distance and stops falling. That’s a flat rotation curve, and its height is set by the visible mass alone (Milgrom 1983). Between the two rules the simulator blends smoothly, using a formula fitted to SPARC galaxies (McGaugh, Lelli &amp; Schombert 2016; see the Method page).</p>
        </details>
        </div>
      </article>
      <article class="mond a0-card" id="findA0"><h3>Find a<sub>0</sub> yourself</h3>
        <div class="a0-layout">
        <div class="a0-words">
        <p class="tldr">MOND doesn’t predict the value of a<sub>0</sub>. It has to be measured from real galaxies, and you can measure it here.</p>
        <p><b>How it’s measured.</b> Far out in a galaxy, MOND says \(v^4 = GMa_0\). So if you measure how fast the outer stars move (\(v\)) and weigh the visible matter (\(M\)), you can rearrange for \(a_0 = v^4/GM\), where \(G\) is the gravitational constant. The graph does this for every measured point at once.</p>
        <p><b>Reading the graph.</b> Each dot is one measured point in a real galaxy. Going across shows how strong its visible matter’s pull is. Going up shows how many times stronger gravity has to be there to match the measured speed. The dots are measurements, so they stay put. Slide a<sub>0</sub> to move MOND’s curve until it runs through them.</p>
        <div class="a0-facts">
          <p><b>The measured value.</b> Using 153 SPARC galaxies, McGaugh, Lelli &amp; Schombert (2016) found a<sub>0</sub> = 1.20 × 10⁻¹⁰ m/s², with the same value working for every galaxy, just as MOND claims.</p>
          <p><b>A strange coincidence.</b> a<sub>0</sub> is close to \(cH_0/2\pi\), where \(c\) is the speed of light and \(H_0\) is the Hubble constant, how fast the Universe is expanding (Famaey &amp; McGaugh 2012). Nobody knows why.</p>
        </div>
        </div>
        <figure class="a0-graph">
          <svg id="a0Plot" viewBox="0 0 400 250" role="img" aria-label="Log-log graph of the gravity boost real galaxies need against the visible matter’s pull, with MOND’s curve for the chosen a0. The curve runs through the dots only when a0 is close to 1.2 × 10⁻¹⁰ m/s²."></svg>
          <div class="a0-controls"><span class="a0-value" id="a0Value"></span><input type="range" id="a0Slider" min="-11" max="-9" step="0.005" value="-10.6" aria-label="MOND’s a0, from 0.1 to 10 × 10⁻¹⁰ m/s²"><button type="button" class="a0-snap" id="a0Snap">Measured value</button></div>
          <p class="a0-readout" id="a0Readout" aria-live="polite"></p>
          <figcaption>Dots: every radius of the five SPARC galaxies here (Lelli, McGaugh &amp; Schombert 2016). Curve: the simulator’s MOND formula (McGaugh, Lelli &amp; Schombert 2016). One inner NGC 3198 point lies below the graph.</figcaption>
        </figure>
        </div>
      </article>
      <article class="compare"><h3>Side by side</h3>
        <div class="score-scroll" tabindex="0" role="region" aria-label="The two ideas compared">
        <table class="compare-table">
          <thead><tr><th scope="col"><span class="sr-only">Question</span></th><th scope="col" class="nfw">Dark matter halo</th><th scope="col" class="mond">MOND</th></tr></thead>
          <tbody>
            <tr><th scope="row">What it changes</th><td>Adds unseen mass. Newton’s gravity is unchanged.</td><td>No extra mass. Gravity is boosted where it’s very weak.</td></tr>
            <tr><th scope="row">Values tuned to each galaxy (standard values)</th><td><b>2</b>: halo mass and scale radius</td><td><b>0</b>: one constant, a<sub>0</sub>, shared by every galaxy</td></tr>
            <tr><th scope="row">Best evidence for it</th><td>Galaxy clusters, the Bullet Cluster and the cosmic microwave background (see <a href="#evidence">the wider evidence</a>)</td><td>Visible matter alone predicts the pull in galaxies (McGaugh, Lelli &amp; Schombert 2016)</td></tr>
            <tr><th scope="row">Biggest open problem</th><td>No dark matter particle has been confirmed, only a weak possible hint (Bertone &amp; Hooper 2018; LZ Collaboration 2026)</td><td>Galaxy clusters and the cosmic microwave background still need unseen matter (Famaey &amp; McGaugh 2012)</td></tr>
          </tbody>
        </table>
        </div>
      </article>
    </section>
    <nav class="page-next tour-cta" aria-label="Next page">
      <div class="tour-cta-text"><span class="tour-cta-eyebrow">Now test them</span><p>Put both ideas to work on real galaxies: follow the guided tour, or explore the simulator on your own.</p></div>
      <div class="tour-cta-actions"><button type="button" class="tour-go" id="fullTourButton"><span class="tour-go-icon" aria-hidden="true"><svg viewBox="0 0 32 32"><ellipse cx="16" cy="16" rx="13" ry="6.5" transform="rotate(-24 16 16)"/><circle class="tour-go-core" cx="16" cy="16" r="3.2"/><g class="tour-go-orbit"><circle cx="29" cy="16" r="2.2"/></g></svg></span><span class="tour-go-text"><b>Take the full guided tour</b><small>The simulator, the sandbox, then the scores</small></span><span class="tour-go-arrow" aria-hidden="true">→</span></button><a class="next-link" href="#simulator" id="exploreAlone">Explore on my own <span class="next-arrow" aria-hidden="true">→</span></a></div>
    </nav>
    </div>
    <div class="page" data-page="simulator">
    <div class="sim-head">
    <div class="section-head" id="simulator"><span class="kicker">03</span><h2>Model setup</h2><p>Choose a real galaxy, or build your own.</p></div>
    <button type="button" class="tutorial-launch" id="tutorialLaunch">Simulator tutorial</button>
    </div>
    <section class="model-bar galaxy-bar" id="galaxyBar" aria-label="Galaxy source">
      <div class="source-toggle" id="sourceToggle" role="radiogroup" aria-label="Galaxy source">
        <label><input type="radio" name="galaxyMode" value="preset" checked autocomplete="off"><span class="source-card"><svg class="source-icon" viewBox="0 0 40 40" aria-hidden="true"><path d="M20 20c3-1 4-5 1-7s-9 0-10 5 3 11 10 11 13-5 12-13S24 3 15 5" fill="none" stroke="currentColor" stroke-width="2.2" stroke-linecap="round"/><circle cx="20" cy="20" r="2.4" fill="currentColor"/></svg><span class="source-text"><small>Real data</small><b>Preset Galaxies</b><span>Test both ideas against real galaxies whose speeds astronomers have measured (SPARC).</span></span></span></label>
        <label><input type="radio" name="galaxyMode" value="custom" autocomplete="off"><span class="source-card"><svg class="source-icon" viewBox="0 0 40 40" aria-hidden="true"><g stroke="currentColor" stroke-width="2.2" stroke-linecap="round"><path d="M8 11h24M8 20h24M8 29h24" opacity=".45"/></g><g fill="currentColor"><circle cx="15" cy="11" r="3.4"/><circle cx="26" cy="20" r="3.4"/><circle cx="12" cy="29" r="3.4"/></g></svg><span class="source-text"><small>Build your own</small><b>Custom Sandbox</b><span>Design a galaxy’s stars, gas and bulge, and see the dark matter halo it would need.</span></span></span></label>
      </div>
      <div class="preset-picker" id="presetPicker">
        <span class="model-label" id="galaxyLabel">Galaxy</span>
        <div class="galaxy-menu" id="galaxyMenu">
          <button type="button" class="galaxy-menu-btn" id="galaxyMenuBtn" aria-haspopup="listbox" aria-expanded="false" aria-labelledby="galaxyLabel galaxyMenuBtn" title="Choose which SPARC galaxy to model"><span class="gm-code" id="galaxyMenuCode"></span><span id="galaxyMenuName"></span></button>
          <ul class="galaxy-menu-list" id="galaxyMenuList" role="listbox" aria-labelledby="galaxyLabel" tabindex="-1" hidden></ul>
        </div>
        <div class="galaxy-profile" id="galaxyProfile" aria-live="polite">
          <figure class="gp-photo"><img id="gpPhoto" alt="" width="118" height="118"><div class="gp-badge" aria-hidden="true"><span id="gpCode"></span></div><figcaption id="gpPhotoCredit"><span data-survey="sdss">Image: <a href="https://www.sdss.org/" target="_blank" rel="noopener">SDSS</a> (CC BY 4.0)</span><span data-survey="legacy" hidden>Image: <a href="https://www.legacysurvey.org/" target="_blank" rel="noopener">Legacy Surveys</a> / D. Lang (Perimeter Institute)</span></figcaption></figure>
          <div class="gp-body">
            <div>
            <p class="galaxy-type-kicker" id="gpFamily"></p>
            <h3 id="gpShape"></h3>
            <p class="gp-summary" id="gpSummary"></p>
            </div>
            <div>
            <dl class="gp-stats">
              <div><dt>Distance</dt><dd><b id="gpDistance"></b><small id="gpDistanceLy"></small></dd></div>
              <div><dt>Flat rotation speed</dt><dd><b id="gpSpeed"></b><small id="gpSpeedKmh"></small></dd></div>
              <div><dt>Measured out to</dt><dd><b id="gpExtent"></b><small id="gpPoints"></small></dd></div>
            </dl>
            <div class="gp-mass-head"><span>Visible mass, in billions of Suns</span><span><i class="gp-dot stars"></i>Stars <b id="gpStars"></b> &nbsp; <i class="gp-dot gas"></i>Gas <b id="gpGas"></b></span></div>
            <div class="gp-bar" role="img" id="gpBar"><span id="gpStarsBar"></span></div>
            <p class="gp-note">Source: SPARC Table 1 (Lelli, McGaugh &amp; Schombert 2016).</p>
            </div>
          </div>
        </div>
      </div>
    </section>
    <div class="section-head" id="results"><span class="kicker">04</span><h2>Simulation</h2><p>Move the sliders: the orbits and the rotation curve respond straight away.</p></div>
    <div class="stats-row">
    <div class="header-stats" aria-label="Simulation summary">
      <div class="ml-col">
        <div class="stat ml" id="starsStat"><div class="stat-label"><span>Test stars</span><button type="button" class="ml-info" id="starsInfoBtn" aria-expanded="false" aria-controls="starsExplainer" title="What are test stars?">?</button></div><div class="stat-value"><span id="starCountStat">800</span></div></div>
        <div class="ml-explainer" id="starsExplainer" role="dialog" aria-labelledby="starsExplainerTitle" aria-hidden="true">
          <button type="button" class="ml-close" id="starsExplainerClose" aria-label="Close">×</button>
          <h3 id="starsExplainerTitle">What are test stars?</h3>
          <p>The dots in the 3D view are <b>test stars</b>. Each one feels the model’s gravity but doesn’t pull on the others, so it shows how that gravity alone would move a star.</p>
          <ul>
            <li><b>They start on balanced orbits</b>, set by the starting galaxy’s gravity (for a real galaxy, its measured speeds).</li>
            <li><b>Change the gravity and they respond.</b> With too little pull they drift outwards, and once they pass 1.5 times the galaxy’s visible edge they count as ejected.</li>
          </ul>
          <p>How many there are is just a display choice. NGC 3198 gets 800, and other galaxies get more or fewer depending on their visible mass (200 to 2400). A real galaxy has billions.</p>
        </div>
      </div>
      <div class="stat"><div class="stat-label">Timeline</div><div class="stat-value">1 billion years</div></div>
      <div class="ml-col">
        <div class="ml-row">
        <div class="stat ml" id="mlStat" title="Mass-to-light ratios used to turn the stars’ light into mass"><div class="stat-label"><span>Mass-to-light (M/L)</span><button type="button" class="ml-info" id="mlInfoBtn" aria-expanded="false" aria-controls="mlExplainer" title="What is a mass-to-light ratio?">?</button></div><div class="stat-value ml-pair"><div><b id="mlDisk">0.50</b><span>DISK</span></div><div><b id="mlBulge">0.70</b><span>BULGE</span></div></div><small class="ml-source" id="mlSource">standard SPARC values</small></div>
        <div class="stat ml" id="tiltStat" title="The galaxy’s tilt (inclination) in use"><div class="stat-label"><span>Tilt</span><button type="button" class="ml-info" id="tiltInfoBtn" aria-expanded="false" aria-controls="tiltExplainer" title="What is the tilt?">?</button></div><div class="stat-value"><b id="tiltValue">–</b></div><small class="ml-source" id="tiltSource">standard SPARC value</small></div>
        </div>
        <div class="ml-explainer" id="mlExplainer" role="dialog" aria-labelledby="mlExplainerTitle" aria-hidden="true">
          <button type="button" class="ml-close" id="mlExplainerClose" aria-label="Close">×</button>
          <h3 id="mlExplainerTitle">What is a mass-to-light ratio?</h3>
          <p>Telescopes measure a galaxy's <b>light</b>, not its mass. The mass-to-light ratio (M/L) turns one into the other. It’s how many Suns’ worth of mass there is for each Sun’s worth of light, so multiplying the light by M/L gives the mass.</p>
          <ul>
            <li><b>Low M/L means young stars.</b> Young, massive blue stars are very bright for their mass.</li>
            <li><b>High M/L means old stars.</b> Old populations are mostly small, dim red stars: lots of mass, not much light.</li>
          </ul>
          <p>SPARC’s standard values, for infrared light at 3.6 μm, are <b>0.5 for the disk</b> and <b>0.7 for the older bulge</b>. These are averages, so each real galaxy will differ a little. A higher M/L lifts the visible-matter curve and leaves less for dark matter to do.</p>
          <p><b>Best realistic fits</b> may scale them by 0.6 to 1.6, the range stellar models allow.</p>
          <p class="ml-source">Source: Lelli, McGaugh &amp; Schombert (2016), SPARC; McGaugh &amp; Schombert (2014).</p>
        </div>
        <div class="ml-explainer" id="tiltExplainer" role="dialog" aria-labelledby="tiltExplainerTitle" aria-hidden="true">
          <button type="button" class="ml-close" id="tiltExplainerClose" aria-label="Close">×</button>
          <h3 id="tiltExplainerTitle">What is the tilt?</h3>
          <p>We see every galaxy at some angle. The <b>tilt</b> (or <b>inclination</b>, i) is that angle, where 0° means we see it face-on and 90° edge-on.</p>
          <ul>
            <li><b>Telescopes only see motion towards or away from us</b> (the Doppler shift), not sideways.</li>
            <li><b>So a tilted disk looks slower than it really spins.</b> The true speed is \(V_\text{true} = V_\text{measured}/\sin i\).</li>
          </ul>
          <p>SPARC’s speeds are already corrected, but each tilt has an error of a few degrees. Nearly face-on galaxies are the most sensitive to it.</p>
          <p><b>Best realistic fits</b> may change the tilt, but each step away from SPARC’s value costs points, and it never goes past 3 × SPARC’s error.</p>
          <p class="ml-source">Source: Lelli, McGaugh &amp; Schombert (2016), SPARC; Li et al. (2018).</p>
        </div>
      </div>
        <label class="fit-toggle" id="bestFitWrap" title="Off: every model uses SPARC’s standard M/L, distance and tilt. On: the halo and MOND may each move them under the same rules, paying points for every step away from SPARC’s values."><span class="fit-label">Best realistic fits</span><input type="checkbox" id="bestFitToggle" autocomplete="off"><span class="track" aria-hidden="true"></span></label>
    </div>
    </div>
    <div class="sim-stage" id="simStage">
    <section class="sandbox" id="sandboxPanel" aria-labelledby="sandboxTitle" hidden>
      <div class="sandbox-head"><h2 id="sandboxTitle">Custom galaxy builder</h2></div>
      <div class="galaxy-type" id="galaxyType">
        <p class="galaxy-type-kicker">What you have built</p>
        <h3 id="gtName" aria-live="polite"></h3>
        <p id="gtText"></p>
        <p class="galaxy-type-example" id="gtExample"></p>
        <ul class="galaxy-type-tags" id="gtTags" aria-label="Galaxy traits"></ul>
        <p class="galaxy-type-note">Rough guide from star mass, bulge share, gas fraction and disk density (Hubble 1926; Freeman 1970; Graham &amp; Worley 2008).</p>
      </div>
      <div class="sandbox-groups" id="sandboxGroups">
        <div class="sandbox-group">
          <h3>Stellar disk</h3>
          <div class="control"><label for="sbDiskMass"><span>Disk mass, M<sub>disk</sub></span><output id="sbDiskMassValue" for="sbDiskMass"></output></label><input id="sbDiskMass" type="range" min="1e9" max="1e11" step="1e8" value="2e10" autocomplete="off"><p class="control-help">Mass of the stars in the flat disk.</p></div>
          <div class="control"><label for="sbDiskScale"><span>Scale length, R<sub>d</sub></span><output id="sbDiskScaleValue" for="sbDiskScale"></output></label><input id="sbDiskScale" type="range" min="1.5" max="6" step="0.1" value="3.1" autocomplete="off"><p class="control-help">How quickly the disk fades outwards. Bigger means more spread out.</p></div>
          <div class="control"><label for="sbTruncation"><span>Truncation radius, R<sub>max</sub></span><output id="sbTruncationValue" for="sbTruncation"></output></label><input id="sbTruncation" type="range" min="15" max="40" step="0.5" value="30" autocomplete="off"><p class="control-help">Outer edge of the visible galaxy. Stars past 1.5 × R<sub>max</sub> are ejected.</p></div>
        </div>
        <div class="sandbox-group">
          <h3>Bulge</h3>
          <div class="control"><label for="sbBulgeMass"><span>Bulge mass, M<sub>bulge</sub></span><output id="sbBulgeMassValue" for="sbBulgeMass"></output></label><input id="sbBulgeMass" type="range" min="0" max="5e10" step="1e8" value="0" autocomplete="off"><p class="control-help">Mass of the round ball of stars at the centre. Zero means no bulge.</p></div>
          <div class="control" id="sbBulgeRadiusControl"><label for="sbBulgeRadius"><span>Hernquist scale radius, r<sub>b</sub></span><output id="sbBulgeRadiusValue" for="sbBulgeRadius"></output></label><input id="sbBulgeRadius" type="range" min="0.2" max="2" step="0.1" value="1" autocomplete="off"><p class="control-help" id="sbBulgeRadiusHelp">Size of the bulge (not the halo’s scale radius). Half its mass lies within about 2.4 × r<sub>b</sub>.</p></div>
        </div>
        <div class="sandbox-group">
          <h3>Gas</h3>
          <div class="control"><label for="sbGasMass"><span>Gas mass, M<sub>gas</sub></span><output id="sbGasMassValue" for="sbGasMass"></output></label><input id="sbGasMass" type="range" min="5e8" max="2e10" step="1e8" value="1.4e10" autocomplete="off"><p class="control-help">Mass of cold hydrogen gas, spread three times wider than the stars.</p></div>
          <h3 class="sandbox-stats-title">Stats</h3>
          <dl class="sandbox-summary" id="sandboxSummary" aria-label="Sandbox galaxy stats">
            <dt>Visible mass<span class="stat-q" tabindex="0" role="img" aria-label="Disk stars + bulge stars + gas: everything you could see with a telescope." data-tip="Disk stars + bulge stars + gas: everything you could see with a telescope.">?</span></dt><dd id="sbTotalMass"></dd>
            <dt>Bulge-to-total<span class="stat-q" tabindex="0" role="img" aria-label="Share of the stars that sit in the central bulge. 0% is a pure disk." data-tip="Share of the stars that sit in the central bulge. 0% is a pure disk.">?</span></dt><dd id="sbBulgeFraction"></dd>
            <dt>Gas fraction<span class="stat-q" tabindex="0" role="img" aria-label="Share of the visible mass that’s gas rather than stars." data-tip="Share of the visible mass that’s gas rather than stars.">?</span></dt><dd id="sbGasFraction"></dd>
            <dt>Typical halo M<sub>200</sub><span class="stat-q" tabindex="0" role="img" aria-label="The dark matter halo mass expected around this many stars, from matching real galaxy counts to simulated halos (Moster et al. 2013). The halo mass slider starts here." data-tip="The dark matter halo mass expected around this many stars, from matching real galaxy counts to simulated halos (Moster et al. 2013). The halo mass slider starts here.">?</span></dt><dd id="sbHaloBaseline"></dd>
            <dt>Test stars<span class="stat-q" tabindex="0" role="img" aria-label="Stars in the 3D simulation, split between the disk and the bulge." data-tip="Stars in the 3D simulation, split between the disk and the bulge.">?</span></dt><dd id="sbStarCount"></dd>
            <dt>Ejection radius<span class="stat-q" tabindex="0" role="img" aria-label="A star that moves beyond this distance counts as ejected: gravity failed to hold it." data-tip="A star that moves beyond this distance counts as ejected: gravity failed to hold it.">?</span></dt><dd id="sbEjectRadius"></dd>
          </dl>
        </div>
      </div>
      <div class="sandbox-footer"><p id="sandboxNote">Changing the galaxy resets the halo to its typical size. An imaginary galaxy has no measured speeds.</p><button type="button" id="sandboxReset" title="Return the anatomy sliders to an NGC 3198-like galaxy">Reset anatomy</button></div>
    </section>
    <div id="controlsAnchor" aria-hidden="true"></div>
    <section class="controls" aria-label="Model controls">
    <div class="control gravity-control" id="modelBar" role="group" aria-labelledby="gravityLabel"><span class="gravity-label" id="gravityLabel">Gravity model</span><input type="checkbox" id="mondToggle" hidden autocomplete="off"><div class="model-cards" role="radiogroup" aria-labelledby="gravityLabel"><label class="model-card is-dm" id="optNfw"><input type="radio" name="gravityModel" value="nfw" checked autocomplete="off"><span><b>Dark matter halo</b><small>Extra unseen mass</small></span></label><label class="model-card is-mond" id="optMond"><input type="radio" name="gravityModel" value="mond" autocomplete="off"><span><b>MOND</b><small>Gravity changes, no extra mass</small></span></label></div><p class="control-help" id="nfwNote">Or try MOND: change gravity instead of adding mass.</p><p class="control-help mond-note" id="mondNote" hidden>MOND is on, so there’s no dark matter. MOND boosts gravity a little where it’s strong and a lot where it’s weaker than a<sub>0</sub> = <span id="mondA0Text">1.2×10⁻¹⁰</span> m/s².<span id="mondZoneNote" hidden> On the graph, the gold is in proportion to the boost: faint gold is a small boost, deep gold a big one.</span></p></div>
    <div class="control" id="massControl"><label for="massSlider"><span>Halo mass, M<sub>200</sub></span><output id="massValue"></output></label><input id="massSlider" type="range" min="0.00" max="2.00" step="0.01"><p class="control-help" id="massHelp">How much dark matter the model puts around the galaxy. More mass, faster orbits: the orange curve rises.</p><div class="fit-actions"><button id="applyObservedFit" class="fit-button" type="button">Fit halo to data</button><button id="visibleMatterOnly" class="fit-button" type="button" title="Set the dark matter halo mass to zero">Visible matter only</button></div></div>
    <div class="control" id="a0Control" hidden><label for="mondA0Slider"><span>MOND’s constant, a<sub>0</sub></span><output id="mondA0Value"></output></label><input id="mondA0Slider" type="range" min="-11" max="-9" step="0.005" value="-9.921"><p class="control-help" id="a0Help">The strength of gravity below which MOND’s boost grows large. Smaller: less boost, so the orange curve sinks towards the cyan one.</p><div class="fit-actions"><button id="a0Measured" class="fit-button" type="button">Measured value</button></div></div>
    <div class="control" id="scaleControl"><label for="scaleSlider"><span>Scale radius, r<sub>s</sub></span><output id="scaleValue"></output></label><input id="scaleSlider" type="range" min="5" max="60" step="0.5"><p class="control-help" id="scaleHelp">How spread out the halo is. Small packs it near the centre and speeds up the inner stars.</p></div>
      <div class="control"><label for="timeSlider"><span>Orbit time</span><output id="timeValue"></output></label><div class="timeline-row"><button type="button" id="playPauseBtn" class="play-btn" aria-pressed="false" aria-label="Play simulation" title="Play / pause (Space)"><span class="play-icon" aria-hidden="true">▶</span><span class="play-text">Play</span></button><input id="timeSlider" type="range" min="0" max="__FRAME_MAX__" step="1" value="0"></div><p class="control-help">One billion years of orbits. Drag, or press Play.</p></div>
      <div class="control"><label for="trackInput"><span>Track a star</span><output id="trackMax"></output></label><input id="trackInput" class="track-input" type="number" min="1" step="1" inputmode="numeric" placeholder="Star number"><p class="control-help">Rings one star and shows its laps, speed and distance. Star 1 starts nearest the centre, star <span id="trackLast">800</span> furthest out.</p></div>
    </section>
    <section class="panel-grid">
    <article class="panel"><div class="panel-heading"><h2><span class="fig">Fig. 1</span>3D galaxy simulation</h2><span>Test-star orbits over 1 billion years</span></div><div id="orbitPlot" class="plot" role="img" aria-label="Interactive three-dimensional __DEFAULT_GALAXY_NAME__ star trajectories"><div id="escape-counter" class="telemetry" aria-label="Live simulation readout"><div class="tm-row"><span>Ejected</span><b><span id="escape-count-val">0</span> / <span id="star-total-val">800</span></b></div><div class="tm-row" id="tmHaloRow"><span>Halo r<sub>200</sub></span><b id="tm-r200">—</b></div><div class="tm-row tm-chi" id="tmChiRow"><span>χ²ᵣ</span><b id="tm-chi">—</b></div></div><div class="stability-chip" id="stabilityChip" role="status" hidden></div><div class="view-panel" id="viewPanel" role="group" aria-label="3D view controls"><button type="button" class="view-head" id="viewToggle" aria-expanded="true" title="Collapse or expand the view controls"><span>View</span><span class="chev" aria-hidden="true">▾</span></button><div class="view-row view-primary"><button type="button" id="toggleFullscreen" aria-pressed="false" title="Toggle fullscreen view of 3D simulation">⛶ Fullscreen</button><button type="button" id="viewReset" title="Return to the default __DEFAULT_GALAXY_NAME__ view">↺ Reset</button></div><div class="view-label">Camera</div><div class="view-seg"><button type="button" id="viewFaceOn" title="Look straight down on the galactic plane">Face-on</button><button type="button" id="viewEdgeOn" title="Look along the galactic plane">Edge-on</button><button type="button" id="viewFullHalo" title="Pull back to see the full dark matter halo around the tiny disk">Full halo</button></div><div class="view-label">Show</div><div class="view-switches"><button type="button" role="switch" id="toggleOrbits" aria-checked="false" aria-pressed="false" title="Show or hide the orbit trajectory lines"><span class="sw" aria-hidden="true"></span>Orbits</button><button type="button" role="switch" id="toggleGas" aria-checked="true" aria-pressed="true" title="Show or hide the faint cold-gas cloud around the stars"><span class="sw" aria-hidden="true"></span>Gas</button><button type="button" role="switch" id="toggleHalo" aria-checked="true" aria-pressed="true" title="Show or hide the dark matter halo"><span class="sw" aria-hidden="true"></span>Halo</button><button type="button" role="switch" id="toggleEjection" class="sw-eject" aria-checked="false" aria-pressed="false" title="Show the red ejection line: stars beyond 1.5 × the galaxy’s visible edge count as ejected"><span class="sw" aria-hidden="true"></span>Ejection line</button><button type="button" role="switch" id="toggleMondZone" class="sw-mond" aria-checked="false" aria-pressed="false" hidden title="Show where MOND boosts gravity: the gold deepens where the boost is bigger, as on the graph (MOND only)"><span class="sw" aria-hidden="true"></span>Where MOND acts</button></div><div class="view-label">Speed</div><div class="speed-toggle" role="radiogroup" aria-label="Playback speed"><button type="button" role="radio" aria-checked="false" data-speed="0.25" title="0.25x speed">0.25x</button><button type="button" role="radio" aria-checked="false" data-speed="0.5" title="0.5x speed">0.5x</button><button type="button" role="radio" aria-checked="true" data-speed="1" title="1x speed">1x</button><button type="button" role="radio" aria-checked="false" data-speed="2" title="2x speed">2x</button></div><div class="mode-toggle" role="radiogroup" aria-label="Mouse drag mode" title="What a mouse drag does"><button type="button" role="radio" aria-checked="true" data-mode="rotate">Rotate</button><button type="button" role="radio" aria-checked="false" data-mode="pan">Pan</button></div></div><div class="fs-sliders" id="fsSliders" role="group" aria-label="Quick controls"><div class="fs-time"><button type="button" id="fsPlay" class="fs-play" aria-pressed="false" aria-label="Play simulation" title="Play / pause (Space)">▶</button><button type="button" id="fsRestart" class="fs-play" aria-label="Restart from 0 Myr" title="Back to 0 Myr and play">↺</button><input id="fsTrack" class="track-input" type="number" min="1" step="1" inputmode="numeric" placeholder="Star #" aria-label="Track a star by number" title="Type a star number to ring it and count its laps"><output id="fsTimeValue">0 / 1000 Myr</output></div><div class="fs-row" id="fsSandboxRows" hidden></div><div class="fs-row" id="fsHaloRows"><label for="fsMassSlider"><span>Halo mass</span><output id="fsMassValue"></output></label><input id="fsMassSlider" type="range" min="0.00" max="2.00" step="0.01"><label for="fsScaleSlider"><span>Scale radius</span><output id="fsScaleValue"></output></label><input id="fsScaleSlider" type="range" min="5" max="60" step="0.5"></div><div class="fs-row" id="fsMondRows" hidden><label for="fsA0Slider"><span>MOND’s a₀</span><output id="fsA0Value"></output></label><input id="fsA0Slider" type="range" min="-11" max="-9" step="0.005" value="-9.921"></div></div></div>
      <section class="halo-info" id="haloInfo" aria-labelledby="haloInfoTitle">
        <h3 id="haloInfoTitle">Your NFW halo</h3>
        <p class="halo-info-intro">Updates with the sliders. 1 kpc ≈ 3,260 light-years. <span class="on-mouse">Hover over a value for more.</span><span class="on-touch">Tap a value for more.</span></p>
        <dl class="halo-metrics" id="haloMetrics">
          <div class="halo-metric" id="haloRadiusCard"><dt><button type="button" aria-expanded="false" aria-controls="haloRadiusHelp">Halo radius, r<sub>200</sub><span class="info-icon" aria-hidden="true">ⓘ</span><span class="metric-value" id="haloRadius">—</span></button></dt><dd id="haloRadiusHelp"><span><span>Halos fade out gradually, so this is the usual way to mark where one ends. Inside it, the dark matter’s average density is 200 times the Universe’s critical density (about five hydrogen atoms’ worth per cubic metre).</span></span></dd></div>
          <div class="halo-metric" id="haloScaleCard"><dt><button type="button" aria-expanded="false" aria-controls="haloScaleHelp">Scale radius, r<sub>s</sub><span class="info-icon" aria-hidden="true">ⓘ</span><span class="metric-value" id="haloScale">—</span></button></dt><dd id="haloScaleHelp"><span><span>Where the halo’s density stops falling as 1/r (inside) and starts heading towards 1/r³ (outside). A small r<sub>s</sub> packs the dark matter towards the centre.</span></span></dd></div>
          <div class="halo-metric" id="haloConcentrationCard"><dt><button type="button" aria-expanded="false" aria-controls="haloConcentrationHelp">Concentration, c<span class="info-icon" aria-hidden="true">ⓘ</span><span class="metric-value" id="haloConcentration">—</span></button></dt><dd id="haloConcentrationHelp"><span><span>Halo radius ÷ scale radius. Higher c means the dark matter is packed more towards the centre.</span></span></dd></div>
        </dl>
        <p class="halo-empty" id="haloEmpty" hidden></p>
      </section>
    </article>
      <article class="panel" id="curvePanel">
        <div class="panel-heading"><h2><span class="fig">Fig. 2</span>Rotation curve</h2><div class="chi-wrap"><small id="chiFit" class="chi-fit" title="Every model uses the same settings: SPARC’s standard values, or, with Best realistic fits on, values each model tunes within the same limits."></small><span id="chiBadge" title="Goodness of fit of visible matter + NFW halo to the SPARC points"><b id="chiVerdict"></b> <span id="chiNumbers">χ² –</span></span></div></div>
        <div class="curve-wrap"><div id="curvePlot" class="plot" role="img" aria-label="__DEFAULT_GALAXY_NAME__ observed, baryonic, and fitted rotation curves"></div></div>
        <p class="curve-hint">Tap or slide along the graph to read the speeds. Tap outside to close.</p>
        <div class="stability" id="stabilityMonitor" data-state="stable" aria-label="Halo shape monitor" hidden>
          <div class="stability-head"><span class="stability-title">Halo shape monitor</span><span class="stability-badge" id="stabilityBadge" role="status"></span></div>
          <div class="stability-reading"><span class="stability-c" id="stabilityC">c = —</span><span class="stability-detail" id="stabilityDetail"></span></div>
          <div class="c-gauge" aria-hidden="true"><div class="c-band" id="cBand"></div><div class="c-marker" id="cMarker"></div></div>
          <div class="c-ticks" id="cTicks" aria-hidden="true"></div>
          <p class="stability-message" id="stabilityMessage"></p>
        </div>
        <details class="key">
          <summary>Understanding the colours<span data-preset-only> and χ²</span></summary>
          <div class="key-content">
            <ul><li data-preset-only><i class="sw dot" style="background:#f4f7fb"></i><b>White points</b> are measured speeds of <span data-galaxy-name>__DEFAULT_GALAXY_NAME__</span> (SPARC); bars show uncertainty.</li><li><i class="sw ldash" style="border-color:#5fd0e0"></i><b>Cyan dashed</b> is the speed expected from visible matter only (stars + gas).</li><li><i class="sw dash" style="border-color:#b39ae8"></i><b>Purple</b> is the extra speed supplied by the dark matter halo (NFW mode).</li><li><i class="sw" style="background:#ffae5c"></i><b>Orange</b> is the combined model (or the MOND prediction in MOND mode).<span data-preset-only> The closer it hugs the white points, the better the fit.</span></li><li data-preset-only><i class="sw bar" style="background:#aab8cc"></i><b>Grey bars</b> show each point’s gap in error bars: up means the model is too slow there, down too fast.</li><li data-preset-only><b>Fit badge:</b> <span class="g">green</span> close (χ<sup>2</sup><sub>r</sub> below 2), <span class="o">yellow</span> rough (2 to 10), <span class="r">red</span> poor (above 10). The cut-offs are this site’s rule of thumb, not a published standard.</li><li id="componentKey" hidden><b>Thin dotted lines</b> show your custom galaxy's stellar disk, bulge and gas contributions; their squared speeds add to give the cyan curve.</li></ul>
            <div data-preset-only>
            <h3>What do χ² and χ<sup>2</sup><sub>r</sub> mean?</h3>
            <p>At each point, take the gap between the model and the measurement, divide it by the error bar and square it. χ² is the total of these. χ<sup>2</sup><sub>r</sub> divides that total by the number of points minus the number of values tuned, so different galaxies and models can be compared fairly. Missing every point by one error bar gives about 1, and missing by three gives about 9.</p>
            <h3>Why not 0?</h3>
            <p>Measurements are noisy, so even a correct model misses by about one error bar.</p>
            <h3>Why count tuned values?</h3>
            <p>More dials can always bend a model closer to the data. With standard values the halo tunes 2 (mass and size) and MOND none, or 1 once you move its a<sub>0</sub> slider. Best realistic fits also tune M/L, distance and tilt, paying points for each step (MOND keeps a<sub>0</sub> at 1.20): 3 to 6 in total.</p>
            </div>
          </div>
        </details>
      </article>
    </section>
    </div>
    <nav class="page-next" aria-label="Next page"><a class="next-link" href="#scorecard">Next: how both ideas score on every galaxy <span class="next-arrow" aria-hidden="true">→</span></a></nav>
    </div>
    <div class="page" data-page="scorecard">
    <div class="section-head" id="scorecard"><span class="kicker">05</span><h2>Scorecard</h2><p>Which idea fits real galaxies better, at a glance.</p></div>
    <section class="scorecard" aria-label="Fit scores for every preset galaxy">
      <p class="score-answer" id="scoreAnswer" aria-live="polite"></p>
      <figure class="score-chart" id="scoreChart">
        <p class="score-notes-title">The galaxies in the simulator</p>
        <p class="score-intro">Each dot shows how far an idea’s curve misses a galaxy’s measured speeds, counted in error bars (χ<sup>2</sup><sub>r</sub>, reduced chi-squared). Further left is closer, and about 1 is as close as the data allow.</p>
        <ul class="sc-key" aria-hidden="true"><li><i class="sc-dot sc-visible"></i>Visible matter only</li><li><i class="sc-dot sc-nfw"></i>Dark matter halo (NFW)</li><li><i class="sc-dot sc-mond"></i>MOND</li><li class="sc-key-gap"><i class="sc-dot"></i>standard values</li><li><i class="sc-dot ring"></i>best realistic fit</li></ul>
        <div class="sc-plot" id="scoreChartRows" role="group" aria-label="Calculating the scores…"></div>
        <figcaption>Log scale: each grid line is ten times the one before. <b>Fits best</b> adds to an idea’s miss 2 points for each value it tunes for itself and the points it paid for moving uncertain inputs, and the lower total wins (AIC, <a href="#aicFold">how it works</a>). Select a galaxy to open it in the simulator.</figcaption>
      </figure>
      <div class="all-sparc" id="allGalaxies">
        <p class="score-notes-title">All 175 SPARC galaxies</p>
        <p class="as-verdict" id="allVerdict"></p>
        <div class="as-bar as-aic" id="allAic" role="img"></div>
      </div>
      <details class="score-details" id="scoreDetails">
      <summary>All the numbers</summary>
      <div class="score-more">
        <p class="as-subtitle" id="aicVerdict">AIC for each galaxy</p>
        <div class="score-scroll" tabindex="0" role="region" aria-label="AIC verdicts">
          <table class="score-table glance-table aic-table" id="aicTable">
            <thead><tr><th scope="col">Galaxy</th><th scope="col">Dark matter halo<small>AIC</small></th><th scope="col">MOND<small>AIC</small></th><th scope="col">AIC favours</th></tr></thead>
            <tbody id="aicBody"><tr><td colspan="4">Calculating the scores…</td></tr></tbody>
          </table>
        </div>
        <p class="glance-note">Lower wins. Visible matter alone is thousands of points behind on every galaxy. Point at a number to see its sum.</p>
        <p class="as-subtitle">Full scores, error bars and tuned values</p>
        <div class="score-scroll" tabindex="0" role="region" aria-label="Scorecard table">
          <table class="score-table">
            <thead><tr><th scope="col" rowspan="2">Galaxy</th><th scope="colgroup" colspan="3" class="score-group">Standard values<small>SPARC’s M/L, distance and tilt for every model</small></th><th scope="colgroup" colspan="2" class="score-group">Best realistic fits<small>each model also tunes M/L, distance and tilt</small></th></tr><tr><th scope="col">Visible matter only<small>Newton’s gravity, nothing added</small></th><th scope="col">Dark matter halo (NFW)<small>halo mass and size tuned</small></th><th scope="col">MOND<small>nothing tuned</small></th><th scope="col">Dark matter halo (NFW)</th><th scope="col">MOND<small>a₀ also tuned</small></th></tr></thead>
            <tbody id="scoreBody"><tr><td colspan="6">Calculating the scores…</td></tr></tbody>
          </table>
        </div>
        <p class="glance-note">The small ± numbers are each fitted value’s likely range (<a href="#rangeFold">what they mean</a>), and <span class="at-limit">at limit</span> marks a value that reached its wall, 3 uncertainties from its usual value.</p>
        <p class="as-subtitle">How close is each fit, across all 175?</p>
        <div class="as-switch" role="group" aria-label="Values the models use"><button type="button" data-set="standard" aria-pressed="true">Standard values</button><button type="button" data-set="best" aria-pressed="false">Best realistic fits</button></div>
        <div class="as-plot" id="allRows" role="group" aria-label="Scores for every SPARC galaxy"></div>
        <p class="as-caption">Green: close fit (χ²<sub>r</sub> below 2). Yellow: rough (2 to 10). Red: poor (above 10).</p>
        <p class="as-subtitle">By galaxy type and size</p>
        <div class="as-groups">
          <div><p class="as-group-title">Median χ²<sub>r</sub> by galaxy type</p><div class="score-scroll"><table class="score-table as-table" id="allByType"></table></div></div>
          <div><p class="as-group-title">Median χ²<sub>r</sub> by size (mass of stars)</p><div class="score-scroll"><table class="score-table as-table" id="allBySize"></table></div></div>
        </div>
        <ul class="as-notes" id="allNotes"></ul>
        <p class="glance-note">How every score is worked out, and what limits the comparison: <a href="#mScore">Method, step 4</a>.</p>
      </div>
      </details>
    </section>
    <nav class="page-next" aria-label="Next page"><a class="next-link" href="#evidence">Next: the wider evidence <span class="next-arrow" aria-hidden="true">→</span></a></nav>
    </div>
    <div class="page" data-page="evidence">
    <div class="section-head" id="evidence"><span class="kicker">06</span><h2>The wider evidence</h2><p>Beyond rotation curves: what else points to each idea, and what is still unsolved.</p></div>
    <section class="learn wider-evidence" aria-label="The wider evidence">
      <article class="evidence" id="evidenceClues"><h3>Four more clues</h3>
        <div class="learn-content">
        <p class="tldr">A close fit to a rotation curve is consistent with an idea, but it doesn’t prove it. Rotation curves are one clue among several, and a winning explanation has to account for all of them.</p>
        <div class="evidence-grid">
          <div class="evidence-card" id="evClusters"><span class="evidence-tag dm">Points to dark matter</span><h4>Galaxy clusters</h4><p><b>Seen:</b> galaxies in the Coma cluster move too fast for the cluster’s visible mass to hold them together (Zwicky 1933).</p><p><b>Why it matters:</b> the first hint of missing mass. MOND shrinks the gap but still needs some unseen matter (Famaey &amp; McGaugh 2012).</p></div>
          <div class="evidence-card" id="evBullet"><span class="evidence-tag dm">Points to dark matter</span><h4>The Bullet Cluster</h4><p><b>Seen:</b> two clusters collided. Their hot gas, which is most of the visible matter, slowed down in the middle. But the way the mass bends light from galaxies behind shows most of the mass carried on with the galaxies (Clowe et al. 2006).</p><p><b>Why it matters:</b> the mass and the visible matter ended up in different places.</p></div>
          <div class="evidence-card" id="evCmb"><span class="evidence-tag dm">Points to dark matter</span><h4>The oldest light</h4><p><b>Seen:</b> the cosmic microwave background, light left over from the early Universe, has a pattern of slightly hotter and cooler patches.</p><p><b>Why it matters:</b> the pattern fits a universe with about five times as much dark matter as ordinary matter (Planck Collaboration 2020).</p></div>
          <div class="evidence-card" id="evRar"><span class="evidence-tag mond">Points to MOND</span><h4>Visible matter predicts the pull</h4><p><b>Seen:</b> across 153 galaxies, the pull worked out from the measured speeds closely follows one curve set only by the visible matter (McGaugh, Lelli &amp; Schombert 2016).</p><p><b>Why it matters:</b> MOND predicts exactly this. Dark matter can match it only if every halo is closely tied to its galaxy’s visible matter, which still needs explaining.</p></div>
        </div>
        <div class="ev-open" id="evOpen"><h4 class="ev-open-title">Still open: each idea’s unsolved problem</h4>
        <div class="evidence-grid two">
          <div class="evidence-card"><h4>No confirmed dark matter particle</h4><p>Decades of searches have found nothing certain (Bertone &amp; Hooper 2018). In September 2026 the LZ experiment reported one unexplained event that could be a first hint, but at 2.6σ it’s far below the 5σ needed to claim a discovery, and it isn’t peer reviewed yet (LZ Collaboration 2026).</p></div>
          <div class="evidence-card"><h4>MOND beyond galaxies</h4><p>MOND hasn’t matched galaxy clusters or the cosmic microwave background without adding unseen matter of its own (Famaey &amp; McGaugh 2012).</p></div>
        </div>
        </div>
        </div>
      </article>
    </section>
    <nav class="page-next" aria-label="Next page"><a class="next-link" href="#quiz">Next: test your knowledge <span class="next-arrow" aria-hidden="true">→</span></a></nav>
    </div>
    <div class="page" data-page="quiz">
    <div class="section-head" id="quiz"><span class="kicker">07</span><h2>Test your knowledge</h2><p>15 questions on the story so far, with the reason behind every answer.</p></div>
    <section class="quiz" id="quizBox" aria-label="Quiz">
      <div class="quiz-view quiz-intro" id="quizIntro">
        <svg class="quiz-emblem" viewBox="0 0 168 168" aria-hidden="true"><defs><radialGradient id="quizCoreGlow"><stop offset="0" stop-color="#fff6df"/><stop offset=".35" stop-color="#e9c88a" stop-opacity=".75"/><stop offset="1" stop-color="#e9c88a" stop-opacity="0"/></radialGradient></defs><circle cx="84" cy="84" r="80" class="qe-halo"/><circle cx="84" cy="84" r="36" class="qe-ring"/><circle cx="84" cy="84" r="64" class="qe-ring"/><circle cx="84" cy="84" r="24" class="qe-core"/><g class="qe-orbit inner"><circle cx="120" cy="84" r="4"/></g><g class="qe-orbit outer"><circle cx="148" cy="84" r="5"/></g></svg>
        <div>
          <p class="quiz-eyebrow">Test your knowledge</p>
          <h3>How well do you know the missing mass problem?</h3>
          <p class="quiz-to-beat" id="quizToBeat" hidden><span>Score to beat</span><b id="quizToBeatScore">0/10</b><small>your score before exploring</small></p>
          <p id="quizIntroFirst">15 questions that follow the site’s story, from what a rotation curve is to what the simulator shows and where each idea stands: 12 to choose from and 3 to answer in your own words. Take them <b>before</b> you explore to set a score to beat: you won’t see the answers yet. Then come back at the end, take them again and see how much you’ve learned.</p>
          <p id="quizIntroAgain" hidden>You’ve set your score to beat. Once you’ve explored the site, take the same questions again. This time each answer shows why, with a link to where the site explains it.</p>
          <ul class="quiz-chips"><li>12 multiple choice</li><li>3 written</li><li>About 10 minutes</li></ul>
          <label class="quiz-name" id="quizNameRow"><span>Your first name <small>(optional)</small></span><input type="text" id="quizName" maxlength="40" autocomplete="off" placeholder="Leave blank to stay anonymous"></label>
          <p class="quiz-who" id="quizWho" hidden></p>
          <p class="quiz-saved">Your answers are saved only in this browser, for my EPQ user testing. Nothing is sent anywhere.</p>
          <div class="quiz-start-actions"><button type="button" class="quiz-btn" id="quizStartBefore">Set my starting score <span class="next-arrow" aria-hidden="true">→</span></button><button type="button" class="quiz-btn ghost" id="quizStart">Skip to the quiz with answers</button></div>
          <p class="quiz-forget" hidden><button type="button" class="quiz-forget-btn">New visitor? Clear the score to beat</button></p>
        </div>
      </div>
      <div class="quiz-view" id="quizQuestion" hidden>
        <div class="quiz-top"><span class="quiz-count" id="quizCount">Question 1 of 10</span><span class="quiz-topic" id="quizTopic">Definition</span></div>
        <ol class="quiz-progress" id="quizProgress" aria-hidden="true"></ol>
        <h3 class="quiz-q" id="quizPrompt" tabindex="-1">Question</h3>
        <div class="quiz-options" id="quizOptions" role="group" aria-labelledby="quizPrompt"></div>
        <div class="quiz-feedback" id="quizFeedback" aria-live="polite" hidden>
          <p class="quiz-verdict" id="quizVerdict">Correct</p>
          <p class="quiz-why" id="quizWhy">Why</p>
          <ul class="quiz-points" id="quizPoints" aria-label="A full answer mentions" hidden></ul>
          <a class="quiz-more" id="quizMore" href="#puzzle">See it on the site</a>
        </div>
        <div class="quiz-actions"><button type="button" class="quiz-btn ghost quiz-back" id="quizBack" hidden><span aria-hidden="true">←</span> Back</button><span class="quiz-keys">Keys 1–4 to pick · ← → to move</span><button type="button" class="quiz-btn" id="quizNext" disabled><span id="quizNextLabel">Check answer</span> <span class="next-arrow" aria-hidden="true">→</span></button></div>
      </div>
      <div class="quiz-view quiz-results" id="quizResults" hidden>
        <div class="quiz-score">
          <svg class="quiz-ring" viewBox="0 0 140 140" aria-hidden="true"><defs><linearGradient id="quizRingGrad" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#8ab4f8"/><stop offset="1" stop-color="#e9c88a"/></linearGradient></defs><circle cx="70" cy="70" r="58" class="qr-track"/><circle cx="70" cy="70" r="45" class="qr-before" id="quizRingBefore"/><circle cx="70" cy="70" r="58" class="qr-fill" id="quizRingFill"/></svg>
          <div class="quiz-score-num"><b id="quizScore">0</b><span>out of <span id="quizTotal">10</span></span></div>
          <div class="quiz-sparks" aria-hidden="true"><i style="--a:0deg"></i><i style="--a:45deg"></i><i style="--a:90deg"></i><i style="--a:135deg"></i><i style="--a:180deg"></i><i style="--a:225deg"></i><i style="--a:270deg"></i><i style="--a:315deg"></i></div>
        </div>
        <div class="quiz-summary">
          <p class="quiz-eyebrow" id="quizResultEyebrow">Your score</p>
          <h3 id="quizBand" tabindex="-1">Score</h3>
          <p class="quiz-compare" id="quizCompare" hidden></p>
          <p id="quizBandText">Summary</p>
          <p class="quiz-mcq-note" id="quizMcqNote">This score counts the multiple-choice questions only.</p>
          <div class="quiz-result-actions"><a class="quiz-btn" id="quizExplore" href="#puzzle" hidden>Start exploring <span class="next-arrow" aria-hidden="true">→</span></a><button type="button" class="quiz-btn ghost" id="quizRetry">Try again</button><button type="button" class="quiz-btn ghost" id="quizCopy" hidden>Copy my result</button><button type="button" class="quiz-btn ghost quiz-forget-btn" hidden>New visitor? Clear the score to beat</button></div>
          <p class="quiz-copy-note" id="quizCopyNote" aria-live="polite" hidden></p>
          <textarea class="quiz-copy-text" id="quizCopyText" readonly rows="6" aria-label="Your result, to copy" hidden></textarea>
        </div>
        <ol class="quiz-review" id="quizReview" aria-label="Your answers"></ol>
      </div>
    </section>
    <nav class="page-next" aria-label="Next page"><a class="next-link" href="#method">Next: method and sources <span class="next-arrow" aria-hidden="true">→</span></a></nav>
    </div>
    <div class="page" data-page="method">
    <div class="section-head" id="method"><span class="kicker">08</span><h2>Method &amp; sources</h2><p>From telescope measurements to a score, and where every number comes from.</p></div>
    <section class="method" aria-label="How the simulator works">
      <ol class="method-flow" role="tablist" aria-label="Method and sources, one step at a time">
        <li role="presentation"><button type="button" role="tab" id="tab-mMeasure" aria-controls="mMeasure" aria-selected="true"><span class="mf-n">1</span><b>Measure</b><span>Real orbit speeds</span></button></li>
        <li role="presentation"><button type="button" role="tab" id="tab-mVisible" aria-controls="mVisible" aria-selected="false" tabindex="-1"><span class="mf-n">2</span><b>Weigh</b><span>Add up what we can see</span></button></li>
        <li role="presentation"><button type="button" role="tab" id="tab-mExplain" aria-controls="mExplain" aria-selected="false" tabindex="-1"><span class="mf-n">3</span><b>Explain</b><span>A halo, or new gravity</span></button></li>
        <li role="presentation"><button type="button" role="tab" id="tab-mScore" aria-controls="mScore" aria-selected="false" tabindex="-1"><span class="mf-n">4</span><b>Score</b><span>How big is the miss?</span></button></li>
        <li role="presentation"><button type="button" role="tab" id="tab-mOrbits" aria-controls="mOrbits" aria-selected="false" tabindex="-1"><span class="mf-n">5</span><b>Animate</b><span>Stars under that gravity</span></button></li>
        <li role="presentation" class="mf-extra"><button type="button" role="tab" id="tab-mLimits" aria-controls="mLimits" aria-selected="false" tabindex="-1"><span class="mf-n">!</span><b>Leaves out</b><span>The model’s shortcuts</span></button></li>
        <li role="presentation" class="mf-extra"><button type="button" role="tab" id="tab-mSources" aria-controls="mSources" aria-selected="false" tabindex="-1"><span class="mf-n">§</span><b>Sources</b><span>And the raw data</span></button></li>
      </ol>
      <article class="method-step" id="mMeasure" role="tabpanel" aria-labelledby="tab-mMeasure">
        <div class="ms-head"><span class="ms-n">1</span><div><h3>Start from real measurements</h3><p>Every speed on the Simulator comes from SPARC, a public catalogue of 175 disk galaxies (Lelli, McGaugh &amp; Schombert 2016).</p></div></div>
        <div class="ms-body">
          <div class="ms-words">
            <p>For each galaxy, SPARC picks a series of distances from the centre, r, and lists at each one:</p>
            <ul>
              <li><b>The measured orbit speed</b>, V<sub>obs</sub>, with its error bar, ±σ (the one-standard-deviation uncertainty in that speed).</li>
              <li><b>The speed each visible part would give on its own</b>: the gas (V<sub>gas</sub>), the disk of stars (V<sub>disk</sub>) and the central bulge (V<sub>bulge</sub>). SPARC works these out from radio maps of the hydrogen gas and infrared (3.6 μm) images of the starlight from the Spitzer Space Telescope.</li>
            </ul>
            <p>The site reads SPARC’s table as published for __GALAXY_NAMES__; no speed is typed in or adjusted. (The Custom Sandbox galaxy is imaginary, so it has none.)</p>
          </div>
          <div class="ms-maths">
            <h4>Correcting for tilt</h4>
            <p class="eq-key"><b>Key:</b> \(i\) = the tilt, 0° face-on and 90° edge-on; \(V\) = a star’s true orbit speed; \(V_\text{line of sight}\) = the part of that speed pointing towards or away from us, which is all a telescope can measure; \(V_\text{obs}\) = the corrected speed SPARC lists.</p>
            <p>A telescope only sees motion towards or away from us (the Doppler shift). When a disk is tilted at an angle \(i\), where 0° is face-on and 90° edge-on, only part of each star’s speed \(V\) points along our line of sight:</p>
            <span class="eq">\[V_\text{line of sight}=V\sin i\]</span>
            <p>So a tilted disk looks slower than it really spins, and SPARC divides by \(\sin i\) to get the true orbit speed:</p>
            <span class="eq">\[V_\text{obs}=\frac{V_\text{line of sight}}{\sin i}\]</span>
            <details class="fold"><summary>What if SPARC’s tilt is slightly off?</summary>
              <p>SPARC’s tilt, \(i_\text{SPARC}\), has an error of a few degrees. If the true tilt is \(i\), the true speed is \(V_\text{line of sight}/\sin i\) instead of SPARC’s \(V_\text{line of sight}/\sin i_\text{SPARC}\). Dividing one by the other, \(V_\text{line of sight}\) cancels, so every speed changes by the same factor. Call it \(s\), the speed correction factor (Li et al. 2018, eq. 5):</p>
              <span class="eq">\[s=\frac{V_\text{true}}{V_\text{obs}}=\frac{\sin i_\text{SPARC}}{\sin i}\]</span>
              <p class="eq-key"><b>Key:</b> \(s\) = the speed correction factor: the true speeds are \(s\) times SPARC’s; \(i_\text{SPARC}\) = the tilt SPARC used; \(i\) = the true tilt; \(V_\text{obs}\) = SPARC’s speed; \(V_\text{true}\) = the speed with the true tilt.</p>
              <p><b>Example.</b> If SPARC says 60° but the truth is 55°, then \(s = 0.866/0.819 \approx 1.06\), so the real speeds are 6% higher. At 25° instead of 30°, \(s \approx 1.18\). Nearly face-on galaxies are far more sensitive.</p>
              <p>With Best realistic fits on, each model may change \(i\), paying points for each step and never past __FIT_LIMIT_SIGMA__× SPARC’s error (or 90°). The page leaves the points where SPARC put them and divides the model by \(s\) instead, which gives the same score.</p>
            </details>
          </div>
        </div>
      </article>
      <article class="method-step" id="mVisible" role="tabpanel" aria-labelledby="tab-mVisible" hidden>
        <div class="ms-head"><span class="ms-n">2</span><div><h3>Add up the visible matter</h3><p>How fast things would orbit if only the visible stars and gas pulled: the cyan dashed line.</p></div></div>
        <div class="ms-body" id="visiblePreset">
          <div class="ms-words">
            <p><b>Why add squares?</b> For a circular orbit the pull is \(g = V^2/r\), so \(V^2 = gr\). The pulls of the gas, disk and bulge simply add together, so their \(V^2\) values add too. The square root at the end turns the total back into a speed.</p>
            <p><b>Turning starlight into mass.</b> Telescopes measure starlight, not mass. So the formula multiplies the disk and the bulge by a mass-to-light ratio, \(\Upsilon\) (upsilon): the number of Suns’ worth of mass for each Sun’s worth of infrared light. SPARC’s standard 0.50 for the disk and 0.70 for the older bulge come from models of how ageing stars change in brightness and mass (McGaugh &amp; Schombert 2014).</p>
          </div>
          <div class="ms-maths">
            <p class="eq-key"><b>Key:</b> \(g\) = the pull, as an acceleration; \(V\) = an orbit speed; \(r\) = distance from the centre; \(V_\text{bar}\) = the speed from all the visible matter together (“bar” for baryons, the ordinary matter that atoms are made of); \(V_\text{gas}\), \(V_\text{disk}\), \(V_\text{bulge}\) = the speed each part would give on its own, from SPARC; \(\lvert V_\text{gas}\rvert\) = the size of \(V_\text{gas}\), ignoring its sign; \(\Upsilon\) = a mass-to-light ratio.</p>
            <p>Since \(g = V^2/r\) and the pulls add,</p>
            <span class="eq">\[\frac{V_\text{bar}^2}{r}=\frac{V_\text{gas}^2}{r}+\frac{V_\text{disk}^2}{r}+\frac{V_\text{bulge}^2}{r}\]</span>
            <p>Multiply by \(r\), put in the mass-to-light ratios and take the square root:</p>
            <span class="eq">\[V_\text{bar}=\sqrt{V_\text{gas}\lvert V_\text{gas}\rvert+\Upsilon_\text{disk}V_\text{disk}^2+\Upsilon_\text{bulge}V_\text{bulge}^2}\]</span>
            <p>\(V_\text{bar}\) is the speed a star would have if only the visible matter pulled on it. In use now: \(\Upsilon_\text{disk}\) = <b id="methodDisk">0.50</b> and \(\Upsilon_\text{bulge}\) = <b id="methodBulge">0.70</b>, <span id="methodMlSource">standard SPARC values</span>.</p>
            <details class="fold"><summary>Why multiply by the mass-to-light ratio?</summary>
              <p>SPARC lists \(V_\text{disk}\) and \(V_\text{bulge}\) for a ratio of 1. \(V^2\) is proportional to mass (as in \(V^2 = GM/r\)), so doubling \(\Upsilon\) doubles the stars’ mass and doubles their \(V^2\). That’s why \(\Upsilon\) multiplies \(V^2\), not \(V\).</p>
            </details>
            <details class="fold"><summary>Why \(V_\text{gas}\lvert V_\text{gas}\rvert\) instead of \(V_\text{gas}^2\)?</summary>
              <p>A galaxy’s stars are packed towards its middle, but much of its gas lies further out, often thickest in a ring. That matters, because a flat ring pulls differently from a round cloud.</p>
              <p>Imagine floating inside the ring, near the centre. The near side of the ring pulls you outwards and the far side pulls you inwards. Whichever way you look, the far side holds more mass, but it’s further away. In a round shell those two effects cancel exactly, which is Newton’s shell theorem. In a flat ring the far side’s extra mass isn’t enough to make up for the extra distance, so the near side wins and the gas pulls you outwards overall.</p>
              <p>SPARC marks an outward pull by listing \(V_\text{gas}\) as negative. Squaring would turn that negative into a positive, so an outward pull would wrongly count as an inward one. \(V_\text{gas}\lvert V_\text{gas}\rvert\) keeps the minus sign, so in those places the gas lowers the total instead of raising it.</p>
            </details>
          </div>
        </div>
        <div class="ms-body" id="visibleCustom" hidden>
          <div class="ms-words">
            <p>In the Custom Sandbox you set the masses yourself, so nothing needs converting from light. The stars and the gas are flat disks that fade steadily outwards (exponential disks), and the bulge is a ball of stars (a Hernquist profile).</p>
            <p>Their speeds add as squares, for the same reason as in a real galaxy: \(V^2 = gr\), and pulls add.</p>
          </div>
          <div class="ms-maths">
            <span class="eq">\[V_\text{bar}=\sqrt{V_\text{disk}^2+V_\text{bulge}^2+V_\text{gas}^2}\]</span>
            <p>The thin dotted lines on the rotation curve show each part on its own.</p>
          </div>
        </div>
      </article>
      <article class="method-step" id="mExplain" role="tabpanel" aria-labelledby="tab-mExplain" hidden>
        <div class="ms-head"><span class="ms-n">3</span><div><h3>Supply the missing pull</h3><p>The measured speeds sit above the cyan line, so something must pull harder. Each idea gives a different answer: the orange line.</p></div></div>
        <div class="ms-body">
          <section class="ms-option nfw" aria-labelledby="mNfwTitle">
            <h4 id="mNfwTitle">Answer A: a dark matter halo</h4>
            <p>Keep Newton’s gravity and add unseen mass. The halo’s speed is worked out like any orbit, from the mass inside it:</p>
            <p class="eq-key"><b>Key:</b> \(G\) = the gravitational constant; \(r\) = distance from the centre; \(M_\text{halo}(r)\) = the dark matter inside radius \(r\); \(V_\text{halo}\) = the speed the halo alone would give; \(V_\text{model}\) = the model’s total speed (the orange line); \(M_{200}\) = the halo’s mass, set by a slider; \(r_s\) = its scale radius, set by a slider; \(r_{200}\) = the halo’s edge (see below); \(c = r_{200}/r_s\) = its concentration; \(x = r/r_s\) = distance measured in scale radii, and \(f(x)\) = how much of the halo’s mass has built up by then; \(\ln\) = the natural logarithm.</p>
            <span class="eq">\[V_\text{halo}=\sqrt{\frac{GM_\text{halo}(r)}{r}}\]</span>
            <p>Its pull adds to the visible matter’s, so the speeds add as squares, for the same reason as in step 2:</p>
            <span class="eq">\[V_\text{model}=\sqrt{V_\text{bar}^2+V_\text{halo}^2}\]</span>
            <p>\(M_\text{halo}(r)\) is the dark matter inside radius \(r\). For a round cloud, only that mass pulls overall (Newton’s shell theorem). In an NFW halo it is</p>
            <span class="eq">\[M_\text{halo}(r)=M_{200}\,\frac{f(r/r_s)}{f(c)}\]</span>
            <span class="eq">\[f(x)=\ln(1+x)-\frac{x}{1+x},\qquad c=\frac{r_{200}}{r_s}\]</span>
            <p>A halo fades out gradually and has no sharp edge, so astronomers use an agreed one, \(r_{200}\). It’s the radius inside which the halo’s average density is 200 times the Universe’s critical density (the density that would make the Universe’s geometry exactly flat). That’s tiny, only about five hydrogen atoms’ worth per cubic metre, taking the Hubble constant \(H_0\) = 70 km/s/Mpc. Dividing by \(f(c)\) makes the mass inside \(r_{200}\) exactly \(M_{200}\), and the model adds no dark matter beyond it. A bigger concentration \(c\) means the dark matter is packed more towards the centre.</p>
            <details class="fold"><summary>Where the mass formula comes from</summary>
              <p>The idea is to slice the halo like an onion into thin round shells, find the mass of each shell, then add them all up. Adding up infinitely thin slices is exactly what an integral does.</p>
              <p><b>1. The mass of one shell.</b> Take a shell of radius \(r'\) and thickness \(dr'\). (The dash keeps the shell’s radius separate from \(r\), the radius we’re adding up to.) Its volume is its surface area, \(4\pi r'^2\), times its thickness, and mass is density times volume:</p>
              <span class="eq">\[dM=4\pi r'^2\,\rho(r')\,dr'\]</span>
              <p><b>2. Add up every shell</b> from the centre out to \(r\):</p>
              <span class="eq">\[M(r)=\int_0^r 4\pi r'^2\,\rho(r')\,dr'\]</span>
              <p><b>3. Put in the NFW density</b> (from The two ideas page):</p>
              <span class="eq">\[M(r)=\int_0^r \frac{4\pi r'^2\rho_s}{\dfrac{r'}{r_s}\left(1+\dfrac{r'}{r_s}\right)^2}\,dr'\]</span>
              <p><b>4. Tidy it up.</b> The fraction \(r'/r_s\) appears twice, so call it \(x\). Then \(r' = r_s x\), so \(r'^2 = r_s^2 x^2\) and \(dr' = r_s\,dx\). The top limit \(r' = r\) becomes \(x = r/r_s\), which we’ll call \(X\). Substituting, one \(x\) cancels from the top and bottom, and the constants \(4\pi\rho_s r_s^3\) come outside the integral:</p>
              <span class="eq">\[M(r)=4\pi\rho_s r_s^3\int_0^{X}\frac{x}{(1+x)^2}\,dx\]</span>
              <p><b>5. Split the fraction</b> (partial fractions). The trick is to write the top as \(x = (1+x) - 1\):</p>
              <span class="eq">\[\frac{x}{(1+x)^2}=\frac{(1+x)-1}{(1+x)^2}=\frac{1}{1+x}-\frac{1}{(1+x)^2}\]</span>
              <p>Both parts are now standard integrals: \(\frac{1}{1+x}\) integrates to \(\ln(1+x)\), and \(-\frac{1}{(1+x)^2}\) integrates to \(+\frac{1}{1+x}\).</p>
              <p><b>6. Put in the limits.</b></p>
              <span class="eq">\[\int_0^{X}\frac{x}{(1+x)^2}\,dx=\Big[\ln(1+x)+\frac{1}{1+x}\Big]_0^{X}=\ln(1+X)+\frac{1}{1+X}-\big(\ln 1+1\big)\]</span>
              <p>Since \(\ln 1 = 0\) and \(\frac{1}{1+X}-1=\frac{1-(1+X)}{1+X}=-\frac{X}{1+X}\), this simplifies to</p>
              <span class="eq">\[\ln(1+X)-\frac{X}{1+X}=f(X)\]</span>
              <p><b>7. Swap the density for the mass.</b> So \(M(r) = 4\pi\rho_s r_s^3 f(r/r_s)\). Nobody measures \(\rho_s\) directly, but the slider sets \(M_{200}\), the mass inside the edge. At the edge \(r = r_{200}\) and \(r_{200}/r_s = c\), so \(M_{200} = 4\pi\rho_s r_s^3 f(c)\). Divide the first equation by the second, and \(4\pi\rho_s r_s^3\) cancels:</p>
              <span class="eq">\[\frac{M(r)}{M_{200}}=\frac{f(r/r_s)}{f(c)}\]</span>
              <p>Multiply both sides by \(M_{200}\) and you have the formula above. The NFW shape itself comes from cosmological simulations of cold dark matter (Navarro, Frenk &amp; White 1996).</p>
            </details>
          </section>
          <section class="ms-option mond" aria-labelledby="mMondTitle">
            <h4 id="mMondTitle">Answer B: MOND</h4>
            <p>Keep only the visible matter and change the law of gravity instead (Milgrom 1983). The page does this in three steps, with \(a_0 = 1.2\times10^{-10}\ \text{m/s}^2\):</p>
            <ol class="ms-steps">
              <li><b>Newton’s pull</b>, \(g_N\), from the visible matter:<span class="eq">\[g_N=\frac{V_\text{bar}^2}{r}\]</span></li>
              <li><b>MOND’s boost</b> turns it into the actual pull, \(g\), where \(e = 2.718\ldots\) is the base of natural logarithms:<span class="eq">\[g=\frac{g_N}{1-e^{-\sqrt{g_N/a_0}}}\]</span></li>
              <li><b>Back to a speed</b>, since \(g = V^2/r\):<span class="eq">\[V_\text{model}=\sqrt{gr}\]</span></li>
            </ol>
            <p><b>What the boost does.</b> When \(g_N\) is much bigger than \(a_0\), the exponential is tiny, so the bottom of the fraction is almost 1 and \(g \approx g_N\), which is plain Newton. When \(g_N\) is much smaller than \(a_0\), write \(x=\sqrt{g_N/a_0}\), which is small. For small \(x\), \(e^{-x}\approx 1-x\), so</p>
            <span class="eq">\[g\approx\frac{g_N}{1-(1-x)}=\frac{g_N}{x}=g_N\sqrt{\frac{a_0}{g_N}}=\sqrt{g_N\,a_0}\]</span>
            <p>This is MOND’s weak-gravity rule, the stronger pull that keeps the curve flat far out.</p>
            <details class="fold"><summary>Why this formula?</summary>
              <p>MOND fixes how gravity behaves when it’s strong and when it’s very weak, but not the blend in between. This site uses the radial acceleration relation’s formula (McGaugh, Lelli &amp; Schombert 2016, eq. 4), because a<sub>0</sub> was measured with it from the same SPARC data, and Li et al. (2018), whose fit limits the site follows, use it too. Older work often used the “standard” formula, which works the other way round: Newton’s pull is \(g_N = \mu(x)\,g\), with \(\mu(x) = x/\sqrt{1+x^2}\) and \(x = g/a_0\) (Famaey &amp; McGaugh 2012).</p>
              <p>The choice matters for single galaxies. Plain MOND’s χ<sup>2</sup><sub>r</sub> with each formula:</p>
              <table class="mini-table"><thead><tr><th>Galaxy</th><th>Standard</th><th>RAR (used)</th></tr></thead><tbody>__MOND_FORMULA_ROWS__</tbody></table>
              <p>So MOND’s formula was itself fitted to SPARC (one curve shared by 153 galaxies, not tuned to each), while the halo is fitted to each galaxy separately. Neither model meets this data completely fresh.</p>
            </details>
          </section>
        </div>
      </article>
      <article class="method-step" id="mScore" role="tabpanel" aria-labelledby="tab-mScore" hidden>
        <div class="ms-head"><span class="ms-n">4</span><div><h3>Score the fit</h3><p>How far each orange line misses the measured points, with their error bars as the ruler.</p></div></div>
        <div class="ms-body">
          <div class="ms-words">
            <p><b>For each point,</b> find the gap between the model and the measurement, divide it by that point’s error bar and square it. Add these up to get χ² (“chi-squared”). Squaring means misses above and below both count, and big misses count far more than small ones.</p>
            <p><b>Then divide by \(N - k\),</b> the number of points minus the number of values tuned to fit this galaxy. The result, χ<sup>2</sup><sub>r</sub>, is roughly the squared miss per point. About 1 means the curve misses by about one error bar: as close as the measurements allow.</p>
            <p><b>Why subtract k?</b> A model with more dials can always be bent closer to the data, so each dial counts against it. With standard values, k = 0 for visible matter only and for MOND at the measured a<sub>0</sub> (1 if you set a<sub>0</sub> yourself). It’s 2 for the halo (its mass and scale radius, even when set by hand). Best realistic fits tune more: k = __K_NFW_FIT__ for the halo and __K_MOND_FIT__ for MOND.</p>
            <p><b>Close, rough or poor.</b> The fit badge says Close fit below 2, Rough fit from 2 to 10 and Poor fit above 10. These cut-offs are this site’s own rule of thumb, not a published standard.</p>
            <p><b>Two scores, two jobs.</b> χ<sup>2</sup><sub>r</sub> says how close a curve is to the points: it’s the fit badge in the simulator. To say which idea fits <i>better</i>, the Scorecard uses AIC (Akaike 1974), which also charges each idea for the values it tuned and for any inputs it moved. The lower AIC wins, and a gap of more than 10 points is decisive.</p>
            <details class="fold" id="aicFold"><summary>How AIC works</summary><div class="fold-body">
              <p><b>Each value an idea tunes for itself costs 2 points,</b> so the halo, with its mass and concentration, starts 4 behind MOND. The inputs both ideas share (mass-to-light, distance, tilt) cost \(P\) instead, so they aren’t charged twice. Each idea uses whichever of its two fits (standard values or best realistic fit) scores lower.</p>
              <p><b>Only the gap matters.</b> Less than 2 points apart is too close to call, while a model 10 points behind is about 150 times less likely to be the better one (Burnham &amp; Anderson 2004).</p>
              <p><b>Why not χ²<sub>r</sub>?</b> It shows how close a fit is, but it isn’t a valid way to choose between models like these (Andrae, Schulze-Hartung &amp; Melchior 2010).</p>
              <p><b>Limits.</b> AIC assumes the error bars are right. A value that reached its wall wasn’t fully free to move.</p>
            </div></details>
          </div>
          <div class="ms-maths">
            <p class="eq-key"><b>Key:</b> \(V_\text{obs}\) = a measured speed; \(V_\text{model}\) = the model’s speed at the same radius; \(\sigma\) = that point’s error bar; \(\sum\) = add up over every measured point; \(N\) = the number of points; \(k\) = the number of values tuned to fit; \(\chi^2_r\) = reduced chi-squared.</p>
            <span class="eq">\[\chi^2=\sum_{\text{points}}\left(\frac{V_\text{obs}-V_\text{model}}{\sigma}\right)^2\]</span>
            <span class="eq">\[\chi^2_r=\frac{\chi^2}{N-k}\]</span>
            <p><b>Example.</b> Twenty points, each missed by exactly one error bar, give \(\chi^2 = 20\). With the halo’s two tuned values, \(\chi^2_r = 20/(20-2) \approx 1.1\).</p>
            <h4>Picking a winner: AIC</h4>
            <span class="eq">\[\text{AIC}=\chi^2+P+2k\]</span>
            <span class="eq">\[P=\sum_{\text{inputs moved}}\left(\frac{x-x_0}{\sigma_x}\right)^2\]</span>
            <p class="eq-key"><b>Key:</b> \(k\) = values the idea tunes for itself (2 for the halo: its mass and concentration; 0 for MOND); \(P\) = points paid for moving uncertain inputs; \(x\) = an input’s fitted value, \(x_0\) its usual value, \(\sigma_x\) its uncertainty. Textbook AIC is \(\chi^2 + 2k\); adding \(P\) is this site’s adaptation, so moving an input counts against a model (the points follow Li et al. 2018, 2020).</p>
            __AIC_EXAMPLE__
            <h4>Best realistic fits</h4>
            <p>Some inputs are uncertain for every galaxy. With the switch on, each model may move them away from their usual values to fit better, but every step costs points: one uncertainty away costs 1, two cost 4, three cost 9. Those points (\(P\)) count in AIC, so a value only moves if the better fit is worth it, and nothing goes past 3 uncertainties. Both ideas follow the same rules, the method published for SPARC (Li et al. 2018, 2020):</p>
            <table class="mini-table limits-table"><tbody>
              <tr><th scope="row">Disk mass-to-light</th><td>0.50 ± 0.1 dex (walls __ML_DISK_RANGE__)</td></tr>
              <tr><th scope="row">Bulge mass-to-light</th><td>0.70 ± 0.1 dex (walls __ML_BULGE_RANGE__)</td></tr>
              <tr><th scope="row">Distance and tilt</th><td>SPARC’s value ± its error (walls at 3 errors)</td></tr>
              <tr><th scope="row">Halo concentration</th><td>typical for its mass ± 0.11 dex (walls __C_RANGE__ × typical)</td></tr>
              <tr><th scope="row">MOND’s a<sub>0</sub></th><td>kept at 1.20 ×10⁻¹⁰ m/s²</td></tr>
            </tbody></table>
            <details class="fold"><summary>Where the rules come from</summary>
              <p><b>Mass-to-light:</b> 0.1 dex of scatter around SPARC’s standard values (McGaugh &amp; Schombert 2014; Li et al. 2018). <b>Distance and tilt:</b> SPARC’s own errors. <b>Concentration:</b> the scatter of simulated halos (Dutton &amp; Macciò 2014). A dex is a factor of 10, so 0.1 dex is about 26%.</p>
              <p><b>a<sub>0</sub>:</b> measured as 1.20 ± 0.02 (McGaugh, Lelli &amp; Schombert 2016). MOND says it’s the same in every galaxy, so the fits keep it there, as Li et al. (2018) do; they found that letting it change from galaxy to galaxy didn’t improve the fits.</p>
              <p><b>Why points, not hard limits?</b> Until 10 Dec 2026 each input could move 2 uncertainties and then stopped dead. That held MOND back more than the halo, because MOND has no halo to reshape when a galaxy needs a value just past the limit. Points let either idea go further if the data really need it, and the cost shows in its score.</p>
              <p><b>Distance</b> matters because a galaxy twice as far away as thought must be twice as wide and four times as bright to look the same. So every radius and every visible-matter V² changes with it.</p>
            </details>
            <details class="fold" id="rangeFold"><summary>What the small ± numbers mean</summary><div class="fold-body">
              <p>Each fitted value is followed by its likely range (1σ), which shows how far it could move and still fit about as well. Point at a range to see its two ends.</p>
              <p><b>How it’s found.</b> Hold the value a little away from its best fit, let every other value refit, and see how much worse the fit’s total (χ² plus the points paid) gets. The range ends where it has risen by 1, the standard rule for one value (Avni 1976).</p>
              <p><b>Poor fits.</b> If a model misses by more than the error bars, the rise used is χ²<sub>r</sub> instead, as if every error bar were bigger. That assumes the model has the right shape, so ranges on red (poor) fits are only a rough guide.</p>
              <p><b>Walls.</b> A range never goes past a wall, so it can be one-sided. A range that ends at a wall means the data alone would allow more.</p>
            </div></details>
          </div>
        </div>
        <p class="score-notes-title" id="scoreNotes">Before drawing conclusions</p>
        <ul class="score-notes">
          <li><b>A fair test</b>Every model starts from the same stars and gas. Each value a model tunes counts against it in the score, so extra freedom isn’t free.</li>
          <li><b>Only realistic values</b>Star masses that stellar models allow (McGaugh &amp; Schombert 2014), SPARC’s distances and tilts, and a typical halo (Dutton &amp; Macciò 2014). A fit can move them only by paying points, and never past 3 uncertainties; <span class="at-limit">at limit</span> means it reached that wall. MOND’s a<sub>0</sub> stays at the measured 1.20 × 10⁻¹⁰ m/s² (McGaugh, Lelli &amp; Schombert 2016).</li>
          <li><b>Why MOND often scores badly here</b>Some error bars are under 1 km/s (UGC 128), so a small steady miss adds up fast. MOND has no halo to reshape, so it can only close a gap by moving the uncertain inputs, and that costs points. The halo here is also just one shape (NFW); cored halos fit SPARC better still (Li et al. 2020).</li>
        </ul>
      </article>
      <article class="method-step" id="mOrbits" role="tabpanel" aria-labelledby="tab-mOrbits" hidden>
        <div class="ms-head"><span class="ms-n">5</span><div><h3>Watch stars move under that gravity</h3><p>The 3D view moves test stars under the model’s gravity for a billion years.</p></div></div>
        <div class="ms-body">
          <div class="ms-words">
            <p><b>Test stars</b> feel the model’s gravity but don’t pull on each other. There are 800 for NGC 3198, scaled with visible mass (200 to 2400): a display choice, since a real galaxy has billions.</p>
            <p><b>They start in balance.</b> Disk stars start on circular orbits at the measured speeds; bulge stars get random motions (a velocity dispersion) that hold the bulge up, much as pressure holds up a gas. With too little pull they drift outwards, and past 1.5 × the visible edge they count as ejected.</p>
            <p><b>The pull on each star</b> gives it an acceleration \(a = V_\text{model}(r)^2/r\) towards the centre, the same centripetal acceleration as in step 2.</p>
          </div>
          <div class="ms-maths">
            <h4>One small step at a time</h4>
            <p class="eq-key"><b>Key:</b> \(x\) = a star’s position; \(v\) = its velocity; \(a\) = its acceleration where it is now; \(\Delta t\) = one time step; \(x_\text{new}\), \(v_\text{new}\), \(a_\text{new}\) = the same after the step; in SUVAT, \(s\) = displacement, \(u\) = starting velocity and \(t\) = time.</p>
            <p>An orbit can’t be solved in one go, so the computer moves each star in small steps of \(\Delta t = 0.5\) Myr, 2000 times over 1 Gyr (the velocity-Verlet method). First it moves the star, using SUVAT’s \(s = ut + \tfrac12 at^2\) with \(u = v\) and \(t = \Delta t\):</p>
            <span class="eq">\[x_\text{new}=x+v\,\Delta t+\tfrac12 a\,\Delta t^2\]</span>
            <p>Then it works out the acceleration at the new position, \(a_\text{new}\), and updates the velocity using the average of the old and new accelerations, as in \(v = u + at\):</p>
            <span class="eq">\[v_\text{new}=v+\frac{a+a_\text{new}}{2}\,\Delta t\]</span>
            <details class="fold"><summary>Why this method?</summary>
              <p>Using only the old acceleration (Euler’s method) makes each step slightly wrong in a way that builds up, so the orbit’s energy drifts and stars slowly spiral in or out. Velocity-Verlet is symplectic, which means its energy error stays small and bounded instead of growing. So a star that leaves does so because of the physics, not the size of the step.</p>
            </details>
          </div>
        </div>
      </article>
      <article class="method-step ms-limits" id="mLimits" role="tabpanel" aria-labelledby="tab-mLimits" hidden>
        <div class="ms-head"><span class="ms-n" aria-hidden="true">!</span><div><h3>What this model leaves out</h3><p>The simplifications that matter most, so you can judge the results yourself.</p></div></div>
        <ul class="limits-grid">
          <li><b>A round pull</b>The 3D view treats the galaxy’s mass as a ball, though the disk is flat. The rotation curve uses SPARC’s own disk calculations and is unaffected; the stars’ bobbing is approximate.</li>
          <li><b>A softened centre</b>Near the centre the pull is smoothed over 0.5 to 1 kpc, so close passes don’t fling stars out. Beyond 2.8 softening lengths it’s exactly Newtonian (the GADGET-2 spline; Springel 2005).</li>
          <li><b>A smooth, round halo</b>The halo is perfectly smooth and stops at r<sub>200</sub>. In many small, faint galaxies, the speeds near the centre suggest a flatter middle than NFW’s (the cusp–core problem; de Blok 2010).</li>
          <li><b>Estimated star masses</b>Mass-to-light ratios are averages, not measured per galaxy. Best realistic fits vary them within limits.</li>
          <li><b>Hard limits</b>Best fits stop sharply at each range’s edge. With softer limits, Li et al. (2018) found acceptable MOND fits for most SPARC galaxies.</li>
          <li><b>Five galaxies</b>SPARC has 175. Five are in the simulator, to show the method; all 175 are scored on the <a href="#allGalaxies">Scorecard</a>, as numbers only.</li>
          <li><b>Drawn, not calculated</b>The glow, star spikes, purple halo cloud and MOND’s gold shading are visual aids. They change no numbers.</li>
          <li><b>Spiral arms are drawn on</b>The test stars don’t pull on each other, so they can’t form arms. The drawn arms follow density-wave theory (Lin &amp; Shu 1964): a slower pattern the stars pass through, lit mostly by young stars and absent in gas-poor disks. Their shape and speed are a visual choice.</li>
        </ul>
      </article>
    </section>
    <div class="method-panel" id="mSources" role="tabpanel" aria-labelledby="tab-mSources" hidden>
    <section class="refs" id="references" aria-labelledby="refsTitle">
      <h3 id="refsTitle">Sources</h3>
      <p class="refs-intro">Every source cited on this site, in Harvard style. Links open in a new tab.</p>
      <ul>
          <li>Akaike, H. (1974) ‘A new look at the statistical model identification’, <i>IEEE Transactions on Automatic Control</i>, 19(6), pp. 716–723. <a href="https://doi.org/10.1109/TAC.1974.1100705" target="_blank" rel="noopener">doi:10.1109/TAC.1974.1100705</a></li>
          <li>Andrae, R., Schulze-Hartung, T. and Melchior, P. (2010) <i>Dos and don’ts of reduced chi-squared</i>. arXiv:1012.3754 [Preprint]. Available at: <a href="https://arxiv.org/abs/1012.3754" target="_blank" rel="noopener">https://arxiv.org/abs/1012.3754</a></li>
          <li>Avni, Y. (1976) ‘Energy spectra of X-ray clusters of galaxies’, <i>The Astrophysical Journal</i>, 210, pp. 642–646. <a href="https://doi.org/10.1086/154870" target="_blank" rel="noopener">doi:10.1086/154870</a></li>
          <li>Bertone, G. and Hooper, D. (2018) ‘History of dark matter’, <i>Reviews of Modern Physics</i>, 90(4), 045002. <a href="https://doi.org/10.1103/RevModPhys.90.045002" target="_blank" rel="noopener">doi:10.1103/RevModPhys.90.045002</a></li>
          <li>Burnham, K.P. and Anderson, D.R. (2004) ‘Multimodel inference: understanding AIC and BIC in model selection’, <i>Sociological Methods &amp; Research</i>, 33(2), pp. 261–304. <a href="https://doi.org/10.1177/0049124104268644" target="_blank" rel="noopener">doi:10.1177/0049124104268644</a></li>
          <li>Clowe, D., Bradač, M., Gonzalez, A.H., Markevitch, M., Randall, S.W., Jones, C. and Zaritsky, D. (2006) ‘A direct empirical proof of the existence of dark matter’, <i>The Astrophysical Journal</i>, 648(2), pp. L109–L113. <a href="https://doi.org/10.1086/508162" target="_blank" rel="noopener">doi:10.1086/508162</a></li>
          <li>de Blok, W.J.G. (2010) ‘The core-cusp problem’, <i>Advances in Astronomy</i>, 2010, 789293. <a href="https://doi.org/10.1155/2010/789293" target="_blank" rel="noopener">doi:10.1155/2010/789293</a></li>
          <li>de Blok, W.J.G. and McGaugh, S.S. (1996) ‘Does low surface brightness mean low density?’, <i>The Astrophysical Journal</i>, 469(2), pp. L89–L92. <a href="https://doi.org/10.1086/310266" target="_blank" rel="noopener">doi:10.1086/310266</a></li>
          <li>Dey, A. et al. (2019) ‘Overview of the DESI Legacy Imaging Surveys’, <i>The Astronomical Journal</i>, 157(5), 168. NGC 3109’s photo on the Simulator’s galaxy card is a Legacy Surveys DR10 image (credit: Legacy Surveys / D. Lang, Perimeter Institute), since SDSS’s images don’t cover that part of the sky. <a href="https://doi.org/10.3847/1538-3881/ab089d" target="_blank" rel="noopener">doi:10.3847/1538-3881/ab089d</a></li>
          <li>Dutton, A.A. and Macciò, A.V. (2014) ‘Cold dark matter haloes in the Planck era: evolution of structural parameters for Einasto and NFW profiles’, <i>Monthly Notices of the Royal Astronomical Society</i>, 441(4), pp. 3359–3374. <a href="https://doi.org/10.1093/mnras/stu742" target="_blank" rel="noopener">doi:10.1093/mnras/stu742</a></li>
          <li>Famaey, B. and McGaugh, S.S. (2012) ‘Modified Newtonian Dynamics (MOND): observational phenomenology and relativistic extensions’, <i>Living Reviews in Relativity</i>, 15, 10. <a href="https://doi.org/10.12942/lrr-2012-10" target="_blank" rel="noopener">doi:10.12942/lrr-2012-10</a></li>
          <li>Freeman, K.C. (1970) ‘On the disks of spiral and S0 galaxies’, <i>The Astrophysical Journal</i>, 160, p. 811. <a href="https://doi.org/10.1086/150474" target="_blank" rel="noopener">doi:10.1086/150474</a></li>
          <li>Graham, A.W. and Worley, C.C. (2008) ‘Inclination- and dust-corrected galaxy parameters: bulge-to-disc ratios and size–luminosity relations’, <i>Monthly Notices of the Royal Astronomical Society</i>, 388(4), pp. 1708–1728. <a href="https://doi.org/10.1111/j.1365-2966.2008.13506.x" target="_blank" rel="noopener">doi:10.1111/j.1365-2966.2008.13506.x</a></li>
          <li>Hubble, E.P. (1926) ‘Extragalactic nebulae’, <i>The Astrophysical Journal</i>, 64, p. 321. <a href="https://doi.org/10.1086/143018" target="_blank" rel="noopener">doi:10.1086/143018</a></li>
          <li>Lelli, F., McGaugh, S.S. and Schombert, J.M. (2016) ‘SPARC: mass models for 175 disk galaxies with Spitzer photometry and accurate rotation curves’, <i>The Astronomical Journal</i>, 152(6), 157. <a href="https://doi.org/10.3847/0004-6256/152/6/157" target="_blank" rel="noopener">doi:10.3847/0004-6256/152/6/157</a></li>
          <li>Li, P., Lelli, F., McGaugh, S. and Schombert, J. (2018) ‘Fitting the radial acceleration relation to individual SPARC galaxies’, <i>Astronomy &amp; Astrophysics</i>, 615, A3. <a href="https://doi.org/10.1051/0004-6361/201732547" target="_blank" rel="noopener">doi:10.1051/0004-6361/201732547</a></li>
          <li>LZ Collaboration (Akerib, D.S. et al.) (2026) ‘Search for dark matter particle interactions in an extended nuclear recoil energy window with the LUX-ZEPLIN (LZ) experiment’. Preprint, not yet peer reviewed. <a href="https://arxiv.org/abs/2609.02823" target="_blank" rel="noopener">arXiv:2609.02823</a></li>
          <li>Lin, C.C. and Shu, F.H. (1964) ‘On the spiral structure of disk galaxies’, <i>The Astrophysical Journal</i>, 140, p. 646. <a href="https://doi.org/10.1086/147955" target="_blank" rel="noopener">doi:10.1086/147955</a></li>
          <li>McGaugh, S.S., Lelli, F. and Schombert, J.M. (2016) ‘Radial acceleration relation in rotationally supported galaxies’, <i>Physical Review Letters</i>, 117(20), 201101. <a href="https://doi.org/10.1103/PhysRevLett.117.201101" target="_blank" rel="noopener">doi:10.1103/PhysRevLett.117.201101</a></li>
          <li>McGaugh, S.S. and Schombert, J.M. (2014) ‘Color–mass-to-light-ratio relations for disk galaxies’, <i>The Astronomical Journal</i>, 148(5), 77. <a href="https://doi.org/10.1088/0004-6256/148/5/77" target="_blank" rel="noopener">doi:10.1088/0004-6256/148/5/77</a></li>
          <li>Milgrom, M. (1983) ‘A modification of the Newtonian dynamics as a possible alternative to the hidden mass hypothesis’, <i>The Astrophysical Journal</i>, 270, p. 365. <a href="https://doi.org/10.1086/161130" target="_blank" rel="noopener">doi:10.1086/161130</a></li>
          <li>Moster, B.P., Naab, T. and White, S.D.M. (2013) ‘Galactic star formation and accretion histories from matching galaxies to dark matter haloes’, <i>Monthly Notices of the Royal Astronomical Society</i>, 428(4), pp. 3121–3138. <a href="https://doi.org/10.1093/mnras/sts261" target="_blank" rel="noopener">doi:10.1093/mnras/sts261</a></li>
          <li>Navarro, J.F., Frenk, C.S. and White, S.D.M. (1996) ‘The structure of cold dark matter halos’, <i>The Astrophysical Journal</i>, 462, pp. 563–575. <a href="https://doi.org/10.1086/177173" target="_blank" rel="noopener">doi:10.1086/177173</a></li>
          <li>Planck Collaboration (2020) ‘Planck 2018 results. VI. Cosmological parameters’, <i>Astronomy &amp; Astrophysics</i>, 641, A6. <a href="https://doi.org/10.1051/0004-6361/201833910" target="_blank" rel="noopener">doi:10.1051/0004-6361/201833910</a></li>
          <li>Rubin, V.C., Ford, W.K. and Thonnard, N. (1980) ‘Rotational properties of 21 Sc galaxies with a large range of luminosities and radii, from NGC 4605 (R = 4 kpc) to UGC 2885 (R = 122 kpc)’, <i>The Astrophysical Journal</i>, 238, p. 471. <a href="https://doi.org/10.1086/158003" target="_blank" rel="noopener">doi:10.1086/158003</a></li>
          <li>Sloan Digital Sky Survey (2026) <i>Image use policy</i>. The other galaxy photos on the Simulator's galaxy card are SDSS colour images (CC BY 4.0), cut out with the Legacy Surveys viewer. Available at: <a href="https://www.sdss.org/collaboration/image-use-policy/" target="_blank" rel="noopener">sdss.org/collaboration/image-use-policy</a> (Accessed: 26 November 2026).</li>
          <li>Springel, V. (2005) ‘The cosmological simulation code GADGET-2’, <i>Monthly Notices of the Royal Astronomical Society</i>, 364(4), pp. 1105–1134. <a href="https://doi.org/10.1111/j.1365-2966.2005.09655.x" target="_blank" rel="noopener">doi:10.1111/j.1365-2966.2005.09655.x</a></li>
          <li>Williams, D.R. (2024) <i>Planetary fact sheet</i>. NASA Goddard Space Flight Center. <a href="https://nssdc.gsfc.nasa.gov/planetary/factsheet/" target="_blank" rel="noopener">nssdc.gsfc.nasa.gov/planetary/factsheet</a></li>
          <li>Zwicky, F. (1933) ‘Die Rotverschiebung von extragalaktischen Nebeln’, <i>Helvetica Physica Acta</i>, 6, pp. 110–127. Translated by H. Andernach (2017) as ‘The redshift of extragalactic nebulae’. <a href="https://arxiv.org/abs/1711.01693" target="_blank" rel="noopener">arXiv:1711.01693</a></li>
      </ul>
    </section>
    <div class="method-data">
      <p><b>Check the numbers yourself</b>Download the model on screen as two CSV files: the rotation curve and the stars’ time series.</p>
      <button type="button" id="exportCsv" class="export-btn" title="Download the time-series log and the rotation-curve model as two CSV files">Export raw data (CSV)</button>
    </div>
    </div>
    <nav class="page-next" aria-label="Next page"><a class="next-link" href="#puzzle">Back to the homepage <span class="next-arrow up" aria-hidden="true">↑</span></a></nav>
    </div>
  </main>
  <dialog class="quiz-admin" id="quizAdmin" aria-labelledby="quizAdminTitle">
    <div class="qa-head"><h2 id="quizAdminTitle">Quiz responses</h2><div class="qa-tools"><button type="button" class="quiz-btn ghost" id="qaCopy">Copy all as text</button><button type="button" class="quiz-btn ghost" id="qaClose">Close</button></div></div>
    <p class="qa-note">Saved in this browser only. Scores count the multiple-choice questions; mark each written answer out of 3 with its mark scheme (one mark per point). Marks save as you click.</p>
    <p class="qa-note" id="qaCopyNote" aria-live="polite" hidden></p>
    <textarea class="quiz-copy-text" id="qaCopyText" readonly rows="6" aria-label="All responses, to copy" hidden></textarea>
    <div id="qaList"></div>
  </dialog>
  <dialog class="tutorial-welcome" id="tutorialWelcome" aria-labelledby="welcomeTitle" aria-describedby="welcomeDescription">
    <div class="tutorial-eyebrow">Explore <span data-galaxy-name>__DEFAULT_GALAXY_NAME__</span></div>
    <h2 id="welcomeTitle">Welcome to the simulator</h2>
    <p id="welcomeDescription">A short hands-on tour: find the missing mass in a real galaxy’s rotation curve, then test dark matter and modified gravity against it. Skip it any time.</p>
    <div class="tutorial-welcome-actions"><button type="button" class="tutorial-primary" id="tutorialStart">Start simulator tutorial</button><button type="button" id="tutorialWelcomeSkip">I've been here before</button></div>
  </dialog>
  <div class="tutorial-done" id="tutorialDone" role="status" aria-labelledby="tutorialDoneTitle" hidden>
    <div class="tutorial-done-box">
      <div class="tutorial-done-orbit" aria-hidden="true"><i></i><i></i><i></i><b>✓</b></div>
      <h2 id="tutorialDoneTitle">Tutorial complete!</h2>
      <p>Now it’s yours: try other galaxies, switch between dark matter and MOND, or build your own.</p>
      <button type="button" class="tutorial-primary" id="tutorialDoneClose">Start exploring</button>
    </div>
  </div>
  <div class="tutorial-spotlight" id="tutorialSpotlight" aria-hidden="true" hidden>
    <span class="tutorial-tag" id="tutorialTag"></span>
    <svg class="tutorial-pointer" viewBox="0 0 28 34" aria-hidden="true"><path d="M3 2v23l6-5 4 10 5-2-4-10h8z" fill="#eaffff" stroke="#09212c" stroke-width="2" stroke-linejoin="round"/></svg>
  </div>
  <svg class="tutorial-dim" id="tutorialDim" aria-hidden="true"><mask id="tutorialDimMask"><rect width="100%" height="100%" fill="#fff"/><g id="tutorialDimHoles" fill="#000"></g></mask><rect width="100%" height="100%" mask="url(#tutorialDimMask)"/></svg>
  <aside class="tutorial-card" id="tutorialCard" aria-labelledby="tutorialTitle" hidden>
    <div class="tutorial-top"><span class="tutorial-eyebrow" id="tutorialProgress"></span><button type="button" class="tutorial-skip" id="tutorialSkip">Skip tutorial</button></div>
    <div class="tutorial-progress-track" aria-hidden="true"><div class="tutorial-progress-fill" id="tutorialProgressFill"></div></div>
    <div class="tutorial-content" id="tutorialContent" tabindex="0"><div aria-live="polite" aria-atomic="true"><h2 id="tutorialTitle" tabindex="-1"></h2><p id="tutorialText"></p><p class="tutorial-try" id="tutorialTry"></p></div></div>
    <div class="tutorial-sliders" id="tutorialSliders" hidden></div>
    <div class="tutorial-readout" id="tutorialReadout" aria-live="polite" hidden></div>
    <div class="tutorial-feedback" id="tutorialFeedback" hidden><span id="tutorialFeedbackText" role="status" aria-live="polite"></span><button type="button" class="tutorial-auto" id="tutorialAuto" aria-label="Go to the next slide now" title="Moving on in a few seconds. Press to go now." hidden>Next slide<span class="tutorial-clock" aria-hidden="true"><svg viewBox="0 0 20 20"><circle class="track" cx="10" cy="10" r="7"/><circle class="ring" id="tutorialAutoRing" cx="10" cy="10" r="7"/></svg><b id="tutorialAutoNum">5</b></span></button></div>
    <div class="tutorial-actions"><span class="tutorial-keys">← → to navigate</span><button type="button" id="tutorialBack">Back</button><button type="button" id="tutorialMore" hidden>Sandbox tutorial</button><button type="button" class="tutorial-primary" id="tutorialNext">Next</button></div>
  </aside>
  <!-- Plotly's basic bundle (scatter and bar, all the page draws): about a quarter of the full bundle's download. -->
  <script src="__PLOTLY_URL__"></script>
  <!-- KaTeX typesets the page's LaTeX once the page has loaded: \( \) inline, \[ \] on a line of its own. -->
  <script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.js"></script>
  <script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/contrib/auto-render.min.js" onload="renderMathInElement(document.body,{delimiters:[{left:'\\[',right:'\\]',display:true},{left:'\\(',right:'\\)',display:false}],throwOnError:false})"></script>
  <script src="https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"></script>
  <script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/shaders/CopyShader.js"></script>
  <script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/shaders/LuminosityHighPassShader.js"></script>
  <script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/postprocessing/EffectComposer.js"></script>
  <script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/postprocessing/RenderPass.js"></script>
  <script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/postprocessing/ShaderPass.js"></script>
  <script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/postprocessing/UnrealBloomPass.js"></script>
  <script>
__GALAXIES_JS__
  </script>
  <script>
    /* Lite visuals (Settings' "High-quality visuals" unticked, or chosen automatically on a slow device): the html
       element gets the class "lite", which turns off the page's glows, pulsing highlights, blur and motion, and the 3D
       view's bloom. Set here, before anything draws, from the choice remembered in this browser. calmMotion() is the
       one test the page's scripts use for "skip the animation": lite visuals or Settings' Reduce motion. */
    try{if(localStorage.getItem('galaxySimQuality')==='low')document.documentElement.classList.add('lite');}catch(e){}
    window.calmMotion=()=>document.documentElement.classList.contains('lite')||motionSetting.reduced();
    /* Runs before the simulator. If a library did not load (a network that blocks CDNs, or no internet) or the
       browser has WebGL turned off, say so plainly, show every page as one long scroll so the text still reads,
       and stop: the simulator below needs all of them. */
    (()=>{
      const canvas=document.createElement('canvas');
      let webgl=false;
      try{webgl=!!(window.WebGLRenderingContext&&(canvas.getContext('webgl2')||canvas.getContext('webgl')));}catch(err){}
      const missing=[];
      if(typeof Plotly==='undefined')missing.push('Plotly (graphs)');
      if(typeof THREE==='undefined'||!THREE.EffectComposer||!THREE.UnrealBloomPass)missing.push('Three.js (3D view)');
      if(!missing.length&&webgl)return;
      window.SIM_UNAVAILABLE=missing.length?`couldn’t load ${missing.join(' and ')}`:'WebGL is turned off in this browser';
      const note=document.createElement('div');
      note.className='load-failed';note.setAttribute('role','alert');
      note.innerHTML=`<b>The interactive simulator couldn’t start:</b> ${window.SIM_UNAVAILABLE}.`+(missing.length
        ?'These load from the internet, so a school or work network may be blocking them. Try another network, or reload.'
        :'Try another browser, or turn on hardware acceleration in this one.')+' The explanations below still work.';
      document.body.classList.add('sim-unavailable');
      document.querySelector('main').prepend(note);
    })();
  </script>
  <script>
    if(window.SIM_UNAVAILABLE)throw new Error('Simulator not started: '+window.SIM_UNAVAILABLE); // see the check above
    document.querySelectorAll('details').forEach(details=>{
      const summary=details.querySelector('summary');
      const content=summary.nextElementSibling;
      let animation=null, targetOpen=details.open;
      function updateDisclosure(){
        const opening=!targetOpen;
        targetOpen=opening;
        const height=details.open?content.getBoundingClientRect().height:0;
        const opacity=details.open?Number(getComputedStyle(content).opacity):0;
        if(animation){
          animation.cancel();
          animation=null;
          content.style.overflow='';
        }
        details.open=true;
        content.inert=!opening;
        if(calmMotion()){
          details.open=opening;
          content.inert=false;
          return;
        }
        content.style.overflow='hidden';
        animation=content.animate(
          [{height:height+'px',opacity},{height:(opening?content.scrollHeight:0)+'px',opacity:opening?1:0}],
          {duration:opening?350:200,easing:'ease',fill:'both'}
        );
        animation.onfinish=()=>{
          details.open=opening;
          content.inert=false;
          content.style.overflow='';
          animation.cancel();
          animation=null;
        };
      }
      summary.addEventListener('click',event=>{
        event.preventDefault();
        updateDisclosure();
      });
    });
    const DATA = __DATA_JSON__;
    // GALAXIES (the inlined galaxies.js above) holds one SPARC rotation curve per preset galaxy.
    // Best realistic fits switch: off, every model uses SPARC's standard values (the halo fit tunes only the halo);
    // on, the NFW and MOND best fits also tune M/L, distance and tilt under the same rules (points for each step, walls at 3σ).
    let bestFits = false;
    const nfwFitOf = galaxy => galaxy.best_fit[bestFits ? 'nfw' : 'nfw_standard'];
    const haloDefaultsOf = galaxy => ({massT: nfwFitOf(galaxy).m200_msun / 1e12, scaleRadius: nfwFitOf(galaxy).scale_radius_kpc});
    let activeGalaxy = GALAXIES[DATA.default_galaxy_id];
    let DEFAULTS = haloDefaultsOf(activeGalaxy);
    let customActive = false; // true while the Custom Sandbox, not a SPARC preset, drives the physics
    let customModel = null; // PhysicsEngine circular-speed functions of the sandbox galaxy
    let customGridRmax = null; // R_max of the sandbox's radius grid (null while a preset's SPARC data are loaded)
    const G = 4.30091e-6;
    const H0 = 0.07;
    const BG = '#050910';
    const GRID = '#1c2936';
    const textColor = '#b8c4d6';
    const SIM_TOTAL_TIME_MYR = 1000.0;
    const SIM_DT_MYR = 1.0;
    const frameCount = 1001; // 0 to 1000 Myr (1 Gyr)
    const SUBSTEPS = 2; // 2 Velocity-Verlet substeps per 1 Myr frame
    const DT_SUB = SIM_DT_MYR / SUBSTEPS;
        const KM_S_TO_KPC_MYR = 0.0010227121650537077;

        /* ---------- Physics engine: gravitational potentials of a custom galaxy ----------
           Pure functions of the anatomy sliders (no DOM). Each component contributes its circular speed
           V_c^2 = R dPhi/dR in (km/s)^2, and the components add in quadrature:
             stellar disk, gas  exponential disks, Sigma(R) = Sigma_0 exp(-R/R_s) cut at R_max. Inside R_max: Freeman's (1970)
                                Bessel-function solution for the infinite disk, minus the annulus beyond R_max (a sum of
                                softened elliptic-integral rings). Outside R_max: the rings out to R_max.
             bulge              Hernquist sphere, Phi = -G M / (r + r_b), so V_c^2 = G M r / (r + r_b)^2.
           The halo baseline couples to the stellar mass through the Moster et al. (2013) stellar-to-halo mass relation
           (inverted for M200) and the Dutton & Maccio (2014) mass-concentration relation (giving the NFW scale radius). */
        const PhysicsEngine=(()=>{
            const TWO_PI=2*Math.PI;
            const RHO_CRIT=3*H0*H0/(8*Math.PI*G);
            const GAS_SCALE_RATIO=3; // the gas disk is this many times more extended than the stellar disk
            let ellipK=0,ellipE=0;
            // Complete elliptic integrals K(m) and E(m), m = k^2, by the arithmetic-geometric mean.
            function ellipticKE(m){
                let a=1,b=Math.sqrt(1-m),sum=m/2,weight=1;
                for(let i=0;i<40;i++){
                    const c=(a-b)/2,next=(a+b)/2;
                    b=Math.sqrt(a*b);a=next;
                    sum+=weight*c*c;weight*=2;
                    if(c<1e-16*a)break;
                }
                ellipK=Math.PI/(2*a);ellipE=ellipK*(1-sum);
            }
            // Modified Bessel functions (Abramowitz & Stegun 9.8.1-9.8.8, relative error ~1e-7).
            const poly=(t,c)=>{let s=0;for(let i=c.length-1;i>=0;i--)s=s*t+c[i];return s;};
            const I0_SMALL=[1,3.5156229,3.0899424,1.2067492,0.2659732,0.0360768,0.0045813];
            const I0_LARGE=[0.39894228,0.01328592,0.00225319,-0.00157565,0.00916281,-0.02057706,0.02635537,-0.01647633,0.00392377];
            const I1_SMALL=[0.5,0.87890594,0.51498869,0.15084934,0.02658733,0.00301532,0.00032411];
            const I1_LARGE=[0.39894228,-0.03988024,-0.00362018,0.00163801,-0.01031555,0.02282967,-0.02895312,0.01787654,-0.00420059];
            const K0_SMALL=[-0.57721566,0.42278420,0.23069756,0.03488590,0.00262698,0.00010750,0.00000740];
            const K0_LARGE=[1.25331414,-0.07832358,0.02189568,-0.01062446,0.00587872,-0.00251540,0.00053208];
            const K1_SMALL=[1,0.15443144,-0.67278579,-0.18156897,-0.01919402,-0.00110404,-0.00004686];
            const K1_LARGE=[1.25331414,0.23498619,-0.03655620,0.01504268,-0.00780353,0.00325614,-0.00068245];
            const besselI0=x=>x<3.75?poly((x/3.75)**2,I0_SMALL):Math.exp(x)/Math.sqrt(x)*poly(3.75/x,I0_LARGE);
            const besselI1=x=>x<3.75?x*poly((x/3.75)**2,I1_SMALL):Math.exp(x)/Math.sqrt(x)*poly(3.75/x,I1_LARGE);
            const besselK0=x=>x<=2?-Math.log(x/2)*besselI0(x)+poly((x/2)**2,K0_SMALL):Math.exp(-x)/Math.sqrt(x)*poly(2/x,K0_LARGE);
            const besselK1=x=>x<=2?Math.log(x/2)*besselI1(x)+poly((x/2)**2,K1_SMALL)/x:Math.exp(-x)/Math.sqrt(x)*poly(2/x,K1_LARGE);
            // Gauss-Legendre nodes and weights on [-1, 1].
            function gaussLegendre(n){
                const x=new Float64Array(n),w=new Float64Array(n);
                for(let i=0;i<n;i++){
                    let z=Math.cos(Math.PI*(i+0.75)/(n+0.5)),dp=1;
                    for(let it=0;it<100;it++){
                        let p1=1,p2=0;
                        for(let j=0;j<n;j++){const p3=p2;p2=p1;p1=((2*j+1)*z*p2-j*p3)/(j+1);}
                        dp=n*(z*p1-p2)/(z*z-1);
                        const dz=p1/dp;z-=dz;
                        if(Math.abs(dz)<1e-15)break;
                    }
                    x[i]=z;w[i]=2/((1-z*z)*dp*dp);
                }
                return{x,w};
            }
            const GL=gaussLegendre(10),PANELS=7;
            // (dPhi/dR)/G for a thin ring of unit mass and radius a, seen at in-plane radius R with Plummer softening eps.
            // Positive pulls inwards. Phi_ring = -(2/pi) K(m) / sqrt(s), s = (a+R)^2 + eps^2, m = 4aR/s.
            function ringGradient(a,R,eps2){
                const s=(a+R)*(a+R)+eps2,m=4*a*R/s;
                ellipticKE(m);
                const mc=1-m,dm=4*a*(a*a-R*R+eps2)/(s*s);
                const dK=m<1e-6?Math.PI/8*(1+9*m/16):(ellipE-mc*ellipK)/(2*m*mc);
                const root=Math.sqrt(s);
                return -(2/Math.PI)*(dK*dm/root-ellipK*(a+R)/(s*root));
            }
            // Composite Gauss-Legendre nodes on [lo, hi]: visit(a, weight) for each, with panels that shrink geometrically
            // towards sharpEnd, where the ring kernel is sharpest.
            function forEachRingNode(lo,hi,sharpEnd,visit){
                let far=hi-lo;
                for(let p=0;p<PANELS;p++){
                    const near=p===PANELS-1?0:far/2;
                    const from=sharpEnd==='high'?hi-far:lo+near,to=sharpEnd==='high'?hi-near:lo+far;
                    const mid=(from+to)/2,half=(to-from)/2;
                    for(let i=0;i<GL.x.length;i++)visit(mid+half*GL.x[i],GL.w[i]*half);
                    far=near;
                }
            }
            // Outside a disk, its ring kernels at radius R depend only on R, the disk's edge and the softening, not on its
            // mass or scale length, so they are kept: dragging the disk size (or the gas, which shares the edge) reuses
            // them instead of recomputing the elliptic integrals. Same numbers, several times faster.
            const OUTER_KERNEL_CACHE_MAX=8192;
            const outerKernels={key:'',byR:new Map()};
            function outerKernel(R,rMax,eps2){
                const key=rMax+'|'+eps2;
                if(outerKernels.key!==key||outerKernels.byR.size>=OUTER_KERNEL_CACHE_MAX){outerKernels.key=key;outerKernels.byR.clear();}
                let kernel=outerKernels.byR.get(R);
                if(!kernel){
                    kernel=new Float64Array(PANELS*GL.x.length);let n=0;
                    forEachRingNode(0,rMax,'high',a=>{kernel[n++]=ringGradient(a,R,eps2);});
                    outerKernels.byR.set(R,kernel);
                }
                return kernel;
            }
            // Exponential disk of the given mass inside r_max (so the slider is the mass actually present).
            function exponentialDisk(mass,scale,rMax,eps){
                const xm=rMax/scale,sigma0=mass/(TWO_PI*scale*scale*(1-(1+xm)*Math.exp(-xm)));
                const eps2=eps*eps;
                // integral of 2 pi a Sigma(a) (dPhi_ring/dR)/G over [lo, hi] (forEachRingNode)
                function ringSum(R,lo,hi,sharpEnd){
                    let sum=0;
                    forEachRingNode(lo,hi,sharpEnd,(a,weight)=>{sum+=weight*a*Math.exp(-a/scale)*ringGradient(a,R,eps2);});
                    return TWO_PI*sigma0*sum;
                }
                // The same sum over the whole disk, seen from outside it: the nodes, and so these weight x a x exp(-a/R_s)
                // terms, are the same for every R, and the ring kernels come from outerKernel.
                let outerTerms=null;
                function outerRingSum(R){
                    if(!outerTerms){
                        outerTerms=new Float64Array(PANELS*GL.x.length);let n=0;
                        forEachRingNode(0,rMax,'high',(a,weight)=>{outerTerms[n++]=weight*a*Math.exp(-a/scale);});
                    }
                    const kernel=outerKernel(R,rMax,eps2);
                    let sum=0;
                    for(let n=0;n<kernel.length;n++)sum+=outerTerms[n]*kernel[n];
                    return TWO_PI*sigma0*sum;
                }
                function vSq(R){
                    if(!(R>0))return 0;
                    if(R<rMax){
                        const y=R/(2*scale);
                        const freeman=4*Math.PI*G*sigma0*scale*y*y*(besselI0(y)*besselK0(y)-besselI1(y)*besselK1(y));
                        return Math.max(0,freeman-G*R*ringSum(R,rMax,rMax+16*scale,'low'));
                    }
                    return Math.max(0,G*R*outerRingSum(R));
                }
                return{sigma0,vSq};
            }
            // Circular-speed functions (km/s squared) of a galaxy with the given anatomy.
            function buildGalaxy(anatomy,eps){
                const stars=exponentialDisk(anatomy.diskMass,anatomy.diskScale,anatomy.rMax,eps);
                const gas=exponentialDisk(anatomy.gasMass,GAS_SCALE_RATIO*anatomy.diskScale,anatomy.rMax,eps);
                const bulgeMass=anatomy.bulgeMass>0?anatomy.bulgeMass:0,rb=anatomy.bulgeRadius;
                const bulgeSq=r=>bulgeMass>0?G*bulgeMass*r/((r+rb)*(r+rb)):0;
                return{diskSq:stars.vSq,gasSq:gas.vSq,bulgeSq,vSq:r=>stars.vSq(r)+gas.vSq(r)+bulgeSq(r)};
            }
            // Moster et al. (2013), z = 0: M*/M_h = 2 N [(M_h/M_1)^-beta + (M_h/M_1)^gamma]^-1.
            const SHMR={logM1:11.59,norm:0.0351,beta:1.376,gamma:0.608};
            function stellarMassOfHalo(m200){
                const x=m200/10**SHMR.logM1;
                return m200*2*SHMR.norm/(x**-SHMR.beta+x**SHMR.gamma);
            }
            function haloMassFromStellar(mStar){
                let lo=7,hi=16;
                for(let i=0;i<60;i++){const mid=(lo+hi)/2;if(stellarMassOfHalo(10**mid)<mStar)lo=mid;else hi=mid;}
                return 10**((lo+hi)/2);
            }
            // Dutton & Maccio (2014): log10 c200 = 0.905 - 0.101 log10(M200 / (10^12 h^-1 Msun)), with h = 0.7.
            const concentrationOf=m200=>10**(0.905-0.101*Math.log10(m200/(1e12/0.7)));
            const virialRadius=m200=>Math.cbrt(3*m200/(4*Math.PI*200*RHO_CRIT));
            function baselineHalo(stellarMass){
                const m200=haloMassFromStellar(stellarMass);
                return{m200,scaleRadius:virialRadius(m200)/concentrationOf(m200)};
            }
            // Rough anatomy of a SPARC galaxy from its mass-model speeds; it only shapes the 3D star population.
            function anatomyFromRotation(rotation,upsilonDisk,upsilonBulge){
                const r=rotation.radius_kpc,n=r.length,rLast=r[n-1];
                const vDisk=rotation.v_disk_kms.map(Math.abs),vBulge=rotation.v_bulge_kms.map(Math.abs);
                let peak=0;
                for(let i=1;i<n;i++)if(vDisk[i]>vDisk[peak])peak=i;
                // An exponential disk's speed peaks at 2.16 R_d, where V^2 = 0.3872 G M / R_d (Freeman 1970).
                const diskScale=r[peak]/2.16,diskMass=upsilonDisk*vDisk[peak]**2*diskScale/(0.3872*G);
                // A spherical bulge's enclosed mass is V^2 r / G; its Hernquist half-mass radius is (1 + sqrt 2) r_b.
                const enclosed=r.map((x,i)=>upsilonBulge*vBulge[i]**2*x/G),bulgeMass=enclosed[n-1];
                let halfRadius=r[0];
                for(let i=0;i<n;i++){
                    if(enclosed[i]>=bulgeMass/2){
                        const previous=i>0?i-1:0,span=enclosed[i]-enclosed[previous]||1;
                        halfRadius=i>0?r[previous]+(r[i]-r[previous])*(bulgeMass/2-enclosed[previous])/span:r[0];
                        break;
                    }
                }
                const gasMass=rotation.v_gas_kms[n-1]**2*rLast/G;
                return{diskMass,diskScale,rMax:rLast,bulgeMass:bulgeMass>1e6?bulgeMass:0,bulgeRadius:Math.max(0.05,halfRadius/(1+Math.SQRT2)),gasMass};
            }
            return{buildGalaxy,baselineHalo,anatomyFromRotation,GAS_SCALE_RATIO};
        })();

        /* ---------- Test-star population ----------
           The 800-star NGC 3198 disk is the template: other galaxies scale it with their visible mass (starCountFor).
           Each star owns fixed random numbers (STAR_SEEDS), so moving a slider slides the stars smoothly instead of
           reshuffling them. Stars are ordered bulge first, then disk. */
        const PM=DATA.particle_model;
        const MAX_STARS=PM.max_count,MIN_BULGE_STARS=12,MIN_DISK_STARS=24,BULGE_ROTATION=0.3;
        const GALAXY={scaleHeight:0.15,diskMin:0.45,bulgeMin:0.1,blackHoleRadius:0.16};
        function mulberry32(seed){return()=>{seed|=0;seed=seed+0x6D2B79F5|0;let t=Math.imul(seed^seed>>>15,1|seed);
            t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296;};}
        // Box-Muller transform: converts pairs of uniform random numbers to standard normal distribution
        function boxMuller(mean,stdDev,rng){
            let u1=rng();
            while(u1<=1e-15)u1=rng();
            const u2=rng();
            return mean+stdDev*Math.sqrt(-2.0*Math.log(u1))*Math.cos(2.0*Math.PI*u2);
        }
        // Fixed uniform and Gaussian random numbers for every star the page can ever show.
        const STAR_SEEDS=(()=>{
            const rng=mulberry32(3198),uniform=new Float32Array(MAX_STARS*4),gauss=new Float32Array(MAX_STARS*4);
            for(let i=0;i<MAX_STARS*4;i++){uniform[i]=rng();gauss[i]=boxMuller(0,1,rng);}
            return{uniform,gauss};
        })();
        const starCountFor=(visibleMass,templateMass)=>Math.max(PM.min_count,Math.min(PM.max_count,
            Math.round(PM.base_count*Math.pow(visibleMass/templateMass,PM.count_exponent))));
        const visibleMassOf=anatomy=>anatomy.diskMass+anatomy.bulgeMass+anatomy.gasMass;
        const presetAnatomy=galaxy=>PhysicsEngine.anatomyFromRotation(galaxy.rotation,DATA.upsilon_disk,DATA.upsilon_bulge);
        const PRESET_TEMPLATE_MASS=visibleMassOf(presetAnatomy(GALAXIES[DATA.default_galaxy_id]));
        // The sandbox template is its own slider defaults, an NGC 3198-like galaxy.
        const sandboxTemplateMass=()=>['sbDiskMass','sbBulgeMass','sbGasMass'].reduce((sum,id)=>sum+Number(document.getElementById(id).defaultValue),0);
        // Radius enclosing the fraction u of an exponential disk's stars (cumulative 1-(1+x)e^-x, x = R/R_d) between rMin and rMax.
        function diskRadius(u,scale,rMin,rMax){
            const cdf=x=>1-(1+x)*Math.exp(-x),c0=cdf(rMin/scale),target=c0+u*(cdf(rMax/scale)-c0);
            let lo=rMin/scale,hi=rMax/scale;
            for(let i=0;i<40;i++){const mid=(lo+hi)/2;if(cdf(mid)<target)lo=mid;else hi=mid;}
            return scale*(lo+hi)/2;
        }
        // Radius enclosing the fraction u of a Hernquist bulge's stars (cumulative (r/(r+a))^2) between rMin and rMax.
        function hernquistRadius(u,a,rMin,rMax){
            const fraction=r=>(r/(r+a))**2,f0=fraction(rMin),s=Math.sqrt(f0+u*(fraction(rMax)-f0));
            return a*s/(1-s);
        }
        // Positions of `count` stars for an anatomy: an exponential disk to R_max and, when there is a bulge, a
        // spheroidal Hernquist cluster (its share of the stars follows its share of the stellar mass).
        function generatePopulation(anatomy,count){
            let bulgeCount=0;
            if(anatomy.bulgeMass>0){
                const share=anatomy.bulgeMass/(anatomy.diskMass+anatomy.bulgeMass);
                bulgeCount=Math.min(count-MIN_DISK_STARS,Math.max(MIN_BULGE_STARS,Math.round(count*share)));
            }
            const bulgeCut=Math.min(anatomy.rMax,25*anatomy.bulgeRadius);
            const u=STAR_SEEDS.uniform,g=STAR_SEEDS.gauss,list=new Array(count);
            for(let k=0;k<count;k++){
                const phi=2*Math.PI*u[4*k+1],kick=[g[4*k+1],g[4*k+2],g[4*k+3]];
                if(k<bulgeCount){
                    const r=hernquistRadius(u[4*k],anatomy.bulgeRadius,GALAXY.bulgeMin,bulgeCut);
                    const cosT=2*u[4*k+2]-1,sinT=Math.sqrt(1-cosT*cosT);
                    list[k]={kind:'bulge',seed:k,position:[r*sinT*Math.cos(phi),r*sinT*Math.sin(phi),r*cosT],radius:r,kick,colorSeed:u[4*k+3]};
                }else{
                    const R=diskRadius(u[4*k],anatomy.diskScale,GALAXY.diskMin,anatomy.rMax);
                    list[k]={kind:'disk',seed:k,position:[R*Math.cos(phi),R*Math.sin(phi),g[4*k]*GALAXY.scaleHeight],radius:R,kick,colorSeed:u[4*k+3]};
                }
            }
            // Number the stars from the centre outwards (by starting distance), so star 1 is innermost and the last is outermost.
            // seed keeps each star's draw number, so the orbit blend (swapOrbits) can follow a star when the order changes.
            list.sort((a,b)=>Math.hypot(...a.position)-Math.hypot(...b.position));
            return{particles:list,bulgeCount,bulgeCut};
        }
        /* ---------- Active galaxy: SPARC rotation curve ----------
           galaxies.js stores the raw SPARC columns. loadGalaxyData() rebuilds every array below for the chosen
           galaxy, so the rest of the page reads radii / vObs / vBary without knowing which galaxy is active. */
        const mlState={disk:DATA.upsilon_disk,bulge:DATA.upsilon_bulge};
        /* A best fit may also use a distance and tilt (inclination) within SPARC's errors. As factors on SPARC's values:
           f = D / D_SPARC scales the radii and the squared visible-matter speeds; s = sin(i_SPARC) / sin(i) scales the
           measured speeds. The page keeps SPARC's points where they are and divides the model by s instead, which gives
           the same chi-squared (see _chi_squared in the generator). SPARC_FRAME (f = s = 1) is SPARC's own values. */
        const SPARC_FRAME={f:1,s:1};
        let fitFrame=SPARC_FRAME;
        const frameOf=(galaxy,fit)=>fit?{f:fit.distance_mpc/galaxy.catalogue.distance_mpc,
            s:Math.sin(galaxy.catalogue.inclination_deg*Math.PI/180)/Math.sin(fit.inclination_deg*Math.PI/180)}:SPARC_FRAME;
        let rotationRows=[],radii=[],vObs=[],obsV=[],obsErr=[],vBary=[];
        function sparcRowsOf(galaxy){
            const t=galaxy.rotation;
            return t.radius_kpc.map((radius,i)=>{
                const gas=t.v_gas_kms[i];
                return{radius_kpc:radius,observed_kms:Math.abs(t.v_obs_kms[i]),error_kms:Math.abs(t.v_obs_err_kms[i]),
                    gas_kms:Math.abs(gas),gas_sq:gas*Math.abs(gas),disk_kms:Math.abs(t.v_disk_kms[i]),bulge_kms:Math.abs(t.v_bulge_kms[i])};
            });
        }
        // Visible-matter speed at each SPARC row for the given disk and bulge mass-to-light ratios (the gas term keeps its sign).
        const sparcBaryons=(rows,ud,ub,frame=SPARC_FRAME)=>rows.map(p=>Math.sqrt(frame.f*Math.max(0,p.gas_sq+ud*p.disk_kms**2+ub*p.bulge_kms**2))/frame.s);
        const baryonsFor=(ud,ub)=>customActive&&customModel
            ?rotationRows.map(p=>Math.sqrt(customModel.vSq(p.radius_kpc)))
            :sparcBaryons(rotationRows,ud,ub,fitFrame);
        function loadGalaxyData(galaxy){
            rotationRows=sparcRowsOf(galaxy);
            radii=rotationRows.map(p=>p.radius_kpc);
            vObs=rotationRows.map(p=>p.observed_kms);
            obsV=vObs.slice();
            obsErr=rotationRows.map(p=>p.error_kms);
            vBary=baryonsFor(mlState.disk,mlState.bulge);
        }
        loadGalaxyData(activeGalaxy);
        // The Custom Sandbox galaxy is imaginary, so it has no measured speeds: its curves are drawn on an even
        // grid of 60 radii out to 1.25 x R_max instead of at a SPARC galaxy's data radii. A few extra radii inside
        // the first grid step (CUSTOM_GRID_INNER, as fractions of that step) let the curve start right at the centre,
        // where every speed goes to zero, instead of jumping in at the first step. r = 0 itself is left out, since
        // some speed and gravity formulas divide by r.
        const CUSTOM_GRID_INNER=[0.05,0.25,0.5,0.75];
        function loadCustomGrid(rMax){
            const n=60,rEnd=1.25*rMax,step=rEnd/n;
            const gridRadii=[...CUSTOM_GRID_INNER.map(f=>f*step),...Array.from({length:n},(_,i)=>step*(i+1))];
            rotationRows=gridRadii.map(r=>({radius_kpc:r,observed_kms:0,error_kms:0,gas_kms:0,gas_sq:0,disk_kms:0,bulge_kms:0}));
            radii=rotationRows.map(p=>p.radius_kpc);
            vObs=radii.map(()=>0);obsV=vObs.slice();obsErr=vObs.slice();
            vBary=radii.map(()=>0);
        }
        function observedVelocity(radius){
            const last=radii.length-1;
            if(radius<=radii[0])return vObs[0]*radius/radii[0];
            if(radius>=radii[last])return vObs[last];
            let low=0,high=last;
            while(high-low>1){const m=(low+high)>>1;if(radii[m]<=radius)low=m;else high=m;}
            return vObs[low]+(radius-radii[low])/(radii[high]-radii[low])*(vObs[high]-vObs[low]);
        }
        function nfwVelocityModel(massSolar,scaleRadius,frame=SPARC_FRAME) {
            if(massSolar<=0)return ()=>0;
            const rhoCrit=3*H0*H0/(8*Math.PI*G);
            const r200=Math.cbrt(3*massSolar/(4*Math.PI*200*rhoCrit));
            const shape=x=>x<=0?0:Math.log1p(x)-x/(1+x);
            const fc=Math.max(shape(r200/scaleRadius),1e-12);
            return radius=>{
                const r=radius*frame.f;
                if(r<=0)return 0;
                const enclosed=r>=r200?massSolar:massSolar*shape(r/scaleRadius)/fc;
                return Math.sqrt(G*enclosed/r)/frame.s;
            };
        }
        function haloCurve(massT,scaleRadius) {return radii.map(nfwVelocityModel(massT*1e12,scaleRadius,fitFrame));}
        const M_PER_KPC = 3.08567758e19;
        const MOND_A0_DEFAULT = 1.2e-10; // m/s^2
        let MOND_A0 = MOND_A0_DEFAULT;
        let mondMode = false;
        // SI calculation with the RAR interpolating function, g = g_N / (1 − e^−√(g_N/a₀)) (McGaugh, Lelli & Schombert 2016,
        // eq. 4), the form a₀ was measured with. −expm1(−x) is 1 − e^−x without rounding loss when x is tiny.
        function mondVelocity(vBarKms, rKpc, a0 = MOND_A0) {
            const rM = rKpc * M_PER_KPC, vMs = vBarKms * 1000;
            if (rM <= 0 || vMs <= 0) return 0;
            const gN = vMs * vMs / rM;
            const g = gN / -Math.expm1(-Math.sqrt(gN / a0));
            return Math.sqrt(g * rM) / 1000;
        }
        // MOND prediction drawn against SPARC's points, for a drawn visible-matter speed and a best fit's distance and tilt.
        const mondModelVelocity = (vBarKms, rKpc, a0 = MOND_A0, frame = fitFrame) => mondVelocity(vBarKms * frame.s, rKpc * frame.f, a0) / frame.s;
        // Velocity added on top of the baryons (in quadrature): NFW halo, or the MOND boost.
        function extraVelocityModel(massSolar, scaleRadius, vbOf) {
            if (!mondMode) return nfwVelocityModel(massSolar, scaleRadius, fitFrame);
            return radius => {
                if (radius <= 0) return 0;
                const vb = vbOf(radius), vm = mondModelVelocity(vb, radius);
                return Math.sqrt(Math.max(vm * vm - vb * vb, 0));
            };
        }
        // Baryonic circular speed: the custom galaxy's engine table, or the SPARC mass model interpolated at the data radii.
        let customBaryonTable=null;
        function baryonicVelocity(radius) {
            if(customActive&&customBaryonTable){
                const t=radius*INV_DR_TABLE;
                if(t>=ACCEL_TABLE_SIZE-1)return Math.sqrt(customBaryonTable[ACCEL_TABLE_SIZE-1]*R_MAX_TABLE/radius);
                const i=t|0,f=t-i;
                return Math.sqrt(customBaryonTable[i]+f*(customBaryonTable[i+1]-customBaryonTable[i]));
            }
            if(radius<=radii[0])return vBary[0]*radius/radii[0];
            const last=radii.length-1;
            if(radius>=radii[last])return vBary[last]*Math.sqrt(radii[last]/radius);
            let low=0,high=last;
            while(high-low>1){const middle=Math.floor((low+high)/2);if(radii[middle]<=radius)low=middle;else high=middle;}
            const fraction=(radius-radii[low])/(radii[high]-radii[low]);
            return vBary[low]+fraction*(vBary[high]-vBary[low]);
        }

        // Radial acceleration tables: a = -k(r) r_vec (k in 1/Myr^2) for the total potential of baryons + halo.
        const ACCEL_TABLE_SIZE = 2048;
        const R_MAX_TABLE = 160.0;
        const INV_DR_TABLE = (ACCEL_TABLE_SIZE - 1) / R_MAX_TABLE;
        const DR_TABLE = R_MAX_TABLE / (ACCEL_TABLE_SIZE - 1);
        const SOFTENING_SPLINE = 2.8; // the cubic-spline force is exactly Newtonian beyond 2.8 epsilon (Plummer-equivalent epsilon)
        // Gravitational softening: the fraction of the Newtonian force left at u = r / (2.8 epsilon), which smooths the
        // dense centre so no star meets a force singularity or a time step too coarse for its orbit.
        function softeningFactor(u) {
            if (u >= 1) return 1;
            const u3 = u * u * u;
            return (u < 0.5
                ? 10.666666666667 + u * u * (32 * u - 38.4)
                : 21.333333333333 - 48 * u + 38.4 * u * u - 10.666666666667 * u3 - 0.066666666667 / u3) * u3;
        }
        // A pure disk gets the smallest softening; with a bulge it follows the bulge's scale radius within the allowed range.
        const softeningFor = anatomy => anatomy.bulgeMass > 0
            ? Math.min(PM.softening_kpc[1], Math.max(PM.softening_kpc[0], anatomy.bulgeRadius))
            : PM.softening_kpc[0];
        let softening = PM.softening_kpc[0];
        const forceTable = new Float64Array(ACCEL_TABLE_SIZE), referenceTable = new Float64Array(ACCEL_TABLE_SIZE);
        function fillForceTable(table, speedSquaredAt) {
            const scale = SOFTENING_SPLINE * softening;
            for (let i = 0; i < ACCEL_TABLE_SIZE; i++) {
                const r = Math.max(i * DR_TABLE, 1e-4);
                table[i] = speedSquaredAt(r) * (KM_S_TO_KPC_MYR ** 2) * softeningFactor(r / scale) / (r * r);
            }
        }
        function accelFactor(table, r) {
            const idxFloat = r * INV_DR_TABLE;
            if (idxFloat >= ACCEL_TABLE_SIZE - 1) {
                const ratio = R_MAX_TABLE / r;
                return table[ACCEL_TABLE_SIZE - 1] * ratio * ratio * ratio;
            }
            const idx = idxFloat | 0;
            return table[idx] + (idxFloat - idx) * (table[idx + 1] - table[idx]);
        }

        /* ---------- Active population and its initial orbits ----------
           Stars start on the orbits that balance a reference galaxy: the observed SPARC curve of a preset, or the
           baryons plus the baseline halo of a custom galaxy. Moving the halo sliders or switching to MOND then changes
           the gravity under them. Disk stars begin on circular orbits; bulge stars get an isotropic velocity dispersion
           from the Jeans equation, so the spheroid is held up by pressure instead of rotation. */
        const presetReferenceSpeedSquared = r => observedVelocity(r) ** 2;
        let referenceSpeedSquared = presetReferenceSpeedSquared;
        let particles = [], starCount = 0, bulgeStarCount = 0, bulgeCutRadius = 1, currentAnatomy = null, ejectionRadius = 1;
        const JEANS_POINTS = 240, JEANS_R_MIN = 0.01, JEANS_R_MAX = 1500;
        // sigma^2(r) = (1/rho) integral_r^inf rho g dr' for a Hernquist tracer (rho ~ 1/(r (r+a)^3)) in the reference gravity g.
        function bulgeDispersionSquared(scale) {
            const lnStep = Math.log(JEANS_R_MAX / JEANS_R_MIN) / (JEANS_POINTS - 1), sigma2 = new Float64Array(JEANS_POINTS);
            let tail = 0, previous = 0;
            for (let i = JEANS_POINTS - 1; i >= 0; i--) {
                const r = JEANS_R_MIN * Math.exp(i * lnStep), rho = 1 / (r * (r + scale) ** 3);
                const flux = rho * accelFactor(referenceTable, r) * r * r;
                if (i < JEANS_POINTS - 1) tail += 0.5 * (flux + previous) * lnStep;
                previous = flux;
                sigma2[i] = tail / rho;
            }
            return r => {
                const t = Math.log(Math.max(r, JEANS_R_MIN) / JEANS_R_MIN) / lnStep, i = Math.min(Math.floor(t), JEANS_POINTS - 2);
                return Math.max(0, sigma2[i] + Math.min(1, t - i) * (sigma2[i + 1] - sigma2[i]));
            };
        }
        function assignInitialVelocities() {
            fillForceTable(referenceTable, referenceSpeedSquared);
            const dispersion = bulgeStarCount > 0 ? bulgeDispersionSquared(currentAnatomy.bulgeRadius) : null;
            const streaming = Math.sqrt(1 - BULGE_ROTATION ** 2);
            for (const p of particles) {
                const [x, y, z] = p.position;
                if (p.kind === 'disk') {
                    const rho = Math.max(Math.hypot(x, y), 1e-6);
                    const speed = Math.sqrt(accelFactor(referenceTable, Math.hypot(x, y, z))) * rho;
                    p.velocity = [-y / rho * speed, x / rho * speed, 0];
                } else {
                    const sigma = Math.sqrt(dispersion(p.radius)), rho = Math.hypot(x, y);
                    const c = rho > 1e-9 ? x / rho : 1, s = rho > 1e-9 ? y / rho : 0;
                    const vR = sigma * p.kick[0], vPhi = sigma * (streaming * p.kick[1] + BULGE_ROTATION), vZ = sigma * p.kick[2];
                    p.velocity = [vR * c - vPhi * s, vR * s + vPhi * c, vZ];
                }
            }
        }
        // Builds the test stars for an anatomy. referenceSpeedSquared must already describe the galaxy.
        function setPopulation(anatomy, count) {
            currentAnatomy = anatomy;
            softening = softeningFor(anatomy);
            ejectionRadius = PM.ejection_factor * anatomy.rMax;
            const population = generatePopulation(anatomy, count);
            particles = population.particles;
            bulgeStarCount = population.bulgeCount;
            bulgeCutRadius = population.bulgeCut;
            starCount = particles.length;
            assignInitialVelocities();
        }
        // The population as one object, so a background orbit calculation can build a custom galaxy's next stars
        // without showing them before their orbits are ready (requestOrbits).
        const populationState = () => ({currentAnatomy, softening, ejectionRadius, particles, bulgeStarCount, bulgeCutRadius, starCount});
        function restorePopulation(s) {
            ({currentAnatomy, softening, ejectionRadius, particles, bulgeStarCount, bulgeCutRadius, starCount} = s);
        }

        let sortedEscapeTimes = [], escapeTimeByStar = new Float64Array(0);
        let activeHaloMassT = DEFAULTS.massT;

        // The main thread's star paths (frameCount x 3 floats per star) share one buffer, which only grows. The
        // background worker (requestOrbits) fills buffers of its own.
        let trajectoryBuffer = null, trajectoryViews = [];
        const trajectoryViewsOf = (buffer, count) => {
            const stride = frameCount * 3;
            return Array.from({length: count}, (_, k) => buffer.subarray(k * stride, (k + 1) * stride));
        };
        function trajectoryViewsFor(count) {
            if (trajectoryViews.length < count) {
                trajectoryBuffer = new Float32Array(count * frameCount * 3);
                trajectoryViews = trajectoryViewsOf(trajectoryBuffer, count);
            }
            return trajectoryViews;
        }

        // Everything one orbit calculation needs for the current stars: the gravity (force table) of this halo,
        // each star's starting position and velocity (6 numbers per star) and the ejection radius.
        function orbitJobFor(massT, scaleRadius) {
            const haloVelocity = extraVelocityModel(massT * 1e12, scaleRadius, baryonicVelocity);
            fillForceTable(forceTable, r => {
                const vb = baryonicVelocity(r), vh = haloVelocity(r);
                return vb * vb + vh * vh;
            });
            const count = particles.length, initial = new Float64Array(count * 6);
            for (let p = 0; p < count; p++) {
                initial.set(particles[p].position, p * 6);
                initial.set(particles[p].velocity, p * 6 + 3);
            }
            return {massT, mond: mondMode, count, table: forceTable, initial, limit: ejectionRadius};
        }
        // Makes a finished calculation's escapes the ones the counter and the tutorial use.
        function applyEscapes(job, escapeByStar, escapeTimes) {
            escapeTimeByStar = escapeByStar;
            sortedEscapeTimes = escapeTimes.sort((a, b) => a - b);
            activeHaloMassT = job.mond ? 0 : job.massT;
        }
        // All stars at once on the main thread (start-up, galaxy changes, the physics checks, and browsers without workers).
        function integrateTrajectories(massT, scaleRadius) {
            const job = orbitJobFor(massT, scaleRadius), trajectories = trajectoryViewsFor(job.count);
            const escapeByStar = new Float64Array(job.count), escapeTimes = [];
            integrateStars(job, trajectories, escapeByStar, escapeTimes);
            applyEscapes(job, escapeByStar, escapeTimes);
            return trajectories;
        }

        // Velocity-Verlet symplectic integration loop across the 1 Gyr (1000 Myr) timeline. It uses only its arguments,
        // accelFactor and numeric constants, because the background worker runs this same function's source.
        function integrateStars(job, trajectories, escapeByStar, escapeTimes) {
            const table = job.table, initial = job.initial;
            const dtSub = DT_SUB;
            const dtSub2Half = 0.5 * dtSub * dtSub;
            const dtSubHalf = 0.5 * dtSub;
            const limit = job.limit, limit2 = limit * limit;

            for (let p = 0; p < job.count; p++) {
                const positions = trajectories[p], o = p * 6;
                let x = initial[o], y = initial[o + 1], z = initial[o + 2];
                let vx = initial[o + 3], vy = initial[o + 4], vz = initial[o + 5];
                let k = accelFactor(table, Math.max(Math.sqrt(x * x + y * y + z * z), 1e-4));
                let ax = -k * x, ay = -k * y, az = -k * z;
                positions[0] = x; positions[1] = y; positions[2] = z;

                // A star is ejected once it is beyond the ejection radius (1.5 x R_max); the crossing time is kept.
                let escTime = x * x + y * y + z * z > limit2 ? 0.0 : Infinity;

                for (let frame = 1; frame < frameCount; frame++) {
                    const prevR2 = x * x + y * y + z * z;
                    for (let s = 0; s < SUBSTEPS; s++) {
                        // Velocity-Verlet step 1: advance position
                        x += vx * dtSub + ax * dtSub2Half;
                        y += vy * dtSub + ay * dtSub2Half;
                        z += vz * dtSub + az * dtSub2Half;

                        // Velocity-Verlet step 2: evaluate acceleration at new position
                        k = accelFactor(table, Math.max(Math.sqrt(x * x + y * y + z * z), 1e-4));
                        const nax = -k * x, nay = -k * y, naz = -k * z;

                        // Velocity-Verlet step 3: advance velocity
                        vx += (ax + nax) * dtSubHalf;
                        vy += (ay + nay) * dtSubHalf;
                        vz += (az + naz) * dtSubHalf;

                        ax = nax; ay = nay; az = naz;
                    }

                    const currR2 = x * x + y * y + z * z;
                    if (escTime === Infinity && currR2 > limit2) {
                        const rPrev = Math.sqrt(prevR2), rCurr = Math.sqrt(currR2);
                        const frac = Math.max(0, Math.min(1, (limit - rPrev) / Math.max(rCurr - rPrev, 1e-6)));
                        escTime = (frame - 1 + frac) * SIM_DT_MYR;
                    }

                    const idx = frame * 3;
                    positions[idx] = x; positions[idx + 1] = y; positions[idx + 2] = z;
                }

                escapeByStar[p] = escTime; // kept per star so the tutorial can follow the first one out
                if (escTime < Infinity) {
                    escapeTimes.push(escTime);
                }
            }
        }
        setPopulation(presetAnatomy(activeGalaxy), starCountFor(visibleMassOf(presetAnatomy(activeGalaxy)), PRESET_TEMPLATE_MASS));
        let activeTrajectories = integrateTrajectories(DEFAULTS.massT, DEFAULTS.scaleRadius);
        let currentFrame=0,orbitModelTimer=null;
        const orbitPlot=document.getElementById('orbitPlot');

        /* ---------- Camera / input module: damped orbit controls (mouse, pen, touch) ---------- */
        class SmoothOrbitControls {
            // Z-up spherical orbit. Input only edits `goal`; update(dt) eases `view` toward it
            // with a frame-rate independent exponential filter, so nothing ever snaps.
            constructor(camera,element,options={}) {
                this.camera=camera;this.element=element;this.dragMode='rotate';
                // friction: how fast a released fling dies away (1/s). flingWindowMs: how much recent motion the
                // release speed is averaged over. stillMs: a pointer held still this long before lifting gives no fling.
                this.o=Object.assign({damping:11,touchDamping:5,rotateSpeed:1,panSpeed:1,zoomSpeed:0.0016,
                    friction:4.5,flingWindowMs:90,stillMs:45,maxSpin:9,glide:()=>true,
                    minDistance:5,maxDistance:1000,minPhi:0.04,maxPhi:Math.PI-0.04,panLimit:80,
                    initial:{theta:-0.82,phi:1.01,radius:72,target:[0,0,0]},onChange:()=>{}},options);
                const i=this.o.initial;
                this.goal={theta:i.theta,phi:i.phi,radius:i.radius,target:new THREE.Vector3(...i.target)};
                this.view={theta:i.theta,phi:i.phi,radius:i.radius,target:this.goal.target.clone()};
                this.pointers=new Map();this.pinch=null;
                // Recent goal positions (timestamped) for the release speed, and the glide that carries on after release.
                this.samples=[];this.glide={theta:0,phi:0,target:new THREE.Vector3(),active:false};
                this._right=new THREE.Vector3();this._up=new THREE.Vector3();
                this.enabled=true; // false while the guided tour is open: the camera only moves when a card asks
                this._bind();this._apply();
            }
            _bind() {
                const el=this.element;
                this._h={
                    down:e=>this._down(e),move:e=>this._move(e),up:e=>this._up_(e),
                    wheel:e=>{if(this.enabled)this._wheel(e);},menu:e=>e.preventDefault(),dbl:()=>{if(this.enabled)this.reset();}
                };
                el.addEventListener('pointerdown',this._h.down);
                el.addEventListener('pointermove',this._h.move);
                el.addEventListener('pointerup',this._h.up);
                el.addEventListener('pointercancel',this._h.up);
                el.addEventListener('lostpointercapture',this._h.up);
                el.addEventListener('wheel',this._h.wheel,{passive:false});
                el.addEventListener('contextmenu',this._h.menu);
                el.addEventListener('dblclick',this._h.dbl);
            }
            dispose() {
                const el=this.element,h=this._h;
                el.removeEventListener('pointerdown',h.down);el.removeEventListener('pointermove',h.move);
                el.removeEventListener('pointerup',h.up);el.removeEventListener('pointercancel',h.up);
                el.removeEventListener('lostpointercapture',h.up);el.removeEventListener('wheel',h.wheel);
                el.removeEventListener('contextmenu',h.menu);el.removeEventListener('dblclick',h.dbl);
            }
            // Eases to a preset; theta takes the shortest way round so the camera never spins the long way.
            flyTo({theta,phi,radius,target,rate}={}) {
                const g=this.goal;
                this.flyRate=rate||0;
                if(theta!==undefined){
                    const turn=Math.PI*2;
                    g.theta=theta+Math.round((this.view.theta-theta)/turn)*turn;
                }
                if(phi!==undefined)g.phi=this._clampPhi(phi);
                if(radius!==undefined)g.radius=this._clampRadius(radius);
                if(target)g.target.set(...target);
                this._stopGlide();
                this.o.onChange();
            }
            reset() {this.flyTo(Object.assign({rate:this.view.radius>200?3:0},this.o.initial));}
            _down(e) {
                if(!this.enabled||(e.pointerType==='mouse'&&e.button>2))return;
                try{this.element.setPointerCapture(e.pointerId);}catch(_){}
                this.pointers.set(e.pointerId,{x:e.clientX,y:e.clientY,button:e.button,shift:e.shiftKey||e.ctrlKey||e.metaKey,type:e.pointerType});
                this.touchActive=e.pointerType==='touch';
                this.flyRate=0;
                this._stopGlide(); // grabbing a spinning galaxy catches it
                this.samples.length=0;this._sample(e.timeStamp);
                if(this.pointers.size===2)this.pinch=this._pinchState();
                this.element.classList.add('dragging');
                this.o.onChange();
            }
            _pinchState() {
                const [a,b]=[...this.pointers.values()];
                return{dist:Math.hypot(a.x-b.x,a.y-b.y)||1,x:(a.x+b.x)/2,y:(a.y+b.y)/2};
            }
            _move(e) {
                const p=this.pointers.get(e.pointerId);
                if(!p)return;
                // Coalesced events keep fast swipes smooth on high-polling-rate devices.
                const events=e.getCoalescedEvents?e.getCoalescedEvents():[];
                for(const ev of (events.length?events:[e])) {
                    const dx=ev.clientX-p.x,dy=ev.clientY-p.y;
                    p.x=ev.clientX;p.y=ev.clientY;
                    if(this.pointers.size===1) {
                        const mousePan=p.type!=='touch'&&p.button===0&&this.dragMode==='pan';
                        if(p.button===2||p.button===1||p.shift||mousePan)this._pan(dx,dy);
                        else this._rotate(dx,dy);
                    } else if(this.pointers.size===2&&this.pinch) {
                        const s=this._pinchState();
                        this.goal.radius=this._clampRadius(this.goal.radius*this.pinch.dist/s.dist);
                        this._pan(s.x-this.pinch.x,s.y-this.pinch.y);
                        this.pinch=s;
                    }
                    this._sample(ev.timeStamp);
                }
            }
            _up_(e) {
                if(!this.pointers.delete(e.pointerId))return;
                try{this.element.releasePointerCapture(e.pointerId);}catch(_){}
                this.pinch=null;
                if(this.pointers.size===0) {
                    this.element.classList.remove('dragging');
                    this._startGlide(e.timeStamp);
                } else if(this.pointers.size===1) {
                    // Remaining finger continues as a rotate from where it is, without a jump or a pinch fling.
                    const rest=[...this.pointers.values()][0];rest.button=0;rest.shift=false;
                    this.samples.length=0;
                }
                this.o.onChange();
            }
            // Event timestamps (not the time the handler runs), so coalesced samples get their true spacing.
            _sample(t) {
                const g=this.goal,s=this.samples;
                s.push({t,theta:g.theta,phi:g.phi,x:g.target.x,y:g.target.y,z:g.target.z});
                while(s.length>2&&t-s[0].t>this.o.flingWindowMs)s.shift();
            }
            // On release the goal keeps moving at the pointer's last speed and slows smoothly, so the
            // camera's speed is continuous through the release instead of lurching or stopping dead.
            _startGlide(t) {
                const s=this.samples,a=s[0],b=s[s.length-1];
                this.samples=[];
                if(!this.o.glide()||!a||b===a||t-b.t>this.o.stillMs)return;
                const span=Math.max(b.t-a.t,16)/1000,G=this.glide,cap=this.o.maxSpin;
                G.theta=Math.max(-cap,Math.min(cap,(b.theta-a.theta)/span));
                G.phi=Math.max(-cap,Math.min(cap,(b.phi-a.phi)/span));
                G.target.set(b.x-a.x,b.y-a.y,b.z-a.z).divideScalar(span).clampLength(0,this.goal.radius*3);
                G.active=Math.abs(G.theta)+Math.abs(G.phi)>0.05||G.target.length()>0.02*this.goal.radius;
            }
            _stopGlide() {const G=this.glide;G.active=false;G.theta=G.phi=0;G.target.set(0,0,0);}
            _stepGlide(dt) {
                const G=this.glide,g=this.goal;
                if(!G.active)return;
                g.theta+=G.theta*dt;
                const phi=g.phi+G.phi*dt;
                g.phi=this._clampPhi(phi);
                if(g.phi!==phi)G.phi=0; // ease off at the poles rather than pushing into them
                g.target.addScaledVector(G.target,dt);
                this._clampTarget();
                const decay=Math.exp(-this.o.friction*dt);
                G.theta*=decay;G.phi*=decay;G.target.multiplyScalar(decay);
                if(Math.abs(G.theta)+Math.abs(G.phi)<0.002&&G.target.length()<0.001*g.radius)this._stopGlide();
            }
            _height() {return this.element.clientHeight||1;}
            _rotate(dx,dy) {
                const f=2*Math.PI*this.o.rotateSpeed/this._height();
                this.goal.theta-=dx*f;
                this.goal.phi=this._clampPhi(this.goal.phi-dy*f);
                this.o.onChange();
            }
            _clampTarget() {
                const L=this.o.panLimit,t=this.goal.target;
                t.set(Math.max(-L,Math.min(L,t.x)),Math.max(-L,Math.min(L,t.y)),Math.max(-L,Math.min(L,t.z)));
            }
            _pan(dx,dy) {
                const cam=this.camera,k=2*this.goal.radius*Math.tan(THREE.MathUtils.degToRad(cam.fov)/2)/this._height()*this.o.panSpeed;
                cam.updateMatrixWorld();
                this._right.setFromMatrixColumn(cam.matrixWorld,0);
                this._up.setFromMatrixColumn(cam.matrixWorld,1);
                this.goal.target.addScaledVector(this._right,-dx*k).addScaledVector(this._up,dy*k);
                this._clampTarget();
                this.o.onChange();
            }
            _wheel(e) {
                this.flyRate=0;
                e.preventDefault();
                const unit=e.deltaMode===1?16:e.deltaMode===2?100:1;
                const delta=Math.max(-400,Math.min(400,e.deltaY*unit))*(e.ctrlKey?2.5:1);
                this.goal.radius=this._clampRadius(this.goal.radius*Math.exp(delta*this.o.zoomSpeed));
                this.o.onChange();
            }
            _clampPhi(v) {return Math.max(this.o.minPhi,Math.min(this.o.maxPhi,v));}
            _clampRadius(v) {return Math.max(this.o.minDistance,Math.min(this.o.maxDistance,v));}
            // Returns true while the view is still easing toward the goal (caller keeps rendering).
            update(dt) {
                this._stepGlide(Math.min(dt,0.1));
                const g=this.goal,v=this.view,rate=this.flyRate||(this.touchActive?this.o.touchDamping:this.o.damping),a=1-Math.exp(-rate*Math.min(dt,0.1));
                const dTheta=g.theta-v.theta,dPhi=g.phi-v.phi,dR=g.radius-v.radius;
                const dT=g.target.distanceTo(v.target);
                if(!this.glide.active&&Math.abs(dTheta)<1e-5&&Math.abs(dPhi)<1e-5&&Math.abs(dR)<1e-3&&dT<1e-3) {
                    this.flyRate=0;
                    if(dTheta||dPhi||dR||dT){v.theta=g.theta;v.phi=g.phi;v.radius=g.radius;v.target.copy(g.target);this._apply();return true;}
                    return false;
                }
                v.theta+=dTheta*a;v.phi+=dPhi*a;v.radius+=dR*a;v.target.lerp(g.target,a);
                this._apply();
                return true;
            }
            _apply() {
                const v=this.view,s=Math.sin(v.phi);
                this.camera.up.set(0,0,1);
                this.camera.position.set(v.target.x+v.radius*s*Math.cos(v.theta),v.target.y+v.radius*s*Math.sin(v.theta),v.target.z+v.radius*Math.cos(v.phi));
                this.camera.lookAt(v.target);
            }
        }

        /* ---------- Three.js scene ---------- */
        // With bloom, the scene is drawn into the composer's own target and the canvas only receives a full-screen copy,
        // so the canvas needs no antialiasing of its own (the composer target does that where it is worth it).
        const BLOOM_AVAILABLE=!!(THREE.EffectComposer&&THREE.UnrealBloomPass);
        const renderer=new THREE.WebGLRenderer({antialias:!BLOOM_AVAILABLE,powerPreference:'high-performance'});
        renderer.setClearColor(0x020206, 1.0); // Deep space dark navy/black.
        orbitPlot.appendChild(renderer.domElement);
        const scene=new THREE.Scene();
        const camera=new THREE.PerspectiveCamera(40,1,1,3000);
        // Bloom (visual choice, like a camera exposure): bright light bleeds softly into its surroundings, then a soft
        // highlight shoulder stops piled-up light clipping to flat white. Falls back to a plain render if the add-ons fail to load.
        let bloomPass=null; // switched off with lite visuals (Settings)
        const composer=(()=>{
            if(!BLOOM_AVAILABLE)return null;
            try{
                const gl2=renderer.capabilities&&renderer.capabilities.isWebGL2;
                const opts={type:THREE.HalfFloatType,format:THREE.RGBAFormat};
                const target=gl2&&THREE.WebGLMultisampleRenderTarget?new THREE.WebGLMultisampleRenderTarget(1,1,opts):new THREE.WebGLRenderTarget(1,1,opts);
                const fx=new THREE.EffectComposer(renderer,target); // MSAA samples are set per resolution level in resizeOrbit
                fx.addPass(new THREE.RenderPass(scene,camera));
                bloomPass=new THREE.UnrealBloomPass(new THREE.Vector2(256,256),0.55,0.45,0.62);fx.addPass(bloomPass);
                fx.addPass(new THREE.ShaderPass({uniforms:{tDiffuse:{value:null}},
                    vertexShader:`varying vec2 vUv;void main(){vUv=uv;gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.0);}`,
                    fragmentShader:`uniform sampler2D tDiffuse;varying vec2 vUv;
                        void main(){vec4 c=texture2D(tDiffuse,vUv);vec3 x=c.rgb,k=0.7+0.3*(1.0-exp(-(x-0.7)/0.3));
                            gl_FragColor=vec4(mix(x,k,step(0.7,x)),1.0);}`}));
                return fx;
            }catch(e){console.warn('Bloom unavailable',e);return null;}
        })();
        const distantStarCount=900,distantStarPositions=new Float32Array(distantStarCount*3);
        let starSeed=3198;
        const randomStar=()=>{starSeed=(starSeed*1664525+1013904223)>>>0;return starSeed/4294967296;};
        for(let i=0;i<distantStarCount;i++){
            const y=randomStar()*2-1,r=Math.sqrt(1-y*y),angle=randomStar()*Math.PI*2;
            const distance=820+randomStar()*120;
            distantStarPositions[i*3]=Math.cos(angle)*r*distance;
            distantStarPositions[i*3+1]=y*distance;
            distantStarPositions[i*3+2]=Math.sin(angle)*r*distance;
        }
        const distantStarGeometry=new THREE.BufferGeometry();
        distantStarGeometry.setAttribute('position',new THREE.BufferAttribute(distantStarPositions,3));
        const distantStars=new THREE.Points(distantStarGeometry,new THREE.PointsMaterial({
            color:0x68708a,size:1.1,sizeAttenuation:false,transparent:true,opacity:0.16,depthWrite:false,toneMapped:false
        }));
        distantStars.frustumCulled=false;scene.add(distantStars);
        // Three-quarter view: ~39 degrees above the disk plane, framed to fit the galaxy.
        const GALAXY_VIEW=(()=>{const e=[0.55,-1.0,0.8],r=Math.hypot(...e);return{theta:Math.atan2(e[1],e[0]),phi:Math.acos(e[2]/r),radius:r*40,target:[0,0,0]};})();
        // Every simulated star (bulge + disk) is one point of light: a bright core with soft wings, like a star seen through
        // a telescope, and diffraction spikes on the brightest few (visual choice). The buffers hold the largest possible
        // population and draw only the first starCount; syncStarMeshes() fills colour and brightness, updateStarTransforms() positions.
        const starGeometry=new THREE.BufferGeometry();
        starGeometry.setAttribute('position',new THREE.BufferAttribute(new Float32Array(MAX_STARS*3),3).setUsage(THREE.DynamicDrawUsage));
        starGeometry.setAttribute('aColor',new THREE.BufferAttribute(new Float32Array(MAX_STARS*3),3));
        starGeometry.setAttribute('aLum',new THREE.BufferAttribute(new Float32Array(MAX_STARS),1));
        starGeometry.setAttribute('aArm',new THREE.BufferAttribute(new Float32Array(MAX_STARS),1)); // arm response, 0 to 1
        // Spiral arms (drawn, not simulated): the test stars do not pull on each other, so the model cannot form arms. What is
        // drawn follows density-wave theory (Lin & Shu 1964): two trailing logarithmic arms (pitch SPIRAL_PITCH_DEG, a visual
        // choice) turning at one pattern speed while the stars move through them. Short-lived massive stars mark the arms
        // strongly; old low-mass stars, most of the disk, only weakly (SPIRAL_OLD_RESPONSE); bulge stars not at all. Gas-poor
        // disks (lenticulars) get no arms. Arms only brighten or dim stars and the diffuse glow; no star moves because of them.
        // The diffuse glow is visible starlight, in which the few young stars outshine many old ones, so its arms show more strongly.
        const SPIRAL_PITCH_DEG=18,SPIRAL_OLD_RESPONSE=0.2,SPIRAL_GLOW_RESPONSE=0.6,SPIRAL_GAS_FRACTION=[0.01,0.05]; // arms fade in between these gas fractions
        const spiralUniforms={uArm:{value:0},uArmK:{value:1/Math.tan(SPIRAL_PITCH_DEG*Math.PI/180)},uArmRd:{value:3},uArmOn:{value:1}};
        let spiralPatternSpeed=0; // radians per Myr, set by updateDiffuseGlow
        const starUniforms={uScale:{value:600},uDpr:{value:1},uWorld:{value:1.1},...spiralUniforms};
        const starPoints=new THREE.Points(starGeometry,new THREE.ShaderMaterial({
            uniforms:starUniforms,transparent:true,depthWrite:false,blending:THREE.AdditiveBlending,
            vertexShader:`attribute vec3 aColor;attribute float aLum;attribute float aArm;uniform float uScale;uniform float uDpr;uniform float uWorld;
                uniform float uArm;uniform float uArmK;uniform float uArmRd;uniform float uArmOn;
                varying vec3 vCol;varying float vInt;varying float vSpike;
                void main(){vCol=aColor;vSpike=step(0.88,aLum);vInt=0.3+0.7*aLum;
                    float R=length(position.xy);
                    float arm=pow(0.5+0.5*cos(2.0*(atan(position.y,position.x)+uArmK*log(max(R,0.3*uArmRd)/uArmRd)-uArm)),2.0);
                    vInt*=mix(1.0,0.12+2.0*arm,uArmOn*aArm*smoothstep(0.6*uArmRd,1.6*uArmRd,R));
                    vec4 mv=modelViewMatrix*vec4(position,1.0);
                    float px=clamp(uWorld*(0.55+0.9*aLum)*uScale/max(-mv.z,1.0),2.2*uDpr,22.0*uDpr);
                    gl_PointSize=px*mix(1.0,2.6,vSpike);gl_Position=projectionMatrix*mv;}`,
            fragmentShader:`varying vec3 vCol;varying float vInt;varying float vSpike;
                void main(){vec2 d=gl_PointCoord*2.0-1.0;float r=length(d);if(r>1.0)discard;
                    vec2 q=d*mix(1.0,2.6,vSpike);float qr=length(q),q2=qr*qr;
                    float core=exp(-q2*22.0);
                    float wing=0.28/(1.0+q2*40.0)*(1.0-smoothstep(0.45,1.0,qr));
                    float spike=vSpike*(exp(-abs(d.x)*70.0)+exp(-abs(d.y)*70.0))*pow(1.0-r,2.0)*0.55;
                    vec3 col=mix(vCol,vec3(1.0),core*0.35);
                    gl_FragColor=vec4(col*(core+wing+spike)*vInt,1.0);}`
        }));
        starPoints.frustumCulled=false;starPoints.renderOrder=1;
        scene.add(starPoints);

        // Star colour and brightness from a stellar mass drawn per star (its colorSeed):
        //   masses follow the Kroupa (2001) IMF slope dN/dM ~ M^-2.3 above 0.5 solar masses,
        //   main-sequence luminosity L ~ M^3.5 and radius R ~ M^0.8, so temperature T ~ (L/R^2)^(1/4) ~ M^0.475 (T_sun = 5772 K),
        //   and the colour is that temperature's blackbody colour. Brightness is shown on a log scale, like magnitudes.
        // Old bulge stars stop at ~1 solar mass (heavier ones have died) plus a few red giants; the disk gets more young,
        // massive blue stars further out, so discs look bluer outwards (de Jong 1996). Simplified, visual only.
        const IMF_SLOPE=2.3,M_LO=0.5,M_HI=8,LOG_L_RANGE=3.5*Math.log10(M_HI/M_LO);
        function blackbodyRGB(T,c){ // Approximate blackbody colour (fit to the CIE colour-matching data, 1000-40000 K)
            const t=T/100,k=v=>Math.min(255,Math.max(0,v))/255;
            if(t<=66)c.setRGB(1,k(99.4708025861*Math.log(t)-161.1195681661),t<=19?0:k(138.5177312231*Math.log(t-10)-305.0447927307));
            else c.setRGB(k(329.698727446*Math.pow(t-60,-0.1332047592)),k(288.1221695283*Math.pow(t-60,-0.0755148492)),1);
            return c;
        }
        function starAppearance(pt,c){ // returns brightness 0..1 and fills c with the star's colour
            if(pt.kind==='bulge'&&pt.colorSeed>0.92){blackbodyRGB(4000+4000*(pt.colorSeed-0.92),c);return 0.62;} // red giant
            const mHi=pt.kind==='bulge'?1.0:1.2+(M_HI-1.2)*Math.min(1,pt.radius/(3*currentAnatomy.diskScale));
            const a=1-IMF_SLOPE,lo=M_LO**a,u=pt.kind==='bulge'?pt.colorSeed/0.92:pt.colorSeed;
            const M=(lo+u*(mHi**a-lo))**(1/a);
            blackbodyRGB(5772*M**0.475,c);
            const grey=(c.r+c.g+c.b)/3,sat=1.7; // colours boosted like an astrophoto (visual choice)
            c.setRGB(Math.max(0,grey+(c.r-grey)*sat),Math.max(0,grey+(c.g-grey)*sat),Math.max(0,grey+(c.b-grey)*sat));
            return Math.min(1,3.5*Math.log10(M/M_LO)/LOG_L_RANGE);
        }

        // Diffuse starlight (visual layer drawn from the real model): the billions of stars too faint to see one by one.
        // The disk glow follows the exponential disk the physics uses, I(R) ~ exp(-R/R_d) (Freeman 1970), with the galaxy's own
        // scale length; the bulge glow is a de Vaucouleurs profile (Hernquist 1990 links it to the bulge model), always facing the camera.
        // Their relative brightness comes from the disk and bulge masses (same mass-to-light ratio assumed).
        const diskGlowUniforms={...spiralUniforms,uRd:{value:3},uRmax:{value:20},uGain:{value:0.3},
            uInner:{value:new THREE.Color(0xffd9a8)},uOuter:{value:new THREE.Color(0xc4d4ff)}};
        const diskGlow=new THREE.Mesh(new THREE.PlaneGeometry(2,2),new THREE.ShaderMaterial({
            uniforms:diskGlowUniforms,transparent:true,depthWrite:false,blending:THREE.AdditiveBlending,side:THREE.DoubleSide,
            vertexShader:`varying vec2 vP;uniform float uRmax;void main(){vP=position.xy*uRmax;gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.0);}`,
            fragmentShader:`varying vec2 vP;uniform float uRd;uniform float uRmax;uniform float uGain;uniform vec3 uInner;uniform vec3 uOuter;
                uniform float uArm;uniform float uArmK;uniform float uArmOn;const float SPIRAL_GLOW_RESPONSE=${SPIRAL_GLOW_RESPONSE.toFixed(2)};
                void main(){float R=length(vP);float I=exp(-R/uRd)*(1.0-smoothstep(0.8*uRmax,uRmax,R));
                    float arm=pow(0.5+0.5*cos(2.0*(atan(vP.y,vP.x)+uArmK*log(max(R,0.3*uRd)/uRd)-uArm)),2.0);
                    I*=mix(1.0,0.12+2.4*arm,SPIRAL_GLOW_RESPONSE*uArmOn*smoothstep(0.6*uRd,1.8*uRd,R));
                    vec3 col=mix(uInner,uOuter,smoothstep(0.0,3.0*uRd,R));I=uGain*I/(1.0+0.5*I);
                    gl_FragColor=vec4(col*I,1.0);}`
        }));
        diskGlow.frustumCulled=false;diskGlow.renderOrder=-1;scene.add(diskGlow);
        const bulgeGlowUniforms={uRe:{value:0.5},uAmp:{value:0},uGain:{value:0.3},uColor:{value:new THREE.Color(0xffcc88)}};
        const bulgeGlow=new THREE.Mesh(new THREE.PlaneGeometry(2,2),new THREE.ShaderMaterial({
            uniforms:bulgeGlowUniforms,transparent:true,depthWrite:false,blending:THREE.AdditiveBlending,
            vertexShader:`varying vec2 vP;uniform float uRe;void main(){vP=position.xy*6.0*uRe;gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.0);}`,
            fragmentShader:`varying vec2 vP;uniform float uRe;uniform float uAmp;uniform float uGain;uniform vec3 uColor;
                void main(){float R=length(vP);float I=uAmp*exp(-7.669*(pow(max(R,0.03*uRe)/uRe,0.25)-1.0))*(1.0-smoothstep(0.7,1.0,R/(6.0*uRe)));
                    I=uGain*I/(1.0+0.5*I);gl_FragColor=vec4(uColor*I,1.0);}`
        }));
        bulgeGlow.frustumCulled=false;bulgeGlow.renderOrder=-1;scene.add(bulgeGlow);
        function updateDiffuseGlow(anatomy){
            const Rd=anatomy.diskScale;
            diskGlowUniforms.uRd.value=Rd;diskGlowUniforms.uRmax.value=anatomy.rMax;spiralUniforms.uArmRd.value=Rd;
            // Pattern speed: corotation at 3.5 disk scale lengths (a visual choice), from the measured speed there.
            const rCo=3.5*Rd,iCo=radii.findIndex(r=>r>=rCo);
            const vCo=customActive&&customModel?Math.sqrt(customModel.vSq(rCo)):vObs[iCo>=0?iCo:vObs.length-1];
            spiralPatternSpeed=vCo/rCo*1.0227e-3; // radians per Myr (1 km/s/kpc = 1.0227e-3 rad/Myr)
            const gasFraction=anatomy.gasMass/Math.max(1,anatomy.gasMass+anatomy.diskMass+anatomy.bulgeMass);
            spiralUniforms.uArmOn.value=smoothStep(SPIRAL_GAS_FRACTION[0],SPIRAL_GAS_FRACTION[1],gasFraction);
            diskGlow.scale.set(anatomy.rMax,anatomy.rMax,1);
            const Re=1.8153*anatomy.bulgeRadius; // projected half-light radius of a Hernquist bulge
            const amp=anatomy.bulgeMass>0&&anatomy.diskMass>0?anatomy.bulgeMass*2*Rd*Rd/(7.215*anatomy.diskMass*Re*Re):0;
            bulgeGlowUniforms.uRe.value=Re;bulgeGlowUniforms.uAmp.value=amp;
            bulgeGlow.visible=amp>0;bulgeGlow.scale.set(6*Re,6*Re,1);
        }

        // Black hole (visual choice only, not a physics result): shadow, thin photon ring, an accretion disk
        // that tilts with the camera, the far side of the disk lensed over and under the shadow, Doppler
        // beaming (the side coming towards you is brighter and whiter) and inner gas swirling faster than outer gas.
        const BH_R=GALAXY.blackHoleRadius,BH_EXTENT=3.2;
        const blackHole=new THREE.Mesh(
            new THREE.PlaneGeometry(2*BH_R*BH_EXTENT,2*BH_R*BH_EXTENT),
            new THREE.ShaderMaterial({
                uniforms:{uView:{value:new THREE.Vector3(0,0,1)},uTime:{value:0}},
                transparent:true,depthWrite:false,blending:THREE.CustomBlending,
                blendEquation:THREE.AddEquation,blendSrc:THREE.OneFactor,blendDst:THREE.OneMinusSrcAlphaFactor,
                vertexShader:`varying vec2 vP;void main(){vP=position.xy;gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.0);}`,
                fragmentShader:`
                    varying vec2 vP;
                    uniform vec3 uView;   // galaxy spin axis in camera space
                    uniform float uTime;
                    float hash(vec2 q){return fract(sin(dot(q,vec2(127.1,311.7)))*43758.5453);}
                    float noise(vec2 q){vec2 i=floor(q),f=fract(q);f=f*f*(3.0-2.0*f);
                        return mix(mix(hash(i),hash(i+vec2(1,0)),f.x),mix(hash(i+vec2(0,1)),hash(i+vec2(1,1)),f.x),f.y);}
                    float streaks(float r,float phi){
                        // Keplerian-style shear: angular speed ~ r^-1.5, so inner gas laps the outer gas.
                        float a=phi+uTime*pow(r,-1.5);
                        vec2 q=vec2(a*2.5,log(r)*9.0);
                        return 0.55*noise(q)+0.3*noise(q*2.1+3.7)+0.15*noise(q*4.3+9.1);
                    }
                    vec3 heat(float t){ // 0 = cool deep orange, 1 = hot white
                        return mix(mix(vec3(0.75,0.16,0.02),vec3(1.0,0.55,0.12),smoothstep(0.0,0.5,t)),vec3(1.0,0.93,0.80),smoothstep(0.5,1.0,t));
                    }
                    void main(){
                        vec2 p=vP/${BH_R.toFixed(3)};
                        float d=length(p);
                        float cosI=clamp(abs(uView.z),0.0,1.0),sinI=sqrt(1.0-cosI*cosI);
                        float side=uView.z>=0.0?1.0:-1.0;
                        vec2 ax=length(uView.xy)>1e-4?normalize(uView.xy):vec2(0.0,1.0);
                        // q.x along the disk's long axis, q.y along its short axis (positive = far side)
                        vec2 q=vec2(dot(p,vec2(ax.y,-ax.x)),dot(p,ax)*side);
                        const float RIN=1.25,ROUT=3.0;

                        // Direct image of the disk, squashed by the viewing angle, with a little thickness edge-on.
                        float c=max(cosI,0.04);
                        float rD=length(vec2(q.x,q.y/c));
                        float phiD=atan(q.y/c,q.x);
                        float thick=exp(-pow(q.y/(0.05+0.95*cosI*ROUT),2.0));
                        float band=smoothstep(RIN-0.05,RIN+0.12,rD)*(1.0-smoothstep(ROUT-0.7,ROUT,rD));
                        float prof=pow(RIN/max(rD,RIN),1.8);
                        float vlos=sinI*cos(phiD)*side*inversesqrt(max(rD,RIN));   // + = coming towards you
                        float beam=pow(max(1.0+0.75*vlos,0.15),3.0);
                        float diskI=band*prof*(0.45+0.9*streaks(rD,phiD))*beam*mix(1.0,thick,sinI);
                        float diskT=clamp(prof*0.9+0.35*vlos,0.0,1.0);
                        // The far half sits behind the hole, so the shadow hides it.
                        float behind=step(0.0,q.y)*(1.0-smoothstep(0.96,1.02,d));
                        diskI*=1.0-behind;

                        // Lensed image of the far disk, bent over the top (and faintly under the bottom).
                        float ang=atan(q.y,q.x);
                        float lr=1.0+0.42*max(sinI,0.25);
                        float ringW=0.10+0.10*cosI;
                        float lensRing=exp(-pow((d-lr)/ringW,2.0));
                        float over=mix(0.55,1.0,smoothstep(-0.2,0.8,q.y/max(d,1e-3)));
                        float under=0.35*smoothstep(0.2,-0.8,q.y/max(d,1e-3));
                        float lBeam=pow(max(1.0+0.6*sinI*cos(ang)*side,0.2),2.0);
                        float lensI=lensRing*(over+under)*(0.5+0.8*streaks(lr*1.3,ang))*lBeam*mix(0.6,1.0,sinI);

                        // Photon ring: a razor-thin bright circle just outside the shadow.
                        float photon=exp(-pow((d-1.03)/0.022,2.0))*1.6+exp(-pow((d-1.07)/0.07,2.0))*0.35;
                        float shadow=1.0-smoothstep(0.95,1.01,d);
                        float halo=exp(-pow((d-1.2)/0.9,2.0))*0.10;
                        float fade=1.0-smoothstep(2.6,3.15,d);

                        vec3 col=heat(diskT)*diskI*2.4+heat(0.75)*lensI*2.0+vec3(1.0,0.9,0.75)*photon+vec3(0.9,0.35,0.08)*halo;
                        col=(vec3(1.0)-exp(-col*1.3))*fade*(1.0-shadow);   // soft tone map so nothing clips
                        // A soft dark backdrop round the hole so the disk stands out against the bright galactic centre.
                        float backdrop=0.6*(1.0-smoothstep(1.0,2.9,d));
                        float a=max(max(shadow*0.97,backdrop),clamp(max(col.r,max(col.g,col.b)),0.0,1.0)*0.85)*fade;
                        gl_FragColor=vec4(col,a);
                    }
                `
            })
        );
        blackHole.position.set(0,0,0);
        blackHole.renderOrder=3;scene.add(blackHole);
        const bhAxis=new THREE.Vector3(),bhInv=new THREE.Quaternion();
        function updateBlackHole(t){
            blackHole.quaternion.copy(camera.quaternion);
            bhAxis.set(0,0,1).applyQuaternion(bhInv.copy(camera.quaternion).invert());
            blackHole.material.uniforms.uView.value.copy(bhAxis);
            blackHole.material.uniforms.uTime.value=t*0.04;
        }

        // Optional orbit trajectory lines: full paths of an evenly spaced subset of the stars (mostly disk, a few bulge).
        const ORBIT_LINE_STARS=60,ORBIT_LINE_STEP=5;
        let orbitLineIdx=[];
        const orbitSegs=Math.ceil((frameCount-1)/ORBIT_LINE_STEP);
        const orbitLineGeom=new THREE.BufferGeometry();
        orbitLineGeom.setAttribute('position',new THREE.BufferAttribute(new Float32Array(ORBIT_LINE_STARS*orbitSegs*6),3).setUsage(THREE.DynamicDrawUsage));
        const orbitLines=new THREE.LineSegments(orbitLineGeom,new THREE.LineBasicMaterial({color:0x9ff0ff,transparent:true,opacity:0.6,depthWrite:false,blending:THREE.AdditiveBlending}));
        orbitLines.frustumCulled=false;orbitLines.visible=false;orbitLines.renderOrder=0;scene.add(orbitLines);
        // A faint circle in the disk plane at the ejection radius (1.5 x R_max), shown by the Ejection line switch or the tutorial.
        const ejectionRing=new THREE.LineLoop(new THREE.BufferGeometry().setFromPoints(Array.from({length:128},(_,i)=>new THREE.Vector3(Math.cos(i*Math.PI/64),Math.sin(i*Math.PI/64),0))),
            new THREE.LineBasicMaterial({color:0xff5a4f,transparent:true,opacity:0.85,depthWrite:false}));
        ejectionRing.frustumCulled=false;ejectionRing.visible=false;scene.add(ejectionRing);
        let ejectionLineShown=false;
        // MOND boost in 3D (MOND mode, "Where MOND acts" switch): the graph's gold shading laid into the disk plane. Each
        // radius glows with the same shade as the graph at that radius (mondZoneLayout hands over mondZoneLevel), so
        // the gold is in proportion to MOND's boost: faint near the centre and deeper outwards; past the last data
        // radius it holds the last shade and fades softly to nothing by MOND_PLANE_EXTENT x that radius. No line or
        // ring: MOND has no switch-on point. It is drawn in the graph's gold
        // (MOND_GOLD, #f2c879) so the two read as one thing. A haze of faint points spread a little
        // above and below the plane, brighter where the shade is deeper, gives it depth like the stars. All a visual
        // choice: the plane and haze carry no physics beyond the graph's shading.
        const MOND_PLANE_SAMPLES=256,MOND_PLANE_EXTENT=1.6,MOND_PLANE_STRENGTH=0.16,MOND_GOLD=[242/255,200/255,121/255];
        const MOND_HAZE_POINTS=3000,MOND_HAZE_THICKNESS=0.012,MOND_HAZE_STRENGTH=0.65;
        let mondZoneShown=false,mondZoneReady=false;
        const mondZone=new THREE.Group();mondZone.visible=false;scene.add(mondZone);
        const mondLevelData=new Uint8Array(MOND_PLANE_SAMPLES*4);
        const mondLevelTexture=new THREE.DataTexture(mondLevelData,MOND_PLANE_SAMPLES,1,THREE.RGBAFormat);
        mondLevelTexture.magFilter=mondLevelTexture.minFilter=THREE.LinearFilter;
        const mondPlaneUniforms={uLevels:{value:mondLevelTexture},uDataEdge:{value:1/MOND_PLANE_EXTENT},
            uStrength:{value:MOND_PLANE_STRENGTH},uGold:{value:new THREE.Vector3(...MOND_GOLD)}};
        const mondPlane=new THREE.Mesh(new THREE.CircleGeometry(1,256),new THREE.ShaderMaterial({
            uniforms:mondPlaneUniforms,transparent:true,depthWrite:false,side:THREE.DoubleSide,blending:THREE.AdditiveBlending,
            vertexShader:`varying float vU;void main(){vU=length(position.xy);gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.0);}`,
            fragmentShader:`varying float vU;uniform sampler2D uLevels;uniform float uDataEdge;uniform float uStrength;uniform vec3 uGold;
                void main(){float level=texture2D(uLevels,vec2(min(vU,uDataEdge)/uDataEdge*(1.0-1.0/${MOND_PLANE_SAMPLES}.0)+0.5/${MOND_PLANE_SAMPLES}.0,0.5)).r;
                float fade=1.0-smoothstep(uDataEdge,1.0,vU);
                gl_FragColor=vec4(mix(uGold,vec3(1.0),0.3),uStrength*level*fade);}`
        }));
        mondPlane.frustumCulled=false;mondPlane.renderOrder=1;mondZone.add(mondPlane);
        // Haze: fixed points spread evenly over the plane's area; their brightness is set from the shade where they sit.
        const mondHazeU=new Float32Array(MOND_HAZE_POINTS),mondHazeGeom=new THREE.BufferGeometry();
        (()=>{const rng=mulberry32(5310),pos=new Float32Array(MOND_HAZE_POINTS*3),tw=new Float32Array(MOND_HAZE_POINTS);
            for(let i=0;i<MOND_HAZE_POINTS;i++){
                const u=Math.sqrt(rng()),phi=2*Math.PI*rng();mondHazeU[i]=u;
                pos[3*i]=u*Math.cos(phi);pos[3*i+1]=u*Math.sin(phi);pos[3*i+2]=MOND_HAZE_THICKNESS*boxMuller(0,1,rng);
                tw[i]=0.4+0.6*rng();
            }
            mondHazeGeom.setAttribute('position',new THREE.BufferAttribute(pos,3));
            mondHazeGeom.setAttribute('aTwinkle',new THREE.BufferAttribute(tw,1));
            mondHazeGeom.setAttribute('aAlpha',new THREE.BufferAttribute(new Float32Array(MOND_HAZE_POINTS),1));})();
        const mondHazeUniforms={uSize:{value:1},uScale:{value:600}};
        const mondHaze=new THREE.Points(mondHazeGeom,new THREE.ShaderMaterial({
            uniforms:mondHazeUniforms,transparent:true,depthWrite:false,blending:THREE.AdditiveBlending,
            vertexShader:`attribute float aAlpha;attribute float aTwinkle;uniform float uSize;uniform float uScale;varying float vA;
                void main(){vA=aAlpha*aTwinkle;vec4 mv=modelViewMatrix*vec4(position,1.0);
                gl_PointSize=clamp(uSize*uScale/max(-mv.z,1.0),1.5,9.0);gl_Position=projectionMatrix*mv;}`,
            fragmentShader:`varying float vA;void main(){vec2 d=gl_PointCoord-0.5;float r2=dot(d,d)*4.0;if(r2>1.0)discard;
                gl_FragColor=vec4(${MOND_GOLD.join(',')},vA*exp(-3.0*r2));}`
        }));
        mondHaze.frustumCulled=false;mondHaze.renderOrder=1;mondZone.add(mondHaze);
        const mondZoneToggle=document.getElementById('toggleMondZone');
        // While the gold shows, the panels over the 3D view turn solid (CSS .mond-zone-on) so it never tints them.
        const showMondZone=()=>{
            mondZone.visible=mondMode&&mondZoneShown&&mondZoneReady;
            orbitPlot.classList.toggle('mond-zone-on',mondZone.visible);
            requestRender();
        };
        // levelAt(rKpc): the graph's shade at that radius, 0 to 1; lastKpc: the last data radius. levelAt null clears
        // it (NFW mode).
        function setMondZone3D(levelAt,lastKpc){
            mondZoneToggle.hidden=!mondMode; // each model shows only its own controls (no greyed-out ones)
            mondZoneReady=!!levelAt&&lastKpc>0;
            if(mondZoneReady){
                const extent=MOND_PLANE_EXTENT*lastKpc,levels=new Float32Array(MOND_PLANE_SAMPLES);
                for(let i=0;i<MOND_PLANE_SAMPLES;i++){levels[i]=levelAt(lastKpc*i/(MOND_PLANE_SAMPLES-1));mondLevelData[4*i]=Math.round(255*levels[i]);}
                mondLevelTexture.needsUpdate=true;
                mondZone.scale.set(extent,extent,extent);
                const alpha=mondHazeGeom.attributes.aAlpha.array,dataEdge=1/MOND_PLANE_EXTENT;
                for(let i=0;i<MOND_HAZE_POINTS;i++){
                    const u=mondHazeU[i],k=Math.min(1,u/dataEdge)*(MOND_PLANE_SAMPLES-1),j=Math.min(Math.floor(k),MOND_PLANE_SAMPLES-2);
                    alpha[i]=MOND_HAZE_STRENGTH*(levels[j]+(levels[j+1]-levels[j])*(k-j))*(1-smoothStep(dataEdge,1,u));
                }
                mondHazeGeom.attributes.aAlpha.needsUpdate=true;
                mondHazeUniforms.uSize.value=0.012*extent;
            }
            showMondZone();
        }
        mondZoneToggle.addEventListener('click',()=>{
            if(!mondMode)return;
            mondZoneShown=!mondZoneShown;
            setSwitch(mondZoneToggle,mondZoneShown);
            showMondZone();
        });

        // Cold gas: a faint, thicker, more extended exponential cloud (PhysicsEngine.GAS_SCALE_RATIO x the stellar scale
        // length, cut at R_max) drawn as soft points; its brightness follows the gas mass.
        const GAS_POINTS=2400,GAS_SCALE_HEIGHT=0.35,GAS_REFERENCE_MASS=2e10;
        const gasSeeds=(()=>{
            const rng=mulberry32(2403),uniform=new Float32Array(GAS_POINTS*2),gauss=new Float32Array(GAS_POINTS*3);
            for(let i=0;i<GAS_POINTS*2;i++)uniform[i]=rng();
            for(let i=0;i<GAS_POINTS*3;i++)gauss[i]=boxMuller(0,1,rng);
            return{uniform,gauss};
        })();
        function createSoftTexture(){
            const canvas=document.createElement('canvas');
            canvas.width=canvas.height=64;
            const ctx=canvas.getContext('2d'),grad=ctx.createRadialGradient(32,32,0,32,32,32);
            grad.addColorStop(0,'rgba(255,255,255,0.9)');grad.addColorStop(0.45,'rgba(255,255,255,0.3)');grad.addColorStop(1,'rgba(255,255,255,0)');
            ctx.fillStyle=grad;ctx.fillRect(0,0,64,64);
            return new THREE.CanvasTexture(canvas);
        }
        const gasGeometry=new THREE.BufferGeometry();
        gasGeometry.setAttribute('position',new THREE.BufferAttribute(new Float32Array(GAS_POINTS*3),3).setUsage(THREE.DynamicDrawUsage));
        const gasMaterial=new THREE.PointsMaterial({map:createSoftTexture(),color:0x5fc8e6,size:1.6,sizeAttenuation:true,transparent:true,opacity:0.2,blending:THREE.AdditiveBlending,depthWrite:false});
        const gasCloud=new THREE.Points(gasGeometry,gasMaterial);
        gasCloud.frustumCulled=false;gasCloud.renderOrder=0;scene.add(gasCloud);
        let gasBaseOpacity=0.2; // set from the gas mass; the render loop dims it when zoomed in (visual choice)
        // Visual choice: gas is dim close up (star view), brightest at the reset view, easing back to normal far out.
        const smoothStep=(a,b,x)=>{const t=Math.min(1,Math.max(0,(x-a)/(b-a)));return t*t*(3-2*t);};
        const GAS_RESET_RADIUS=72,GAS_RESET_BOOST=1.22; // the reset view is the reference look; zooming either way works off it
        const gasZoomOpacity=r=>gasBaseOpacity*(r<=GAS_RESET_RADIUS
            ?0.15+(GAS_RESET_BOOST-0.15)*smoothStep(28,GAS_RESET_RADIUS,r)
            :1+(GAS_RESET_BOOST-1)*(1-smoothStep(GAS_RESET_RADIUS,200,r)));
        function fillGasCloud(anatomy){
            const a=gasGeometry.attributes.position.array,scale=PhysicsEngine.GAS_SCALE_RATIO*anatomy.diskScale;
            for(let i=0;i<GAS_POINTS;i++){
                const R=diskRadius(gasSeeds.uniform[2*i],scale,0,anatomy.rMax),phi=2*Math.PI*gasSeeds.uniform[2*i+1];
                a[3*i]=R*Math.cos(phi);a[3*i+1]=R*Math.sin(phi);a[3*i+2]=gasSeeds.gauss[3*i]*GAS_SCALE_HEIGHT;
            }
            gasGeometry.attributes.position.needsUpdate=true;
            gasBaseOpacity=0.1+0.2*Math.min(1,Math.sqrt(anatomy.gasMass/GAS_REFERENCE_MASS));
        }

        // Refills the star meshes (position, size, colour) and the orbit-line selection from the current population.
        function syncStarMeshes(){
            fillGasCloud(currentAnatomy);
            // Camera framing for Reset / Face-on / Edge-on: NGC 3198 (extent 22 kpc) keeps its original distance.
            const extent=Math.min(55,Math.max(11,Math.max(6*currentAnatomy.diskScale,0.5*currentAnatomy.rMax)));
            GALAXY_VIEW.radius=Math.hypot(0.55,-1.0,0.8)*40*extent/22;
            updateDiffuseGlow(currentAnatomy);
            starGeometry.setDrawRange(0,starCount);
            const c=new THREE.Color(),pos=starGeometry.attributes.position.array,
                cols=starGeometry.attributes.aColor.array,lums=starGeometry.attributes.aLum.array,arms=starGeometry.attributes.aArm.array;
            for(let k=0;k<starCount;k++){
                const pt=particles[k],p=pt.position;
                lums[k]=starAppearance(pt,c);
                arms[k]=pt.kind==='bulge'?0:SPIRAL_OLD_RESPONSE+(1-SPIRAL_OLD_RESPONSE)*smoothStep(0.25,0.65,lums[k]); // 0.25 ~ 1 M_sun, 0.65 ~ 3 M_sun
                cols[k*3]=c.r;cols[k*3+1]=c.g;cols[k*3+2]=c.b;
                pos[k*3]=p[0];pos[k*3+1]=p[1];pos[k*3+2]=p[2];
            }
            starGeometry.attributes.position.needsUpdate=true;
            starGeometry.attributes.aColor.needsUpdate=true;starGeometry.attributes.aLum.needsUpdate=true;starGeometry.attributes.aArm.needsUpdate=true;
            const diskStars=starCount-bulgeStarCount;
            const bulgeLines=bulgeStarCount>0?Math.min(bulgeStarCount,Math.max(6,Math.round(ORBIT_LINE_STARS*bulgeStarCount/starCount))):0;
            const diskLines=Math.min(diskStars,ORBIT_LINE_STARS-bulgeLines);
            orbitLineIdx=[];
            const bulgeIdx=[],diskIdx=[];
            for(let k=0;k<starCount;k++)(particles[k].kind==='bulge'?bulgeIdx:diskIdx).push(k);
            for(let j=0;j<bulgeLines;j++)orbitLineIdx.push(bulgeIdx[Math.floor(j*bulgeStarCount/bulgeLines)]);
            for(let j=0;j<diskLines;j++)orbitLineIdx.push(diskIdx[Math.floor(j*diskStars/diskLines)]);
            orbitLineGeom.setDrawRange(0,orbitLineIdx.length*orbitSegs*2);
        }

        /* ---------- NFW dark matter halo visual ----------
           Points are drawn from the true NFW enclosed-mass profile M(<r) ~ ln(1+x)-x/(1+x), x=r/rs,
           truncated at r200. Fixed uniform samples are re-mapped whenever M200 or rs changes, so the
           cloud's size (r200 ~ M200^(1/3)) and central concentration (c=r200/rs) track the sliders. */
        const HALO_POINTS=16000,HALO_TABLE=512;
        const haloGroup=new THREE.Group();haloGroup.visible=false;scene.add(haloGroup);
        const haloU=new Float32Array(HALO_POINTS),haloDirs=new Float32Array(HALO_POINTS*3);
        (()=>{const rng=mulberry32(8200);for(let i=0;i<HALO_POINTS;i++){
            haloU[i]=rng();const cz=2*rng()-1,sz=Math.sqrt(1-cz*cz),ph=2*Math.PI*rng();
            haloDirs[i*3]=sz*Math.cos(ph);haloDirs[i*3+1]=sz*Math.sin(ph);haloDirs[i*3+2]=cz;}})();
        const haloGeom=new THREE.BufferGeometry();
        haloGeom.setAttribute('position',new THREE.BufferAttribute(new Float32Array(HALO_POINTS*3),3));
        haloGeom.setAttribute('aFrac',new THREE.BufferAttribute(new Float32Array(HALO_POINTS),1));
        const haloUniforms={uScale:{value:600},uAlpha:{value:0.2},uSize:{value:2.5}};
        const haloPoints=new THREE.Points(haloGeom,new THREE.ShaderMaterial({
            uniforms:haloUniforms,transparent:true,depthWrite:false,blending:THREE.AdditiveBlending,
            vertexShader:`            attribute float aFrac;uniform float uScale;uniform float uSize;varying float vFrac;varying float vFade;
                            void main(){vFrac=aFrac;vec4 mv=modelViewMatrix*vec4(position,1.0);vFade=0.08+0.92*smoothstep(40.0,200.0,-mv.z);
                            gl_PointSize=clamp(uSize*uScale/max(-mv.z,1.0),2.0,10.0);gl_Position=projectionMatrix*mv;}`,
                        fragmentShader:`varying float vFrac;varying float vFade;uniform float uAlpha;
                void main(){vec2 d=gl_PointCoord-0.5;float r2=dot(d,d)*4.0;if(r2>1.0)discard;
                vec3 inner=vec3(0.55,0.35,1.0),outer=vec3(0.15,0.35,0.9);
                float a=exp(-3.0*r2)*uAlpha*vFade*mix(1.0,0.55,vFrac);
                gl_FragColor=vec4(mix(inner,outer,sqrt(vFrac)),a);}`
        }));
        haloPoints.frustumCulled=false;haloPoints.renderOrder=1;haloGroup.add(haloPoints);
        // Faint rim marking the virial radius r200.
        const haloShell=new THREE.Mesh(new THREE.IcosahedronGeometry(1,4),new THREE.ShaderMaterial({
            uniforms:{uFade:{value:1}},
            transparent:true,depthWrite:false,side:THREE.DoubleSide,blending:THREE.AdditiveBlending,
            vertexShader:`varying vec3 vN;varying vec3 vV;void main(){vec4 mv=modelViewMatrix*vec4(position,1.0);
                vN=normalize(normalMatrix*normal);vV=normalize(-mv.xyz);gl_Position=projectionMatrix*mv;}`,
            fragmentShader:`varying vec3 vN;varying vec3 vV;uniform float uFade;void main(){float f=1.0-abs(dot(normalize(vN),normalize(vV)));
                gl_FragColor=vec4(0.3,0.45,1.0,uFade*(0.05+0.4*pow(f,2.5)));}`
        }));
        haloShell.frustumCulled=false;haloShell.renderOrder=1;haloGroup.add(haloShell);
        // Geodesic (icosahedral) grid: uniform cells with no pole pinching.
                const haloGrid=new THREE.LineSegments(new THREE.WireframeGeometry(new THREE.IcosahedronGeometry(1,2)),
            new THREE.LineBasicMaterial({color:0x5a7dff,transparent:true,opacity:0.13,depthWrite:false,blending:THREE.AdditiveBlending}));
        haloGrid.frustumCulled=false;haloGrid.renderOrder=1;haloGroup.add(haloGrid);
        let haloR200=158;
        const haloToggle=document.getElementById('toggleHalo');
        const haloMetrics=document.getElementById('haloMetrics'),haloEmpty=document.getElementById('haloEmpty');
        let haloHidden=false;
        const fullHaloBtn=document.getElementById('viewFullHalo');
        fullHaloBtn.addEventListener('click',()=>{
            if(haloHidden)haloToggle.click();
            controls.flyTo({theta:GALAXY_VIEW.theta,phi:1.2,radius:haloR200*4.2,target:[0,0,0],rate:2.4});
        });
        const nfwShape=x=>Math.log1p(x)-x/(1+x);
        function updateHaloVisual(massT,rs){
            const show=!mondMode&&!haloHidden&&massT>0;
            document.getElementById('tm-r200').textContent=mondMode||massT<=0?'no halo':`${Math.cbrt(3*massT*1e12/(4*Math.PI*200*(3*H0*H0/(8*Math.PI*G)))).toFixed(0)} kpc`;
            haloGroup.visible=show;
            // MOND has no halo, so every halo control and readout goes (and Full halo goes at zero halo mass too).
            haloToggle.hidden=mondMode;fullHaloBtn.hidden=mondMode||massT<=0;
            document.getElementById('haloInfo').hidden=document.getElementById('tmHaloRow').hidden=mondMode;
            haloMetrics.hidden=mondMode||massT<=0;
            haloEmpty.hidden=!haloMetrics.hidden;
            haloEmpty.textContent='Set the halo mass above zero to see its size and shape.';
            if(mondMode||massT<=0){requestRender();return;}
            const rhoCrit=3*H0*H0/(8*Math.PI*G);
            const r200=Math.cbrt(3*massT*1e12/(4*Math.PI*200*rhoCrit)),c=r200/rs,mc=nfwShape(c);
            // Invert the enclosed-mass fraction -> x table by bisection.
            const table=new Float32Array(HALO_TABLE+1);
            for(let k=1;k<=HALO_TABLE;k++){
                const target=k/HALO_TABLE*mc;let lo=0,hi=c;
                for(let it=0;it<40;it++){const mid=(lo+hi)/2;if(nfwShape(mid)<target)lo=mid;else hi=mid;}
                table[k]=(lo+hi)/2*rs;
            }
            const pos=haloGeom.attributes.position.array,frac=haloGeom.attributes.aFrac.array;
            for(let i=0;i<HALO_POINTS;i++){
                const t=haloU[i]*HALO_TABLE,k=Math.min(Math.floor(t),HALO_TABLE-1),r=table[k]+(t-k)*(table[k+1]-table[k]);
                pos[i*3]=haloDirs[i*3]*r;pos[i*3+1]=haloDirs[i*3+1]*r;pos[i*3+2]=haloDirs[i*3+2]*r;frac[i]=r/r200;
            }
            haloGeom.attributes.position.needsUpdate=true;haloGeom.attributes.aFrac.needsUpdate=true;
            haloShell.scale.setScalar(r200);haloGrid.scale.setScalar(r200);haloR200=r200;
            haloUniforms.uAlpha.value=0.05+0.28*Math.min(1,massT/2);
            document.getElementById('haloRadius').textContent=`${r200.toFixed(0)} kpc`;
            document.getElementById('haloScale').textContent=`${rs.toFixed(1)} kpc`;
            document.getElementById('haloConcentration').textContent=c.toFixed(1);
            requestRender();
        }
        haloToggle.addEventListener('click',()=>{
            haloHidden=!haloHidden;
            setSwitch(haloToggle,!haloHidden);
            updateHaloVisual(Number(massSlider.value),Number(scaleSlider.value));
        });
        function fillOrbitLines(){
            const a=orbitLineGeom.attributes.position.array;let o=0;
            for(const idx of orbitLineIdx){
                const t=activeTrajectories[idx];
                for(let s=0;s<orbitSegs;s++){
                    const f0=s*ORBIT_LINE_STEP;
                    const f1=Math.min((s+1)*ORBIT_LINE_STEP,frameCount-1);
                    const i0=f0*3,i1=f1*3;
                    a[o++]=t[i0];a[o++]=t[i0+1];a[o++]=t[i0+2];
                    a[o++]=t[i1];a[o++]=t[i1+1];a[o++]=t[i1+2];
                }
            }
            if(orbitBlendWeight>0)for(let i=0;i<o;i++)a[i]+=lineBlend[i]*orbitBlendWeight;
            orbitLineGeom.attributes.position.needsUpdate=true;
        }
        // Orbit blend (a visual choice, not physics): when a new set of orbits replaces the old one because a slider
        // moved, each star and orbit line eases from where it was drawn onto its new path over ORBIT_BLEND_MS instead of
        // jumping. starBlend / lineBlend hold old drawing minus new path; orbitBlendWeight falls from 1 to 0.
        const ORBIT_BLEND_MS=250;
        const starBlend=new Float32Array(starGeometry.attributes.position.array.length);
        const lineBlend=new Float32Array(orbitLineGeom.attributes.position.array.length);
        let orbitBlendStart=-1,orbitBlendWeight=0;
        // Advances the blend; true while the stars and lines need redrawing for it (including its last step).
        function orbitBlendStep(now){
            if(orbitBlendStart<0)return false;
            const t=Math.min(1,Math.max(0,(now-orbitBlendStart)/ORBIT_BLEND_MS));
            orbitBlendWeight=(1-t)**3; // ease-out: most of the move happens early, so the stars follow a drag closely
            if(t>=1)orbitBlendStart=-1;
            return true;
        }
        // Shows a new set of orbits. blend: ease in from the current drawing. beforeShow runs after the current drawing is
        // copied and before the new orbits are drawn (a custom galaxy swaps in its new stars there, which may change their
        // number and order), so each star and orbit line is matched to its old drawing by its seed; a new star has none
        // and appears on its path at once.
        function swapOrbits(trajectories,blend,beforeShow){
            const pos=starGeometry.attributes.position.array,line=orbitLineGeom.attributes.position.array;
            blend=blend&&!calmMotion();
            let oldPos=null,oldLine=null,oldStar=null,oldLineSlot=null;
            if(blend){ // what is on screen now, any earlier blend included
                oldPos=pos.slice(0,starCount*3);oldLine=line.slice(0,orbitLineIdx.length*orbitSegs*6);
                oldStar=new Map();for(let k=0;k<starCount;k++)oldStar.set(particles[k].seed,k);
                oldLineSlot=new Map(orbitLineIdx.map((k,j)=>[particles[k].seed,j]));
            }
            if(beforeShow)beforeShow();
            activeTrajectories=trajectories;orbitBlendWeight=0;orbitBlendStart=-1;
            updateStarTransforms(simTime);fillOrbitLines();
            if(!blend){requestRender();return;}
            starBlend.fill(0);lineBlend.fill(0);
            for(let k=0;k<starCount;k++){
                const j=oldStar.get(particles[k].seed);
                if(j!==undefined)for(let c=0;c<3;c++)starBlend[k*3+c]=oldPos[j*3+c]-pos[k*3+c];
            }
            const perLine=orbitSegs*6;
            orbitLineIdx.forEach((k,j)=>{
                const old=oldLineSlot.get(particles[k].seed);
                if(old!==undefined)for(let i=0;i<perLine;i++)lineBlend[j*perLine+i]=oldLine[old*perLine+i]-line[j*perLine+i];
            });
            orbitBlendStart=performance.now(); // the render loop draws the blend from its next frame
            requestRender();
        }
        syncStarMeshes();
        fillOrbitLines();

        // A star is ejected once it passes the ejection radius, PM.ejection_factor x R_max of the active galaxy.
        const escapeCountVal=document.getElementById('escape-count-val');
        let lastEscaped=-1;
        // The corner readout follows the active population: its star total and where the ejection radius lies.
        function updateStarTelemetry(){
            document.getElementById('star-total-val').textContent=starCount;
            document.getElementById('starCountStat').textContent=starCount;
            // The star locator's range follows the population, so a bigger galaxy offers more stars to find.
            ['trackInput','fsTrack'].forEach(id=>{const el=document.getElementById(id);if(el)el.max=starCount;});
            const trackMaxEl=document.getElementById('trackMax');if(trackMaxEl)trackMaxEl.textContent=`1–${starCount}`;const trackLastEl=document.getElementById('trackLast');if(trackLastEl)trackLastEl.textContent=starCount;
            if(typeof ejectionRing!=='undefined')ejectionRing.scale.setScalar(ejectionRadius);
            document.getElementById('escape-counter').title=`Stars more than ${ejectionRadius.toFixed(1)} kpc from the centre (${PM.ejection_factor} × the galaxy’s visible edge) count as ejected`;
            lastEscaped=-1;
        }
        updateStarTelemetry();

        // Synchronized escape counter using bisection on exact particle ejection times
        function updateEscapeCounter(timeMyr){
            const t=Math.max(0,Math.min(SIM_TOTAL_TIME_MYR,timeMyr));
            let low=0,high=sortedEscapeTimes.length;
            while(low<high){
                const mid=(low+high)>>1;
                if(sortedEscapeTimes[mid]<=t)low=mid+1;
                else high=mid;
            }
            const escaped=low;
            if(escaped!==lastEscaped){lastEscaped=escaped;escapeCountVal.textContent=escaped;}
        }

        // Sub-frame continuous orbit updates for locked 60 FPS animation
        function updateStarTransforms(timeMyr){
            const fFloat=Math.max(0,Math.min(frameCount-1,timeMyr/SIM_DT_MYR));
            const f0=Math.floor(fFloat);
            const f1=Math.min(f0+1,frameCount-1);
            const alpha=fFloat-f0;
            const posArray=starGeometry.attributes.position.array;
            const i0=f0*3,i1=f1*3;
            for(let k=0;k<starCount;k++){
                const t=activeTrajectories[k];
                posArray[k*3]=t[i0]+(t[i1]-t[i0])*alpha;
                posArray[k*3+1]=t[i0+1]+(t[i1+1]-t[i0+1])*alpha;
                posArray[k*3+2]=t[i0+2]+(t[i1+2]-t[i0+2])*alpha;
            }
            if(orbitBlendWeight>0)for(let i=0,n=starCount*3;i<n;i++)posArray[i]+=starBlend[i]*orbitBlendWeight;
            starGeometry.attributes.position.needsUpdate=true;
        }

        // Render loop: continuous delta-time playback spanning 0 to 1000 Myr (1 Gyr)
        let needsRender=true,lastTime=performance.now(),simTime=0.0,playing=false,lastReportedFrame=-1,playbackMultiplier=1.0;
        const PLAYBACK_SPEED_MYR_PER_SEC=25.0; // half of the nominal 50 Myr/s; UI labels stay 0.25x-2x
        const controls=new SmoothOrbitControls(camera,orbitPlot,{initial:GALAXY_VIEW,glide:motionSetting.glide,onChange:()=>{needsRender=true;}});
        function requestRender(){needsRender=true;}
        // Panel clicks must not reach the controls' drag / wheel / double-click handlers.
        const viewPanel=document.getElementById('viewPanel');
        function setSwitch(btn,on){btn.setAttribute('aria-checked',String(on));btn.setAttribute('aria-pressed',String(on));}
        ['pointerdown','pointermove','pointerup','wheel','dblclick','contextmenu'].forEach(type=>viewPanel.addEventListener(type,e=>e.stopPropagation(),{passive:true}));
        const viewToggle=document.getElementById('viewToggle');
        // Collapsed, the panel is clipped down to a pill around its "View" heading (CSS); this measures that pill, keeping
        // the panel's own padding around the heading.
        function fitViewPill(){
            const panel=viewPanel.getBoundingClientRect(),label=viewToggle.firstElementChild.getBoundingClientRect(),chev=viewToggle.lastElementChild.getBoundingClientRect();
            const padX=panel.right-chev.right,padY=label.top-panel.top;
            viewPanel.style.setProperty('--pill-w',`${Math.ceil(panel.right-label.left+padX)}px`);
            viewPanel.style.setProperty('--pill-h',`${Math.ceil(label.bottom-panel.top+padY)}px`);
        }
        new ResizeObserver(fitViewPill).observe(viewPanel);
        viewPanel.classList.add('collapsed');
        viewToggle.setAttribute('aria-expanded','false');
        viewToggle.addEventListener('click',()=>{
            const collapsed=viewPanel.classList.toggle('collapsed');
            viewToggle.setAttribute('aria-expanded',String(!collapsed));
        });
        // The "?" tips open on hover with a mouse; on a touch screen a tap opens one (and closes the others).
        document.addEventListener('click',e=>{
            const tip=e.target.closest&&e.target.closest('.stat-q');
            document.querySelectorAll('.stat-q.open').forEach(q=>{if(q!==tip)q.classList.remove('open');});
            if(tip)tip.classList.toggle('open');
        });
        document.querySelectorAll('.halo-metric').forEach(metric=>{
            const button=metric.querySelector('button');
            // A mouse has to rest on the card for a moment before it opens, so sweeping past does not open it.
            let openTimer=null;
            metric.addEventListener('pointerenter',event=>{
                if(event.pointerType==='touch')return;
                clearTimeout(openTimer);openTimer=setTimeout(()=>{metric.classList.add('hovered');sync();},HOVER_OPEN_DELAY_MS);
            });
            metric.addEventListener('pointerleave',event=>{
                if(event.pointerType==='touch')return;
                clearTimeout(openTimer);metric.classList.remove('hovered');sync();
            });
            // A mouse only hovers (a click does not pin the card open); touch and keyboard toggle it instead, one card at a time.
            const sync=()=>{
                const open=metric.classList.contains('hovered')||metric.classList.contains('expanded');
                button.setAttribute('aria-expanded',String(open));
                trackExplainerRead(metric,open);
            };
            let lastPointer='';
            button.addEventListener('pointerdown',event=>{lastPointer=event.pointerType;});
            button.addEventListener('click',()=>{
                const mouse=lastPointer==='mouse';lastPointer='';
                if(mouse)return;
                // Opening one card closes the others, so only one explainer is open at a time.
                document.querySelectorAll('.halo-metric.expanded').forEach(other=>{
                    if(other===metric)return;
                    other.classList.remove('expanded');
                    const open=other.classList.contains('hovered');
                    other.querySelector('button').setAttribute('aria-expanded',String(open));
                    trackExplainerRead(other,open);
                });
                metric.classList.toggle('expanded');sync();
            });
        });
        function resetView(){controls.reset();requestRender();}
        document.getElementById('viewReset').addEventListener('click',resetView);
        const nativeFsElement=()=>document.fullscreenElement||document.webkitFullscreenElement||null;
        function setCssFullscreen(on){
            orbitPlot.classList.toggle('fullscreen-active',on);
            document.body.classList.toggle('fullscreen-lock',on);
            if(fsBtn)fsBtn.setAttribute('aria-pressed',String(on));
            syncTutorialFullscreen();
            resizeOrbit();requestAnimationFrame(resizeOrbit);
        }
        function toggleFullscreen() {
            const container = orbitPlot;
            if (nativeFsElement()) {
                (document.exitFullscreen||document.webkitExitFullscreen).call(document);
                return;
            }
            if (container.classList.contains('fullscreen-active')) { setCssFullscreen(false); return; }
            const request=container.requestFullscreen||container.webkitRequestFullscreen;
            if (!request) { setCssFullscreen(true); return; }
            try {
                const result=request.call(container);
                if (result&&result.catch) result.catch(()=>setCssFullscreen(true));
            } catch (err) { setCssFullscreen(true); }
            // iOS Safari silently ignores the request on non-video elements.
            setTimeout(()=>{ if(!nativeFsElement()&&!container.classList.contains('fullscreen-active'))setCssFullscreen(true); },250);
        }
        const fsBtn = document.getElementById('toggleFullscreen');
        fsBtn.addEventListener('click', toggleFullscreen);
        // Builds the Time vs. Escaped Count log from the exact escape times of the active run (independent of scrubbing).
        const LOG_INTERVAL_MYR=5;
        function buildSimulationLog(){
            const log=[];
            let n=0;
            for(let t=0;t<=SIM_TOTAL_TIME_MYR+1e-9;t+=LOG_INTERVAL_MYR){
                while(n<sortedEscapeTimes.length&&sortedEscapeTimes[n]<=t)n++;
                log.push({time:t,escaped:n,total:particles.length,haloMass:activeHaloMassT});
            }
            return log;
        }
        function interpolateAt(values,radius){
            const last=radii.length-1;
            if(radius<=radii[0])return values[0];
            if(radius>=radii[last])return values[last];
            let low=0,high=last;
            while(high-low>1){const m=(low+high)>>1;if(radii[m]<=radius)low=m;else high=m;}
            return values[low]+(radius-radii[low])/(radii[high]-radii[low])*(values[high]-values[low]);
        }
        // Radial profile on a 1 kpc grid, limited to the range covered by the active galaxy's SPARC data.
        function buildRotationCurveCsv(){
            const gas=customActive?componentCurves[2].slice():rotationRows.map(p=>p.gas_kms),gasSq=customActive?componentCurves[2].map(v=>v*v):rotationRows.map(p=>p.gas_sq);
            const disk=customActive?componentCurves[0].map((v,i)=>Math.hypot(v,componentCurves[1][i])):rotationRows.map(p=>Math.sqrt(mlState.disk*p.disk_kms**2+mlState.bulge*p.bulge_kms**2)),err=rotationRows.map(p=>p.error_kms);
            const rs=Number(scaleSlider.value),halo=extraVelocityModel(activeHaloMassT*1e12,rs,r=>interpolateAt(vBary,r));
            const f=v=>v.toFixed(3),frameScale=Math.sqrt(fitFrame.f)/fitFrame.s; // a best fit's distance and tilt (1 otherwise)
            // The sandbox galaxy has no measurements, so its file leaves out the observed and residual columns.
            // In MOND mode the extra column is MOND's boost sqrt(V_MOND^2 - V_bar^2), not a halo, so it is named for that.
            const extra=mondMode?'V_mond_boost':'V_nfw_halo';
            let csv=customActive?`Radius_kpc,V_gas,V_stars,V_bar,${extra},V_total_model\n`:`Radius_kpc,V_obs,V_obs_err,V_gas,V_stars,V_bar,${extra},V_total_model,Residual_V_obs_minus_V_bar\n`;
            for(let r=Math.max(1,Math.ceil(radii[0]-1e-9));r<=radii[radii.length-1]+1e-9;r++){
                const vo=interpolateAt(vObs,r),eo=interpolateAt(err,r),vg=interpolateAt(gas,r)*frameScale,vd=interpolateAt(disk,r)*frameScale;
                const vb=Math.sqrt(Math.max(0,interpolateAt(gasSq,r)*frameScale**2+vd*vd)),vh=mondMode?Math.sqrt(Math.max(mondModelVelocity(vb,r)**2-vb*vb,0)):halo(r);
                const row=customActive?[r,f(vg),f(vd),f(vb),f(vh),f(Math.hypot(vb,vh))]:[r,f(vo),f(eo),f(vg),f(vd),f(vb),f(vh),f(Math.hypot(vb,vh)),f(vo-vb)];
                csv+=row.join(',')+"\n";
            }
            return csv;
        }
        function downloadCsv(filename,content){
            const link=document.createElement('a');
            link.href='data:text/csv;charset=utf-8,'+encodeURIComponent(content);
            link.download=filename;
            document.body.appendChild(link);
            link.click();
            document.body.removeChild(link);
        }
        function exportSimulationData(){
            let csvContent="Time_Myr,Escaped_Count,Total_Particles,Halo_Mass_M200\n";
            buildSimulationLog().forEach(row=>{
                csvContent+=`${row.time},${row.escaped},${row.total},${(row.haloMass*1e12).toExponential(4)}\n`;
            });
            const filePrefix=customActive?'custom_galaxy':activeGalaxy.id.toLowerCase();
            downloadCsv(`${filePrefix}_timeseries_log.csv`,csvContent);
            // Browsers may block back-to-back downloads, so stagger the second file.
            setTimeout(()=>downloadCsv(`${filePrefix}_rotation_curve_model.csv`,buildRotationCurveCsv()),300);
        }
        document.getElementById('exportCsv').addEventListener('click',exportSimulationData);
        const orbitToggle=document.getElementById('toggleOrbits');
        orbitToggle.addEventListener('click',()=>{
            orbitLines.visible=!orbitLines.visible;
            setSwitch(orbitToggle,orbitLines.visible);
            requestRender();
        });
        const gasToggle=document.getElementById('toggleGas');
        gasToggle.addEventListener('click',()=>{
            gasCloud.visible=!gasCloud.visible;
            setSwitch(gasToggle,gasCloud.visible);
            requestRender();
        });
        // Ejection line: the red ring at PM.ejection_factor x R_max. Off by default; the ejection tour cards ask for it.
        const ejectionToggle=document.getElementById('toggleEjection');
        ejectionToggle.addEventListener('click',()=>{
            ejectionLineShown=!ejectionLineShown;
            setSwitch(ejectionToggle,ejectionLineShown);
            ejectionRing.scale.setScalar(ejectionRadius);ejectionRing.visible=ejectionLineShown;
            requestRender();
        });
        document.getElementById('viewFaceOn').addEventListener('click',()=>controls.flyTo({phi:0.04,target:[0,0,0],radius:GALAXY_VIEW.radius,rate:3}));
        document.getElementById('viewEdgeOn').addEventListener('click',()=>controls.flyTo({phi:Math.PI/2,target:[0,0,0],radius:GALAXY_VIEW.radius,rate:3}));
        // Rotate/Pan only changes what a primary mouse drag does; touch gestures are unaffected.
        const modeButtons=[...viewPanel.querySelectorAll('[data-mode]')];
        function setDragMode(mode){
            controls.dragMode=mode;
            orbitPlot.classList.toggle('pan-mode',mode==='pan');
            modeButtons.forEach(b=>b.setAttribute('aria-checked',String(b.dataset.mode===mode)));
        }
        modeButtons.forEach(b=>b.addEventListener('click',()=>setDragMode(b.dataset.mode)));
        // Playback speed multiplier (0.25x, 0.5x, 1x, 2x)
        const speedButtons=[...viewPanel.querySelectorAll('[data-speed]')];
        function setPlaybackMultiplier(speed){
            playbackMultiplier=parseFloat(speed)||1.0;
            speedButtons.forEach(b=>b.setAttribute('aria-checked',String(parseFloat(b.dataset.speed)===playbackMultiplier)));
        }
        speedButtons.forEach((b,idx)=>{
            b.addEventListener('click',()=>setPlaybackMultiplier(b.dataset.speed));
            b.addEventListener('keydown',e=>{
                let nextIdx=-1;
                if(e.key==='ArrowRight'||e.key==='ArrowDown')nextIdx=(idx+1)%speedButtons.length;
                else if(e.key==='ArrowLeft'||e.key==='ArrowUp')nextIdx=(idx-1+speedButtons.length)%speedButtons.length;
                if(nextIdx>=0){
                    e.preventDefault();
                    speedButtons[nextIdx].focus();
                    setPlaybackMultiplier(speedButtons[nextIdx].dataset.speed);
                }
            });
        });
        let containerOriginalWidth = orbitPlot.clientWidth || 800;
        let containerOriginalHeight = orbitPlot.clientHeight || 600;
        /* Adaptive resolution (performance only; the physics is untouched). The GPU cost of the 3D view grows with its pixel
           count, so a large or high-DPI screen (fullscreen especially) can drop well below 60 fps. While the view redraws every
           frame, resolution levels step down when most frames run slow and back up after a spell of smooth frames; a level that
           proves too slow waits longer each time before it is tried again, so the resolution does not flicker between two.
           Level 0 is the screen's own pixel ratio (capped at 2), with 4x MSAA only on low-DPI screens, where edges show most. */
        const RES_SCALES=[1,0.85,0.7,0.6,0.5],RES_MIN_PIXEL_RATIO=0.6;
        const RES_WINDOW_FRAMES=20,RES_SLOW_MS=1000/45,RES_FAST_MS=1000/55,RES_UPGRADE_WINDOWS=8,RES_IGNORE_MS=250;
        let resLevels=[],resLevel=0,resFrames=0,resSlow=0,resFastWindows=0,resUpgradeWindows=RES_UPGRADE_WINDOWS,resLastDowngradeFrom=-1;
        /* Settings' "High-quality visuals" tick box. Until the visitor uses it, quality is automatic (the adaptive steps above)
           and the box shows whether the view is at full resolution. Ticking fixes level 0; unticking fixes the lowest level
           and lite visuals for the whole page (no glow, pulsing, blur or motion; no bloom in the 3D view). In automatic
           mode, lite visuals also come on, for the rest of the visit, once the resolution has had to drop to its lowest
           level. The choice is remembered in this browser (localStorage) so it can be set once before a presentation. */
        const QUALITY_STORAGE_KEY='galaxySimQuality';
        let qualityChoice=null,autoLite=false; // qualityChoice: 'high', 'low' or null (automatic)
        try{const saved=localStorage.getItem(QUALITY_STORAGE_KEY);if(saved==='high'||saved==='low')qualityChoice=saved;}catch(e){}
        function buildResolutionLevels(){
            const native=Math.min(window.devicePixelRatio||1,2);
            resLevels=native<1.5?[{pixelRatio:native,msaa:true}]:[];
            RES_SCALES.forEach(s=>{const pixelRatio=Math.round(native*s*100)/100;if(pixelRatio>=RES_MIN_PIXEL_RATIO||s===1)resLevels.push({pixelRatio,msaa:false});});
            resLevel=qualityChoice==='high'?0:qualityChoice==='low'?resLevels.length-1:Math.min(resLevel,resLevels.length-1);
        }
        buildResolutionLevels();
        const qualityToggle=document.getElementById('qualityToggle'),qualityNote=document.getElementById('qualityNote'),qualityAuto=document.getElementById('qualityAuto');
        function syncQualitySetting(){
            if(!qualityChoice&&resLevel===resLevels.length-1&&resLevels.length>1)autoLite=true;
            const lite=qualityChoice==='low'||!qualityChoice&&autoLite;
            if(document.documentElement.classList.contains('lite')!==lite){document.documentElement.classList.toggle('lite',lite);needsRender=true;}
            document.documentElement.classList.toggle('lite-auto',lite&&!qualityChoice); // automatic lite keeps CSS transitions
            if(bloomPass)bloomPass.enabled=!lite;
            const full=resLevel===0&&!lite;
            qualityToggle.checked=qualityChoice?qualityChoice==='high':full;
            qualityNote.textContent=qualityChoice?'Your choice, remembered on this device.'
                :full?'Automatic: high quality on this device.':'Automatic: lowered to keep the 3D view smooth.';
            qualityAuto.hidden=!qualityChoice;
        }
        function setQualityChoice(choice){
            qualityChoice=choice;autoLite=false;
            try{if(choice)localStorage.setItem(QUALITY_STORAGE_KEY,choice);else localStorage.removeItem(QUALITY_STORAGE_KEY);}catch(e){}
            resUpgradeWindows=RES_UPGRADE_WINDOWS;resLastDowngradeFrom=-1; // automatic starts afresh
            setResolutionLevel(choice==='high'?0:choice==='low'?resLevels.length-1:resLevel);
        }
        qualityToggle.disabled=false;
        qualityToggle.addEventListener('change',()=>setQualityChoice(qualityToggle.checked?'high':'low'));
        qualityAuto.addEventListener('click',()=>{setQualityChoice(null);qualityToggle.focus();});
        function setResolutionLevel(level){
            resLevel=level;resFrames=resSlow=resFastWindows=0;
            resizeOrbit();syncQualitySetting();
        }
        syncQualitySetting();
        // Called once per drawn frame with the time since the previous one (only when the previous frame was drawn too).
        function trackFrameTime(ms){
            if(qualityChoice)return; // the visitor fixed the quality in Settings
            if(ms>RES_IGNORE_MS)return; // a background tab or a one-off stall, not the steady frame rate
            resFrames++;if(ms>RES_SLOW_MS)resSlow++;
            if(resFrames<RES_WINDOW_FRAMES)return;
            const slow=resSlow>RES_WINDOW_FRAMES/2,fast=resSlow===0&&ms<RES_FAST_MS;
            resFrames=resSlow=0;
            if(slow&&resLevel<resLevels.length-1){
                // Falling straight back from a level just tried means it is too slow: wait twice as long before the next try.
                resUpgradeWindows=resLastDowngradeFrom===resLevel?Math.min(resUpgradeWindows*2,64*RES_UPGRADE_WINDOWS):RES_UPGRADE_WINDOWS;
                resLastDowngradeFrom=resLevel;setResolutionLevel(resLevel+1);
            }else if(fast&&resLevel>0&&++resFastWindows>=resUpgradeWindows){
                resLastDowngradeFrom=resLevel-1;setResolutionLevel(resLevel-1);
            }else if(!fast)resFastWindows=0;
        }
        function resizeOrbit(){
            if (!nativeFsElement()) {
                containerOriginalWidth = orbitPlot.clientWidth;
                containerOriginalHeight = orbitPlot.clientHeight;
            }
            if(Math.min(window.devicePixelRatio||1,2)!==(resLevels[0]&&resLevels[0].pixelRatio))buildResolutionLevels(); // moved to another screen
            const w=Math.max(orbitPlot.clientWidth,1),h=Math.max(orbitPlot.clientHeight,1),{pixelRatio,msaa}=resLevels[resLevel];
            renderer.setPixelRatio(pixelRatio);renderer.setSize(w,h,false);
            if(composer){
                const samples=msaa?4:0;
                [composer.renderTarget1,composer.renderTarget2].forEach(t=>{if(t.samples!==undefined&&t.samples!==samples){t.samples=samples;t.dispose();}});
                composer.setPixelRatio(pixelRatio);composer.setSize(w,h);
            }
            starUniforms.uDpr.value=pixelRatio;
            camera.aspect=w/h;camera.updateProjectionMatrix();
            needsRender=true;
        }
        if(window.ResizeObserver)new ResizeObserver(resizeOrbit).observe(orbitPlot);
        window.addEventListener('resize',resizeOrbit);
        function onFullscreenChange() {
            const isFullscreen = Boolean(nativeFsElement() || orbitPlot.classList.contains('fullscreen-active'));
            if (fsBtn) fsBtn.setAttribute('aria-pressed', String(isFullscreen));
            // Layout settles after the change event, so resize now and on the next frame.
            resizeOrbit();
            requestAnimationFrame(resizeOrbit);
        }
        document.addEventListener('fullscreenchange', onFullscreenChange);
        document.addEventListener('webkitfullscreenchange', onFullscreenChange);
        let drewLastFrame=false;
        function renderLoop(now){
            const frameMs=now-lastTime,dt=Math.min(frameMs/1000,0.1);
            lastTime=now;
            if(controls.update(dt))needsRender=true;
            if(orbitBlendStep(now)){
                if(!playing)updateStarTransforms(simTime); // while playing, the step below moves the stars
                fillOrbitLines();needsRender=true;
            }
            if(playing){
                simTime+=dt*PLAYBACK_SPEED_MYR_PER_SEC*playbackMultiplier;
                if(simTime>=SIM_TOTAL_TIME_MYR){
                    simTime=SIM_TOTAL_TIME_MYR;
                    setPlaying(false);
                }
                updateStarTransforms(simTime);
                updateEscapeCounter(simTime);
                const intMyr=Math.floor(simTime);
                if(intMyr!==lastReportedFrame){
                    lastReportedFrame=intMyr;
                    syncTimelineUI(simTime);
                }
                needsRender=true;
            }
            if(needsRender&&drewLastFrame)trackFrameTime(frameMs); // only back-to-back frames measure the frame rate
            drewLastFrame=needsRender;
            if(needsRender){needsRender=false;haloUniforms.uScale.value=starUniforms.uScale.value=mondHazeUniforms.uScale.value=renderer.domElement.height/(2*Math.tan(camera.fov*Math.PI/360));
                // Diffuse glow: dimmer close up so single stars stand out; the disk plane brightens edge-on (longer line of sight).
                const glowZoom=0.35+0.65*smoothStep(20,GAS_RESET_RADIUS,controls.view.radius);
                const tilt=Math.abs(Math.cos(controls.view.phi));
                diskGlowUniforms.uGain.value=0.6*glowZoom*Math.min(3,1/Math.max(tilt,0.33));
                bulgeGlowUniforms.uGain.value=0.6*glowZoom;bulgeGlow.quaternion.copy(camera.quaternion);
                spiralUniforms.uArm.value=spiralPatternSpeed*simTime;
                // Fade the boundary grid as the camera closes in on the visible galaxy.
                const haloFade=0.3+0.7*Math.min(1,Math.max(0,(controls.view.radius-30)/120));
                haloShell.material.uniforms.uFade.value=haloFade;gasMaterial.opacity=gasZoomOpacity(controls.view.radius);haloGrid.material.opacity=0.13*haloFade;updateBlackHole(simTime);if(composer)composer.render();else renderer.render(scene,camera);updateStarMarks();}
            requestAnimationFrame(renderLoop);
        }
        resizeOrbit();requestAnimationFrame(renderLoop);

    const initialHalo=haloCurve(DEFAULTS.massT,DEFAULTS.scaleRadius);
    const totalCurve=vBary.map((v,i)=>Math.hypot(v,initialHalo[i]));
    // χ² needs measured speeds, so the badge is hidden for the imaginary sandbox galaxy.
    // Reduced chi-squared divides by N - k, where k counts the values tuned to the galaxy: the halo's mass and scale
    // radius (NFW) or a0 (MOND best fit), plus the galaxy settings a best fit tunes (disk M/L, bulge M/L where there is
    // a bulge, distance and tilt). Visible matter only and plain MOND use SPARC's standard values and tune nothing.
    const MODEL_VALUES=DATA.model_tuned_values; // MODEL_TUNED_VALUES in the generator
    const tunedCount=(model,fit)=>MODEL_VALUES[model]+(fit?fit.tuned_settings:0);
    const reducedChi=(chi,pointCount,k)=>chi/Math.max(1,pointCount-k);
    // The fit in use: the halo fit (Fit halo to data, until Visible matter only) in NFW mode, or the MOND best fit
    // when Best realistic fits is on. Which halo fit depends on the switch (nfwFitOf). With the halo mass at zero
    // the model is visible matter only, so SPARC's standard values apply however the slider got there.
    let nfwFitApplied=true,appliedFit=null; // appliedFit: the fit applyBaryonState last applied
    function activeFit(){
      if(customActive)return null;
      if(mondMode)return bestFits?activeGalaxy.best_fit.mond:null;
      return nfwFitApplied&&Number(document.getElementById('massSlider').value)>0?nfwFitOf(activeGalaxy):null;
    }
    const activeFitModel=()=>mondMode?(bestFits?'mondBest':a0Manual!==null?'mondTuned':'mond'):(Number(document.getElementById('massSlider').value)>0?'nfw':'visible');
    // Plain-language verdict for a reduced chi-squared. The cut-offs are this site's rule of thumb, not a published standard.
    const CLOSE_FIT_RED_CHI=2,ROUGH_FIT_RED_CHI=10;
    const fitVerdict=red=>red<CLOSE_FIT_RED_CHI?{cls:'good',word:'Close fit'}:red<ROUGH_FIT_RED_CHI?{cls:'ok',word:'Rough fit'}:{cls:'poor',word:'Poor fit'};
    // Akaike information criterion (Akaike 1974). With Gaussian error bars AIC = χ² + P + 2k: the total miss, plus the
    // points a fit paid for moving uncertain inputs (fit.penalty), plus 2 for every value the idea tunes for itself
    // (AIC_OWN_VALUES in the generator: the halo's 2, none for MOND). Only the gap between models scored on the same speeds means anything; the gap words
    // follow Burnham & Anderson (2004): under 2 too close to call, over 10 strong evidence against the trailing model.
    const [AIC_TIE_GAP,AIC_STRONG_GAP]=DATA.aic_gaps; // AIC_TIE_GAP and AIC_STRONG_GAP in the generator
    const aicOf=(chi,k)=>chi+2*k;
    const aicNum=v=>v<100?v.toFixed(1):Math.round(v).toLocaleString('en-GB');
    // Who AIC favours from the gap (MOND's AIC minus the halo's, so positive favours the halo) and how firmly.
    const aicWinner=gap=>Math.abs(gap)<AIC_TIE_GAP?{cls:'tie',word:'Too close to call'}:
      {cls:gap>0?'halo':'mond',word:`${gap>0?'Halo':'MOND'} by ${aicNum(Math.abs(gap))}${Math.abs(gap)>AIC_STRONG_GAP?'':' (narrowly)'}`};
    let shownRedChi=Infinity;  // the reduced χ² on the fit badge now (the tutorial's fitting goal reads it)
    let shownModelKms=null;    // the model speeds behind it, one per measured point
    // Names the model and fit the badge is scoring, so like-for-like pairs are easy to spot.
    function fitLabel(model){
      if(model==='visible')return 'Visible matter only';
      if(model==='mond')return 'Plain MOND';
      if(model==='mondTuned')return 'MOND, your a₀';
      if(model==='mondBest')return a0Manual!==null?'Your a₀, with the best fit’s M/L, distance and tilt':'MOND best fit';
      const fit=activeFit(),massT=Number(document.getElementById('massSlider').value),rs=Number(document.getElementById('scaleSlider').value);
      const isFit=fit&&Math.abs(massT-fit.m200_msun/1e12)<1e-6&&Math.abs(rs-fit.scale_radius_kpc)<1e-6;
      return isFit?(bestFits?'NFW best fit':'NFW halo fit'):fit&&bestFits?'Your halo, with the best fit’s M/L, distance and tilt':'Your halo';
    }
    function updateChi(total){
      const b=document.getElementById('chiBadge');
      b.hidden=customActive;document.getElementById('chiFit').hidden=customActive;document.getElementById('tmChiRow').hidden=customActive;
      if(customActive)return;
      // A hand-set a0 counts as one more tuned value, also on top of the MOND best fit (which keeps a0 at the measured value).
      const model=activeFitModel(),k=tunedCount(model,activeFit())+(model==='mondBest'&&a0Manual!==null?MODEL_VALUES.mondTuned:0);
      const chi=obsV.reduce((s,v,i)=>s+((v-total[i])/obsErr[i])**2,0),red=reducedChi(chi,obsV.length,k),verdict=fitVerdict(red);
      shownRedChi=red;shownModelKms=total;
      const miss=Math.sqrt(chi/obsV.length); // root-mean-square gap in error bars, as on the Scorecard
      document.getElementById('chiFit').textContent=`${fitLabel(model)} · ${k} tuned · about ${miss<10?miss.toFixed(1):miss.toFixed(0)} error bars off`;
      document.getElementById('chiVerdict').textContent=verdict.word;
      const nums=document.getElementById('chiNumbers');
      nums.innerHTML='χ²<sub>r</sub> '+red.toFixed(2);
      nums.title=`χ² = ${chi.toFixed(0)} over ${obsV.length} measured speeds, ${k} values tuned. Lower is better; a χ²ᵣ of about 1 is as close as the measurements allow.`;
      b.className=verdict.cls;
      const fc=document.getElementById('tm-chi');fc.textContent=red.toFixed(2);fc.className=verdict.cls;
    }
    // Each bar is that point's miss in error bars, (V_obs − V_model)/σ, the term χ² squares and adds up (the sandbox has none).
    const residualsOf=total=>obsV.map((v,i)=>obsErr[i]>0?(v-total[i])/obsErr[i]:0);
    // Residual bars are one neutral grey (direction shows the sign), so they never share a colour with a curve or a fit verdict.
    const RESIDUAL_COLOR='rgba(170,184,204,0.6)',RESIDUAL_SWATCH='#aab8cc';
    const AXIS={gridcolor:'rgba(148,170,200,0.08)',gridwidth:1,zerolinecolor:'rgba(148,170,200,0.3)',linecolor:'rgba(148,170,200,0.32)',showline:true,mirror:false,tickcolor:'rgba(148,170,200,0.32)',ticks:'outside',ticklen:4,automargin:true,tickfont:{size:11,color:'#8e9db3',family:'JetBrains Mono,ui-monospace,Consolas,monospace'},title:{font:{size:12,color:'#b8c4d6'}}};
    // Residual bars are about half the mean spacing of the SPARC radii, so dense and sparse curves both read clearly.
    const residualBarWidth=()=>Math.round(53*(radii[radii.length-1]-radii[0])/(radii.length-1))/100;
    // The custom galaxy's stellar disk, bulge and gas speeds are drawn as thin dotted lines (hidden for presets).
    const COMPONENT_STYLE=[['Stellar disk','#ffd166'],['Bulge','#ff8fab'],['Gas','#7bd88f']];
    let componentCurves=COMPONENT_STYLE.map(()=>radii.map(()=>0));
    const componentVisible=i=>customActive&&(i!==1||sandbox.bulgeMass>0); // the sliders' anatomy: the stars may still be catching up
    // "Before" line (a visual aid only): while a slider that reshapes the curve is moved, and for CURVE_GHOST_HOLD_MS
    // after it is let go, a faint wide band in the same colour stays where the changed line was, labelled "before".
    // Anatomy sliders leave the cyan visible-matter line behind; the halo sliders leave the orange total.
    const CURVE_GHOST_HOLD_MS=4000,CURVE_GHOST_FADE_IN_MS=300,CURVE_GHOST_FADE_OUT_MS=900; // it fades in and out, never pops
    const curveGhost={x:[],y:[],rgb:'95,208,224',visible:false,fade:0,leaving:false};
    const curveGhostTrace=()=>({type:'scatter',mode:'lines+text',name:'Before',uid:'curveGhost',showlegend:false,hoverinfo:'skip',visible:curveGhost.visible,opacity:curveGhost.fade,x:curveGhost.x,y:curveGhost.y,
      text:curveGhost.y.map((_,i,a)=>i===a.length-1?'before':''),textposition:'top left',textfont:{size:11,color:`rgba(${curveGhost.rgb},0.8)`},
      line:{color:`rgba(${curveGhost.rgb},0.2)`,width:7,shape:'spline',smoothing:0.6}});
    const buildCurveData=(halo,total)=>[
      {type:'scatter',mode:'markers',name:LEGEND_NAMES.observed,visible:!customActive,x:radii,y:obsV,error_y:{type:'data',array:obsErr,visible:true,color:'rgba(232,238,246,0.5)',thickness:1.1,width:3},marker:{size:6.5,color:'#f4f7fb',line:{color:'#070b14',width:1.4}},customdata:obsErr,hovertemplate:'Observed <b>%{y:.0f}</b> ± %{customdata:.0f} km/s<extra></extra>'},
      {type:'scatter',mode:'lines',name:LEGEND_NAMES.visible,x:radii,y:vBary.slice(),line:{color:'#5fd0e0',width:2.2,dash:'6px,4px',shape:'spline',smoothing:0.6},hovertemplate:'Visible <b>%{y:.0f}</b> km/s<extra></extra>'},
      {type:'scatter',mode:'lines',name:'Dark matter halo',x:radii,y:halo,fill:'tozeroy',fillcolor:'rgba(179,154,232,0.08)',line:{color:'#b39ae8',width:1.8,dash:'dot',shape:'spline',smoothing:0.6},hovertemplate:'Halo <b>%{y:.0f}</b> km/s<extra></extra>'},
      {type:'scatter',mode:'lines',name:'Total model',x:radii,y:total,line:{color:'#ffae5c',width:3,shape:'spline',smoothing:0.6},hovertemplate:'Model <b>%{y:.0f}</b> km/s<extra></extra>'},
      {type:'bar',name:'Residual',visible:!customActive,x:radii,y:residualsOf(total),yaxis:'y2',showlegend:false,width:residualBarWidth(),marker:{color:RESIDUAL_COLOR},hovertemplate:'Residual <b>%{y:+.1f}</b> error bars<extra></extra>'},
      ...COMPONENT_STYLE.map(([name,color],i)=>({type:'scatter',mode:'lines',name,x:radii,y:componentCurves[i].slice(),visible:componentVisible(i),line:{color,width:1.6,dash:'dot',shape:'spline',smoothing:0.6},hovertemplate:name+' <b>%{y:.0f}</b><extra></extra>'})),
      curveGhostTrace() // last trace: updateHalo's Plotly.update leaves it alone
    ];
    // Narrow graphs (phones, and laptops under 1200px where it shares the row with the 3D view) use shorter legend names
    // so no entry is cut off.
    const NARROW_LEGEND=innerWidth<600||(innerWidth>960&&innerWidth<1200);
    const LEGEND_NAMES=NARROW_LEGEND?{observed:'Observed',visible:'Visible matter',noHalo:'No halo'}:{observed:'Observed (SPARC)',visible:'Visible matter (baryons)',noHalo:'Dark matter halo (none)'};
    const curveLayout={paper_bgcolor:'rgba(0,0,0,0)',plot_bgcolor:'rgba(0,0,0,0)',margin:{l:66,r:20,t:44,b:54},font:{color:textColor,size:12,family:'Inter,Segoe UI,system-ui,sans-serif'},
      xaxis:{...AXIS,fixedrange:true,title:{text:'Radius, R (kpc)',standoff:10,font:{size:12,color:'#b8c4d6'}},anchor:'y2',showgrid:true,zeroline:false,hoverformat:'.1f'},
      yaxis:{...AXIS,title:{text:'Orbital speed, V (km/s)',standoff:10,font:{size:12,color:'#b8c4d6'}},range:[0,190],fixedrange:true,domain:[0.32,1],zeroline:false},
      yaxis2:{...AXIS,title:{text:'Obs − model<br>(error bars)',standoff:6,font:{size:11,color:'#b8c4d6'}},domain:[0,0.24],anchor:'x',zeroline:true,zerolinewidth:1.5,nticks:4,fixedrange:true},
      bargap:0.2,legend:{orientation:'h',yanchor:'bottom',y:1.02,xanchor:'left',x:0,font:{size:11.5,color:'#cdd6e3'},itemsizing:'constant',itemwidth:36,entrywidth:196,tracegroupgap:4}, // fixed width: Plotly can measure the text before Inter loads, so entries overlapped
      hovermode:false,dragmode:false};
    // On a phone-width screen the legend sits two entries per row (with shorter names, see LEGEND_NAMES) and the
    // speed axis has a shorter title, leaving more height for the graph.
    if(NARROW_LEGEND){
      curveLayout.legend={...curveLayout.legend,entrywidth:0.5,entrywidthmode:'fraction',itemwidth:30,font:{...curveLayout.legend.font,size:11}};
      curveLayout.yaxis.title={...curveLayout.yaxis.title,text:'Speed, V (km/s)'};
    }
    const curveConfig={responsive:true,displaylogo:false,displayModeBar:false,scrollZoom:false,doubleClick:false};
    // The sandbox has no residuals, so its velocity axis fills the whole plot.
    // A preset galaxy's axis starts at its first measured radius (nothing is drawn inside it, so nothing is extrapolated)
    // and hugs the y axis: CURVE_X_PAD_FRACTION of the span either side keeps the end points and bars from being cut.
    const CURVE_X_PAD_FRACTION=0.012;
    const presetXRange=()=>{const a=radii[0],b=radii[radii.length-1],pad=(b-a)*CURVE_X_PAD_FRACTION;return[Math.max(0,a-pad),b+pad];};
    const curveLayoutNow=()=>({...(customActive?{...curveLayout,xaxis:{...curveLayout.xaxis,anchor:'y',range:[0,radii[radii.length-1]]},yaxis:{...curveLayout.yaxis,domain:[0,1]},yaxis2:{...curveLayout.yaxis2,visible:false}}:{...curveLayout,xaxis:{...curveLayout.xaxis,range:presetXRange()}}),...mondZoneLayout()});
    // MOND boost shading (MOND mode, every galaxy). MOND has no switch-on point: it boosts gravity at every radius, by
    // an amount that grows as the visible matter's own pull g_N = V_bar²/R weakens (Milgrom 1983; the size of the
    // boost follows the interpolating function in mondVelocity, McGaugh, Lelli & Schombert 2016). So the gold's
    // opacity is simply proportional to MOND's speed boost, V_MOND/V_bar − 1: MOND_ZONE_ALPHA_PER_BOOST × boost, so a
    // 1 % boost is all but invisible and 100 % is clear, capped at MOND_ZONE_ALPHA_MAX (a 200 % boost). There is no
    // line: the visitor judges where the boost becomes significant. g_N is taken in the same distance and tilt frame
    // as the MOND curve (mondModelVelocity), so with Best realistic fits on it follows the fit's distance, tilt and
    // a₀. Only the speed panel is shaded (y domain), not the residuals. The shading is a visual aid. The graph is cut
    // into MOND_ZONE_STRIPS strips, each shaded at its midpoint's boost, rounded to MOND_ZONE_LEVELS steps (fine
    // enough that a 1 % boost still gets its own faint step) so neighbouring strips of the same shade merge.
    const MOND_ZONE_ALPHA_PER_BOOST=0.2,MOND_ZONE_ALPHA_MAX=0.4,MOND_ZONE_STRIPS=120,MOND_ZONE_LEVELS=400;
    const mondBoostOfGN=gN=>{const vb=Math.sqrt(gN*M_PER_KPC)/1000;return mondVelocity(vb,1)/vb-1;};
    // ln g_N at any radius, linear between the radii where it is finite; held flat beyond them.
    function mondLogGNAt(logG,r){
      const pts=radii.map((x,i)=>[x,logG[i]]).filter(p=>isFinite(p[1]));
      if(!pts.length)return -Infinity;
      if(r<=pts[0][0])return pts[0][1];
      for(let i=1;i<pts.length;i++)if(r<=pts[i][0]){const[a,ga]=pts[i-1],[b,gb]=pts[i];return ga+(gb-ga)*(r-a)/(b-a);}
      return pts[pts.length-1][1];
    }
    // The shade at radius r, 0 (no boost) to 1 (MOND_ZONE_ALPHA_MAX), proportional to the boost; the graph and the
    // 3D plane both use it.
    function mondZoneLevel(logG,r){
      const lg=mondLogGNAt(logG,r),boost=isFinite(lg)?mondBoostOfGN(Math.exp(lg)):Infinity;
      return Math.min(1,Math.max(0,boost*MOND_ZONE_ALPHA_PER_BOOST/MOND_ZONE_ALPHA_MAX));
    }
    function mondZoneStrips([x0,x1],logG){
      const width=(radii[radii.length-1]-radii[0])/MOND_ZONE_STRIPS,n=Math.max(1,Math.ceil((x1-x0)/width)),strips=[];
      for(let k=0;k<n;k++){
        const a=x0+(x1-x0)*k/n,b=x0+(x1-x0)*(k+1)/n,level=Math.round(mondZoneLevel(logG,(a+b)/2)*MOND_ZONE_LEVELS);
        const last=strips[strips.length-1];
        if(last&&last.level===level)last.x1=b;else strips.push({x0:a,x1:b,level});
      }
      return strips.filter(s=>s.level>0).map(({x0,x1,level})=>({type:'rect',layer:'below',xref:'x',yref:'y domain',x0,x1,y0:0,y1:1,line:{width:0},
        fillcolor:`rgba(242,200,121,${(MOND_ZONE_ALPHA_MAX*level/MOND_ZONE_LEVELS).toFixed(4)})`}));
    }
    const mondLogGN=()=>radii.map((r,i)=>r>0&&vBary[i]>0?Math.log((vBary[i]*fitFrame.s*1000)**2/(r*fitFrame.f*M_PER_KPC)):-Infinity);
    // True when the visible pull is above a₀ somewhere, where MOND's boost is under ≈26 % and the gold is faint.
    const mondFaintSomewhere=()=>mondLogGN().some(g=>g>=Math.log(MOND_A0));
    function mondZoneLayout(){
      if(!mondMode){setMondZone3D(null);return{shapes:[],annotations:[]};}
      const logG=mondLogGN(),last=radii[radii.length-1];
      setMondZone3D(r=>mondZoneLevel(logG,r),last); // the 3D view's gold plane uses the same shade at every radius
      return{
        shapes:mondZoneStrips([radii[0],last],logG),
        // The label sits in the bottom-right corner, below the curves, where the graph is emptiest.
        annotations:[{xref:'x',yref:'y domain',x:last,xanchor:'right',xshift:-6,y:0.02,yanchor:'bottom',showarrow:false,
          text:'Deeper gold = bigger MOND boost',font:{size:11,color:'#f2c879'}}]
      };
    }
    Plotly.newPlot('curvePlot',buildCurveData(initialHalo,totalCurve),curveLayoutNow(),curveConfig);
    updateChi(totalCurve);
    setupCurveReadout();
    /* ---------- a₀ explainer (The two ideas page, "Find a₀ yourself" card) ----------
       "Find a₀ yourself": a log-log plot of gravity boost g/g_N against the visible matter's own pull g_N in m/s².
       The dots are fixed measurements, every SPARC radius of the presets: g_N = V_bar²/R with SPARC's standard
       mass-to-light ratios, and the boost the measured speed asks for, V_obs²/V_bar² (points outside the axes are
       drawn nowhere but still count in the miss). The slider sets a₀, which slides the simulator's own MOND formula
       (mondVelocity: McGaugh, Lelli & Schombert 2016, eq. 4) and its two limiting rules, Newton's ×1 and the deep-MOND
       ×√(a₀/g_N) (Milgrom 1983), sideways. The readout gives the rms gap between curve and dots (in log g) as a speed. */
    const A0_PLOT={w:400,h:250,l:40,r:12,t:16,b:38,xMin:-12.3,xMax:-8.7,yMin:Math.log10(0.6),yMax:Math.log10(20),yTicks:[1,3,10]};
    const A0_MEASURED_LOG=Math.log10(MOND_A0_DEFAULT),A0_NEAR_BEST_DEX=0.04; // "close to the best match" within ±10 % of it
    const a0GravityBoost=(gN,a0)=>{const vb=Math.sqrt(gN*M_PER_KPC)/1000;return(mondVelocity(vb,1,a0)/vb)**2;};
    function setupA0Explainer(){
      const svg=document.getElementById('a0Plot'),slider=document.getElementById('a0Slider'),readout=document.getElementById('a0Readout');
      if(!svg)return;
      const P=A0_PLOT,plotW=P.w-P.l-P.r,plotH=P.h-P.t-P.b;
      const X=lx=>P.l+(lx-P.xMin)/(P.xMax-P.xMin)*plotW,Y=b=>P.t+(P.yMax-Math.log10(b))/(P.yMax-P.yMin)*plotH;
      const x0=X(P.xMin),x1=X(P.xMax),yTop=P.t,yBot=P.t+plotH,yOne=Y(1);
      const points=Object.values(GALAXIES).flatMap(galaxy=>{
        const rows=sparcRowsOf(galaxy),vBar=sparcBaryons(rows,DATA.upsilon_disk,DATA.upsilon_bulge);
        return rows.flatMap((p,i)=>vBar[i]>0&&p.radius_kpc>0?[{gN:(vBar[i]*1000)**2/(p.radius_kpc*M_PER_KPC),boost:(p.observed_kms/vBar[i])**2}]:[]);
      });
      const dots=points.map(({gN,boost})=>{const lx=Math.log10(gN),ly=Math.log10(boost);
        return lx<P.xMin||lx>P.xMax||ly<P.yMin||ly>P.yMax?'':`<circle cx="${X(lx).toFixed(1)}" cy="${Y(boost).toFixed(1)}" r="2"/>`;}).join('');
      // Mean and rms of log10(measured boost ÷ MOND's boost): positive mean = MOND gives too little boost.
      const gap=la=>{const d=points.map(({gN,boost})=>Math.log10(boost/a0GravityBoost(gN,10**la)));
        return{mean:d.reduce((s,v)=>s+v,0)/d.length,rms:Math.sqrt(d.reduce((s,v)=>s+v*v,0)/d.length)};};
      let bestLog=+slider.min;
      for(let la=+slider.min;la<=+slider.max;la+=0.005)if(gap(la).rms<gap(bestLog).rms)bestLog=la;
      const xTicks=[-12,-11,-10,-9].map(e=>[e,`10${String(e).replace('-','⁻').replace(/\d/g,d=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[d])}`]);
      svg.innerHTML=P.yTicks.map(b=>`<path d="M${x0} ${Y(b)}H${x1}" stroke="currentColor" stroke-opacity=".1"/><text x="${x0-5}" y="${Y(b)+3.5}" text-anchor="end">×${b}</text>`).join('')
        +xTicks.map(([lx,t])=>`<path d="M${X(lx)} ${yBot}v4" stroke="currentColor" stroke-opacity=".5"/><text x="${X(lx)}" y="${yBot+15}" text-anchor="middle">${t}</text>`).join('')
        +`<path d="M${x0} ${yTop}V${yBot}H${x1}" fill="none" stroke="currentColor" stroke-opacity=".35"/>`
        +`<g fill="#cfdcf0" fill-opacity=".45">${dots}</g>`
        +`<path d="M${x0} ${yOne}H${x1}" stroke="#8ab4f8" stroke-width="1.4" stroke-dasharray="5 4"/>`
        +`<text x="${x0+5}" y="${yOne+14}" class="a0-newton">Newton: ×1</text>`
        +`<g id="a0Moving"><path stroke="#ffe2c2" stroke-opacity=".45" stroke-dasharray="2 3"/><text class="a0-mark-text" text-anchor="middle"></text>`
        +`<path stroke="#ffae5c" stroke-opacity=".7" stroke-width="1.4" stroke-dasharray="5 4"/><path fill="none" stroke="#ffae5c" stroke-width="2.6"/>`
        +`<circle r="3.5" fill="none" stroke="#f4f7fb" stroke-width="1.4"/></g>`
        +`<text x="${(x0+x1)/2}" y="${P.h-4}" text-anchor="middle">Visible matter’s pull (m/s²) →</text>`
        +`<text x="11" y="${(yTop+yBot)/2}" text-anchor="middle" transform="rotate(-90 11 ${(yTop+yBot)/2})">Gravity boost needed</text>`;
      const svgClip=`<clipPath id="a0Clip"><rect x="${x0}" y="${yTop}" width="${plotW}" height="${plotH}"/></clipPath>`;
      svg.insertAdjacentHTML('afterbegin',`<defs>${svgClip}</defs>`);
      const moving=svg.querySelector('#a0Moving'),[line,label,rule,curve,corner]=moving.children;
      moving.setAttribute('clip-path','url(#a0Clip)');
      const sci=la=>`${(10**(la+10)).toFixed(2)} × 10⁻¹⁰ m/s²`;
      function update(){
        const la=+slider.value,a0=10**la,xa=X(la),ruleEnd=la+0.3,{mean,rms}=gap(la);
        line.setAttribute('d',`M${xa} ${yTop+12}V${yBot}`);
        label.setAttribute('x',xa);label.setAttribute('y',yTop+8);label.textContent='a₀';
        rule.setAttribute('d',`M${x0} ${Y(10**((la-P.xMin)/2))}L${X(ruleEnd)} ${Y(10**((la-ruleEnd)/2))}`);
        curve.setAttribute('d',Array.from({length:181},(_,i)=>{const lx=P.xMin+(P.xMax-P.xMin)*i/180;return`${i?'L':'M'}${X(lx).toFixed(1)} ${Y(a0GravityBoost(10**lx,a0)).toFixed(1)}`;}).join(''));
        corner.setAttribute('cx',xa);corner.setAttribute('cy',yOne);
        document.getElementById('a0Value').textContent=`a₀ = ${sci(la)}`;
        const miss=Math.round((10**(rms/2)-1)*100);
        readout.innerHTML=Math.abs(la-bestLog)<=A0_NEAR_BEST_DEX
          ?`<b>Best fit</b> for these galaxies: MOND misses the measured speeds by only <b>${miss}%</b>.`
          :`Too ${mean>0?'small':'big'}: MOND predicts stars too ${mean>0?'slow':'fast'}, off by <b>${miss}%</b>. Slide ${mean>0?'right':'left'}.`;
      }
      slider.addEventListener('input',update);
      document.getElementById('a0Snap').addEventListener('click',()=>{slider.value=A0_MEASURED_LOG;update();});
      update();
    }
    setupA0Explainer();
    /* ---------- Rotation-curve readout ----------
       Replaces Plotly's hover box, which jumped from point to point. The numbers are always the values at a real
       SPARC radius (the nearest one to the pointer); only the box, guide line and dots glide between radii, so the
       motion is smooth without inventing values between measurements. Mouse: hover. Touch: tap or slide along the
       graph; the readout stays put (and updates live as sliders move) until you tap outside the graph. */
    function setupCurveReadout(){
      const gd=document.getElementById('curvePlot'),wrap=gd.parentElement;
      const layer=document.createElement('div');
      layer.className='curve-hover';layer.setAttribute('aria-hidden','true');
      layer.innerHTML='<div class="ch-line"></div><div class="ch-dots"></div><div class="ch-box"><div class="ch-r"></div><div class="ch-rows"></div></div>';
      wrap.appendChild(layer);
      const line=layer.querySelector('.ch-line'),dotsEl=layer.querySelector('.ch-dots'),box=layer.querySelector('.ch-box');
      const rEl=layer.querySelector('.ch-r'),rowsEl=layer.querySelector('.ch-rows');
      // [trace index, short label (null = 'Model' or 'MOND'), colour]; trace 4 (residual) is added as its own row.
      const ROWS=[[0,'Observed','#f4f7fb'],[3,null,'#ffae5c'],[1,'Visible','#5fd0e0'],[2,'Halo','#b39ae8'],[5,'Disk','#ffd166'],[6,'Bulge','#ff8fab'],[7,'Gas','#7bd88f']];
      const isOn=t=>!!t&&t.visible!==false&&t.visible!=='legendonly';
      let active=false,pinned=false,touchDown=false,idx=-1,target=0,shown=0,boxX=0,boxY=0,boxGoal=0,lastT=0,raf=0,dots=[];
      const axes=()=>{const fl=gd._fullLayout;return fl&&fl.xaxis&&fl.yaxis&&fl.xaxis.p2l?fl:null;};
      const radiiNow=()=>(gd.data&&gd.data[3]&&gd.data[3].x)||[];
      // Nearest SPARC radius to a screen point, or null if the point is outside the plotting area (e.g. on the legend).
      function indexAt(clientX,clientY){
        const fl=axes(),xs=radiiNow();if(!fl||!xs.length)return null;
        const rect=gd.getBoundingClientRect(),px=clientX-rect.left-fl.xaxis._offset,py=clientY-rect.top;
        if(px<-24||px>fl.xaxis._length+24||py<fl.yaxis._offset-8)return null;
        const x=fl.xaxis.p2l(px);let best=0;
        for(let i=1;i<xs.length;i++)if(Math.abs(xs[i]-x)<Math.abs(xs[best]-x))best=i;
        return best;
      }
      function fill(i){
        const d=gd.data,xs=radiiNow();if(!xs.length)return;
        rEl.textContent=`R = ${Number(xs[i]).toFixed(1)} kpc`;
        let html='';dots=[];
        ROWS.forEach(([k,label,colour])=>{
          const t=d[k];if(!isOn(t)||!t.y||t.y[i]==null)return;
          const v=Number(t.y[i]);
          const value=k===0?`${v.toFixed(0)} ± ${Number(t.customdata[i]).toFixed(0)}`:v.toFixed(0);
          html+=`<div class="ch-row"><i style="background:${colour}"></i><span>${label||(mondMode?'MOND':'Model')}</span><b>${value} km/s</b></div>`;
          dots.push([k,colour]);
        });
        if(isOn(d[4])&&d[4].y){const r=Number(d[4].y[i]);html+=`<div class="ch-row ch-res"><i style="background:${RESIDUAL_SWATCH}"></i><span>Residual</span><b>${r>=0?'+':'−'}${Math.abs(r).toFixed(1)} error bars</b></div>`;}
        rowsEl.innerHTML=html;
        dotsEl.innerHTML=dots.map(([,c])=>`<div class="ch-dot" style="color:${c}"></div>`).join('');
      }
      // Draw at a fractional radius index f (between two SPARC points while gliding).
      function place(f){
        const fl=axes(),xs=radiiNow(),d=gd.data;if(!fl||!xs.length)return;
        const i0=Math.max(0,Math.min(xs.length-1,Math.floor(f))),i1=Math.min(xs.length-1,i0+1),t=f-i0;
        const at=arr=>Number(arr[i0])+(Number(arr[i1])-Number(arr[i0]))*t;
        const xa=fl.xaxis,ya=fl.yaxis,ya2=fl.yaxis2;
        const x=xa._offset+xa.l2p(at(xs)),top=ya._offset;
        const bottom=isOn(d[4])&&ya2&&ya2._length?ya2._offset+ya2._length:ya._offset+ya._length;
        line.style.transform=`translate(${x}px,${top}px)`;line.style.height=`${bottom-top}px`;
        [...dotsEl.children].forEach((el,j)=>{
          const k=dots[j]&&dots[j][0],tr=d[k];if(!tr||!tr.y)return;
          const y=Math.max(top,Math.min(ya._offset+ya._length,ya._offset+ya.l2p(at(tr.y))));
          el.style.transform=`translate(${x}px,${y}px)`;
        });
        // The box sits in the lower part of the speed panel (usually empty: the curves rise to the top), right of
        // the line and flipping left near the edge; boxX eases so the flip is smooth too.
        const w=box.offsetWidth,W=gd.clientWidth;
        boxGoal=x+10+w>W-4?x-10-w:x+10;boxGoal=Math.max(4,Math.min(W-w-4,boxGoal));
        boxY=Math.max(top+6,ya._offset+ya._length-box.offsetHeight-8);
        box.style.transform=`translate(${boxX}px,${boxY}px)`;
        return x;
      }
      function tick(now){
        raf=0;
        const dt=lastT?Math.min(0.1,(now-lastT)/1000):1/60;lastT=now;
        const k=calmMotion()?1:1-Math.exp(-16*dt);
        shown+=(target-shown)*k;if(Math.abs(target-shown)<0.002)shown=target;
        place(shown);
        boxX+=(boxGoal-boxX)*k;if(Math.abs(boxGoal-boxX)<0.3)boxX=boxGoal;
        box.style.transform=`translate(${boxX}px,${boxY}px)`;
        if(active&&(shown!==target||boxX!==boxGoal))raf=requestAnimationFrame(tick);else lastT=0;
      }
      const kick=()=>{if(!raf)raf=requestAnimationFrame(tick);};
      function show(i){
        if(i!==idx){idx=i;fill(i);}
        target=i;
        if(!active){active=true;shown=i;lastT=0;place(i);boxX=boxGoal;layer.classList.add('on');}
        kick();
      }
      function hide(){active=pinned=false;idx=-1;layer.classList.remove('on');}
      wrap.addEventListener('pointermove',e=>{
        if(e.pointerType==='touch'&&!touchDown)return;
        const i=indexAt(e.clientX,e.clientY);
        if(i===null){if(!pinned)hide();return;}
        show(i);
      },{passive:true});
      wrap.addEventListener('pointerleave',e=>{if(e.pointerType!=='touch'&&!pinned)hide();},{passive:true});
      wrap.addEventListener('pointerdown',e=>{
        if(e.pointerType!=='touch')return;
        const i=indexAt(e.clientX,e.clientY);if(i===null)return;
        touchDown=true;pinned=true;show(i);
      },{passive:true});
      ['pointerup','pointercancel'].forEach(type=>window.addEventListener(type,()=>{touchDown=false;},{passive:true}));
      document.addEventListener('pointerdown',e=>{if(pinned&&!wrap.contains(e.target))hide();},{passive:true});
      // Slider moves, MOND, legend clicks and galaxy changes redraw the plot: refresh the numbers in place.
      gd.on('plotly_afterplot',()=>{
        if(!active)return;
        const n=radiiNow().length;if(!n){hide();return;}
        if(idx>n-1){target=shown=n-1;}
        const keep=Math.min(idx,n-1);idx=-1;fill(keep);idx=keep;place(shown);kick();
      });
      window.addEventListener('resize',()=>{if(active){place(shown);boxX=boxGoal;kick();}});
    }

    const massSlider=document.getElementById('massSlider'),scaleSlider=document.getElementById('scaleSlider');
    let sliderFrame=0,curveSettleTimer=null,sliderDragging=false;
    const fsSliders=document.getElementById('fsSliders'),fsMass=document.getElementById('fsMassSlider'),fsScale=document.getElementById('fsScaleSlider');
    // The mass slider grows for massive halos so a fitted value is never pinned to the end of its track. In the Custom
    // Sandbox it spans 0 to HALO_FINE_RANGE x the stellar-to-halo baseline, so it fine-tunes that baseline: haloFine is
    // M200 as a multiple of it, reset to 1 whenever the anatomy changes. rsManual records that the user took over r_s.
    const HALO_FINE_RANGE=5;
    // The scale-radius slider runs 5 to 60 kpc (the presets' fit range). In the sandbox a heavy galaxy's typical halo can
    // be wider than that, so the track stretches to SANDBOX_RS_HEADROOM x the typical value (in 10 kpc steps).
    const HALO_SCALE_MAX_KPC=60,SANDBOX_RS_HEADROOM=2;
    const sandboxScaleMax=rs=>Math.max(HALO_SCALE_MAX_KPC,Math.ceil(SANDBOX_RS_HEADROOM*rs/10)*10);
    let haloFine=1,rsManual=false;
    function configureHaloSliders(){
      if(customActive){
        const maxT=DEFAULTS.massT*HALO_FINE_RANGE;
        massSlider.max=fsMass.max=String(maxT);
        massSlider.step=fsMass.step=String(maxT/500);
        scaleSlider.max=fsScale.max=String(DEFAULTS.scaleMax);
        massSlider.value=haloFine*DEFAULTS.massT;
        if(!rsManual)scaleSlider.value=DEFAULTS.scaleRadius;
        return;
      }
      massSlider.step=fsMass.step='0.01';
      scaleSlider.max=fsScale.max=String(HALO_SCALE_MAX_KPC);
      const maxT=String(Math.max(2,Math.ceil(2*DEFAULTS.massT/0.5)*0.5));
      massSlider.max=maxT;fsMass.max=maxT;
      massSlider.value=DEFAULTS.massT;scaleSlider.value=DEFAULTS.scaleRadius;
    }
    configureHaloSliders();
    const haloMassText=massT=>customActive?formatMass(massT*1e12):`${massT.toFixed(2)} × 10¹² M☉`;
    // Orbits follow the sliders live. Recalculating every star's 1 Gyr orbit takes ~80 ms (longer on slower machines),
    // so it runs in a background worker and the page never freezes. While a slider moves, each finished set is shown
    // (eased in by swapOrbits) and, if the settings changed meanwhile, the next one starts at once: several updates a
    // second during a drag. The worker runs the page's own integrateStars and accelFactor, so the numbers are the same
    // as the main-thread path (integrateTrajectories), which start-up and the physics checks use. Picking a preset
    // galaxy goes through the worker too: its new stars are shown together with their orbits (pendingPresetStars).
    let pendingCustomStars=null; // a custom galaxy's new anatomy, waiting for its stars (rebuildCustomGalaxy)
    let pendingPresetStars=null; // a newly picked preset's stars {anatomy,count}, waiting for their orbits (loadPreset)
    const ORBIT_SEND_FALLBACK_MS=100;
    let orbitWorker=null,orbitInFlight=null,orbitSendQueued=false,orbitRequests=0,orbitGeneration=0,spareOrbitBuffer=null,workerOrbitBuffer=null;
    function getOrbitWorker(){
      if(orbitWorker===null){
        try{
          const constants={DT_SUB,SUBSTEPS,SIM_DT_MYR,frameCount,ACCEL_TABLE_SIZE,R_MAX_TABLE,INV_DR_TABLE};
          const source=Object.entries(constants).map(([k,v])=>`const ${k}=${v};`).join('')+accelFactor+integrateStars+'('+orbitWorkerMain+')();';
          orbitWorker=new Worker(URL.createObjectURL(new Blob([source],{type:'text/javascript'})));
          orbitWorker.onmessage=onOrbitResult;
          orbitWorker.onerror=()=>{orbitWorker=false;orbitInFlight=null;refreshOrbits();}; // fall back to the main thread
        }catch(e){orbitWorker=false;}
      }
      return orbitWorker||null;
    }
    // Runs inside the worker: one calculation per message, written into the buffer it was lent (or a new one).
    function orbitWorkerMain(){
      onmessage=e=>{
        const job=e.data,stride=frameCount*3;
        const buffer=job.buffer&&job.buffer.length>=job.count*stride?job.buffer:new Float32Array(job.count*stride);
        const trajectories=Array.from({length:job.count},(_,k)=>buffer.subarray(k*stride,(k+1)*stride));
        const escapeByStar=new Float64Array(job.count),escapeTimes=[];
        integrateStars(job,trajectories,escapeByStar,escapeTimes);
        postMessage({buffer,escapeByStar,escapeTimes},[buffer.buffer,escapeByStar.buffer]);
      };
    }
    // Asks for the orbits of the current settings. Without a worker, the main thread recalculates once the slider is let go.
    function requestOrbits(){
      orbitRequests++;
      if(!getOrbitWorker()){
        clearTimeout(orbitModelTimer);
        if(!sliderDragging)orbitModelTimer=setTimeout(refreshOrbits,120);
        return;
      }
      queueOrbitJob();
    }
    // Builds and sends the next calculation just after the coming frame is drawn, so building it (a few ms) and showing
    // the last one never land in the same frame.
    function queueOrbitJob(){
      if(orbitInFlight||orbitSendQueued)return;
      orbitSendQueued=true;
      const send=()=>{if(!orbitSendQueued)return;orbitSendQueued=false;if(!orbitInFlight&&orbitWorker)sendOrbitJob();}; // the worker may have failed since
      requestAnimationFrame(()=>setTimeout(send));
      setTimeout(send,ORBIT_SEND_FALLBACK_MS); // no frames come in a background tab; the counter and tutorial still need the orbits
    }
    function sendOrbitJob(){
      const massT=Number(massSlider.value),rs=Number(scaleSlider.value);
      let job,population=null;
      if(pendingCustomStars&&customActive){
        // A custom galaxy's new stars are built now but only shown with their orbits (onOrbitResult).
        const{anatomy,baseline}=pendingCustomStars,shown=populationState();pendingCustomStars=null;pendingPresetStars=null;
        setPopulation(anatomy,starCountFor(visibleMassOf(anatomy),sandboxTemplateMass()));
        job=orbitJobFor(massT,rs);population={state:populationState(),baseline};
        restorePopulation(shown);
      }else if(pendingPresetStars&&!customActive){
        // A new preset's stars, the same way: built now, shown with their orbits (no easing between two galaxies).
        const{anatomy,count}=pendingPresetStars,shown=populationState();pendingPresetStars=null;
        setPopulation(anatomy,count);
        job=orbitJobFor(massT,rs);population={state:populationState(),preset:true};
        restorePopulation(shown);
      }else{
        pendingCustomStars=null;pendingPresetStars=null;
        job=orbitJobFor(massT,rs);
      }
      const buffer=spareOrbitBuffer;spareOrbitBuffer=null;
      orbitInFlight={massT:job.massT,mond:job.mond,population,request:orbitRequests,generation:orbitGeneration};
      orbitWorker.postMessage({count:job.count,table:job.table,initial:job.initial,limit:job.limit,buffer},
        buffer?[job.initial.buffer,buffer.buffer]:[job.initial.buffer]);
    }
    function onOrbitResult(e){
      const sent=orbitInFlight,{buffer,escapeByStar,escapeTimes}=e.data;orbitInFlight=null;
      if(sent.generation===orbitGeneration){
        const count=sent.population?sent.population.state.starCount:starCount;
        const preset=!!sent.population&&sent.population.preset;
        swapOrbits(trajectoryViewsOf(buffer,count),!preset,sent.population&&(()=>{
          restorePopulation(sent.population.state);
          syncStarMeshes();updateStarTelemetry();if(!preset)updateCustomSummary(sent.population.baseline);
        }));
        applyEscapes(sent,escapeByStar,escapeTimes);updateEscapeCounter(simTime);
        spareOrbitBuffer=workerOrbitBuffer;workerOrbitBuffer=buffer; // the set no longer shown is lent out next time
      }else spareOrbitBuffer=buffer; // a galaxy switch since: these orbits are for the old one
      if(sent.request!==orbitRequests)queueOrbitJob();
    }
    // All at once on the main thread (custom galaxy rebuilds that are not live, and anything without a worker); a calculation still in the worker is dropped.
    function refreshOrbits(){
      clearTimeout(orbitModelTimer);
      orbitGeneration++;
      if(pendingCustomStars){if(customActive)rebuildCustomStars();else pendingCustomStars=null;}
      if(pendingPresetStars){
        if(!customActive){setPopulation(pendingPresetStars.anatomy,pendingPresetStars.count);syncStarMeshes();updateStarTelemetry();}
        pendingPresetStars=null;
      }
      swapOrbits(integrateTrajectories(Number(massSlider.value),Number(scaleSlider.value)),false);
      if(workerOrbitBuffer){spareOrbitBuffer=spareOrbitBuffer||workerOrbitBuffer;workerOrbitBuffer=null;}
      updateEscapeCounter(simTime);
    }
    function syncFsSliders(){
      fsMass.value=massSlider.value;fsScale.value=scaleSlider.value;
      document.getElementById('fsMassValue').textContent=haloMassText(Number(massSlider.value));
      document.getElementById('fsScaleValue').textContent=`${Number(scaleSlider.value).toFixed(1)} kpc`;
      document.getElementById('fsHaloRows').hidden=mondMode; // no halo in MOND, so no halo sliders
      document.getElementById('fsMondRows').hidden=!mondMode;
      document.getElementById('fsSandboxRows').hidden=!customActive;
    }
    [[fsMass,massSlider],[fsScale,scaleSlider]].forEach(([mini,main])=>{
      mini.addEventListener('input',()=>{main.value=mini.value;main.dispatchEvent(new Event('input'));});
      mini.addEventListener('change',()=>{main.value=mini.value;main.dispatchEvent(new Event('change'));});
      mini.addEventListener('pointerdown',()=>{sliderDragging=true;clearTimeout(orbitModelTimer);});
    });
    ['pointerdown','pointermove','pointerup','wheel','dblclick','contextmenu','touchstart'].forEach(type=>fsSliders.addEventListener(type,e=>e.stopPropagation(),{passive:true}));
    // Halo and total-model curves for the active galaxy under the current gravity model.
    function modelCurves(massT,rs){
      const halo=mondMode?vBary.map(()=>0):haloCurve(massT,rs);
      const total=mondMode?vBary.map((v,i)=>mondModelVelocity(v,radii[i])):vBary.map((v,i)=>Math.hypot(v,halo[i]));
      return{halo,total};
    }
    /* ---------- Custom sandbox ----------
       "Custom Sandbox" swaps the galaxy dropdown for six anatomy sliders (disk, bulge, gas) and a halo stability
       monitor. sandbox holds the current anatomy; a 'sandboxchange' event announces every change. The monitor
       never blocks anything: out-of-range halos only raise a warning so unphysical "monster galaxies" can be run. */
    const [STABLE_C_MIN,STABLE_C_MAX]=DATA.stable_concentration;
    const superscript=n=>String(n).replace('-','⁻').replace(/\d/g,d=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[d]);
    const formatMass=m=>{
      if(!(m>0))return '0 M☉';
      const e=Math.floor(Math.log10(m));
      return `${(m/10**e).toFixed(2)} × 10${superscript(e)} M☉`;
    };
    const formatKpc=v=>`${v.toFixed(1)} kpc`;
    const formatPercent=f=>`${(100*f).toFixed(1)}%`;
    const SANDBOX_SLIDERS=[
      {key:'diskMass',id:'sbDiskMass',format:formatMass},
      {key:'diskScale',id:'sbDiskScale',format:formatKpc},
      {key:'truncation',id:'sbTruncation',format:formatKpc},
      {key:'bulgeMass',id:'sbBulgeMass',format:formatMass},
      {key:'bulgeRadius',id:'sbBulgeRadius',format:formatKpc},
      {key:'gasMass',id:'sbGasMass',format:formatMass},
    ].map(slider=>({...slider,input:document.getElementById(slider.id),output:document.getElementById(slider.id+'Value')}));
    const sandbox={};
    const sandboxPanel=document.getElementById('sandboxPanel');
    const bulgeRadiusControl=document.getElementById('sbBulgeRadiusControl');
    const bulgeRadiusHelp=document.getElementById('sbBulgeRadiusHelp');
    const BULGE_RADIUS_HELP=bulgeRadiusHelp.innerHTML;
    // Galaxy type card: names the kind of galaxy the anatomy sliders describe. Thresholds are rules of thumb:
    // Hubble-type bulge-to-total ratios (Graham & Worley 2008) and low surface brightness meaning a central stellar
    // surface density well below Freeman's (1970) typical disk value.
    function classifyGalaxy(g){
      const stellar=g.diskMass+g.bulgeMass,bt=g.bulgeMass/stellar,gasFrac=g.gasMass/(stellar+g.gasMass);
      const sigma0=g.diskMass/(2*Math.PI*(g.diskScale*1e3)**2); // central disk surface density, M☉/pc²
      const tags=[];
      if(stellar>=8e10)tags.push('Giant');
      if(stellar<3e9)tags.push('Dark matter dominated');
      if(gasFrac>=0.4)tags.push('Gas-rich: lots of fuel for new stars');else if(gasFrac<0.1)tags.push('Gas-poor: few new stars');
      if(g.bulgeMass<=0)tags.push('No bulge');else if(bt>=0.4)tags.push('Big bulge');
      if(sigma0<100)tags.push('Faint, spread-out disk');else if(g.diskScale<=2)tags.push('Compact disk');
      let type;
      if(stellar>=1.2e11&&g.gasMass>=1.5e10)type={name:'Monster galaxy',
        text:'Every dial turned up. This is heavier than almost any spiral known, a bright, gas-stuffed giant that would need a huge halo to keep its outer stars from flying off.',
        example:'Closest real cousin: UGC 2885 (“Rubin’s galaxy”), one of the largest spirals known.'};
      else if(stellar<3e9&&gasFrac>=0.5)type={name:'Gas-rich dwarf irregular',
        text:'A small, scruffy galaxy with more gas than stars. Its gravity is so weak that dark matter (or MOND) does almost all the work, which makes dwarfs some of the best tests in this project.',
        example:'Real example: DDO 154, where the gas outweighs the stars.'};
      else if(stellar<3e9)type={name:'Dwarf galaxy',
        text:'A lightweight with only a few billion suns of stars. Dwarfs are the most common galaxies in the Universe, but they’re faint, and their slow-spinning stars need far more pull than their stars and gas can give.',
        example:'Real example: the Large Magellanic Cloud, a dwarf orbiting the Milky Way.'};
      else if(sigma0<100&&bt<0.25)type={name:'Low surface brightness galaxy',
        text:'A ghostly disk, with its stars spread so thinly that it barely shows up against the night sky. They give so little pull that nearly all of it must come from dark matter, or from MOND’s boost.',
        example:'Real examples: UGC 128, and the giant Malin 1.'};
      else if(bt>=0.6&&gasFrac<0.1)type={name:'Lenticular (S0) galaxy',
        text:'A big, bright bulge with a smooth disk and almost no gas left. With no fuel left, it has stopped making new stars, so it sits halfway between a spiral and an elliptical.',
        example:'Real example: NGC 5866, the Spindle Galaxy.'};
      else if(bt>=0.6)type={name:'Bulge-heavy spiral (Sa)',
        text:'The central bulge outshines the disk, so the spiral arms are tightly wound and faint. Push the bulge any further and it starts to look like an elliptical.',
        example:'Real example: M104, the Sombrero Galaxy.'};
      else if(bt>=0.25)type={name:'Spiral with a bright bulge (Sb)',
        text:'A classic grand spiral, with a glowing central bulge wrapped in a disk of stars and gas. The bulge makes the inner stars orbit fast, so the curve rises steeply.',
        example:'Real example: Andromeda (M31), our nearest big neighbour.'};
      else if(bt>0)type={name:'Late-type spiral (Sbc–Sc)',
        text:'Mostly disk with a small bulge at its heart and open, loose spiral arms. Plenty of gas keeps new stars forming.',
        example:'Real example: the Milky Way, our home galaxy.'};
      else type={name:'Bulgeless disk galaxy (Sc–Sd)',
        text:'A flat, pure disk with no central bulge. Its rotation curve stays flat far beyond the stars, one of the clearest signs that the visible matter and Newton’s gravity alone aren’t enough.',
        example:'Real examples: NGC 3198 (this project’s main galaxy) and M33.'};
      if(stellar>=8e10&&type.name!=='Monster galaxy'&&!type.name.startsWith('Giant'))type.name='Giant '+type.name.charAt(0).toLowerCase()+type.name.slice(1);
      return{...type,tags};
    }
    function updateGalaxyType(g){
      const t=classifyGalaxy(g);
      const nameEl=document.getElementById('gtName');
      if(nameEl.textContent!==t.name)nameEl.textContent=t.name;
      document.getElementById('gtText').textContent=t.text;
      document.getElementById('gtExample').textContent=t.example;
      document.getElementById('gtTags').replaceChildren(...t.tags.map(tag=>{const li=document.createElement('li');li.textContent=tag;return li;}));
    }
    function updateSandbox(){
      SANDBOX_SLIDERS.forEach(({key,input,output,format})=>{
        sandbox[key]=Number(input.value);
        output.textContent=format(sandbox[key]);
      });
      const noBulge=sandbox.bulgeMass<=0;
      bulgeRadiusControl.classList.toggle('disabled',noBulge);
      bulgeRadiusControl.setAttribute('aria-disabled',String(noBulge));
      document.getElementById('sbBulgeRadius').disabled=noBulge;
      bulgeRadiusHelp.innerHTML=noBulge?'No bulge: this is a pure disk galaxy.':BULGE_RADIUS_HELP;
      const stellar=sandbox.diskMass+sandbox.bulgeMass,visible=stellar+sandbox.gasMass;
      document.getElementById('sbTotalMass').textContent=formatMass(visible);
      document.getElementById('sbBulgeFraction').textContent=formatPercent(sandbox.bulgeMass/stellar);
      document.getElementById('sbGasFraction').textContent=formatPercent(sandbox.gasMass/visible);
      updateGalaxyType(sandbox);
      fsSandboxSliders.forEach(({mini,input,output,miniOutput})=>{mini.value=input.value;miniOutput.textContent=output.textContent;});
      document.dispatchEvent(new CustomEvent('sandboxchange',{detail:{...sandbox}}));
    }
    // The quick-controls box (fullscreen, or docked in the 3D view) also carries the sandbox's three mass sliders.
    const FS_SANDBOX_KEYS=['diskMass','bulgeMass','gasMass'];
    const fsSandboxSliders=SANDBOX_SLIDERS.filter(s=>FS_SANDBOX_KEYS.includes(s.key)).map(s=>{
      const mini=document.createElement('input'),label=document.createElement('label'),name=document.createElement('span'),miniOutput=document.createElement('output');
      mini.type='range';mini.id='fs-'+s.id;mini.min=s.input.min;mini.max=s.input.max;mini.step=s.input.step;mini.value=s.input.value;
      label.htmlFor=mini.id;name.textContent=s.input.labels[0].querySelector('span').textContent.split(',')[0];
      label.append(name,miniOutput);document.getElementById('fsSandboxRows').append(label,mini);
      mini.addEventListener('input',()=>{s.input.value=mini.value;s.input.dispatchEvent(new Event('input'));});
      return {...s,mini,miniOutput};
    });
    SANDBOX_SLIDERS.forEach(({input})=>input.addEventListener('input',updateSandbox));
    document.getElementById('sandboxReset').addEventListener('click',()=>{
      SANDBOX_SLIDERS.forEach(({input})=>{input.value=input.defaultValue;});
      updateSandbox();
    });
    updateSandbox();

    // Halo shape monitor: concentration c = r200 / rs of the current NFW halo.
    const stabilityMonitor=document.getElementById('stabilityMonitor'),stabilityBadge=document.getElementById('stabilityBadge');
    const stabilityChip=document.getElementById('stabilityChip');
    const C_GAUGE_MIN=1,C_GAUGE_MAX=100;
    const gaugePosition=c=>100*Math.min(1,Math.max(0,Math.log(c/C_GAUGE_MIN)/Math.log(C_GAUGE_MAX/C_GAUGE_MIN)))+'%';
    const cBand=document.getElementById('cBand');
    cBand.style.left=gaugePosition(STABLE_C_MIN);
    cBand.style.width=`${parseFloat(gaugePosition(STABLE_C_MAX))-parseFloat(gaugePosition(STABLE_C_MIN))}%`;
    [C_GAUGE_MIN,STABLE_C_MIN,10,STABLE_C_MAX,C_GAUGE_MAX].forEach(c=>{
      const tick=document.createElement('span');
      tick.textContent=c;tick.style.left=gaugePosition(c);
      document.getElementById('cTicks').append(tick);
    });
    const UNSTABLE_BADGE='⚠️ Unusual halo shape';
    function stabilityReport(){
      if(mondMode)return{state:'none',badge:'No halo to assess',message:'MOND has no dark matter halo, so there’s no concentration to check. Choose Dark matter halo to see it.'};
      const massT=Number(massSlider.value),rs=Number(scaleSlider.value);
      if(massT<=0)return{state:'none',badge:'No halo to assess',message:'With the halo mass at zero, there’s no halo to check. Raise it to see its concentration.'};
      const r200=Math.cbrt(3*massT*1e12/(4*Math.PI*200*(3*H0*H0/(8*Math.PI*G))));
      const c=r200/rs,range=`${STABLE_C_MIN} and ${STABLE_C_MAX}`;
      const report={c,r200,rs};
      if(c<STABLE_C_MIN)return{...report,state:'diffuse',badge:UNSTABLE_BADGE,
        message:`c is below ${STABLE_C_MIN}, so this halo is far more spread out than typical NFW halos, whose concentrations mostly lie between ${range} (a rough guide, not a strict limit). You can still run the simulation to see how the galaxy behaves.`};
      if(c>STABLE_C_MAX)return{...report,state:'dense',badge:UNSTABLE_BADGE,
        message:`c is above ${STABLE_C_MAX}, so this halo packs its mass into an extremely dense centre, beyond typical NFW halos, whose concentrations mostly lie between ${range} (a rough guide, not a strict limit). You can still run the simulation to see how the galaxy behaves.`};
      return{...report,state:'stable',badge:'✓ Typical halo shape',message:`c is inside the ${STABLE_C_MIN}–${STABLE_C_MAX} range typical of NFW halos. The monitor follows the halo mass and scale radius sliders.`};
    }
    function updateStability(){
      const report=stabilityReport(),unstable=report.state==='diffuse'||report.state==='dense';
      stabilityMonitor.dataset.state=report.state;
      if(stabilityBadge.textContent!==report.badge)stabilityBadge.textContent=report.badge;
      document.getElementById('stabilityC').textContent=report.c===undefined?'c = —':`c = ${report.c.toFixed(1)}`;
      document.getElementById('stabilityDetail').innerHTML=report.c===undefined?'':`r<sub>200</sub> ${report.r200.toFixed(0)} kpc ÷ r<sub>s</sub> ${report.rs.toFixed(1)} kpc`;
      document.getElementById('cMarker').style.left=report.c===undefined?'0%':gaugePosition(report.c);
      document.getElementById('stabilityMessage').textContent=report.message;
      const showChip=galaxyMode==='custom'&&unstable;
      stabilityChip.hidden=!showChip;
      if(showChip&&stabilityChip.textContent!==UNSTABLE_BADGE)stabilityChip.textContent=UNSTABLE_BADGE;
    }

    let galaxyMode='preset';
    const galaxyModeRadios=[...document.querySelectorAll('input[name=galaxyMode]')];
    function setGalaxyMode(mode){
      const changed=mode!==galaxyMode;
      galaxyMode=mode;
      const custom=mode==='custom';
      galaxyModeRadios.forEach(radio=>{radio.checked=radio.value===mode;});
      sandboxPanel.hidden=!custom;
      stabilityMonitor.hidden=!custom;
      document.getElementById('presetPicker').hidden=custom; // nothing real to compare an imaginary galaxy with
      if(changed){if(custom)activateCustom();else loadPreset(activeGalaxy);}
      updateStability();
      document.dispatchEvent(new CustomEvent('galaxymodechange',{detail:{mode}}));
    }
    galaxyModeRadios.forEach(radio=>radio.addEventListener('change',()=>{if(radio.checked)setGalaxyMode(radio.value);}));
    setGalaxyMode(galaxyModeRadios.find(radio=>radio.checked).value);

    // A full Plotly.update re-lays out the whole chart (~40 ms), too slow to follow a slider. While a slider moves, the
    // curves are redrawn through Plotly's transition path instead (about 1 ms): only the line, fill and bar shapes move,
    // and the speed axis only grows if a curve would leave it. Once the slider settles, a full update tidies everything
    // (axis fit, names), CURVE_SETTLE_MS after the last move or at once when it is let go.
    const CURVE_SETTLE_MS=150;
    const Y_RANGE_SLACK=1.15; // a paused drag keeps the y range while the curves still reach this close to its top
    const LIVE_CURVE_ANIMATION={transition:{duration:0},frame:{duration:0,redraw:false},mode:'immediate'};
    function updateHalo(live){
      // live: true during a drag, 'settle' once it pauses (event listeners pass an Event here). MOND's gold zone follows
      // the baryons, so a pause there still takes the full update below.
      const settle=live==='settle'&&!mondMode;
      live=live===true||settle;
      if(activeFit()!==appliedFit)applyBaryonState(); // the halo slider reached or left zero
      syncFsSliders();
      updateStability();
      cancelAnimationFrame(sliderFrame);sliderFrame=0;clearTimeout(curveSettleTimer);curveSettleTimer=null;
      const massT=Number(massSlider.value),rs=Number(scaleSlider.value);
      const{halo,total}=modelCurves(massT,rs);
      document.getElementById('massValue').textContent=haloMassText(massT);
      document.getElementById('scaleValue').textContent=`${rs.toFixed(1)} kpc`;
      const res=residualsOf(total);updateChi(total);
      document.getElementById('mondZoneNote').hidden=!mondMode;
      const fit=activeFit();
      document.getElementById('chiBadge').title=(mondMode?'Goodness of fit of the MOND prediction to the SPARC points':'Goodness of fit of visible matter + NFW halo to the SPARC points')
        +(fit&&bestFits?`, using the best fit's distance (${fit.distance_mpc.toFixed(1)} Mpc) and tilt (${fit.inclination_deg.toFixed(0)}°)`:'');
      const yMax=Math.max(...obsV.map((v,i)=>v+obsErr[i]),...vBary,...halo,...total,...(curveGhost.visible?curveGhost.y:[]))*1.1;
      // One Plotly call redraws the model lines, the three custom-galaxy component lines and the residual bars (trace 4).
      const curvePlot=document.getElementById('curvePlot'),visible=[true,!mondMode,true,!customActive,...COMPONENT_STYLE.map((_,i)=>componentVisible(i))];
      // A line appearing or vanishing (e.g. the bulge set to zero) needs the full update even mid-drag.
      if(live&&visible.every((v,k)=>curvePlot.data[k+1].visible===v)){
        const range=curvePlot.layout.yaxis.range,xEnd=radii[radii.length-1];
        // The custom galaxy's edge moved, so its curves sit on new radii: the lines move rather than the graph being rebuilt.
        const gridMoved=customActive&&Math.abs(curvePlot.layout.xaxis.range[1]-xEnd)>1e-9;
        // A drag only grows the y range; a pause also shrinks it, unless it is already within Y_RANGE_SLACK of the curves
        // (each range change redraws the axes, ~20 ms).
        const fitY=yMax>range[1]||(settle&&range[1]>yMax*Y_RANGE_SLACK);
        Plotly.animate(curvePlot,{data:[vBary.slice(),halo,total,res,...componentCurves.map(c=>c.slice())].map(y=>gridMoved?{x:radii,y}:{y}),
          traces:[1,2,3,4,5,6,7],layout:{...(fitY?{yaxis:{range:[0,yMax]}}:{}),...(gridMoved?{xaxis:{range:[0,xEnd]}}:{})}},LIVE_CURVE_ANIMATION).catch(()=>{}); // a newer move interrupts it
        updateHaloVisual(massT,rs);
        if(settle)return; // the drag already asked for these orbits
        curveSettleTimer=setTimeout(()=>updateHalo('settle'),CURVE_SETTLE_MS);
        requestOrbits(); // the orbits follow the drag (several updates a second, from the worker)
        return;
      }
      Plotly.update('curvePlot',{y:[vBary.slice(),halo,total,res,...componentCurves.map(c=>c.slice())],name:[LEGEND_NAMES.visible,mondMode?LEGEND_NAMES.noHalo:'Dark matter halo',mondMode?'MOND model':'Total model','Residual',...COMPONENT_STYLE.map(([name])=>name)],visible},{'yaxis.range':[0,yMax],...mondZoneLayout()},[1,2,3,4,5,6,7]);
      updateHaloVisual(massT,rs);
      requestOrbits();
    }
    const mondToggle=document.getElementById('mondToggle'),bestFitToggle=document.getElementById('bestFitToggle');
    // a0 always in units of 10⁻¹⁰ m/s² (as in 'Find a0 yourself'), so any value reads straight against the measured 1.20.
    const formatA0=a0=>`${(a0/1e-10).toFixed(2)}×10⁻¹⁰`;
    // MOND's a0 slider (log10 of a0 in m/s², shared with the fullscreen box). a0Manual is the value the viewer set, or
    // null to use the reference: the measured a0, or the MOND best fit's with Best realistic fits on. A hand-set a0
    // counts as one value tuned to the galaxy (MODEL_TUNED_VALUES.mondTuned), as the halo's two sliders count as two.
    const mondA0Slider=document.getElementById('mondA0Slider'),fsA0Slider=document.getElementById('fsA0Slider');
    const A0_SNAP_DEX=0.01; // within this of the reference (about 2 %), the slider snaps onto it
    let a0Manual=null;
    const a0Reference=()=>{const fit=activeFit();return fit&&mondMode?fit.a0_ms2:MOND_A0_DEFAULT;};
    function syncA0Controls(){
      const log=Math.log10(MOND_A0).toFixed(3),text=`${formatA0(MOND_A0)} m/s²`;
      mondA0Slider.value=fsA0Slider.value=log;
      mondA0Slider.setAttribute('aria-valuetext',`${(MOND_A0/1e-10).toFixed(2)} times 10 to the minus 10 metres per second squared`);
      document.getElementById('mondA0Value').textContent=text;
      document.getElementById('fsA0Value').textContent=text;
      document.getElementById('a0Measured').textContent=activeFit()&&mondMode?'Best-fit value':'Measured value';
    }
    function onA0Input(){
      const a0=10**Number(mondA0Slider.value);
      a0Manual=Math.abs(Math.log10(a0/a0Reference()))<A0_SNAP_DEX?null:a0;
      applyBaryonState();
      if(!sliderFrame)sliderFrame=requestAnimationFrame(()=>{sliderFrame=0;updateHalo(true);}); // at most one redraw per frame
    }
    mondA0Slider.addEventListener('input',onA0Input);
    mondA0Slider.addEventListener('change',updateHalo);
    [mondA0Slider,fsA0Slider].forEach(slider=>slider.addEventListener('pointerdown',()=>{sliderDragging=true;clearTimeout(orbitModelTimer);}));
    fsA0Slider.addEventListener('input',()=>{mondA0Slider.value=fsA0Slider.value;mondA0Slider.dispatchEvent(new Event('input'));});
    fsA0Slider.addEventListener('change',()=>{mondA0Slider.value=fsA0Slider.value;mondA0Slider.dispatchEvent(new Event('change'));});
    document.getElementById('a0Measured').addEventListener('click',()=>{a0Manual=null;applyBaryonState();updateHalo();});
    function applyBaryonState(){
      // The best fit in use sets the M/L ratios, a0, distance and tilt; otherwise SPARC's standard values apply.
      // A custom galaxy is built from masses, so none of these apply to it (activeFit is null).
      const fit=activeFit();
      appliedFit=fit;
      mlState.disk=fit?fit.upsilon_disk:DATA.upsilon_disk;
      mlState.bulge=fit?fit.upsilon_bulge:DATA.upsilon_bulge;
      MOND_A0=a0Manual??(fit&&mondMode?fit.a0_ms2:MOND_A0_DEFAULT);
      fitFrame=frameOf(activeGalaxy,fit);
      baryonsFor(mlState.disk,mlState.bulge).forEach((v,i)=>{vBary[i]=v;});
      document.getElementById('bestFitWrap').hidden=customActive;
      const mlStat=document.getElementById('mlStat');
      mlStat.classList.toggle('off',customActive); // hidden in the sandbox, which sets stellar masses directly
      document.getElementById('tiltStat').classList.toggle('off',customActive); // a sandbox galaxy has no measured tilt
      document.getElementById('mlDisk').textContent=mlState.disk.toFixed(2);
      document.getElementById('mlBulge').textContent=mlState.bulge.toFixed(2);
      document.getElementById('methodDisk').textContent=mlState.disk.toFixed(2);
      document.getElementById('methodBulge').textContent=mlState.bulge.toFixed(2);
      const mlSource=fit&&bestFits?(mondMode?'MOND best fit':'NFW best fit'):'standard SPARC values';
      document.getElementById('mlSource').textContent=mlSource;
      document.getElementById('methodMlSource').textContent=mlSource;
      mlStat.title=`Stellar mass-to-light ratios in use (${mlSource}). Best realistic fits may move them, paying points for each step and never past 3 uncertainties; otherwise SPARC's standard 0.50 and 0.70 apply.`;
      document.getElementById('mondA0Text').textContent=formatA0(MOND_A0);
      syncA0Controls();
      if(!customActive){
        const sparcTilt=activeGalaxy.catalogue.inclination_deg,tilt=fit?fit.inclination_deg:sparcTilt;
        document.getElementById('tiltValue').textContent=`${tilt.toFixed(0)}°`;
        document.getElementById('tiltSource').textContent=fit&&bestFits?`${mlSource} (SPARC ${sparcTilt.toFixed(0)}°)`:'standard SPARC value';
      }
    }
    bestFitToggle.addEventListener('change',()=>{
      bestFits=bestFitToggle.checked;
      a0Manual=null; // the a0 slider follows the new reference (the best fit's a0, or the measured one)
      DEFAULTS=haloDefaultsOf(activeGalaxy);
      if(!customActive){ // the halo sliders follow the new fit unless the halo was set to zero (Visible matter only)
        const m=massSlider.value,rs=scaleSlider.value;
        configureHaloSliders();
        if(!nfwFitApplied){massSlider.value=m;scaleSlider.value=rs;}
      }
      applyBaryonState();updateHalo();
    });
    applyBaryonState();updateHalo(); // the page opens with the preset's halo fit at SPARC's standard values
    // "?" on the M/L and tilt tiles: a mouse hover fades the explainer in and moving away fades it out
    // (a short grace period lets the pointer travel into the box). Touch and keyboard users tap/press
    // the button instead, and close it with ×, Escape or a tap elsewhere.
    // Hover explainers (halo cards, the ? boxes): a mouse rests this long before one opens, and it counts as read
    // (for the tutorial) only once it has stayed open this long, so a brushed-past box is neither opened nor ticked.
    const HOVER_OPEN_DELAY_MS=350;
    const EXPLAINER_READ_MS=1500;
    // Fires an 'explainerread' event on el once it has stayed open for EXPLAINER_READ_MS; closing early cancels it.
    function trackExplainerRead(el,open){
      if(!open){clearTimeout(el._readTimer);el._readTimer=null;return;}
      if(!el._readTimer)el._readTimer=setTimeout(()=>el.dispatchEvent(new Event('explainerread')),EXPLAINER_READ_MS);
    }
    function setupExplainer(btnId,boxId,closeId){
      const btn=document.getElementById(btnId),box=document.getElementById(boxId);
      let hover=false,pinned=false,closeTimer=null,lastPointer='';
      const isOpen=()=>box.classList.contains('open');
      const render=()=>{
        const open=hover||pinned;
        if(open&&!isOpen()){
          // Right-aligned under the tile by default; flip to left-aligned if that would run off a narrow screen.
          box.style.left='';box.style.right='';box.style.transformOrigin='';
          if(box.getBoundingClientRect().left<16){box.style.left='0';box.style.right='auto';box.style.transformOrigin='top left';} // it grows out of the ? either way
        }
        box.classList.toggle('open',open);
        box.setAttribute('aria-hidden',String(!open));
        btn.setAttribute('aria-expanded',String(open));
        trackExplainerRead(btn,open);
      };
      const close=()=>{hover=false;pinned=false;clearTimeout(closeTimer);render();};
      [btn,box].forEach(el=>{
        // Already open (moving from the ? into its box): stay open. Otherwise rest on it for a moment first.
        el.addEventListener('pointerenter',e=>{if(e.pointerType!=='mouse')return;clearTimeout(closeTimer);closeTimer=setTimeout(()=>{hover=true;render();},isOpen()?0:HOVER_OPEN_DELAY_MS);});
        el.addEventListener('pointerleave',e=>{if(e.pointerType!=='mouse')return;clearTimeout(closeTimer);closeTimer=setTimeout(()=>{hover=false;render();},150);});
      });
      btn.addEventListener('pointerdown',e=>{lastPointer=e.pointerType;});
      btn.addEventListener('click',e=>{
        e.stopPropagation();
        if(lastPointer==='mouse'){lastPointer='';return;}  // mouse users already see it on hover
        lastPointer='';pinned=!pinned;render();
      });
      document.getElementById(closeId).addEventListener('click',()=>{close();btn.focus();});
      document.addEventListener('click',e=>{if(isOpen()&&!box.contains(e.target)&&e.target!==btn)close();});
      document.addEventListener('keydown',e=>{if(e.key==='Escape'&&isOpen()){close();btn.focus();}});
    }
    setupExplainer('mlInfoBtn','mlExplainer','mlExplainerClose');
    setupExplainer('tiltInfoBtn','tiltExplainer','tiltExplainerClose');
    setupExplainer('starsInfoBtn','starsExplainer','starsExplainerClose');
    // The two model cards set the hidden mondToggle, which every other listener (tutorial, "before" line) watches.
    const gravityRadios=[...document.querySelectorAll('input[name=gravityModel]')];
    gravityRadios.forEach(radio=>radio.addEventListener('change',()=>{
      if(!radio.checked||(radio.value==='mond')===mondToggle.checked)return;
      mondToggle.checked=radio.value==='mond';mondToggle.dispatchEvent(new Event('change',{bubbles:true}));
    }));
    mondToggle.addEventListener('change',()=>{
      mondMode=mondToggle.checked;
      gravityRadios.forEach(radio=>{radio.checked=(radio.value==='mond')===mondMode;});
      document.getElementById('mondNote').hidden=!mondMode;
      document.getElementById('nfwNote').hidden=mondMode;
      applyBaryonState();
      // MOND has no halo, so its sliders are hidden rather than greyed out.
      ['massControl','scaleControl'].forEach(id=>{document.getElementById(id).hidden=mondMode;});
      document.getElementById('a0Control').hidden=!mondMode;
      updateHalo();
    });
    function queueSliderUpdate(){
      updateStability();
      document.getElementById('massValue').textContent=haloMassText(Number(massSlider.value));
      document.getElementById('scaleValue').textContent=`${Number(scaleSlider.value).toFixed(1)} kpc`;
      if(!sliderFrame)sliderFrame=requestAnimationFrame(()=>{sliderFrame=0;updateHalo(true);}); // at most one redraw per frame
    }
    [massSlider,scaleSlider].forEach(slider=>{
      slider.addEventListener('input',queueSliderUpdate);
      slider.addEventListener('change',updateHalo);
      slider.addEventListener('pointerdown',()=>{sliderDragging=true;clearTimeout(orbitModelTimer);});
    });
    // Only the user's own drags change haloFine / rsManual; the sandbox moves the sliders in code without input events.
    ['input','change'].forEach(type=>{
      massSlider.addEventListener(type,()=>{if(customActive)haloFine=Number(massSlider.value)/DEFAULTS.massT;});
      scaleSlider.addEventListener(type,()=>{if(customActive)rsManual=true;});
    });
    function finishSliderDrag(){
      if(!sliderDragging)return;
      sliderDragging=false;
      requestOrbits();
    }
    // Capture phase: the fullscreen panel stops pointer events bubbling (so drags don't spin the camera), and a
    // bubbling listener here never heard its sliders being released, so the orbits were never rebuilt.
    window.addEventListener('pointerup',finishSliderDrag,true);
    window.addEventListener('pointercancel',finishSliderDrag,true);
    updateHalo();
    document.getElementById('applyObservedFit').addEventListener('click',()=>{
        massSlider.value=DEFAULTS.massT;
        scaleSlider.value=DEFAULTS.scaleRadius;
        haloFine=1;rsManual=false;
        nfwFitApplied=true;applyBaryonState();
        updateHalo();
    });
    document.getElementById('visibleMatterOnly').addEventListener('click',()=>{
        massSlider.value=0;
        haloFine=0;
        nfwFitApplied=false;applyBaryonState(); // visible matter with SPARC's standard values
        updateHalo();
    });

    /* ---------- Galaxy presets and the Custom Sandbox physics ----------
       The dropdown swaps the active SPARC galaxy: its baryonic baseline, observed halo fit, slider ranges,
       rotation-curve plot, chi-squared and orbits are all rebuilt from that galaxy's galaxies.js entry.
       The Custom Sandbox hides the dropdown: its imaginary galaxy has no measurements to compare with, and the
       anatomy sliders drive every output through PhysicsEngine. */
    // SPARC Table 1's Hubble type codes (its note 1), each with the family and a plain description of the shape.
    // SPARC Table 1's Hubble type codes (its note 1), each with the family and how its arms look. Whether there is a
    // bulge comes from the galaxy's own SPARC mass model (any non-zero V_bulge), not from the type, so the card never
    // claims a bulge the model leaves out (NGC 3198 is type Sc but SPARC fits it with no bulge).
    const HUBBLE_TYPES=[['S0','Lenticular','No spiral arms'],['Sa','Spiral','Tightly wound arms'],
      ['Sab','Spiral','Fairly tight arms'],['Sb','Spiral','Medium arms'],['Sbc','Spiral','Fairly open arms'],
      ['Sc','Spiral','Loose arms'],['Scd','Spiral','Very loose arms'],['Sd','Spiral','Loose, patchy arms'],
      ['Sdm','Late-type spiral','Faint, patchy arms'],['Sm','Magellanic spiral','Barely-there arms'],
      ['Im','Irregular','No clear shape'],['BCD','Blue compact dwarf','Small, bright and forming stars']];
    const LIGHT_YEARS_PER_MPC=3.2616e6;
    const GAS_PER_HI=1.33; // SPARC counts helium by scaling the hydrogen mass (Lelli, McGaugh & Schombert 2016)
    const hubbleOf=galaxy=>HUBBLE_TYPES[galaxy.catalogue.hubble_type];
    /* Galaxy menu: a button and a listbox, so each option can carry its type badge and a one-line description.
       Arrow keys, Home/End, Enter/Space and Escape work as in a native menu. */
    const galaxyMenu=document.getElementById('galaxyMenu'),galaxyMenuBtn=document.getElementById('galaxyMenuBtn'),
      galaxyMenuList=document.getElementById('galaxyMenuList');
    const galaxyOptions=Object.values(GALAXIES).map(galaxy=>{
      const li=document.createElement('li'),code=document.createElement('span'),text=document.createElement('span'),
        name=document.createElement('b'),blurb=document.createElement('small');
      li.id=`galaxyOption-${galaxy.id}`;li.setAttribute('role','option');li.dataset.galaxy=galaxy.id;
      code.className='gm-code';code.textContent=hubbleOf(galaxy)[0];
      text.className='gm-text';name.textContent=galaxy.name;blurb.textContent=galaxy.summary;
      text.append(name,blurb);li.append(code,text);galaxyMenuList.append(li);
      return li;
    });
    let galaxyMenuActive=0;
    function setGalaxyMenuActive(index){
      galaxyMenuActive=(index+galaxyOptions.length)%galaxyOptions.length;
      galaxyOptions.forEach((li,i)=>li.classList.toggle('active',i===galaxyMenuActive));
      galaxyMenuList.setAttribute('aria-activedescendant',galaxyOptions[galaxyMenuActive].id);
    }
    function openGalaxyMenu(){
      galaxyMenuList.hidden=false;galaxyMenuBtn.setAttribute('aria-expanded','true');
      // Below the button by default; nudged left if that would run off a narrow screen.
      galaxyMenuList.style.left='';
      const overflow=galaxyMenuList.getBoundingClientRect().right-(document.documentElement.clientWidth-16);
      if(overflow>0)galaxyMenuList.style.left=`${-overflow}px`;
      setGalaxyMenuActive(galaxyOptions.findIndex(li=>li.dataset.galaxy===activeGalaxy.id));
      galaxyMenuList.focus();
    }
    function closeGalaxyMenu(returnFocus){
      if(galaxyMenuList.hidden)return;
      galaxyMenuList.hidden=true;galaxyMenuBtn.setAttribute('aria-expanded','false');
      if(returnFocus)galaxyMenuBtn.focus();
    }
    // Loading a galaxy re-runs every star's orbit (a fraction of a second), so the menu closes and is drawn first,
    // then the new galaxy loads: the click answers at once instead of the open list freezing on screen.
    function pickGalaxy(id){
      closeGalaxyMenu(true);
      if(id===activeGalaxy.id)return;
      requestAnimationFrame(()=>setTimeout(()=>{
        selectGalaxy(id);
        completeTutorialAction('galaxies','New galaxy loaded: its own data, visible matter and starting halo. Its profile is under the menu.');
      }));
    }
    galaxyMenuBtn.addEventListener('click',()=>{if(galaxyMenuList.hidden)openGalaxyMenu();else closeGalaxyMenu(true);});
    galaxyMenuBtn.addEventListener('keydown',e=>{if(e.key==='ArrowDown'||e.key==='ArrowUp'){e.preventDefault();openGalaxyMenu();}});
    galaxyMenuList.addEventListener('keydown',e=>{
      if(e.key==='ArrowDown'||e.key==='ArrowUp'){e.preventDefault();setGalaxyMenuActive(galaxyMenuActive+(e.key==='ArrowDown'?1:-1));}
      else if(e.key==='Home'||e.key==='End'){e.preventDefault();setGalaxyMenuActive(e.key==='Home'?0:-1);}
      else if(e.key==='Enter'||e.key===' '){e.preventDefault();pickGalaxy(galaxyOptions[galaxyMenuActive].dataset.galaxy);}
      else if(e.key==='Escape'){e.preventDefault();e.stopPropagation();closeGalaxyMenu(true);}
      else if(e.key==='Tab')closeGalaxyMenu(false);
    });
    galaxyMenuList.addEventListener('click',e=>{const li=e.target.closest('[role=option]');if(li)pickGalaxy(li.dataset.galaxy);});
    galaxyMenuList.addEventListener('pointermove',e=>{const li=e.target.closest('[role=option]');if(li)setGalaxyMenuActive(galaxyOptions.indexOf(li));});
    document.addEventListener('click',e=>{if(!galaxyMenu.contains(e.target))closeGalaxyMenu(false);});
    // Profile card: SPARC Table 1's catalogue values, with everyday units beside them.
    function renderGalaxyProfile(galaxy){
      const c=galaxy.catalogue,[code,family,arms]=hubbleOf(galaxy),radii=galaxy.rotation.radius_kpc;
      const shape=`${arms}, ${galaxy.rotation.v_bulge_kms.some(v=>v!==0)?'with a central bulge':'no central bulge'}`;
      const stars=DATA.upsilon_disk*c.luminosity_36_1e9_lsun,gas=GAS_PER_HI*c.hi_mass_1e9_msun;
      const billions=v=>v>=10?v.toFixed(0):v.toFixed(1),set=(id,text)=>{document.getElementById(id).textContent=text;};
      set('gpCode',code);set('gpFamily',`${family} · Hubble type ${code}`);set('gpShape',shape);set('gpSummary',galaxy.summary);
      set('gpDistance',`${c.distance_mpc} Mpc`);set('gpDistanceLy',`${Math.round(c.distance_mpc*LIGHT_YEARS_PER_MPC/1e6)} million light-years`);
      set('gpSpeed',`${c.v_flat_kms.toFixed(0)} km/s`);set('gpSpeedKmh',`${(Math.round(c.v_flat_kms*3.6)*1000).toLocaleString('en-GB')} km/h`);
      set('gpExtent',`${radii[radii.length-1].toFixed(0)} kpc`);set('gpPoints',`${radii.length} measured speeds`);
      set('gpStars',billions(stars));set('gpGas',billions(gas));
      const photo=document.getElementById('gpPhoto'),image=DATA.galaxy_images[galaxy.id],credit=document.getElementById('gpPhotoCredit');
      photo.hidden=!image;credit.hidden=!image;
      if(image){
        photo.src=image.src;credit.querySelectorAll('[data-survey]').forEach(el=>{el.hidden=el.dataset.survey!==image.survey;});
        photo.alt=image.survey==='legacy'?`${galaxy.name}, photographed by the Legacy Surveys`:`${galaxy.name}, photographed by the Sloan Digital Sky Survey`;
      }
      document.getElementById('gpStarsBar').style.flexBasis=`${(100*stars/(stars+gas)).toFixed(1)}%`;
      document.getElementById('gpBar').setAttribute('aria-label',`Stars ${Math.round(100*stars/(stars+gas))}% and gas ${Math.round(100*gas/(stars+gas))}% of the visible mass`);
    }
    function applyGalaxyLabels(galaxy){
      document.querySelectorAll('[data-galaxy-name]').forEach(el=>{el.textContent=galaxy.name;});
      document.getElementById('galaxyMenuCode').textContent=hubbleOf(galaxy)[0];
      document.getElementById('galaxyMenuName').textContent=galaxy.name;
      galaxyOptions.forEach(li=>li.setAttribute('aria-selected',String(li.dataset.galaxy===galaxy.id)));
      renderGalaxyProfile(galaxy);
      orbitPlot.setAttribute('aria-label',`Interactive three-dimensional ${galaxyMode==='custom'?'custom galaxy':galaxy.name} star trajectories`);
      document.getElementById('curvePlot').setAttribute('aria-label',galaxyMode==='custom'?'Custom galaxy baryonic, halo and model rotation curves':`${galaxy.name} observed, baryonic, and fitted rotation curves`);
      document.getElementById('viewReset').title=`Return to the default ${galaxyMode==='custom'?'custom galaxy':galaxy.name} view`;
    }
    applyGalaxyLabels(activeGalaxy);
    // Wording that differs between a preset galaxy and the sandbox.
    function applyModeLabels(){
      const custom=customActive,fitButton=document.getElementById('applyObservedFit');
      document.querySelectorAll('[data-preset-only]').forEach(el=>{el.hidden=custom;});
      document.getElementById('massHelp').textContent=custom
        ?'Dark matter around your galaxy: 0 to 5 × the typical halo for these stars (Moster et al. 2013).'
        :'How much dark matter the model puts around the galaxy. More mass, faster orbits: the orange curve rises.';
      document.getElementById('scaleHelp').textContent=custom
        ?'How spread out the halo is. Starts at the typical value for this mass (Dutton & Macciò 2014).'
        :'How spread out the halo is. Small packs it near the centre and speeds up the inner stars.';
      fitButton.textContent=custom?'Typical halo':'Fit halo to data';
      if(custom)fitButton.title='Put both halo sliders back to the typical halo for this mass of stars (Moster et al. 2013; Dutton & Macciò 2014)';else fitButton.removeAttribute('title');
      document.getElementById('visiblePreset').hidden=custom;
      document.getElementById('visibleCustom').hidden=!custom;
      document.getElementById('componentKey').hidden=!custom;
      applyGalaxyLabels(activeGalaxy);
    }
    // Makes a SPARC preset the active galaxy: the page then follows its data, with stars on its observed orbits.
    function loadPreset(galaxy){
      customActive=false;customGridRmax=null;
      activeGalaxy=galaxy;
      DEFAULTS=haloDefaultsOf(galaxy);
      loadGalaxyData(galaxy);
      nfwFitApplied=true;a0Manual=null;applyBaryonState();
      configureHaloSliders();
      applyModeLabels();
      componentCurves=COMPONENT_STYLE.map(()=>radii.map(()=>0));
      referenceSpeedSquared=presetReferenceSpeedSquared;
      const anatomy=presetAnatomy(galaxy);
      // Restart the orbit clock and integrate the new population in the new galaxy's potential. With the background
      // worker, the new stars appear with their orbits once it finishes (updateHalo below asks for them), so the page
      // never freezes on a galaxy switch; without one, everything is worked out here at once.
      pendingPresetStars={anatomy,count:starCountFor(visibleMassOf(anatomy),PRESET_TEMPLATE_MASS)};
      controls.reset();
      simTime=0;syncTimelineUI(0);
      if(getOrbitWorker())orbitGeneration++; // drop a calculation still running for the old galaxy
      else refreshOrbits();
      const{halo,total}=modelCurves(DEFAULTS.massT,DEFAULTS.scaleRadius);
      Plotly.react('curvePlot',buildCurveData(halo,total),curveLayoutNow(),curveConfig);
      updateHalo();clearTimeout(orbitModelTimer);
      document.dispatchEvent(new CustomEvent('galaxychange',{detail:{galaxy}}));
    }
    // Custom Sandbox: everything below is recomputed from the anatomy sliders, as fast as the sliders move.
    const COMPONENT_SQ=['diskSq','bulgeSq','gasSq']; // same order as COMPONENT_STYLE
    const snapScaleRadius=(rs,max=HALO_SCALE_MAX_KPC)=>Math.min(max,Math.max(5,Math.round(rs/0.5)*0.5)); // the slider's range and step
    function updateCustomSummary(baseline){
      document.getElementById('sbHaloBaseline').textContent=formatMass(baseline.m200);
      document.getElementById('sbStarCount').textContent=bulgeStarCount>0?`${starCount} (${starCount-bulgeStarCount} disk + ${bulgeStarCount} bulge)`:`${starCount} (all disk)`;
      document.getElementById('sbEjectRadius').textContent=`${ejectionRadius.toFixed(1)} kpc (${PM.ejection_factor} × R_max)`;
    }
    // V^2 of an exponential disk is proportional to its mass, so the costly per-radius tables are kept per unit mass and
    // only rebuilt when a disk's shape (R_d or R_max) changes. Nodes are exact near the centre, where V^2 changes fastest,
    // and every fourth node further out, interpolated linearly in between.
    const diskShape={key:'',stars:new Float64Array(ACCEL_TABLE_SIZE),gas:new Float64Array(ACCEL_TABLE_SIZE)};
    function fillCoarseTable(table,valueAt){
      const EXACT_NODES=64,STRIDE=4;
      let previous=0,previousValue=0;
      table[0]=0;
      for(let i=1;i<ACCEL_TABLE_SIZE;i++){
        if(i<EXACT_NODES||i%STRIDE===0||i===ACCEL_TABLE_SIZE-1){
          const value=valueAt(i*DR_TABLE);
          for(let j=previous+1;j<i;j++)table[j]=previousValue+(value-previousValue)*(j-previous)/(i-previous);
          table[i]=value;previous=i;previousValue=value;
        }
      }
    }
    // A live rebuild only records the new anatomy here; requestOrbits builds the stars from it and shows them together
    // with their orbits, and refreshOrbits builds them at once (galaxy switches).
    function rebuildCustomStars(){
      const{anatomy,baseline}=pendingCustomStars;pendingCustomStars=null;
      setPopulation(anatomy,starCountFor(visibleMassOf(anatomy),sandboxTemplateMass()));
      syncStarMeshes();updateStarTelemetry();updateCustomSummary(baseline);
    }
    function rebuildCustomGalaxy({replot=false,live=false}={}){
      const anatomy={diskMass:sandbox.diskMass,diskScale:sandbox.diskScale,rMax:sandbox.truncation,bulgeMass:sandbox.bulgeMass,bulgeRadius:sandbox.bulgeRadius,gasMass:sandbox.gasMass};
      if(anatomy.rMax!==customGridRmax){loadCustomGrid(anatomy.rMax);customGridRmax=anatomy.rMax;if(!live)replot=true;} // live: updateHalo moves the lines (a rebuild takes ~80 ms)
      // Rotation curve: the baryonic speed of the new anatomy on the force-table grid and at the data radii.
      customModel=PhysicsEngine.buildGalaxy(anatomy,PM.softening_kpc[0]);
      const shapeKey=`${anatomy.diskScale}|${anatomy.rMax}`;
      if(shapeKey!==diskShape.key){
        fillCoarseTable(diskShape.stars,r=>customModel.diskSq(r)/anatomy.diskMass);
        fillCoarseTable(diskShape.gas,r=>customModel.gasSq(r)/anatomy.gasMass);
        diskShape.key=shapeKey;
      }
      if(!customBaryonTable)customBaryonTable=new Float64Array(ACCEL_TABLE_SIZE);
      for(let i=0;i<ACCEL_TABLE_SIZE;i++)customBaryonTable[i]=diskShape.stars[i]*anatomy.diskMass+diskShape.gas[i]*anatomy.gasMass+customModel.bulgeSq(i*DR_TABLE);
      applyBaryonState();
      componentCurves=COMPONENT_SQ.map(key=>radii.map(r=>Math.sqrt(customModel[key](r))));
      // Halo: the stellar-to-halo mass relation sets the baseline; haloFine and rsManual hold the user's tuning until the anatomy changes.
      const baseline=PhysicsEngine.baselineHalo(anatomy.diskMass+anatomy.bulgeMass);
      const scaleMax=sandboxScaleMax(baseline.scaleRadius);
      DEFAULTS={massT:baseline.m200/1e12,scaleRadius:snapScaleRadius(baseline.scaleRadius,scaleMax),scaleMax};
      configureHaloSliders();
      // Stars start on the orbits of the baryons plus baseline halo, then feel whatever halo the sliders leave.
      const baselineHalo=nfwVelocityModel(baseline.m200,DEFAULTS.scaleRadius);
      referenceSpeedSquared=r=>{const vb=baryonicVelocity(r),vh=baselineHalo(r);return vb*vb+vh*vh;};
      pendingCustomStars={anatomy,baseline};
      if(replot){
        const{halo,total}=modelCurves(Number(massSlider.value),Number(scaleSlider.value));
        Plotly.react('curvePlot',buildCurveData(halo,total),curveLayoutNow(),curveConfig);
      }
      if(live){updateCustomSummary(baseline);updateHalo(true);return;} // updateHalo schedules the stars and orbits
      refreshOrbits();
      updateHalo();clearTimeout(orbitModelTimer);
    }
    function activateCustom(){
      customActive=true;haloFine=1;rsManual=false;a0Manual=null;
      applyModeLabels();
      simTime=0;syncTimelineUI(0);
      rebuildCustomGalaxy({replot:true});
      controls.reset();
      document.dispatchEvent(new CustomEvent('galaxychange',{detail:{galaxy:activeGalaxy}}));
    }
    let customUpdateFrame=0;
    document.addEventListener('sandboxchange',()=>{
      if(!customActive)return;
      haloFine=1;rsManual=false; // a new galaxy gets its own typical halo: earlier halo tuning is dropped
      if(!customUpdateFrame)customUpdateFrame=requestAnimationFrame(()=>{customUpdateFrame=0;rebuildCustomGalaxy({live:true});});
    });
    document.getElementById('sandboxReset').addEventListener('click',()=>{haloFine=1;rsManual=false;});
    function selectGalaxy(id){
      const galaxy=GALAXIES[id];
      if(!galaxy||galaxy===activeGalaxy||customActive)return;
      loadPreset(galaxy);
    }

    /* ---------- Scorecard ----------
       Every preset galaxy scored under each model with the page's own functions. Standard values: visible matter only,
       the halo fit (halo only tuned) and plain MOND. Best realistic fits: the NFW and MOND best fits (points and walls,
       from the generator's fit_nfw and fit_mond). The numbers match the fit badge. */
    function scoreGalaxy(galaxy){
      const rows=sparcRowsOf(galaxy),vBar=sparcBaryons(rows,DATA.upsilon_disk,DATA.upsilon_bulge);
      const chiOf=model=>rows.reduce((s,p,i)=>s+((p.observed_kms-model[i])/p.error_kms)**2,0);
      const{nfw_standard:std,nfw,mond}=galaxy.best_fit,nfwFrame=frameOf(galaxy,nfw),mondFrame=frameOf(galaxy,mond);
      const haloStd=nfwVelocityModel(std.m200_msun,std.scale_radius_kpc);
      const vBarNfw=sparcBaryons(rows,nfw.upsilon_disk,nfw.upsilon_bulge,nfwFrame),vBarMond=sparcBaryons(rows,mond.upsilon_disk,mond.upsilon_bulge,mondFrame);
      const halo=nfwVelocityModel(nfw.m200_msun,nfw.scale_radius_kpc,nfwFrame);
      return{pointCount:rows.length,
        k:{visible:0,nfwStd:tunedCount('nfw',std),mond:0,nfw:tunedCount('nfw',nfw),mondBest:tunedCount('mondBest',mond)},
        // Points each best fit paid for moving values from their typical ones (fit.penalty, from the generator); added to AIC.
        penalty:{visible:0,nfwStd:std.penalty,mond:0,nfw:nfw.penalty,mondBest:mond.penalty},
        kAic:{nfwStd:MODEL_VALUES.nfw,nfw:MODEL_VALUES.nfw,mond:MODEL_VALUES.mond,mondBest:MODEL_VALUES.mondBest},
        chi:{
        visible:chiOf(vBar),
        nfwStd:chiOf(rows.map((p,i)=>Math.hypot(vBar[i],haloStd(p.radius_kpc)))),
        nfw:chiOf(rows.map((p,i)=>Math.hypot(vBarNfw[i],halo(p.radius_kpc)))),
        mond:chiOf(rows.map((p,i)=>mondVelocity(vBar[i],p.radius_kpc,MOND_A0_DEFAULT))),
        mondBest:chiOf(rows.map((p,i)=>mondModelVelocity(vBarMond[i],p.radius_kpc,mond.a0_ms2,mondFrame)))}};
    }
    // The galaxy settings a best fit chose, beside SPARC's own values.
    // A fitted value that reached one of its walls (fit.at_limit, recorded by the generator).
    function limitMark(fit,key){
      const side=fit.at_limit&&fit.at_limit[key];
      return side?` <abbr class="at-limit" title="At its ${side==='low'?'lower':'upper'} wall, 3 uncertainties from its usual value: a closer fit would need a value outside the realistic range">at limit</abbr>`:'';
    }
    // A fitted value with its 1σ range as +up/−down (fit.uncertainty, from analysis/fit_uncertainties.py; see PHYSICS.md).
    // value/scale is shown with at least `digits` decimals, and more if the larger side needs them for 2 significant figures;
    // a side that is 0 (the value is at a wall) is shown as 0.
    function withRange(fit,key,value,scale,digits){
      const range=fit.uncertainty&&fit.uncertainty[key];
      if(!range)return (value/scale).toFixed(digits);
      const up=Math.max(0,range[1]-value)/scale,down=Math.max(0,value-range[0])/scale,larger=Math.max(up,down);
      const d=larger>0?Math.min(4,Math.max(digits,1-Math.floor(Math.log10(larger)))):digits,side=x=>x>0?x.toFixed(d):'0';
      const cut=fit.uncertainty_cut&&fit.uncertainty_cut[key];
      // The method is explained once, in the "What the small ± numbers mean" fold; the tooltip only says what is special about this value.
      const stops=cut?` Stops at the ${cut==='both'?'walls':`${cut==='low'?'lower':'upper'} wall`}.`:'';
      // Halo ends set by a limit on mass and concentration together (fit.uncertainty_halo_limit), not by this value's own limits.
      const haloLimit={concentration_band:'its concentration limit for that mass',scale_radius:'the end of the scale radius slider'};
      const halo=Object.entries((fit.uncertainty_halo_limit||{})[key]||{}).map(([end,limit])=>` ${end==='low'?'Lower':'Upper'} end: the halo is held at ${haloLimit[limit]}.`).join('');
      // For a poor fit the chi-squared rise is chi2_r, which assumes the model's shape is right.
      const poor=fit.uncertainty_chi2_rise>=ROUGH_FIT_RED_CHI?' Poor fit, so only a rough guide.':'';
      const title=`Likely range (1σ): ${(range[0]/scale).toFixed(d)} to ${(range[1]/scale).toFixed(d)}.${stops}${halo}${poor}`;
      return `${(value/scale).toFixed(d)}<span class="fit-range" title="${title}">+${side(up)}/−${side(down)}</span>`;
    }
    function fitSettingsHtml(galaxy,fit){
      const c=galaxy.catalogue,bulge=fit.tuned_settings>3?` · bulge M/L ${withRange(fit,'upsilon_bulge',fit.upsilon_bulge,1,2)}${limitMark(fit,'upsilon_bulge')}`:'';
      return `M/L ${withRange(fit,'upsilon_disk',fit.upsilon_disk,1,2)}${limitMark(fit,'upsilon_disk')}${bulge} · ${withRange(fit,'distance_mpc',fit.distance_mpc,1,1)} Mpc${limitMark(fit,'distance_mpc')} (SPARC ${c.distance_mpc}) · tilt ${withRange(fit,'inclination_deg',fit.inclination_deg,1,0)}°${limitMark(fit,'inclination_deg')} (SPARC ${c.inclination_deg.toFixed(0)}°)`;
    }
    const SCORE_COLUMNS={visible:'Visible matter only',nfwStd:'Dark matter halo (NFW), standard values',mond:'MOND, standard values',nfw:'NFW, best realistic fit',mondBest:'MOND, best realistic fit'};
    function scoreRowHtml(galaxy){
      const score=scoreGalaxy(galaxy),{nfw_standard:std,nfw,mond}=galaxy.best_fit;
      const haloText=fit=>`M<sub>200</sub> ${withRange(fit,'m200_msun',fit.m200_msun,1e12,2)} ×10¹² M☉${limitMark(fit,'m200_msun')} · concentration ${withRange(fit,'concentration',fit.concentration,1,1)}${limitMark(fit,'concentration')}${limitMark(fit,'scale_radius_kpc')}`;
      const stdTuned=`<small>${score.k.nfwStd} tuned: ${haloText(std)}</small>`;
      const cell=(model,note='')=>{ // data-label names the column on phones, where the table stacks
        const red=reducedChi(score.chi[model],score.pointCount,score.k[model]),verdict=fitVerdict(red);
        const miss=Math.sqrt(score.chi[model]/score.pointCount); // root-mean-square gap, in error bars
        return `<td data-label="${SCORE_COLUMNS[model]}"><span class="score ${verdict.cls}" title="χ² = ${score.chi[model].toFixed(0)} over ${score.pointCount} measured speeds, ${score.k[model]} values tuned">${red<100?red.toFixed(2):red.toFixed(0)}</span><small>${verdict.word} · about ${miss<10?miss.toFixed(1):miss.toFixed(0)} error bars off</small>${note}</td>`;
      };
      const nfwTuned=`<small>${score.k.nfw} tuned: ${haloText(nfw)} · ${fitSettingsHtml(galaxy,nfw)}</small>`;
      const mondTuned=`<small>${score.k.mondBest} tuned: ${fitSettingsHtml(galaxy,mond)} · a₀ kept at ${(MOND_A0_DEFAULT/1e-10).toFixed(2)} ×10⁻¹⁰</small>`;
      return `<tr><th scope="row">${galaxy.name}<small>${score.pointCount} measured speeds</small><button type="button" class="score-show" data-galaxy="${galaxy.id}">Show in simulator</button></th>${cell('visible')}${cell('nfwStd',stdTuned)}${cell('mond')}${cell('nfw',nfwTuned)}${cell('mondBest',mondTuned)}</tr>`;
    }
    // Which idea wins on each galaxy: each idea's lower AIC of its standard values and best realistic fit (so AIC also
    // decides whether a best fit's extra values earned their place), the two AICs side by side, and the winner.
    const AIC_IDEA_FITS={halo:['nfwStd','nfw'],mond:['mond','mondBest']}; // AIC_IDEA_FITS in the generator
    const AIC_FIT_NAME={nfwStd:'standard values',nfw:'best realistic fit',mond:'standard values',mondBest:'best realistic fit'};
    function aicCompare(galaxy){
      const score=scoreGalaxy(galaxy);
      const best=idea=>AIC_IDEA_FITS[idea].map(model=>({model,aic:aicOf(score.chi[model]+score.penalty[model],score.kAic[model])})).reduce((a,b)=>b.aic<a.aic?b:a);
      const halo=best('halo'),mond=best('mond');
      return{score,halo,mond,w:aicWinner(mond.aic-halo.aic)};
    }
    function aicRowHtml(galaxy){
      const{score,halo,mond,w}=aicCompare(galaxy);
      const cell=(label,{model,aic})=>{const k=score.kAic[model],paid=score.penalty[model];
        const points=paid>0?` + ${aicNum(paid)} for moving values from their usual ones`:'';
        return `<td data-label="${label} AIC"><span class="aic-value" title="${AIC_FIT_NAME[model]}: χ² ${aicNum(score.chi[model])}${points} + ${2*k} for ${k} value${k===1?'':'s'} only this idea tunes = ${aicNum(aic)}">${aicNum(aic)}</span></td>`;};
      return `<tr><th scope="row"><button type="button" class="score-show glance-name" data-galaxy="${galaxy.id}" title="Show in simulator">${galaxy.name}</button></th>${cell('Dark matter halo',halo)}${cell('MOND',mond)}<td data-label="AIC favours"><span class="score aic-${w.cls}">${w.word}</span></td></tr>`;
    }
    const scoreBody=document.getElementById('scoreBody');
    function renderScorecard(){
      const galaxies=Object.values(GALAXIES);
      scoreBody.innerHTML=galaxies.map(scoreRowHtml).join('');
      document.getElementById('aicBody').innerHTML=galaxies.map(aicRowHtml).join('');
      // The short answer at the top: the AIC winners here and across SPARC (DATA.all_sparc.aic), so it can't drift.
      const here=galaxies.map(g=>aicCompare(g).w.cls),haloHere=here.filter(c=>c==='halo').length,mondHere=here.filter(c=>c==='mond').length,all=DATA.all_sparc&&DATA.all_sparc.aic;
      document.getElementById('scoreAnswer').innerHTML=`<b>Short answer:</b> on this site, once each idea pays for the values it tunes, the dark matter halo fits best on ${haloHere} of these ${galaxies.length} galaxies`+(mondHere?` (MOND on ${mondHere})`:'')+
        (all?` and ${all.halo} of all ${all.scored} in SPARC; MOND fits best on ${all.mond}.`:'.')+
        `<span class="score-caveat"><b>How big the lead is depends on how the fits are done.</b> Both ideas follow the same published rules here (Li et al. 2018, 2020); with the hard limits this site used before 10 Dec 2026, the halo’s lead looked about twice as big. <a href="#scoreNotes">Before drawing conclusions</a></span>`;
      renderScoreChart(galaxies);
    }
    /* The Scorecard's chart: every galaxy's χ²ᵣ on a log scale, one lane per model, standard values (filled dot)
       joined to the best realistic fit (ring), and the AIC winner at the end of each row (aicCompare, as in the AIC
       table). Same scores as the tables; the band colours are fitVerdict's cut-offs. */
    const SCORE_CHART_MIN=0.5,SCORE_CHART_LANES={visible:22,nfw:50,mond:78}; // lowest χ²ᵣ shown; lane heights in % of a row
    function renderScoreChart(galaxies){
      const rows=galaxies.map(galaxy=>{
        const score=scoreGalaxy(galaxy),red={};
        Object.keys(score.chi).forEach(model=>{red[model]=reducedChi(score.chi[model],score.pointCount,score.k[model]);});
        return{galaxy,red};
      });
      const lo=Math.log10(SCORE_CHART_MIN),hi=Math.ceil(Math.log10(Math.max(...rows.map(row=>Math.max(...Object.values(row.red))))));
      const x=v=>`${(100*(Math.log10(Math.max(v,SCORE_CHART_MIN))-lo)/(hi-lo)).toFixed(2)}%`;
      const shown=v=>v<100?v.toFixed(2):v.toFixed(0);
      const decades=[];for(let p=0;p<=hi;p++)decades.push(10**p);
      const grid=decades.map(v=>`<span class="sc-grid" style="--x:${x(v)}"></span>`).join('');
      const bands=(labels)=>[['good',SCORE_CHART_MIN,2,'close'],['ok',2,10,'rough'],['poor',10,10**hi,'poor']].map(([cls,a,b,word])=>
        `<span class="sc-band ${cls}" style="--a:${x(a)};--w:calc(${x(b)} - ${x(a)})">${labels?word:''}</span>`).join('');
      const point=(cls,model,label,v,from,ring,delay)=>`<span class="sc-pt ${cls}${ring?' ring':''}" style="--x:${x(v)};--x0:${from};--y:${SCORE_CHART_LANES[model]}%;--d:${delay}s" title="${label}: χ²ᵣ ${shown(v)} (${fitVerdict(v).word})"></span>`;
      const pair=(cls,model,name,std,best,from,delay)=>{
        const a=Math.min(std,best),b=Math.max(std,best);
        return `<span class="sc-link ${cls}" style="--a:${x(a)};--w:calc(${x(b)} - ${x(a)});--x0:${from};--y:${SCORE_CHART_LANES[model]}%;--d:${delay}s"></span>`+
          point(cls,model,`${name}, standard values`,std,from,false,delay)+point(cls,model,`${name}, best realistic fit`,best,from,true,delay+.12);
      };
      const win=galaxy=>{const{halo,mond,w}=aicCompare(galaxy),gap=Math.abs(mond.aic-halo.aic);
        return `<span class="sc-win"><span class="score aic-${w.cls}" title="AIC: halo ${aicNum(halo.aic)}, MOND ${aicNum(mond.aic)}. Lower wins.">${w.cls==='tie'?'Too close':w.cls==='halo'?'Halo':'MOND'}</span>`+
          (w.cls==='tie'?'':`<small>by ${aicNum(gap)}${gap>AIC_STRONG_GAP?'':', narrowly'}</small>`)+'</span>';};
      const body=rows.map(({galaxy,red},i)=>{
        const from=x(red.visible),delay=0.25+i*0.12;
        return `<div class="sc-row"><button type="button" class="score-show glance-name sc-name" data-galaxy="${galaxy.id}" title="Show in simulator">${galaxy.name}</button><div class="sc-track">${bands(false)}${grid}`+
          point('sc-visible','visible','Visible matter only',red.visible,from,false,0)+
          pair('sc-nfw','nfw','Dark matter halo (NFW)',red.nfwStd,red.nfw,from,delay)+pair('sc-mond','mond','MOND',red.mond,red.mondBest,from,delay+.06)+`</div>${win(galaxy)}</div>`;
      }).join('');
      const ticks=decades.map((v,i)=>`<span class="sc-tick${i===decades.length-1?' end':''}" style="--x:${x(v)}"><span class="sc-long">${v.toLocaleString('en-GB')}</span><span class="sc-short">${v>=1000?`${v/1000}k`:v}</span></span>`).join('');
      const plot=document.getElementById('scoreChartRows');
      plot.innerHTML=`<div class="sc-row sc-head" aria-hidden="true"><span></span><div class="sc-track">${bands(true)}</div><span class="sc-win-head">Fits best</span></div>${body}<div class="sc-row sc-axis" aria-hidden="true"><span class="sc-name">χ²<sub>r</sub> →</span><div class="sc-track">${ticks}</div><span></span></div>`;
      plot.setAttribute('aria-label','Reduced chi-squared for each galaxy, standard values then best realistic fit. '+rows.map(({galaxy,red})=>
        `${galaxy.name}: visible matter only ${shown(red.visible)}; dark matter halo ${shown(red.nfwStd)} then ${shown(red.nfw)}; MOND ${shown(red.mond)} then ${shown(red.mondBest)}; fits best: ${aicCompare(galaxy).w.word}.`).join(' '));
    }
    /* ---------- Every SPARC galaxy (Scorecard) ----------
       All 175 SPARC galaxies scored with the generator's own fits by analysis/fit_all_sparc.py (DATA.all_sparc; numbers
       only, never in the 3D view). One row per model: a bar split into the share of galaxies it fits closely, roughly
       and poorly (fitVerdict's cut-offs), the median, and the counts. The switch picks standard values or best realistic
       fits. Medians, not means: χ²ᵣ spans over four powers of ten, so a mean is set by the few worst galaxies. */
    (()=>{
      const ALL=DATA.all_sparc;
      if(!ALL)return;
      const SETS={ // [model, label, short label, colour class]
        standard:[['visible','Visible matter only','visible matter','sc-visible'],['nfw_standard','Dark matter halo (NFW)','the halo','sc-nfw'],['mond_plain','MOND','MOND','sc-mond']],
        best:[['visible','Visible matter only','visible matter','sc-visible'],['nfw','Dark matter halo (NFW)','the halo','sc-nfw'],['mond','MOND','MOND','sc-mond']]};
      const shown=v=>v<10?v.toFixed(2):v<100?v.toFixed(1):Math.round(v).toLocaleString('en-GB');
      const total=ALL.summary.all.galaxies,lowQuality=ALL.low_quality;
      function rowHtml([model,label,,cls]){
        const s=ALL.summary.all[model],c=s.counts,unscored=total-s.scored;
        const seg=(key,v)=>{const share=100*c[key]/s.scored;
          return c[key]?`<span class="as-seg ${v.cls}" style="--w:${share.toFixed(2)}%" title="${c[key]} of ${s.scored} galaxies: ${v.word.toLowerCase()}">${share>=6?`${Math.round(share)}%`:''}</span>`:'';};
        return `<div class="as-row"><div class="as-label ${cls}"><b>${label}</b><span>median χ²<sub>r</sub> <strong>${shown(s.median_chi2_r)}</strong></span></div>`+
          `<div class="as-bar">${seg('close',fitVerdict(1))}${seg('rough',fitVerdict(5))}${seg('poor',fitVerdict(50))}</div>`+
          `<p class="as-counts"><span class="score good">${c.close} close</span><span class="score ok">${c.rough} rough</span><span class="score poor">${c.poor} poor</span>${unscored?`<span>${unscored} with too few points to score</span>`:''}</p></div>`;
      }
      function groupTable(kind,models){
        const head=`<thead><tr><th scope="col">Group</th>${models.map(([,,short])=>`<th scope="col">${short[0].toUpperCase()+short.slice(1)}</th>`).join('')}</tr></thead>`;
        const rows=ALL.summary.groups[kind].map(group=>`<tr><th scope="row">${group.label}<small>${group.detail} · ${group.galaxies} galaxies</small></th>${models.map(([model,label])=>{
          const v=group[model].median_chi2_r;
          return `<td data-label="${label}">${v==null?'–':`<span class="score ${fitVerdict(v).cls}" title="Median χ²ᵣ of ${group[model].scored} galaxies">${shown(v)}</span>`}</td>`;
        }).join('')}</tr>`).join('');
        return head+`<tbody>${rows}</tbody>`;
      }
      function render(set){
        const models=SETS[set],all=ALL.summary.all,hq=ALL.summary.without_low_quality;
        const [,[halo],[mond]]=models;
        const plot=document.getElementById('allRows');
        plot.innerHTML=models.map(rowHtml).join('');
        plot.setAttribute('aria-label',`Reduced chi-squared for all ${total} SPARC galaxies, ${set==='standard'?'standard values':'best realistic fits'}. `+
          models.map(([model,label])=>`${label}: median ${shown(all[model].median_chi2_r)}; ${all[model].counts.close} close, ${all[model].counts.rough} rough, ${all[model].counts.poor} poor.`).join(' '));
        document.getElementById('allByType').innerHTML=groupTable('type',models);
        document.getElementById('allBySize').innerHTML=groupTable('mass',models);
        const list=(values,unit='')=>{const parts=values.map(v=>v+unit);return parts.slice(0,-1).join(', ')+' and '+parts.at(-1);};
        const limitText=model=>{const s=all[model];return `${s.any_at_limit} of ${total}`;};
        const notes=[
          `<b>Median, not mean.</b> Scores run from under 0.1 to over 1,000, so a mean is pulled up by the few worst galaxies (the means are ${list(models.map(([model])=>shown(all[model].mean_chi2_r)))} for ${list(models.map(([,,short])=>short))}).`,
          `<b>Data quality.</b> Leaving out SPARC’s ${lowQuality} lowest-quality rotation curves (quality flag 3) gives medians of ${list(models.map(([model])=>shown(hq[model].median_chi2_r)))} for ${list(models.map(([,,short])=>short))}.`,
          set==='standard'?
            `<b>Halo rules.</b> The halo fit pays points for moving its concentration away from the typical value for its mass, never past 3 × 0.11 dex. Its mass can be anything from about 3 × 10⁸ to 4 × 10¹³ M☉, the range Li et al. (2020) search. ${limitText(halo)} halo fits reached a wall.`:
            `<b>Walls.</b> ${limitText(halo)} halo best fits and ${limitText(mond)} MOND best fits had a value reach its wall, 3 uncertainties from its usual value. A galaxy with no more measured speeds than values tuned has no score.`,
          `<b>Groups.</b> Types are SPARC’s Hubble types; star mass is about 0.5 × the galaxy’s 3.6 μm light, the rough estimate on the galaxy profile card. Where the groups are cut is this site’s choice.`,
          `<b>The same caution.</b> These use the same hard limits and error bars as the five galaxies above. So the caution in “Why MOND often scores badly here” (<a href="#scoreNotes">Method, step 4</a>) applies to them too: with softer limits, Li et al. (2018) found acceptable MOND fits for most of SPARC.`];
        document.getElementById('allNotes').innerHTML=notes.map(note=>`<li>${note}</li>`).join('');
        document.querySelectorAll('.as-switch button').forEach(button=>button.setAttribute('aria-pressed',String(button.dataset.set===set)));
      }
      // The overall verdict: halo vs MOND by AIC on every galaxy (counted in the generator, all_sparc_scores).
      const aic=ALL.aic,share=n=>`${(100*n/aic.scored).toFixed(2)}%`;
      document.getElementById('allVerdict').innerHTML=`<b>Under the same published rules for both, the dark matter halo describes SPARC best.</b> AIC favours it in ${aic.halo} of ${aic.scored} galaxies (decisively in ${aic.halo_strong}), and MOND in ${aic.mond} (decisively in ${aic.mond_strong}). ${aic.tie} are too close to call.`;
      const seg=(cls,n,label,word)=>n?`<span class="as-seg ${cls}" style="--w:${share(n)}" title="${n} galaxies: ${word}">${100*n/aic.scored>=8?`${label} ${n}`:n}</span>`:'';
      const plotAic=document.getElementById('allAic');
      plotAic.innerHTML=seg('halo',aic.halo,'Halo','AIC favours the halo')+seg('tie',aic.tie,'Tie','too close to call')+seg('mond',aic.mond,'MOND','AIC favours MOND');
      plotAic.setAttribute('aria-label',`AIC favours the halo in ${aic.halo} galaxies, MOND in ${aic.mond}, and ${aic.tie} are too close to call.`);
      document.querySelector('.as-switch').addEventListener('click',e=>{const button=e.target.closest('button[data-set]');if(button)render(button.dataset.set);});
      render('standard');
    })();
    setTimeout(renderScorecard,400);
    document.querySelector('.scorecard').addEventListener('click',e=>{
      const button=e.target.closest('.score-show');
      if(!button)return;
      if(customActive)setGalaxyMode('preset');
      selectGalaxy(button.dataset.galaxy);
      showPage('simulator',{scroll:false});
      document.getElementById('results').scrollIntoView({behavior:'instant'});
    });

    /* ---------- The puzzle figure ----------
       The default galaxy's real SPARC speeds against the speed its visible matter predicts, drawn once as an SVG.
       The colours match the rotation-curve plot; the shaded gap is a visual aid only. */
    function drawPuzzleFigure(){
      const galaxy=GALAXIES[DATA.default_galaxy_id],rows=sparcRowsOf(galaxy),vBar=sparcBaryons(rows,DATA.upsilon_disk,DATA.upsilon_bulge);
      const n=rows.length,outer=rows[n-1],W=400,H=250,LEFT=44,RIGHT=12,TOP=14,BOTTOM=38;
      const rMax=outer.radius_kpc*1.04,vMax=Math.max(...rows.map(p=>p.observed_kms+p.error_kms))*1.14;
      const x=r=>LEFT+(W-LEFT-RIGHT)*r/rMax,y=v=>H-BOTTOM-(H-TOP-BOTTOM)*v/vMax,f=value=>value.toFixed(1);
      const tickStep=(max,target)=>{const raw=max/target,pow=10**Math.floor(Math.log10(raw));return [1,2,5,10].map(m=>m*pow).find(step=>step>=raw);};
      const ticks=(max,target)=>{const step=tickStep(max,target),out=[];for(let t=0;t<=max;t+=step)out.push(t);return out;};
      const axis='#96a5ba',white='#f4f7fb',cyan='#5fd0e0',violet='#c9b8f0',gold='#f2c879';
      let svg=`<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Rotation curve of ${galaxy.name}: measured speeds stay near ${Math.round(outer.observed_kms)} km/s out to ${Math.round(outer.radius_kpc)} kpc, while the speed expected from visible matter falls to ${Math.round(vBar[n-1])} km/s">`;
      ticks(vMax,4).forEach(v=>{svg+=`<path d="M${LEFT} ${f(y(v))}H${W-RIGHT}" stroke="${axis}" stroke-opacity="${v?0.14:0.5}"/><text x="${LEFT-6}" y="${f(y(v)+4)}" text-anchor="end" fill="${axis}">${v}</text>`;});
      ticks(rMax,5).forEach(r=>{svg+=`<path d="M${f(x(r))} ${H-BOTTOM}v4" stroke="${axis}" stroke-opacity=".5"/><text x="${f(x(r))}" y="${H-BOTTOM+17}" text-anchor="middle" fill="${axis}">${r}</text>`;});
      svg+=`<text x="${(LEFT+W-RIGHT)/2}" y="${H-4}" text-anchor="middle" fill="${axis}">Distance from the centre (kpc)</text><text x="12" y="${(TOP+H-BOTTOM)/2}" text-anchor="middle" fill="${axis}" transform="rotate(-90 12 ${(TOP+H-BOTTOM)/2})">Orbital speed (km/s)</text>`;
      // Shade the gap from the last radius where the visible matter still keeps up with the measured speed.
      let from=0;
      rows.forEach((p,i)=>{if(p.observed_kms<=vBar[i])from=Math.min(i+1,n-1);});
      const top=rows.slice(from).map(p=>`${f(x(p.radius_kpc))},${f(y(p.observed_kms))}`),bottom=rows.slice(from).map((p,i)=>`${f(x(p.radius_kpc))},${f(y(vBar[from+i]))}`).reverse();
      // The gap is neutral until the Hypotheses step, when it takes the title's violet-to-gold "missing mass" colours.
      const gap=top.concat(bottom).join(' ');
      svg+=`<defs><linearGradient id="pfGapGrad" x1="0" y1="0" x2="1" y2="0"><stop offset="0" stop-color="#b39ae8"/><stop offset="1" stop-color="${gold}"/></linearGradient></defs>`;
      svg+=`<polygon class="pf-gap" points="${gap}" fill="${white}" fill-opacity=".08"/><polygon class="pf-gap-ideas" points="${gap}" fill="url(#pfGapGrad)" fill-opacity=".2"/>`;
      svg+=`<polyline class="pf-pred" points="${rows.map((p,i)=>`${f(x(p.radius_kpc))},${f(y(vBar[i]))}`).join(' ')}" fill="none" stroke="${cyan}" stroke-width="2" stroke-dasharray="5 4"/>`;
      rows.forEach((p,i)=>{svg+=`<g class="pf-pt" style="--i:${i}"><path d="M${f(x(p.radius_kpc))} ${f(y(p.observed_kms-p.error_kms))}V${f(y(p.observed_kms+p.error_kms))}" stroke="${white}" stroke-opacity=".55"/><circle cx="${f(x(p.radius_kpc))}" cy="${f(y(p.observed_kms))}" r="2.4" fill="${white}"/></g>`;});
      const mid=rows[Math.max(from,Math.round(0.7*(n-1)))],midBar=vBar[rows.indexOf(mid)];
      const gapX=f(x(mid.radius_kpc)),gapY=y((mid.observed_kms+midBar)/2);
      svg+=`<text class="pf-label pf-l-gap" x="${gapX}" y="${f(gapY+4)}" text-anchor="middle" fill="${white}" font-weight="600">the gap</text>`;
      svg+=`<g class="pf-label pf-l-ideas" text-anchor="middle" font-weight="600"><text x="${gapX}" y="${f(gapY-4)}" fill="${violet}">unseen mass?</text><text x="${gapX}" y="${f(gapY+13)}" fill="${gold}">stronger gravity?</text></g>`;
      svg+=`<text class="pf-label pf-l-obs" x="${W-RIGHT}" y="${f(y(outer.observed_kms+outer.error_kms)-9)}" text-anchor="end" fill="${white}">measured</text>`;
      svg+=`<text class="pf-label pf-l-pred" x="${W-RIGHT}" y="${f(y(vBar[n-1])+17)}" text-anchor="end" fill="${cyan}">expected from visible matter</text></svg>`;
      document.getElementById('puzzleChart').innerHTML=svg;
      const ratio=(outer.observed_kms/vBar[n-1])**2;
      setCountable('puzzleObs',Math.round(outer.observed_kms),0,' km/s');
      setCountable('puzzleBar',Math.round(vBar[n-1]),0,' km/s');
      setCountable('puzzleRatio',ratio<3?Number(ratio.toFixed(1)):Math.round(ratio),ratio<3?1:0,'');
    }
    /* A number that counts up from zero when its step scrolls into view (countUp, visual only); it always shows its
       final value first, so nothing depends on the animation running. */
    function setCountable(id,value,decimals,suffix){
      const el=document.getElementById(id);
      Object.assign(el.dataset,{countTo:value,countDecimals:decimals,countSuffix:suffix});
      el.textContent=value.toFixed(decimals)+suffix;
    }
    function countUp(el){
      const to=Number(el.dataset.countTo),decimals=Number(el.dataset.countDecimals),suffix=el.dataset.countSuffix||'',start=performance.now(),DURATION_MS=1400;
      const tick=now=>{const t=Math.min(1,(now-start)/DURATION_MS),eased=1-(1-t)**3;el.textContent=(to*eased).toFixed(decimals)+suffix;if(t<1)requestAnimationFrame(tick);};
      requestAnimationFrame(tick);
    }
    drawPuzzleFigure();

    /* ---------- Opening hero galaxy ----------
       The default galaxy seen face-on, every point moving on a circle at the speed SPARC measured at its radius (straight
       lines between SPARC radii, rising from zero at the centre, held beyond the last). The switch eases every speed to the
       speed its visible matter alone predicts, the puzzle figure's dashed line. Each marked star's trail is the distance it
       covers in HERO_TRAIL_SECONDS, so equal trails mean equal speeds. The speeds are real; where the points sit (stars in
       an exponential disk of the galaxy's own scale length; gas spread out to the last measured radius, since SPARC's
       outer speeds come from gas), the spiral pattern and the colours are visual choices. */
    const HERO_MYR_PER_SECOND=40,HERO_TRAIL_SECONDS=1.6,HERO_STARS=1300,HERO_GAS=900,HERO_BLEND_SECONDS=1.1,HERO_ARM_PITCH_DEG=18;
    const KMS_PER_KPC_IN_RAD_PER_MYR=1.0227e-3; // 1 km/s at 1 kpc turns 1.0227e-3 radians per million years
    function startHeroGalaxy(){
      const canvas=document.getElementById('heroGalaxy');
      if(!canvas||!canvas.getContext)return;
      const ctx=canvas.getContext('2d'),caption=document.getElementById('heroCaption'),buttons=[...document.querySelectorAll('.hero-switch button')];
      const galaxy=GALAXIES[DATA.default_galaxy_id],rows=sparcRowsOf(galaxy),vBarRows=sparcBaryons(rows,DATA.upsilon_disk,DATA.upsilon_bulge);
      const radii=rows.map(p=>p.radius_kpc),vObsRows=rows.map(p=>p.observed_kms),n=rows.length,rEdge=radii[n-1];
      const speedAt=(list,r)=>{
        if(r<=radii[0])return list[0]*r/radii[0];
        let i=1;
        while(i<n-1&&radii[i]<r)i++;
        return list[i-1]+(list[i]-list[i-1])*Math.min(1,(r-radii[i-1])/(radii[i]-radii[i-1]));
      };
      let peak=0;
      rows.forEach((p,i)=>{if(p.disk_kms>rows[peak].disk_kms)peak=i;});
      const scaleLength=radii[peak]/2.16; // an exponential disk's speed peaks at 2.16 scale lengths (Freeman 1970)
      let seed=7;
      const random=()=>{seed=(seed*16807)%2147483647;return (seed-1)/2147483646;};
      const exponentialRadius=h=>{let r;do{r=-h*Math.log(random()*random()+1e-12);}while(r>rEdge);return r;};
      const makePoint=(r,extra)=>Object.assign({r,a:random()*2*Math.PI,vo:speedAt(vObsRows,r),vb:speedAt(vBarRows,r)},extra);
      const points=[];
      const gasScale=Math.max(3*scaleLength,rEdge/3.5);
      for(let i=0;i<HERO_GAS;i++)points.push(makePoint(exponentialRadius(gasScale),{gas:true,s:4+random()*9,alpha:.08+random()*.16}));
      for(let i=0;i<HERO_STARS;i++){
        const r=exponentialRadius(scaleLength),blue=Math.min(1,r/(4*scaleLength))*(.6+.4*random()); // bluer outwards
        const s=.5+random()**4*1.6; // the few large points stand for young massive stars, which mark the arms strongly
        points.push(makePoint(r,{s,arm:s>1.3?1:.2,alpha:.35+random()*.65,
          color:`rgb(${Math.round(255-70*blue)},${Math.round(222-8*blue)},${Math.round(178+77*blue)})`}));
      }
      const nearestRow=r=>radii.reduce((best,x,i)=>Math.abs(x-r)<Math.abs(radii[best]-r)?i:best,0);
      const tracerRows=[...new Set([nearestRow(2.2*scaleLength),nearestRow(.55*rEdge),n-1])]; // where the disk pulls hardest, halfway, the edge
      const tracers=tracerRows.map((i,k)=>({r:radii[i],a:-1.1+k*2.35,vo:vObsRows[i],vb:vBarRows[i]}));
      const armTan=Math.tan(HERO_ARM_PITCH_DEG*Math.PI/180);
      const angularSpeed=(v,r)=>v/Math.max(r,1e-3)*KMS_PER_KPC_IN_RAD_PER_MYR*HERO_MYR_PER_SECOND; // radians per screen second
      const patternSpeed=angularSpeed(speedAt(vObsRows,3.5*scaleLength),3.5*scaleLength);
      const gasSprite=document.createElement('canvas');
      gasSprite.width=gasSprite.height=32;
      {const g=gasSprite.getContext('2d'),grad=g.createRadialGradient(16,16,0,16,16,16);
        grad.addColorStop(0,'rgba(120,170,255,1)');grad.addColorStop(1,'rgba(120,170,255,0)');g.fillStyle=grad;g.fillRect(0,0,32,32);}
      let target=0,blend=0,pattern=0,size=0,dpr=1,scale=1,onScreen=true,raf=0,last=0;
      const labelFont=`600 12px ${getComputedStyle(document.body).getPropertyValue('--f-ui').trim()||'sans-serif'}`,page=canvas.closest('.page');
      const mixed=(vo,vb)=>{const e=blend*blend*(3-2*blend);return vo+(vb-vo)*e;};
      function setCaption(){
        const outer=tracers[tracers.length-1],speeds=tracers.map(t=>Math.round(t.vo)),lo=Math.min(...speeds),hi=Math.max(...speeds);
        caption.textContent=target
          ?`Visible matter alone could hold the edge star at only ${Math.round(outer.vb)} km/s. It really moves at ${Math.round(outer.vo)} km/s.`
          :`${galaxy.name} at its measured speeds: inner and outer stars all orbit at ${lo===hi?`about ${lo}`:`${lo}–${hi}`} km/s, so their trails match.`;
        canvas.setAttribute('aria-label',`${galaxy.name} seen face-on. ${caption.textContent}`);
      }
      document.getElementById('heroNote').textContent=`1 s = ${HERO_MYR_PER_SECOND} Myr · Speeds: SPARC (Lelli et al. 2016) · Layout and arms illustrative`;
      function resize(){
        size=canvas.clientWidth;
        if(!size)return;
        dpr=Math.min(2,window.devicePixelRatio||1);
        canvas.width=Math.round(size*dpr);canvas.height=Math.round(size*dpr);
        scale=size/2*.84/rEdge; // leaves a margin for the speed labels
        draw();
      }
      function draw(){
        if(!size)return;
        const c=size/2,toX=(r,a)=>c+Math.cos(a)*r*scale,toY=(r,a)=>c+Math.sin(a)*r*scale;
        ctx.setTransform(dpr,0,0,dpr,0,0);
        ctx.clearRect(0,0,size,size);
        ctx.globalCompositeOperation='lighter';
        const glow=ctx.createRadialGradient(c,c,0,c,c,6*scaleLength*scale);
        glow.addColorStop(0,'rgba(255,232,204,.75)');glow.addColorStop(.08,'rgba(255,214,176,.3)');glow.addColorStop(.35,'rgba(150,172,232,.08)');glow.addColorStop(1,'rgba(120,150,232,0)');
        ctx.globalAlpha=1;ctx.fillStyle=glow;ctx.fillRect(0,0,size,size);
        for(const p of points){
          // Two trailing arms, as in density-wave theory (Lin & Shu 1964): a logarithmic spiral turning at one rate while the points
          // move through it. Gas and young stars mark it strongly, old stars weakly (as in the 3D view).
          const arm=(.5+.5*Math.cos(2*(p.a+Math.log(Math.max(p.r,.3*scaleLength)/scaleLength)/armTan-pattern)))**4;
          const x=toX(p.r,p.a),y=toY(p.r,p.a);
          if(p.gas){ctx.globalAlpha=p.alpha*(.15+.85*arm);ctx.drawImage(gasSprite,x-p.s,y-p.s,2*p.s,2*p.s);continue;}
          ctx.globalAlpha=Math.min(1,p.alpha*(1+p.arm*(2*arm-.88)));ctx.fillStyle=p.color;
          ctx.beginPath();ctx.arc(x,y,p.s,0,2*Math.PI);ctx.fill();
        }
        ctx.globalCompositeOperation='source-over';
        const e=blend*blend*(3-2*blend),rgb=[244+(95-244)*e,247+(208-247)*e,251+(224-251)*e].map(Math.round).join(',');
        ctx.font=labelFont;
        ctx.textAlign='center';
        for(const t of tracers){
          const v=mixed(t.vo,t.vb),span=angularSpeed(v,t.r)*HERO_TRAIL_SECONDS,rad=t.r*scale,x=toX(t.r,t.a),y=toY(t.r,t.a);
          ctx.globalAlpha=.09;ctx.strokeStyle=`rgb(${rgb})`;ctx.lineWidth=1;
          ctx.beginPath();ctx.arc(c,c,rad,0,2*Math.PI);ctx.stroke();
          ctx.lineWidth=2.4;ctx.lineCap='round';
          for(let k=0;k<20;k++){
            ctx.globalAlpha=.85*(k+1)/20;
            ctx.beginPath();ctx.arc(c,c,rad,t.a-span*(1-k/20),t.a-span*(1-(k+1)/20));ctx.stroke();
          }
          ctx.globalAlpha=1;ctx.fillStyle=`rgb(${rgb})`;
          ctx.beginPath();ctx.arc(x,y,3.6,0,2*Math.PI);ctx.fill();
          ctx.globalAlpha=.5;ctx.beginPath();ctx.arc(x,y,7.5,0,2*Math.PI);ctx.stroke();
          ctx.globalAlpha=1;ctx.fillText(`${Math.round(v)} km/s`,x,y-14);
        }
      }
      const moving=()=>onScreen&&!document.hidden&&(!page||page.classList.contains('active'))&&!calmMotion();
      function frame(now){
        raf=0;
        const dt=last?Math.min(.05,(now-last)/1000):0;
        last=now;
        blend=Math.max(0,Math.min(1,blend+(target?1:-1)*dt/HERO_BLEND_SECONDS));
        pattern+=patternSpeed*dt;
        for(const p of points)p.a+=angularSpeed(mixed(p.vo,p.vb),p.r)*dt;
        for(const t of tracers)t.a+=angularSpeed(mixed(t.vo,t.vb),t.r)*dt;
        draw();
        if(moving())raf=requestAnimationFrame(frame);
      }
      function wake(){
        if(!moving()){if(calmMotion()){blend=target;draw();}return;}
        if(!raf){last=0;raf=requestAnimationFrame(frame);}
      }
      buttons.forEach(button=>button.addEventListener('click',()=>{
        target=button.dataset.speeds==='visible'?1:0;
        buttons.forEach(b=>b.setAttribute('aria-pressed',String(b===button)));
        setCaption();wake();
      }));
      if('IntersectionObserver' in window)new IntersectionObserver(entries=>{onScreen=entries[entries.length-1].isIntersecting;wake();}).observe(canvas);
      if('ResizeObserver' in window)new ResizeObserver(resize).observe(canvas);else window.addEventListener('resize',resize);
      document.addEventListener('visibilitychange',wake);
      document.addEventListener('pagechange',wake);
      document.addEventListener('change',wake); // Settings: Reduce motion or lite visuals switched
      setCaption();resize();wake();
    }
    startHeroGalaxy();

    /* ---------- Settings panel ----------
       The gear opens it; a click outside, Escape or the gear again closes it. The settings themselves are wired where they act
       (High-quality visuals: beside the 3D view's resolution levels). */
    const settingsBtn=document.getElementById('settingsBtn'),settingsPanel=document.getElementById('settingsPanel');
    function setSettingsOpen(open){
      settingsPanel.hidden=!open;settingsBtn.setAttribute('aria-expanded',String(open));
      document.querySelector('.topbar').classList.toggle('settings-open',open); // lifts the menu over the tour's rings and dim
      if(open)(settingsPanel.querySelector('input:not(:disabled)')||settingsPanel).focus();
    }
    settingsBtn.addEventListener('click',()=>setSettingsOpen(settingsPanel.hidden));
    document.addEventListener('pointerdown',e=>{if(!settingsPanel.hidden&&!e.target.closest('.settings'))setSettingsOpen(false);});
    document.addEventListener('keydown',e=>{if(e.key==='Escape'&&!settingsPanel.hidden){setSettingsOpen(false);settingsBtn.focus();}});
    // Reduce motion and Camera glide live in motionSetting (the head script), so they apply before the page draws.
    const motionToggle=document.getElementById('motionToggle'),motionNote=document.getElementById('motionNote'),motionAuto=document.getElementById('motionAuto');
    const glideToggle=document.getElementById('glideToggle'),glideNote=document.getElementById('glideNote'),glideAuto=document.getElementById('glideAuto');
    function syncMotionSettings(){
      const reduced=motionSetting.reduced();
      motionToggle.checked=reduced;motionAuto.hidden=!motionSetting.choice();
      motionNote.textContent=motionSetting.choice()?'Your choice, remembered on this device.':`Following your computer: ${reduced?'reduced':'full'} motion.`;
      glideToggle.checked=motionSetting.glide();glideAuto.hidden=!motionSetting.glideChoice();
      glideNote.textContent=motionSetting.glideChoice()?'Your choice, remembered on this device.':`Default: ${reduced?'off, as motion is reduced':'on'}.`;
    }
    motionToggle.addEventListener('change',()=>motionSetting.set(motionToggle.checked?'reduce':'full'));
    motionAuto.addEventListener('click',()=>{motionSetting.set(null);motionToggle.focus();});
    glideToggle.addEventListener('change',()=>motionSetting.setGlide(glideToggle.checked?'on':'off'));
    glideAuto.addEventListener('click',()=>{motionSetting.setGlide(null);glideToggle.focus();});
    document.getElementById('settingsReset').addEventListener('click',()=>{
      const qualityAuto=document.getElementById('qualityAuto');
      if(!qualityAuto.hidden)qualityAuto.click();
      motionSetting.set(null);motionSetting.setGlide(null);
    });
    document.addEventListener('motionsettingchange',syncMotionSettings);
    syncMotionSettings();

    /* ---------- Pages ----------
       The site is one file split into pages. The top menu, or any #link, shows one .page and hides the rest; a #link
       to something inside a page (such as #curvePanel) opens that page and scrolls to it. */
    const pageEls=[...document.querySelectorAll('.page')];
    let activePage='puzzle';
    const pageOf=el=>{const page=el&&el.closest?el.closest('.page'):null;return page?page.dataset.page:null;};
    const pageLink=page=>document.querySelector(`.topnav a[href="#${page}"]`);
    const navInk=document.querySelector('.nav-ink');
    function placeNavInk(){ // the menu's highlight sits under the current entry and glides when it changes
      const link=document.querySelector('.topnav a[aria-current="page"]');
      if(!navInk||!link||!link.offsetWidth)return;
      navInk.style.width=`${link.offsetWidth}px`;navInk.style.height=`${link.offsetHeight}px`;
      navInk.style.transform=`translate(${link.offsetLeft}px,${link.offsetTop}px)`;
      navInk.parentElement.classList.add('has-ink');
    }
    /* showPage swaps pages at once. With animate (a visitor's own click or Back), and where the browser has View
       Transitions, the old page slides out and the new one in (visual only; never during a tour or fullscreen). */
    function showPage(page,{scroll=true,animate=false,after=null}={}){
      if(!pageEls.some(el=>el.dataset.page===page))return;
      const changed=page!==activePage,order=pageEls.map(el=>el.dataset.page);
      const apply=()=>{
        activePage=page;
        pageEls.forEach(el=>el.classList.toggle('active',el.dataset.page===page));
        document.querySelectorAll('.topnav a').forEach(a=>{if(a.getAttribute('href')==='#'+page)a.setAttribute('aria-current','page');else a.removeAttribute('aria-current');});
        const link=pageLink(page);
        if(link)link.scrollIntoView({block:'nearest',inline:'nearest',behavior:'instant'}); // keeps the menu entry in view on phones
        if(scroll)window.scrollTo({top:0,behavior:'instant'});
        placeNavInk();
        if(after)after();
        if(changed)document.dispatchEvent(new CustomEvent('pagechange',{detail:{page}}));
      };
      const tourOpen=!document.getElementById('tutorialCard').hidden;
      if(!(animate&&changed&&document.startViewTransition&&!calmMotion()&&!document.fullscreenElement&&!tourOpen)){apply();return;}
      document.documentElement.style.setProperty('--nav-dir',order.indexOf(page)>=order.indexOf(activePage)?1:-1);
      if(navInk)navInk.style.transition='none'; // the transition itself moves the highlight
      const transition=document.startViewTransition(()=>{apply();revealInView(page);});
      transition.finished.finally(()=>{if(navInk)navInk.style.transition='';});
    }
    function followHash(hash,animate=false){
      const id=String(hash).replace(/^#/,'');
      if(!id)return false;
      if(pageEls.some(el=>el.dataset.page===id)){showPage(id,{animate});return true;}
      const target=document.getElementById(id),page=pageOf(target);
      if(!page)return false;
      showPage(page,{animate,after:()=>{
        const panel=target.closest('[role="tabpanel"]');
        if(panel&&panel.hidden)document.querySelector(`[role="tab"][aria-controls="${panel.id}"]`).click(); // e.g. #aicFold in Method's Score tab
        if(target.matches('details:not([open])'))target.querySelector('summary').click(); // e.g. the timeline's "Still open →"
        target.scrollIntoView({behavior:'instant'});
      }});
      return true;
    }
    document.addEventListener('click',e=>{
      const link=e.target.closest?e.target.closest('a[href^="#"]'):null;
      if(!link||!followHash(link.getAttribute('href'),true))return;
      e.preventDefault();
      history.pushState(null,'',link.getAttribute('href'));
    });
    window.addEventListener('popstate',()=>{if(!followHash(location.hash,true))showPage('puzzle',{animate:true});});
    window.addEventListener('resize',placeNavInk);
    document.fonts?.ready?.then?.(placeNavInk); // re-measure once the web fonts have changed the menu's widths
    placeNavInk();

    /* ---------- Method tabs ----------
       Method & sources shows one step at a time (10 Dec 2026, Will's request for less text on screen): the five steps,
       what the model leaves out, and the sources. Each tab ends with a button to the next; arrow keys move along the
       tabs. A #link into a closed tab opens it (followHash). */
    (()=>{
      const tabs=[...document.querySelectorAll('.method-flow [role="tab"]')];
      const choose=(tab,{focus=false,scroll=false}={})=>{
        tabs.forEach(t=>{const on=t===tab;t.setAttribute('aria-selected',String(on));t.tabIndex=on?0:-1;document.getElementById(t.getAttribute('aria-controls')).hidden=!on;});
        if(focus)tab.focus();
        if(scroll)document.querySelector('.method-flow').scrollIntoView({behavior:calmMotion()?'instant':'smooth',block:'start'});
      };
      tabs.forEach((tab,i)=>{
        tab.addEventListener('click',()=>choose(tab));
        tab.addEventListener('keydown',e=>{
          const to={ArrowRight:i+1,ArrowDown:i+1,ArrowLeft:i-1,ArrowUp:i-1,Home:0,End:tabs.length-1}[e.key];
          if(to===undefined)return;
          e.preventDefault();
          choose(tabs[(to+tabs.length)%tabs.length],{focus:true});
        });
        const next=tabs[i+1];
        if(!next)return;
        const button=document.createElement('button');
        button.type='button';button.className='ms-next';
        button.innerHTML=`<span>Next: <b>${next.querySelector('b').textContent}</b></span><span aria-hidden="true">→</span>`;
        button.addEventListener('click',()=>choose(next,{focus:true,scroll:true}));
        document.getElementById(tab.getAttribute('aria-controls')).append(button);
      });
    })();

    /* ---------- History timeline (The two ideas) ----------
       One year's story is open at a time: choosing a year opens it and closes the one before. Arrow keys step along. */
    (()=>{
      const picks=[...document.querySelectorAll('.tl-pick')];
      const choose=pick=>picks.forEach(p=>{
        const open=p===pick;
        p.setAttribute('aria-expanded',String(open));
        document.getElementById(p.getAttribute('aria-controls')).classList.toggle('open',open);
      });
      picks.forEach((pick,i)=>{
        pick.addEventListener('click',()=>choose(pick));
        pick.addEventListener('keydown',e=>{
          const step={ArrowRight:1,ArrowDown:1,ArrowLeft:-1,ArrowUp:-1}[e.key];
          if(!step)return;
          e.preventDefault();
          const next=picks[(i+step+picks.length)%picks.length];
          next.focus();choose(next);
        });
      });
    })();

    /* ---------- Test your knowledge (quiz page) ----------
       15 questions in the order of the site's story: 12 multiple choice and 3 written (9 Dec 2026, Will picked each
       one from a longer list; five of them use the simulator). They ask what an idea means or predicts, not for a sum or a
       fact to recall. Wrong answers are near-misses a thoughtful beginner could pick (a half-truth, the right idea for
       the wrong reason, a familiar misconception), each ruled out in the reason. In each multiple-choice question the
       FIRST answer is the right one; the options are shuffled on every attempt. Each answer explains why and links to
       where the site says so. Written questions carry a model answer and a 3-mark scheme: shown to the visitor after
       "Show a model answer" (not on a starting-score run) and to Will when he marks.
       Picking: a pick can be changed until it is checked; a starting-score run has no check, so any answer can be
       changed until the results. Back and Next (or ← →) move between questions; Next only goes past an answered one.
       The score counts the multiple-choice questions only; written answers are marked by hand.
       Before and after (3 Dec 2026, Will's choice): the first try, from the homepage's "Test yourself first" or the
       intro, sets a score to beat and shows no answers, so the same questions can be taken again after exploring; the
       next try shows both scores. The score to beat is kept in sessionStorage (this tab only) and shown on the Quiz
       menu entry; "New visitor?" clears it, for user testing on one computer.
       Saved attempts (9 Dec 2026, Will's request, for user testing): each finished attempt is saved in localStorage
       (this browser only, nothing is sent anywhere) under Person 1, Person 2... with an optional first name. "New
       visitor?" starts the next person. Will reads, marks and deletes them in Settings → Quiz responses, behind a
       password. The password sits in the page's code, so it keeps testers out of the marking screen, nothing more. */
    (()=>{
      const box=document.getElementById('quizBox');
      if(!box)return;
      const $=id=>document.getElementById(id);
      const esc=text=>String(text).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'})[c]);
      const curve=d=>`<svg viewBox="0 0 120 64" aria-hidden="true"><path class="qc-axis" d="M8 58H116M8 58V4"/><path class="qc-line" d="${d}"/></svg>`;
      const QUIZ_QUESTIONS=()=>[
        {topic:'Observation',short:'The shape telescopes measured',link:'#puzzleChart',linkText:'Homepage: what telescopes found',figures:true,
          prompt:'Which of these four rotation curves matches what telescopes actually measured?',
          options:[{answer:'Rises, then stays level',svg:curve('M10 56C18 20 28 14 44 13S100 12 114 12')},{answer:'Rises, then falls away',svg:curve('M10 56C15 18 22 12 32 14S70 37 114 45')},{answer:'Keeps rising in a straight line',svg:curve('M10 56L114 8')},{answer:'Rises, levels off, then drops where the stars end',svg:curve('M10 56C18 20 28 14 44 13L86 13C97 13 105 28 114 42')}],
          why:'The speeds rise, then stay high far beyond most of the stars (Rubin, Ford & Thonnard 1980). They don’t drop where the stars thin out either: gas orbiting further out still moves just as fast, which is the whole puzzle. Rising then falling is what the visible matter alone predicts: the dashed line on the homepage.'},
        {topic:'Prediction',short:'What the dashed line shows',link:'#puzzleChart',linkText:'Homepage: expected from visible matter',
          prompt:'What does the dashed “visible matter” line in the homepage figure show?',
          options:[{answer:'The speeds the stars and gas we can see could hold up on their own'},{answer:'The speeds measured from starlight, before the gas was added'},{answer:'The extra speed the dark matter halo adds on top of the stars'},{answer:'The measured speeds, smoothed out to remove the error bars'}],
          why:'The dashed line isn’t a measurement. It’s worked out from the stars’ light and the gas radio telescopes pick up, turned into mass and then into the speed that mass could hold in orbit (Lelli, McGaugh & Schombert 2016). It has no dark matter in it, as it’s what astronomers expected before they measured. The gap between it and the measured dots is the missing mass problem.'},
        {topic:'The gap',short:'What the visible-matter switch changes',link:'#heroGalaxy',linkText:'Homepage: the spinning galaxy',
          prompt:'What changes when you switch the homepage galaxy to “Visible matter only”?',
          options:[{answer:'The outer stars slow down far more than the inner ones'},{answer:'Every star slows down by about the same amount'},{answer:'The outer stars fly off, since nothing is holding them in any more'},{answer:'The inner stars slow down most, where the dark matter would be densest'}],
          why:'Visible matter can hold the inner stars at close to their real speeds, but its pull fades further out. In NGC 3198, stars 2 kpc out would slow by about 18 km/s and the ones at the edge by about 84 km/s (SPARC, Lelli et al. 2016). Nothing flies off: the switch shows the speeds visible matter could hold, so every star still orbits, just more slowly. Dark matter would be densest in the middle, but there the stars and gas already give most of the pull.'},
        {topic:'The problem',short:'Why fast outer orbits point to missing mass',link:'#puzzleChart',linkText:'Homepage: the gap in the figure',written:true,
          prompt:'Far from a galaxy’s centre, stars and gas are still orbiting fast. Why does that suggest something is missing?',
          model:'To orbit fast at a given distance, something has to pull hard, and that pull comes from the mass inside the orbit. Most of the stars and gas we can see sit near the centre, so far out their pull should be weak and the speeds should drop, like the planets round the Sun. They don’t drop, so either there’s mass we can’t see, or gravity works differently out there.',
          scheme:['A faster orbit at a given distance needs a stronger pull, which comes from the mass inside the orbit.','Most visible matter is near the centre, so far out its pull is too weak for those speeds: they should fall, like the planets’.','So something adds pull: unseen mass (dark matter) or gravity working differently (MOND).']},
        {topic:'MOND',short:'Where MOND’s boost matters most',link:'#ideaMond',linkText:'The two ideas: what is MOND?',
          prompt:'Where in a spiral galaxy does MOND’s boost to gravity matter most?',
          options:[{answer:'In the outskirts, where the pull of the stars has faded'},{answer:'At the centre, where the stars are packed most tightly'},{answer:'Equally everywhere, since one constant a₀ covers every galaxy'},{answer:'Wherever the stars orbit fastest, at the peak of the curve'}],
          why:'MOND (Milgrom 1983) changes nothing where gravity is strong, so near the centre it agrees with Newton. The boost grows as gravity weakens below a₀ ≈ 1.2 × 10⁻¹⁰ m/s², which happens far out. Every galaxy shares the same a₀, but how much it boosts depends on how weak the pull is at each place.'},
        {topic:'Simulator',short:'What a heavier halo changes',link:'#massControl',linkText:'Simulator: the halo mass slider',
          prompt:'In the simulator, if you turn up the halo mass, which part of the curve changes the most?',
          options:[{answer:'The outer part, where the halo gives most of the pull'},{answer:'The centre, where the halo is at its densest'},{answer:'Every part, by about the same amount'},{answer:'Only the peak, since that’s where the halo pulls hardest'}],
          why:'The halo’s pull adds to the pull of the stars and gas. Near the centre the stars and gas already give most of the pull, so a heavier halo adds little there, even though the halo is densest in the middle. Far out the visible matter’s pull has faded and the halo gives most of it, so that’s where the curve lifts most (Navarro, Frenk & White 1996).'},
        {topic:'Simulator',short:'What the scale radius changes',link:'#scaleControl',linkText:'Simulator: the scale radius slider',
          prompt:'In the simulator, keep the halo mass the same and turn up the scale radius (how spread out the halo is). What happens to the curve?',
          options:[{answer:'It rises more gently and reaches its top speed further out'},{answer:'The whole curve moves up, since the halo is now bigger'},{answer:'Nothing changes, as only the halo’s mass sets the speeds'},{answer:'It climbs faster near the centre, then falls away sooner'}],
          why:'The same mass spread over a bigger region means less of it sits inside each inner orbit, so the halo’s pull builds up more slowly with distance. A halo’s own speed peaks at about 2.2 scale radii (Navarro, Frenk & White 1996), so a bigger scale radius moves that peak outwards. The halo isn’t any heavier: a “bigger” halo here is more spread out, and where it ends doesn’t change.'},
        {topic:'Simulator',short:'What a heavier bulge changes',link:'#simulator',linkText:'Simulator: Custom galaxy builder',
          prompt:'In the custom galaxy builder, if you make the bulge (the ball of stars at the centre) heavier, which part of the curve changes the most?',
          options:[{answer:'The inner part, close to the centre where the bulge sits'},{answer:'The outer part, since the bulge’s mass is inside every outer orbit'},{answer:'Every part by the same amount, since the extra mass is the same'},{answer:'None of it: a bulge is too small to change the speeds'}],
          why:'The bulge’s mass is packed into the middle, so its pull weakens with distance, like the Sun’s pull on the planets. It does sit inside every outer orbit, but by the outskirts its pull is small next to everything else, so the outer speeds barely move. Close in it can give most of the pull, so the inner curve climbs much more steeply.'},
        {topic:'Simulator',short:'Whether heavier stars can level the curve',link:'#mlStat',linkText:'Simulator: mass-to-light (M/L)',
          prompt:'If you turn up the mass-to-light ratio (how much mass each bit of starlight stands for), can that alone keep the outer curve level?',
          options:[{answer:'No: it lifts the inner curve most, and the outer curve still falls away'},{answer:'Yes: make the stars heavy enough and the outer speeds can be matched'},{answer:'No: mass-to-light only changes how bright the galaxy looks, not its pull'},{answer:'Yes, but only for galaxies with a big central bulge'}],
          why:'The mass-to-light ratio turns the stars’ light into mass, so raising it makes the stars heavier everywhere by the same factor. The stars’ own curve rises then falls, so the inner curve goes up most and the outer part still falls, just from higher up. Pushing it far enough to reach the outer speeds would make the inner curve far too fast, and needs much heavier stars than stellar models allow (about 0.6 to 1.6 times SPARC’s values; McGaugh & Schombert 2014).'},
        {topic:'Two ideas',short:'How a halo and MOND each add pull',link:'#modelBar',linkText:'Simulator: switch between the two ideas',written:true,
          prompt:'In the simulator, try the dark matter halo and then MOND. Both can keep the outer stars moving fast, so what’s actually different about how they do it?',
          model:'The halo idea adds mass: a huge cloud of dark matter reaching far beyond the stars, whose extra pull keeps the outer stars fast, with Newton’s gravity left as it is. MOND adds nothing. It changes gravity itself, making it stronger than Newton says where it’s very weak, which is out in the edges of a galaxy. So one adds unseen mass and the other changes the law.',
          scheme:['Dark matter: a halo of unseen mass, reaching far beyond the stars, adds the extra pull.','In the dark matter idea, Newton’s gravity stays the same; only the mass is different.','MOND: no extra mass; gravity itself is stronger than Newton says where it’s very weak, as in the outskirts.']},
        {topic:'Testing ideas',short:'Why MOND is easier to prove wrong',link:'#ideaMond',linkText:'The two ideas: what is MOND?',
          prompt:'MOND uses the same constant (a₀) for every galaxy, but each halo gets its own mass and size. Why does that make MOND easier to prove wrong?',
          options:[{answer:'It can’t be re-tuned for each galaxy, so one clear miss counts against it'},{answer:'Halos are measured directly, so only MOND’s constant can be wrong'},{answer:'One fixed constant makes MOND less accurate, so it’s bound to miss'},{answer:'a₀ was set using the Solar System, where MOND can be checked'}],
          why:'A halo’s mass and size are chosen to fit each galaxy, so a halo can be adjusted to match a lot of different curves. MOND gets no such freedom: once the stars and gas are known, its one constant fixes the whole curve (McGaugh, Lelli & Schombert 2016). That’s a sharp prediction, so it’s easier to test, not less accurate. Halos can’t be seen directly, and a₀ was measured from galaxies, not the Solar System.'},
        {topic:'Fair test',short:'Comparing a fit with tuned values',link:'#aicFold',linkText:'Method: how AIC picks a winner',
          prompt:'Model A fits a galaxy slightly better than model B, but A has two values tuned to that galaxy and B has none. What is the fairest conclusion?',
          options:[{answer:'A’s small edge may only come from its tuned values, so they should count against it'},{answer:'A is better: fitting the real measurements more closely is what matters'},{answer:'B is better: a model with tuned values can be bent to fit anything'},{answer:'Neither: with error bars on every point, the two can’t be compared'}],
          why:'A model with more values to tune can be bent closer to the data, so a slightly closer fit alone doesn’t show it’s the better idea. Tuning doesn’t let it fit anything, though: a wrong idea still misses, however it’s tuned. Error bars don’t stop a comparison either, as they say how big a miss counts as a real one. So A’s edge has to be big enough to be worth its two extra values.'},
        {topic:'Fair test',short:'Why the Scorecard penalises tuned values',link:'#aicFold',linkText:'Method: how AIC picks a winner',
          prompt:'Why does the Scorecard add a penalty for every value a model tunes?',
          options:[{answer:'More values to tune make any curve easier to fit, so a close fit means less'},{answer:'Each tuned value is a guess, so it adds extra error to the curve'},{answer:'Simpler models are always right, so extra values are a warning sign'},{answer:'Tuned values can’t be checked against any real measurement'}],
          why:'With more values to tune, a model can be bent closer to almost any curve, so a close fit proves less. The Scorecard uses AIC (Akaike 1974), which adds 2 points for every tuned value, so a model only wins if it fits better by more than its extra freedom explains. Tuned values aren’t guesses: they’re fitted to the measured speeds. And simpler isn’t always right: a simple model that misses still loses.'},
        {topic:'Status',short:'Whether LZ found dark matter',link:'#evOpen',linkText:'Wider evidence: still open',
          prompt:'In September 2026 the LZ experiment (a dark matter detector deep underground) saw one event it couldn’t explain, at 2.6σ. Does that mean dark matter has been found?',
          options:[{answer:'No: 2.6σ is well short of the 5σ needed, and it isn’t peer reviewed yet'},{answer:'Yes: 2.6σ means scientists can be over 99% sure it’s real'},{answer:'Yes: a detector built to find dark matter saw something new'},{answer:'No: LZ’s result showed that dark matter particles don’t exist'}],
          why:'Physicists only claim a discovery at 5σ, where a result this strong would turn up by chance about once in 3.5 million tries. A 2.6σ blip turns up by luck a few times in every thousand, so it’s a hint at most, and it isn’t peer reviewed yet (LZ Collaboration 2026). σ isn’t how sure anyone is that a signal is real, only how often luck alone would give it. And one unexplained event can’t show dark matter doesn’t exist.'},
        {topic:'Dark matter',short:'Why dark matter is thought to be a new particle',link:'#dmWhat',linkText:'The two ideas: what could dark matter be?',written:true,
          prompt:'Why do most astronomers think dark matter is a new kind of particle, instead of just gas or dead stars that are too dim to see?',
          model:'If dark matter were ordinary stuff that’s just dim, like cold gas, dead stars or black holes, it would show up in other ways. Searches for dark, star-sized objects passing in front of background stars found far too few of them. And the pattern in the cosmic microwave background only allows about a sixth of all matter to be ordinary. So most of it has to be something else, probably a new kind of particle that barely interacts with light.',
          scheme:['Dim ordinary matter would show up in other ways: searches for dark star-sized objects found far too few (Bertone & Hooper 2018).','The cosmic microwave background allows only about a sixth of all matter to be ordinary (Planck Collaboration 2020).','So most of it must be something else, probably a new particle that barely interacts with light or ordinary matter.']}
      ];
      const WRITTEN_MARKS=3; // each written answer is marked out of 3, one mark per point in its scheme
      const QUIZ_BANDS=[ // [lowest share of the multiple-choice questions right, title, message]
        [1,'Perfect orbit','Full marks. You could explain the missing mass problem to anyone.'],
        [.7,'Stable orbit','You have the core of the story. The links below go straight to anything you missed.'],
        [.4,'Wobbly orbit','A good start. The links below go straight to the parts worth another look.'],
        [0,'Drifting off','Worth another lap: read the homepage and The two ideas, then try again.']
      ];
      const RING=2*Math.PI*58,RING_BEFORE=2*Math.PI*45,BEFORE_KEY='galaxySimQuizBefore',PEOPLE_KEY='galaxySimQuizPeople',PERSON_KEY='galaxySimQuizPerson';
      const ADMIN_PASSWORD='EPQ'; // Will's choice; a soft lock only, as it sits in the page's code
      let quiz=[],index=0,picks=[],checked=[],answers=[],mode='after'; // picks: the option chosen (or text written) per question; answers: right or not, at the end
      const readBefore=()=>{try{const v=JSON.parse(sessionStorage.getItem(BEFORE_KEY));return v&&Number.isInteger(v.score)&&Number.isInteger(v.total)?v:null;}catch(e){return null;}};
      let before=readBefore(); // {score,total} from the first try, or null
      function setBefore(value){
        before=value;
        try{if(value)sessionStorage.setItem(BEFORE_KEY,JSON.stringify(value));else sessionStorage.removeItem(BEFORE_KEY);}catch(e){}
        renderBefore();
      }
      // Saved attempts: [{id, name, started, attempts:[{kind, at, score, total, choices:[{key,picked,right}], written:[{key,prompt,text,mark}]}]}]
      const readPeople=()=>{try{const v=JSON.parse(localStorage.getItem(PEOPLE_KEY));return Array.isArray(v)?v:[];}catch(e){return [];}};
      const writePeople=people=>{try{localStorage.setItem(PEOPLE_KEY,JSON.stringify(people));}catch(e){}};
      const personId=()=>{try{return Number(sessionStorage.getItem(PERSON_KEY))||0;}catch(e){return 0;}};
      const currentPerson=()=>readPeople().find(p=>p.id===personId())||null;
      function ensurePerson(){
        const found=currentPerson();
        if(found)return found.id;
        const people=readPeople(),id=people.reduce((most,p)=>Math.max(most,p.id),0)+1;
        people.push({id,name:$('quizName').value.trim().slice(0,40),started:Date.now(),attempts:[]});
        writePeople(people);
        try{sessionStorage.setItem(PERSON_KEY,String(id));}catch(e){}
        return id;
      }
      function saveAttempt(attempt){
        const people=readPeople(),person=people.find(p=>p.id===ensurePerson())||people[people.length-1];
        if(person){person.attempts.push(attempt);writePeople(people);}
      }
      // Everywhere the score to beat shows: the intro, the homepage prompt and the Quiz menu entry.
      function renderBefore(){
        const has=!!before,beat=has?`${before.score}/${before.total}`:'';
        $('quizToBeat').hidden=!has;$('quizToBeatScore').textContent=beat;
        $('quizIntroFirst').hidden=has;$('quizIntroAgain').hidden=!has;$('quizStartBefore').hidden=has;
        $('quizStart').classList.toggle('ghost',!has);
        $('quizStart').innerHTML=has?'Beat my score <span class="next-arrow" aria-hidden="true">→</span>':'Skip to the quiz with answers';
        document.querySelector('.quiz-forget').hidden=!has;
        $('quizFirstTitle').textContent=has?`Your score to beat: ${beat}`:'Test yourself first';
        $('quizFirstText').textContent=has?'Take the quiz again once you’ve explored, and see how much you’ve learned.':'15 quick questions set a score to beat. Take them again at the end to see what you’ve learned.';
        const badge=$('navBeat');badge.hidden=!has;badge.textContent=has?before.score:'';
        const person=currentPerson(); // the name box is only for someone new
        $('quizNameRow').hidden=!!person;
        $('quizWho').hidden=!person;
        if(person)$('quizWho').textContent=`Answering as Person ${person.id}${person.name?` (${person.name})`:''}`;
        placeNavInk();
      }
      const shuffle=list=>{const out=list.slice();for(let i=out.length-1;i>0;i--){const j=Math.floor(Math.random()*(i+1));[out[i],out[j]]=[out[j],out[i]];}return out;};
      function show(view){
        ['quizIntro','quizQuestion','quizResults'].forEach(id=>{const el=$(id);el.hidden=id!==view;el.classList.remove('enter');});
        void box.offsetWidth; // restart the entrance animation
        $(view).classList.add('enter');
        if(activePage==='quiz'&&box.getBoundingClientRect().top<0)box.scrollIntoView({block:'start'});
      }
      function start(kind){
        mode=kind;
        ensurePerson();renderBefore();
        quiz=QUIZ_QUESTIONS().map(q=>q.written?q:{...q,options:shuffle(q.options.map((option,i)=>({...option,right:i===0})))});
        index=0;picks=[];checked=[];answers=[];
        $('quizProgress').style.setProperty('--n',quiz.length);
        $('quizProgress').innerHTML=quiz.map(()=>'<li></li>').join('');
        show('quizQuestion');renderQuestion();
      }
      const isRight=i=>!quiz[i].written&&quiz[i].options[picks[i]]?.right===true;
      const hasAnswer=i=>quiz[i].written?!!String(picks[i]||'').trim():picks[i]!==undefined;
      // A question is done once checked (with answers) or answered (a starting score, which shows no answers).
      const isDone=i=>mode==='before'?hasAnswer(i):!!checked[i];
      function renderQuestion(){
        const q=quiz[index];
        $('quizCount').textContent=`Question ${index+1} of ${quiz.length}${q.written?' · in your own words':''}${mode==='before'?' · starting score':''}`;
        $('quizTopic').textContent=q.topic;
        $('quizPrompt').innerHTML=q.prompt;
        $('quizPrompt').style.setProperty('--i',0);
        const list=$('quizOptions');
        list.classList.toggle('figures',!!q.figures);
        if(q.written){
          list.innerHTML='<textarea class="quiz-write" id="quizWrite" rows="4" maxlength="1500" style="--i:1" aria-labelledby="quizPrompt" placeholder="Type your answer in a sentence or two. A guess is fine."></textarea>';
          $('quizWrite').value=picks[index]||'';
        }
        else list.innerHTML=q.options.map((option,i)=>`<button type="button" class="quiz-opt${option.svg?' figure':''}" data-i="${i}" style="--i:${i+1}">${option.svg||''}<span class="quiz-letter">${i+1}</span><span class="quiz-opt-text">${option.answer}</span><span class="quiz-tick" aria-hidden="true"></span></button>`).join('');
        renderState();
        if(index>0)$('quizPrompt').focus({preventScroll:true});
      }
      // Draws the current question's answer, its check (if any), the progress dots and the Back/Next buttons.
      function renderState(){
        const q=quiz[index],pick=picks[index],shown=mode==='after'&&!!checked[index];
        if(q.written)$('quizWrite').readOnly=shown;
        else [...$('quizOptions').children].forEach((button,j)=>{
          const option=q.options[j];
          button.setAttribute('aria-disabled',String(shown));
          button.setAttribute('aria-pressed',String(j===pick));
          button.classList.toggle('is-picked',!shown&&j===pick);
          button.classList.toggle('is-correct',shown&&option.right);
          button.classList.toggle('is-wrong',shown&&j===pick&&!option.right);
          button.classList.toggle('is-dim',shown&&j!==pick&&!option.right);
          button.querySelector('.quiz-tick').textContent=shown?(option.right?'✓':j===pick?'✗':''):'';
        });
        $('quizFeedback').hidden=!shown;
        if(shown){
          const right=isRight(index),answer=q.written?null:q.options.find(option=>option.right);
          $('quizFeedback').className=`quiz-feedback ${q.written?'model':right?'ok':'miss'}`;
          $('quizVerdict').innerHTML=q.written?'A model answer to compare with yours':right?'Correct':`Not quite. The answer is “${answer.answer}”.`;
          $('quizWhy').innerHTML=q.written?q.model:q.why;
          $('quizPoints').hidden=!q.written;
          $('quizPoints').innerHTML=q.written?q.scheme.map(point=>`<li>${point}</li>`).join(''):'';
          $('quizMore').href=q.link;$('quizMore').innerHTML=`${q.linkText} <span aria-hidden="true">→</span>`;
        }
        [...$('quizProgress').children].forEach((li,i)=>{
          const state=!isDone(i)?'':mode==='before'||quiz[i].written?'done':isRight(i)?'ok':'miss';
          li.className=`${state} ${i===index?'now':''}`.trim(); // an answered dot keeps its colour and glows when current
        });
        $('quizBack').hidden=index===0;
        $('quizNext').disabled=!hasAnswer(index);
        $('quizNextLabel').textContent=mode==='after'&&!checked[index]?(q.written?'Show a model answer':'Check answer'):index===quiz.length-1?'See my score':'Next question';
      }
      function choose(i){
        if(mode==='after'&&checked[index])return; // once its answer is shown, a question is settled
        picks[index]=i;
        renderState();
      }
      function check(){
        if(!hasAnswer(index)||checked[index])return;
        checked[index]=true;
        $('quizQuestion').classList.remove('enter'); // so the right answer pops and a wrong one shakes
        renderState();
        $('quizNext').focus({preventScroll:true});
      }
      // Next (button, Enter or →): check the answer first if there's one to show, then move on.
      function next(){
        if(!hasAnswer(index))return;
        if(mode==='after'&&!checked[index]){check();return;}
        if(index<quiz.length-1){index++;show('quizQuestion');renderQuestion();}
        else results();
      }
      function back(){
        if(index===0)return;
        index--;show('quizQuestion');renderQuestion();
      }
      function results(){
        answers=quiz.map((q,i)=>q.written?null:isRight(i));
        const score=answers.filter(a=>a===true).length,total=quiz.filter(q=>!q.written).length;
        const [,title,text]=QUIZ_BANDS.find(([least])=>score/total>=least);
        const first=mode==='before',compare=!first&&before;
        saveAttempt({kind:mode,at:Date.now(),score,total,
          choices:quiz.map((q,i)=>q.written?null:{key:q.short,picked:q.options[picks[i]].answer,right:answers[i]}).filter(Boolean),
          written:quiz.map((q,i)=>q.written?{key:q.short,prompt:q.prompt,text:String(picks[i]).trim(),mark:null}:null).filter(Boolean)});
        if(first)setBefore({score,total,answers:answers.slice()}); // the answers too, for the copied before → after result
        show('quizResults');
        $('quizResults').classList.toggle('perfect',score===total);
        $('quizTotal').textContent=total;
        $('quizResultEyebrow').textContent=first?'Your starting score':'Your score';
        $('quizBand').textContent=first?`Score to beat: ${score} out of ${total}`:title;
        const change=compare?score-before.score:0;
        $('quizBandText').textContent=first?'You haven’t seen any answers yet. Explore the site, then come back to the Quiz, take it again and try to beat this.':
          compare?`${change>0?`You beat your starting score by ${change}.`:change===0?'The same as your starting score.':`${-change} below your starting score.`} ${text}`:text;
        $('quizMcqNote').textContent=`This score counts the ${total} multiple-choice questions only. Your written answers are saved on this device to be marked by hand.`;
        $('quizCompare').hidden=!compare;
        if(compare)$('quizCompare').innerHTML=`<span class="was">Before exploring <b>${before.score}</b></span><span aria-hidden="true">→</span><span>Now <b>${score}</b></span><span class="quiz-delta ${change>0?'up':change<0?'down':'same'}">${change>0?'+':change<0?'−':''}${Math.abs(change)}</span>`;
        $('quizExplore').hidden=!first;$('quizRetry').hidden=first;
        resultText=first?'':copyText(score,total);
        $('quizCopy').hidden=first;$('quizCopyNote').hidden=true;$('quizCopyText').hidden=true;
        document.querySelector('.quiz-result-actions .quiz-forget-btn').hidden=first||!before;
        const ringBefore=$('quizRingBefore'); // the inner gold arc: the score to beat
        ringBefore.style.strokeDashoffset=compare?RING_BEFORE*(1-before.score/before.total):RING_BEFORE;
        $('quizReview').hidden=first;
        $('quizReview').innerHTML=first?'':quiz.map((q,i)=>q.written?
          `<li class="written"><span class="qr-mark" aria-label="Written answer">✎</span><span class="qr-topic">${q.topic}</span><span>${q.short}</span><a href="${q.link}">Revisit →</a></li>`:
          `<li class="${answers[i]?'ok':'miss'}"><span class="qr-mark" aria-label="${answers[i]?'Right':'Wrong'}">${answers[i]?'✓':'✗'}</span><span class="qr-topic">${q.topic}</span><span>${q.short}</span>${answers[i]?'<span></span>':`<a href="${q.link}">Revisit →</a>`}</li>`).join('');
        const fill=$('quizRingFill');
        fill.style.strokeDashoffset=RING;
        void fill.getBoundingClientRect();
        requestAnimationFrame(()=>{fill.style.strokeDashoffset=RING*(1-score/total);});
        if(calmMotion())$('quizScore').textContent=score;
        else{
          const t0=performance.now(),tick=now=>{const p=Math.min(1,Math.max(0,(now-t0)/1100));$('quizScore').textContent=Math.round(score*(1-(1-p)**3));if(p<1)requestAnimationFrame(tick);};
          requestAnimationFrame(tick);
        }
        $('quizBand').focus({preventScroll:true});
      }
      /* "Copy my result" (8 Dec 2026, for user testing): the scores as plain text, before → after question by question,
         so a tester can paste them into feedback. Nothing is sent anywhere. If the clipboard is blocked, the text shows
         in a box, selected, to copy by hand. */
      let resultText='';
      function copyText(score,total){
        const mark=right=>right?'✓':'✗';
        const was=before&&Array.isArray(before.answers)&&before.answers.length===quiz.length?before.answers:null;
        const lines=['Simulating the Invisible: quiz result (multiple choice only)'];
        if(before)lines.push(`Before exploring: ${before.score}/${before.total}`);
        lines.push(`${before?'After exploring':'Score'}: ${score}/${total}${before?` (${score>=before.score?'+':'−'}${Math.abs(score-before.score)})`:''}`);
        lines.push(was?'Question by question (before → after):':'Question by question:');
        quiz.forEach((q,i)=>lines.push(`${i+1}. ${q.short.replace(/<[^>]+>/g,'')}: ${q.written?'written answer, marked by hand':`${was?`${mark(was[i])} → `:''}${mark(answers[i])}`}`));
        return lines.join('\n');
      }
      async function copyOut(text,note,fallback){ // clipboard, or the text selected in a box to copy by hand
        try{
          await navigator.clipboard.writeText(text);
          note.textContent='Copied. Paste it wherever you like: nothing is sent anywhere.';fallback.hidden=true;
        }catch(e){
          fallback.value=text;fallback.hidden=false;fallback.focus();fallback.select();
          note.textContent='Your browser blocked copying, so here is the text, already selected: press Ctrl+C (⌘C on a Mac).';
        }
        note.hidden=false;
      }
      $('quizCopy').addEventListener('click',()=>copyOut(resultText,$('quizCopyNote'),$('quizCopyText')));
      $('quizStartBefore').addEventListener('click',()=>start('before'));
      $('quizStart').addEventListener('click',()=>start('after'));
      $('quizRetry').addEventListener('click',()=>start('after'));
      $('quizFirstLink').addEventListener('click',()=>{if(!before)start('before');}); // the link itself opens the Quiz page
      document.querySelectorAll('.quiz-forget-btn').forEach(button=>button.addEventListener('click',()=>{ // the next person starts afresh
        try{sessionStorage.removeItem(PERSON_KEY);}catch(e){}
        $('quizName').value='';setBefore(null);show('quizIntro');
      }));
      // Back on the Quiz page after setting a starting score: offer "Beat my score" rather than the old result.
      document.addEventListener('pagechange',e=>{if(e.detail.page==='quiz'&&mode==='before'&&!$('quizResults').hidden)show('quizIntro');});
      renderBefore();
      $('quizNext').addEventListener('click',next);
      $('quizBack').addEventListener('click',back);
      $('quizOptions').addEventListener('click',e=>{const button=e.target.closest('.quiz-opt');if(button)choose(Number(button.dataset.i));});
      $('quizOptions').addEventListener('input',e=>{if(e.target.id==='quizWrite'){picks[index]=e.target.value;renderState();}});
      document.addEventListener('keydown',e=>{ // 1–4 pick, Enter or → goes on, ← goes back (only on this page, mid-question, not while typing)
        if(activePage!=='quiz'||$('quizQuestion').hidden||$('quizAdmin').open||e.ctrlKey||e.metaKey||e.altKey||e.target.closest('input,textarea,select'))return;
        const pick='1234'.indexOf(e.key),options=quiz[index].options;
        if(e.key.length===1&&options&&pick>=0&&pick<options.length){e.preventDefault();choose(pick);}
        else if(e.key==='ArrowRight'||(e.key==='Enter'&&!e.target.closest('button,a'))){e.preventDefault();next();}
        else if(e.key==='ArrowLeft'){e.preventDefault();back();}
      });

      /* Quiz responses (Settings, behind the password): every saved person and attempt, the written answers with their
         mark scheme and model answer, a 0–3 mark for each, Delete per person, and Copy all as text for the report. */
      const admin=$('quizAdmin'),adminList=$('qaList');
      const when=at=>new Date(at).toLocaleString('en-GB',{day:'numeric',month:'short',hour:'2-digit',minute:'2-digit'});
      const schemeOf=key=>QUIZ_QUESTIONS().find(q=>q.short===key)||null;
      const attemptName=(people,a,i)=>{const n=people.slice(0,i+1).filter(b=>b.kind===a.kind).length;return `${a.kind==='before'?'Before exploring':'After exploring'}${n>1?` (try ${n})`:''}`;};
      const writtenTotal=a=>{const marked=a.written.filter(w=>Number.isInteger(w.mark));return {got:marked.reduce((sum,w)=>sum+w.mark,0),out:a.written.length*WRITTEN_MARKS,left:a.written.length-marked.length};};
      function renderAdmin(){
        const people=readPeople().sort((a,b)=>a.id-b.id);
        adminList.innerHTML=people.length?people.map(p=>`<section class="qa-person">
          <div class="qa-person-head"><h3>Person ${p.id}${p.name?` <span>· ${esc(p.name)}</span>`:''}</h3><small>Started ${when(p.started)}</small><button type="button" class="qa-delete" data-person="${p.id}">Delete</button></div>
          ${p.attempts.length?p.attempts.map((a,i)=>{const w=writtenTotal(a);return `<div class="qa-attempt">
            <h4>${attemptName(p.attempts,a,i)} <small>${when(a.at)}</small></h4>
            <p class="qa-sum">Multiple choice <b>${a.score}/${a.total}</b> · Written <b>${w.got}/${w.out}</b>${w.left?` <em>(${w.left} to mark)</em>`:''}</p>
            <details class="qa-choices"><summary>Multiple-choice answers</summary><ol>${a.choices.map(c=>`<li class="${c.right?'ok':'miss'}"><span>${c.right?'✓':'✗'}</span> ${esc(c.key)}: <i>${esc(c.picked)}</i></li>`).join('')}</ol></details>
            ${a.written.map((w,j)=>{const q=schemeOf(w.key);return `<div class="qa-written">
              <p class="qa-q">${esc(w.prompt)}</p>
              <blockquote>${w.text?esc(w.text):'<i>(left blank)</i>'}</blockquote>
              ${q?`<details><summary>Mark scheme and model answer</summary><ol>${q.scheme.map(point=>`<li>${point}</li>`).join('')}</ol><p><b>Model answer:</b> ${q.model}</p></details>`:''}
              <div class="qa-marks" role="group" aria-label="Mark out of ${WRITTEN_MARKS}"><span>Mark</span>${Array.from({length:WRITTEN_MARKS+1},(_,m)=>`<button type="button" data-person="${p.id}" data-attempt="${i}" data-written="${j}" data-mark="${m}" aria-pressed="${w.mark===m}">${m}</button>`).join('')}</div>
            </div>`;}).join('')}
          </div>`;}).join(''):'<p class="qa-empty">No finished attempts yet.</p>'}
        </section>`).join(''):'<p class="qa-empty">No responses saved in this browser yet.</p>';
      }
      function adminText(){
        const lines=['Simulating the Invisible: quiz responses',`Copied ${when(Date.now())}`];
        readPeople().sort((a,b)=>a.id-b.id).forEach(p=>{
          lines.push('',`Person ${p.id}${p.name?` (${p.name})`:''}`);
          p.attempts.forEach((a,i)=>{
            const w=writtenTotal(a);
            lines.push(`  ${attemptName(p.attempts,a,i)}, ${when(a.at)}: multiple choice ${a.score}/${a.total}, written ${w.got}/${w.out}${w.left?` (${w.left} unmarked)`:''}`);
            a.choices.forEach(c=>lines.push(`    ${c.right?'✓':'✗'} ${c.key}: ${c.picked}`));
            a.written.forEach(x=>lines.push(`    ✎ ${x.key} [${Number.isInteger(x.mark)?`${x.mark}/${WRITTEN_MARKS}`:'unmarked'}]: ${x.text||'(left blank)'}`));
          });
        });
        return lines.join('\n');
      }
      adminList.addEventListener('click',e=>{
        const del=e.target.closest('.qa-delete'),mark=e.target.closest('.qa-marks button');
        if(del){
          const id=Number(del.dataset.person);
          if(!confirm(`Delete Person ${id} and all their answers? This can’t be undone.`))return;
          writePeople(readPeople().filter(p=>p.id!==id));
          if(personId()===id){try{sessionStorage.removeItem(PERSON_KEY);}catch(err){}renderBefore();}
          renderAdmin();
        }else if(mark){
          const people=readPeople(),person=people.find(p=>p.id===Number(mark.dataset.person));
          const answer=person?.attempts[Number(mark.dataset.attempt)]?.written[Number(mark.dataset.written)];
          if(!answer)return;
          answer.mark=Number(mark.dataset.mark);writePeople(people);
          const scroll=admin.scrollTop;renderAdmin();admin.scrollTop=scroll;
        }
      });
      $('qaCopy').addEventListener('click',()=>copyOut(adminText(),$('qaCopyNote'),$('qaCopyText')));
      $('qaClose').addEventListener('click',()=>admin.close());
      $('adminShow').addEventListener('click',()=>{$('adminForm').hidden=false;$('adminPass').focus();});
      $('adminForm').addEventListener('submit',e=>{
        e.preventDefault();
        const ok=$('adminPass').value.trim()===ADMIN_PASSWORD;
        $('adminMsg').hidden=ok;
        if(!ok)return;
        $('adminPass').value='';$('adminForm').hidden=true;
        $('settingsBtn').click(); // close Settings
        $('qaCopyNote').hidden=true;$('qaCopyText').hidden=true;
        renderAdmin();admin.showModal();
      });
    })();

    /* ---------- Tappable terms ----------
       A .term-btn shows the plain definition after it (.term-def) and keeps it inside the screen. */
    (()=>{
      const EDGE_PX=12;
      let open=null;
      function close(){if(!open)return;open.setAttribute('aria-expanded','false');open.nextElementSibling.hidden=true;open=null;}
      function show(button){
        close();
        const def=button.nextElementSibling;
        def.style.setProperty('--term-left','0px');def.hidden=false;
        button.setAttribute('aria-expanded','true');open=button;
        const box=def.getBoundingClientRect();
        const width=document.documentElement.clientWidth; // without the scrollbar
        const shift=box.right>width-EDGE_PX?width-EDGE_PX-box.right:box.left<EDGE_PX?EDGE_PX-box.left:0;
        def.style.setProperty('--term-left',`${Math.round(shift)}px`);
      }
      document.addEventListener('click',e=>{
        const button=e.target.closest('.term-btn');
        if(button){button===open?close():show(button);return;}
        if(open&&!e.target.closest('.term-def'))close();
      });
      document.addEventListener('keydown',e=>{if(e.key==='Escape'&&open){const button=open;close();button.focus();}});
      document.addEventListener('pagechange',close);
    })();

    /* ---------- Scroll reveal (visual only) ----------
       Cards and sections on the reading pages rise into view as they scroll in, a few at a time. The simulator page is
       left alone so the tour's highlights always find its controls in place. The homepage figure draws itself and its
       numbers count up when they arrive. With reduced motion or lite visuals everything simply shows. */
    const REVEAL_SELECTOR=['.page:not([data-page="simulator"]) .section-head','.puzzle-steps > li','.puzzle-fig','.puzzle-cta',
      '.learn > article:not(.evidence)','.evidence-card','.score-chart','.all-sparc','.score-notes > li',
      '.method-flow > li','.method-step:not(.ms-limits)','.limits-grid > li','.refs','.method-data','.page:not([data-page="simulator"]) .page-next'].join(',');
    const REVEAL_CLEAR_MS=1700;
    let revealObserver=null;
    function arrive(el){
      revealObserver?.unobserve(el);
      el.classList.add('in');
      if(el.matches('.puzzle-fig')&&!PUZZLE_FIG_BESIDE.matches)stagePuzzleFigure(PUZZLE_STAGES.length);
      if(el.matches('.score-chart'))setTimeout(()=>el.classList.add('sc-shown'),350); // the model dots slide in once the chart has faded in
      el.querySelectorAll('[data-count-to]').forEach(countUp);
      setTimeout(()=>el.classList.remove('reveal','in'),REVEAL_CLEAR_MS);
    }
    function revealInView(page){ // before a page-change snapshot: whatever is already on screen arrives at once
      document.querySelectorAll(`.page[data-page="${page}"] .reveal:not(.in)`).forEach(el=>{
        if(el.getBoundingClientRect().top>=innerHeight)return;
        el.classList.remove('reveal');arrive(el);
      });
    }
    /* The homepage figure builds up with the story (visual only). Beside the steps (wide screens) its prediction line
       draws once the Prediction step is being read and the measured points and gap once the Observation step is;
       under the steps (900 px or narrower) both play in turn when it scrolls in. Stages never come closer together
       than PUZZLE_STAGE_GAP_MS, so a fast scroll still shows the prediction before the measurements. */
    const PUZZLE_STAGES=['s-pred','s-obs','s-ideas'],PUZZLE_STAGE_GAP_MS=800,PUZZLE_READ_LINE=.65;
    const PUZZLE_FIG_BESIDE=matchMedia('(min-width:901px)');
    let puzzleStageWanted=0,puzzleStageShown=0,puzzleStageTimer=0;
    function stagePuzzleFigure(stage){
      puzzleStageWanted=Math.max(puzzleStageWanted,stage);
      if(puzzleStageTimer)return;
      (function next(){
        puzzleStageTimer=0;
        if(puzzleStageShown>=puzzleStageWanted)return;
        document.querySelector('.puzzle-fig').classList.add(PUZZLE_STAGES[puzzleStageShown++]);
        puzzleStageTimer=setTimeout(next,PUZZLE_STAGE_GAP_MS);
      })();
    }
    function watchPuzzleSteps(){ // stage = how many of the Prediction and Observation steps have passed the reading line
      const steps=[...document.querySelectorAll('.puzzle-steps > li')],home=document.querySelector('.page[data-page="puzzle"]');
      const check=()=>{
        if(!PUZZLE_FIG_BESIDE.matches||!home.classList.contains('active'))return;
        const read=steps.filter(li=>li.getBoundingClientRect().top<innerHeight*PUZZLE_READ_LINE).length;
        steps.forEach((li,i)=>{li.classList.toggle('is-current',i===Math.max(read,1)-1);li.classList.toggle('is-read',i<read-1);});
        home.querySelector('.puzzle').classList.add('tracking');
        stagePuzzleFigure(Math.max(0,Math.min(PUZZLE_STAGES.length,read-1)));
      };
      const watcher=new IntersectionObserver(check,{rootMargin:`0px 0px -${Math.round((1-PUZZLE_READ_LINE)*100)}% 0px`});
      steps.concat(document.querySelector('.puzzle-cta')).forEach(el=>watcher.observe(el));
    }
    (function setupReveal(){
      if(calmMotion()||!('IntersectionObserver' in window)){document.querySelector('.puzzle-fig').classList.add(...PUZZLE_STAGES);document.getElementById('scoreChart').classList.add('sc-shown');return;}
      watchPuzzleSteps();
      revealObserver=new IntersectionObserver(entries=>entries.forEach(entry=>{if(entry.isIntersecting)arrive(entry.target);}),{rootMargin:'0px 0px -8% 0px',threshold:.06});
      document.querySelectorAll(REVEAL_SELECTOR).forEach(el=>{
        const siblings=[...el.parentElement.children].filter(child=>child.matches(REVEAL_SELECTOR));
        el.style.setProperty('--i',Math.min(siblings.indexOf(el),6));
        el.classList.add('reveal');revealObserver.observe(el);
      });
      // At the very end of a page the last items (its Next button) sit below the reveal line and can never scroll past
      // it, so once the page can scroll no further, whatever is on screen arrives.
      const revealAtPageEnd=()=>{
        if(innerHeight+scrollY<document.documentElement.scrollHeight-4)return;
        document.querySelectorAll('.page.active .reveal:not(.in)').forEach(el=>{if(el.getBoundingClientRect().top<innerHeight)arrive(el);});
      };
      addEventListener('scroll',revealAtPageEnd,{passive:true});
      document.addEventListener('pagechange',()=>requestAnimationFrame(revealAtPageEnd));
      requestAnimationFrame(revealAtPageEnd);
    })();
    // A soft light follows the pointer across cards (visual only).
    document.querySelectorAll('.evidence-card,.answer,.limits-grid > li,.score-notes > li,.method-flow button,.source-card,.learn > article,.method-step,.abstract > div').forEach(card=>card.classList.add('glow'));
    document.addEventListener('pointermove',e=>{
      const card=e.target.closest?e.target.closest('.glow'):null;
      if(!card)return;
      const box=card.getBoundingClientRect();
      card.style.setProperty('--mx',`${e.clientX-box.left}px`);card.style.setProperty('--my',`${e.clientY-box.top}px`);
    },{passive:true});

    const timeSlider=document.getElementById('timeSlider');
    function setPlaying(isPlaying){
        playing=isPlaying;
        const b=document.getElementById('playPauseBtn');
        if(b){
            b.setAttribute('aria-pressed',String(playing));
            b.setAttribute('aria-label',playing?'Pause simulation':'Play simulation');
            b.querySelector('.play-icon').textContent=playing?'❚❚':'▶';
            b.querySelector('.play-text').textContent=playing?'Pause':'Play';
        }
        const fb=document.getElementById('fsPlay');
        fb.textContent=playing?'❚❚':'▶';fb.setAttribute('aria-pressed',String(playing));fb.setAttribute('aria-label',playing?'Pause simulation':'Play simulation');
    }
    document.getElementById('playPauseBtn').addEventListener('click',()=>togglePlayback());
    // Fullscreen hides the timeline, so the corner panel has its own Play button and clock.
    document.getElementById('fsPlay').addEventListener('click',()=>togglePlayback());

    function togglePlayback(){
        if(playing){
            setPlaying(false);
        }else{
            if(simTime>=SIM_TOTAL_TIME_MYR){
                simTime=0.0;
                updateStarTransforms(simTime);
                updateEscapeCounter(simTime);
                syncTimelineUI(simTime);
            }
            setPlaying(true);
        }
        requestRender();
    }
    // After a mouse/touch click, drop focus from the button so Space / arrow keys act globally instead of re-activating it.
    document.addEventListener('click',e=>{
        if(e.detail===0)return;
        const btn=e.target instanceof Element?e.target.closest('button'):null;
        if(btn&&!btn.disabled)setTimeout(()=>{if(document.activeElement===btn)btn.blur();},0);
    });
    // Same for sliders and toggle switches once the mouse/finger lets go, so the arrow keys go back to the tour
    // (or the fullscreen time step) instead of nudging the last slider touched. Keyboard focus via Tab is untouched.
    document.addEventListener('pointerup',()=>setTimeout(()=>{
        const a=document.activeElement;
        if(a&&a.matches&&a.matches('input[type=range],input[type=checkbox],input[type=radio]'))a.blur();
    },0));
    window.addEventListener('keydown',e=>{
        if(e.code==='Escape'&&orbitPlot.classList.contains('fullscreen-active')){setCssFullscreen(false);return;}
        // Space plays/pauses even when a 3D-view button or the tour card has focus (e.g. just after pressing Next or
        // Orbits), so the tour's 'press Space' works; elsewhere it keeps its normal job of pressing the focused button.
        const t=e.target&&e.target.closest?e.target:null;
        const busy=t&&(t.closest('input:not([type=range]),select,textarea,dialog,[contenteditable="true"]')||(t.closest('button,a,summary')&&!t.closest('#orbitPlot,#tutorialCard')));
        if(e.code==='Space'&&!busy&&!document.getElementById('fsPlay').inert){
            e.preventDefault();
            if(!e.repeat)togglePlayback();
        }
    });

    function syncTimelineUI(timeMyr){
        const val=Math.round(Math.max(0,Math.min(SIM_TOTAL_TIME_MYR,timeMyr)));
        timeSlider.value=val;
        document.getElementById('timeValue').textContent=`${val} Myr / 1000 Myr`;
        document.getElementById('fsTimeValue').textContent=`${val} / 1000 Myr`;
    }

    function onSliderInput(val){
        simTime=Math.max(0,Math.min(SIM_TOTAL_TIME_MYR,Number(val)));
        updateStarTransforms(simTime);
        updateEscapeCounter(simTime);
        syncTimelineUI(simTime);
        requestRender();
    }
    timeSlider.addEventListener('input',()=>onSliderInput(timeSlider.value));
    updateStarTransforms(0);updateEscapeCounter(0);syncTimelineUI(0);

    /* ---------- Star marks (tutorial aid) ----------
       Rings that follow chosen test stars across the 3D view with a live label, so the tour can point out things
       that are easy to miss: an inner star lapping an outer one, a star bobbing through the disk, the first star to
       leave. They only read the trajectories already computed; they never change the simulation. */
    const KPC_PER_MYR_TO_KMS=977.8;
    const starMarkEls=[0,1,2].map(()=>{
      const el=document.createElement('div');el.className='star-mark';el.hidden=true;
      el.append(document.createElement('span'));orbitPlot.append(el);return el;
    });
    let starMarks=[];
    const markVec=new THREE.Vector3();
    function starPositionAt(idx,timeMyr){
      const t=activeTrajectories[idx],f=Math.max(0,Math.min(frameCount-1,timeMyr/SIM_DT_MYR)),f0=Math.floor(f),f1=Math.min(f0+1,frameCount-1),a=f-f0;
      return [0,1,2].map(c=>t[f0*3+c]+(t[f1*3+c]-t[f0*3+c])*a);
    }
    function starSpeedAt(idx,timeMyr){
      const t=activeTrajectories[idx],f=Math.min(frameCount-2,Math.floor(Math.max(0,timeMyr)/SIM_DT_MYR));
      return Math.hypot(t[f*3+3]-t[f*3],t[f*3+4]-t[f*3+1],t[f*3+5]-t[f*3+2])/SIM_DT_MYR*KPC_PER_MYR_TO_KMS;
    }
    // Laps round the centre between fromMyr and timeMyr.
    function lapsAt(idx,timeMyr,fromMyr=0){
      const t=activeTrajectories[idx],last=Math.min(frameCount-1,Math.floor(Math.max(0,timeMyr)/SIM_DT_MYR));
      let angle=0;
      for(let f=Math.floor(Math.max(0,fromMyr)/SIM_DT_MYR)+1;f<=last;f++){
        let d=Math.atan2(t[f*3+1],t[f*3])-Math.atan2(t[f*3-2],t[f*3-3]);
        if(d>Math.PI)d-=2*Math.PI;else if(d<-Math.PI)d+=2*Math.PI;
        angle+=d;
      }
      return Math.abs(angle)/(2*Math.PI);
    }
    // Stars are numbered by radius, so bulge and disk stars are mixed in the list: filter by kind.
    function diskStarNear(radius,tilted){
      let best=-1,score=Infinity;
      for(let k=0;k<starCount;k++){
        if(particles[k].kind!=='disk')continue;
        const p=particles[k].position,R=Math.hypot(p[0],p[1]),off=Math.abs(R-radius)/radius;
        const s=tilted?(off<0.25?-Math.abs(p[2]):Infinity):off+Math.abs(p[2]);
        if(s<score){score=s;best=k;}
      }
      return best;
    }
    function firstEscaper(){
      let best=-1,time=Infinity;
      for(let k=0;k<starCount;k++)if(escapeTimeByStar[k]<time){time=escapeTimeByStar[k];best=k;}
      return best;
    }
    function bulgeStar(){
      if(!bulgeStarCount)return -1;
      let best=0,score=Infinity;
      for(let k=0;k<starCount;k++){if(particles[k].kind!=='bulge')continue;const s=Math.abs(particles[k].radius-1.5*currentAnatomy.bulgeRadius);if(s<score){score=s;best=k;}}
      return best;
    }
    // The race card counts laps from the moment the race starts (raceStartMyr), not from 0 Myr, so the counts never
    // give the answer away before the viewer has predicted it. Display only: it reads the computed orbits.
    let raceStartMyr=0;
    const lapText=(name,idx)=>`${name} · ${lapsAt(idx,simTime,raceStartMyr).toFixed(1)} laps · ${starSpeedAt(idx,simTime).toFixed(0)} km/s`;
    const STAR_MARKS={
      race:[
        {pick:()=>diskStarNear(0.1*currentAnatomy.rMax,false),label:idx=>lapText('Inner star',idx)},
        {pick:()=>diskStarNear(0.4*currentAnatomy.rMax,false),warm:true,label:idx=>lapText('Outer star',idx)}
      ],
      tilt:[{pick:()=>diskStarNear(0.4*currentAnatomy.rMax,true),label:idx=>{const h=heightText(starPositionAt(idx,simTime)[2]);return h[0].toUpperCase()+h.slice(1);}}],
      escaper:[{pick:firstEscaper,warm:true,label:idx=>{
        const out=escapeTimeByStar[idx];
        return simTime<out?`First to leave · ${Math.round(out)} Myr`:`Ejected · ${Math.hypot(...starPositionAt(idx,simTime)).toFixed(0)} kpc out`;
      }}],
      bulge:[{pick:bulgeStar,warm:true,label:()=>'Bulge star'}]
    };
    // Star tracker (main view): the viewer types a star number; it gets its own ring alongside any tutorial marks.
    let trackedStar=-1;
    const trackInputs=['trackInput','fsTrack'].map(id=>document.getElementById(id));
    // Seen edge-on (within EDGE_ON_RAD of the disk plane), the tracked star's height above or below the disk, its bob,
    // replaces its distance from the centre: from the side the bob is what the eye sees and distance is hard to judge.
    const EDGE_ON_RAD=0.2;
    const edgeOn=phi=>Math.abs(phi-Math.PI/2)<EDGE_ON_RAD;
    const heightText=z=>`height ${z>=0?'+':'−'}${Math.abs(z).toFixed(2)} kpc`;
    const trackMark={track:true,pick:()=>trackedStar<starCount?trackedStar:-1,label:idx=>{
      const pos=starPositionAt(idx,simTime);
      const where=edgeOn(controls.view.phi)?heightText(pos[2]):`${Math.hypot(...pos).toFixed(1)} kpc`;
      return `Star ${idx+1} · ${lapsAt(idx,simTime).toFixed(1)} laps · ${starSpeedAt(idx,simTime).toFixed(0)} km/s · ${where}`;
    }};
    function syncTrackLimits(){
      trackInputs.forEach(el=>el.max=starCount);
      document.getElementById('trackMax').textContent=`1–${starCount}`;document.getElementById('trackLast').textContent=starCount;
    }
    trackInputs.forEach(el=>el.addEventListener('input',()=>{
      const n=parseInt(el.value,10);
      trackedStar=n>=1&&n<=starCount?n-1:-1;
      trackInputs.forEach(o=>{if(o!==el)o.value=el.value;});
      requestRender();
    }));
    trackInputs.forEach(el=>el.addEventListener('focus',syncTrackLimits));
    syncTrackLimits();
    // A new galaxy (another preset, or the sandbox) has different stars, so star N is no longer the one being followed.
    document.addEventListener('galaxychange',()=>{trackedStar=-1;trackInputs.forEach(el=>{el.value='';});requestRender();});
    function setStarMarks(names){
      starMarks=(names||[]).flatMap(name=>STAR_MARKS[name]);
      requestRender();
    }
    const STAR_LABEL_CHAR_PX=6.6,STAR_LABEL_PAD_PX=34; // rough label width per character, plus the ring and padding
    function updateStarMarks(){
      // Read the view size once: reading it between style writes would force a fresh page layout for every mark.
      const viewW=orbitPlot.clientWidth,viewH=orbitPlot.clientHeight;
      starMarkEls.forEach((el,i)=>{
        const marks=trackedStar>=0?[...starMarks.slice(0,2),trackMark]:starMarks;
        const mark=marks[i],idx=mark?mark.pick():-1;
        if(idx<0){el.hidden=true;return;}
        markVec.set(...starPositionAt(idx,simTime)).project(camera);
        if(markVec.z>1){el.hidden=true;return;}
        // A star that has left the screen stays marked at the edge, on the side it went.
        const edge=Math.max(Math.abs(markVec.x),Math.abs(markVec.y))>0.92;
        if(edge){const f=0.92/Math.max(Math.abs(markVec.x),Math.abs(markVec.y));markVec.x*=f;markVec.y*=f;}
        el.classList.toggle('edge',edge);
        // Keep the label on screen near the right edge: flip it to the left when its estimated width (from its length,
        // so nothing is measured mid-frame) would run past the edge, which on a phone happens well short of it.
        const text=mark.label(idx),px=(markVec.x+1)/2*viewW;
        el.classList.toggle('flip',markVec.x>0.4||px+text.length*STAR_LABEL_CHAR_PX+STAR_LABEL_PAD_PX>viewW);
        el.hidden=false;
        el.style.transform=`translate(${px.toFixed(1)}px,${((1-markVec.y)/2*viewH).toFixed(1)}px)`;
        el.classList.toggle('warm',!!mark.warm);el.classList.toggle('track',!!mark.track);
        if(el.firstChild.textContent!==text)el.firstChild.textContent=text;
      });
      tutorialWatchTick();
    }

    /* ---------- Guided tours ----------
       Two tours share one card: 'main' (the rotation-curve puzzle, the halo, MOND and the 3D view) and 'sandbox'
       (building a custom galaxy). Steps are looked up by id, never by position, so they can be added or reordered.
       The main ring sits on target; also lists other controls the card names, which get dashed rings.
       A step can need NFW mode (nfw), a halo mass above zero (halo) or one galaxy source (mode). When the page is
       not in that state, the card says how to get there and the pointer moves to the control that does it.
       The tours never change the simulator's settings themselves. While a card is open, every control it does not name
       is locked (see tutorialAllowed). A guided tour from the puzzle page runs the main tour, then the sandbox tour. */
    // Leave (~0.45 s) plus the staggered enter animation (~0.85 s): the card's scrollbar stays hidden for this long.
    const TUTORIAL_SWITCH_MS=1350;let tutorialScrollTimer=0;
    const TUTORIAL_REVEAL_MIN_MS=300,TUTORIAL_REVEAL_MAX_MS=1300; // new card's highlights: after its text starts, once the page stops gliding
    const TUTORIAL_RING_MIN_RADIUS_PX=8;  // softest corner any highlight ring gets
    const TUTORIAL_BESIDE_PX=16;          // an opened box this close to its control is drawn inside the control's ring
    const TUTORIAL_RING_FADE_MS=2650;     // a done part's green ring holds, then fades (matches tutorial-ring-done)
    const TUTORIAL_HANDOVER_MS=700;       // the next part's ring cross-fades into the main ring (matches tutorial-handover)
    const TUTORIAL_NEAR_PX=160;           // a ringed thing this close above the control is scrolled into view with it
    const TOUR_RACE_MYR=400; // how long the 'Which star laps more?' race runs
    const TOUR_A0_LOW_DEX=0.1; // 'MOND's one dial' wants a0 within this of the slider's left end (0.1 × 10⁻¹⁰ m/s²)
    const TOUR_HALO_BACK_FRACTION=0.9; // 'Put the halo back' wants at least this share of the fitted halo mass
    const TOUR_BOB_WATCH_MYR=200; // 'Turn it on its side' ticks only after this much playing, so its result has been seen
    // A predict-first card's done message: 'You called it: …' after the right answer, otherwise the same explanation.
    const tutorialCalled=(answer,text)=>tutorialFlags.prediction===answer?'You called it: '+text:text.charAt(0).toUpperCase()+text.slice(1);
    const TOURS={
      main:{label:'Simulator tutorial',steps:[
        {id:'puzzle',mode:'preset',target:'curvePlot',gesture:'scan',tag:'Move along the right half',title:'Spot the gap',
         checks:{scanNear:()=>tutorialFlags.scan0,scanMid:()=>tutorialFlags.scan1,scanFar:()=>tutorialFlags.scan2},
         doneText:'Spotted: all the way out, the measured speeds stay well above the visible-matter prediction. Press Next to test an explanation.',
         text:'Each white point is a measured orbital speed, with its error bar. The cyan dashed line is the speed Newtonian gravity predicts from the visible matter alone (the stars and gas).',
         action:'Move your mouse (or slide your finger) slowly across the right half of the graph, from the middle to the far edge, reading the speeds. Do the white points stay above the cyan line?'},
        {id:'removeHalo',nfw:true,target:'massSlider',cardSlider:{massSlider:'curvePlot'},gesture:'zero',allow:['visibleMatterOnly'],watch:['curvePlot:Watch the orange line'],title:'Take the dark matter away',
         predict:{question:'Predict first: with no dark matter at all, what will the orange line do on the right of the graph?',options:['Drop to the cyan line','Stay at the white points','Rise even higher'],answer:0},
         doneText:()=>tutorialCalled(0,'with no halo, the model is the visible matter alone, so the orange line drops onto the cyan line, far below the measured speeds.'),
         text:'That gap is the missing mass problem. The orange line is one proposed solution: the visible matter plus a halo of dark matter.',
         action:'Drag Halo mass (blue box) all the way to the left, to 0.'},
        {id:'addHalo',nfw:true,mode:'preset',target:'massSlider',cardSlider:{massSlider:'curvePlot'},gesture:'increase',watch:['curvePlot:Watch the orange line'],title:'Add the halo back',
         checks:{massSlider:()=>Number(massSlider.value)>0&&tutorialOuterReached()},doneText:'Gap closed: with enough dark matter, the model reaches the measured speeds.',
         text:'In the dark matter idea, a halo is a vast, roughly spherical cloud of unseen matter around the galaxy. Its extra gravity raises the orbital speeds, most noticeably far out, where the visible matter thins.',
         action:'Drag Halo mass to the right until the orange line climbs up to the white points on the right of the graph.'},
        {id:'haloShape',nfw:true,target:'scaleSlider',cardSlider:{scaleSlider:'curvePlot'},gesture:'adjust',tag:'Drag both ways',watch:['curvePlot:Watch the left of the orange line'],title:'Pack the halo in or spread it out',
         text:'The scale radius, rₛ, sets how centrally concentrated the halo is, while its mass, M₂₀₀, stays fixed. A compact halo pulls hardest near the centre.',
         action:'1. Drag Scale radius left: the inner (left) part of the orange line rises. 2. Drag it right: that part falls.'},
        {id:'haloNumbers',nfw:true,halo:true,cardRight:true,scrollPad:130,target:'haloRadiusCard',gesture:'click',tag:'1 · Open',also:['haloScaleCard:2 · Open','haloConcentrationCard:3 · Open'],title:'Read the halo’s numbers',
         checks:{haloRadiusCard:()=>tutorialFlags.haloRadiusCard,haloScaleCard:()=>tutorialFlags.haloScaleCard,haloConcentrationCard:()=>tutorialFlags.haloConcentrationCard},doneText:'All three read: each value updates as you move the halo sliders.',
         text:'These cards describe your halo. r₂₀₀ is its conventional outer edge, and the concentration, c = r₂₀₀ ÷ rₛ, measures how centrally packed it is.',
         action:'1. Hover over (or tap) Halo radius. 2. Then Scale radius. 3. Then Concentration.'},
        {id:'fit',nfw:true,mode:'preset',target:'massSlider',cardSlider:{massSlider:'curvePlot',scaleSlider:'curvePlot'},gesture:'adjust',tag:'1 · Drag',also:['scaleSlider:2 · Drag'],watch:['chiBadge:χ² (lower is better)'],title:'Score your fit',
         checks:{massSlider:()=>Number(massSlider.value)!==tutorialStart.mass&&shownRedChi>=tutorialChiGoal(),scaleSlider:()=>Number(scaleSlider.value)!==tutorialStart.scale,
           chiGoal:()=>tutorialLatched.massSlider&&tutorialLatched.scaleSlider&&shownRedChi<tutorialChiGoal()},doneText:'Fitted by hand: your halo now reproduces the measured speeds closely.',
         text:'χ² (yellow box) scores the fit. It adds up the squared gaps between the orange line and the white points, each measured in error bars. The badge shows χ²ᵣ, which is roughly that total per point, and about 1 is as close as the error bars allow.',
         action:'1. Drag Halo mass until the yellow box no longer reads Close fit. 2. Drag Scale radius and watch χ² respond. 3. Fine-tune both until it reads Close fit again.'},
        {id:'mond',target:'modelBar',gesture:'switch',tag:'Choose MOND',watch:['chiBadge:Compare χ²'],keepWatch:true,title:'Test a rival idea',
         text:'MOND (Modified Newtonian Dynamics) has no dark matter at all. It changes the law of gravity instead, with a boost that’s small where gravity is strong and grows as gravity weakens. Deeper gold on the graph means a bigger boost.',
         action:'Click the MOND card (blue box), then compare χ² in the yellow box with the halo’s.'},
        {id:'mondZone3d',mond:true,viewPanel:true,cardRight:true,given:['toggleMondZone'],target:'toggleMondZone',gesture:'click',tag:'Switch on',title:'See where MOND acts',
         checks:{toggleMondZone:()=>mondMode&&mondZoneShown},doneText:'Faint gold means a small boost; deep gold means MOND supplies most of the pull there.',
         text:'This puts the graph’s gold onto the galaxy itself. It’s faint near the centre, where gravity is strong and MOND changes little, and deeper further out, always in proportion to the boost.',
         action:'Switch on Where MOND acts in the View panel.'},
        {id:'mondA0',mond:true,target:'mondA0Slider',cardSlider:{mondA0Slider:'curvePlot'},gesture:'decrease',tag:'1 · Drag left',also:['a0Measured:2 · Measured value'],watch:['curvePlot:Watch the orange line'],title:'MOND’s one dial',
         predict:{question:'Predict first: if a₀ were ten times smaller, what would the orange line do on the right of the graph?',options:['Sink towards the cyan line','Rise higher','Stay the same'],answer:0},
         checks:{mondA0Slider:()=>!!tutorialFlags.a0Low,a0Measured:()=>!!tutorialFlags.a0Low&&a0Manual===null},
         text:'MOND has a single constant, a₀, the strength of gravity below which its boost grows large. It’s measured from real galaxies, and MOND says every galaxy shares the same value.',
         action:'1. Drag a₀ all the way to the left. 2. Press Measured value to put it back.',
         doneText:()=>tutorialCalled(0,'with a smaller a₀, gravity must be weaker before MOND boosts it, so the boost shrinks and the orange line sinks towards the cyan line. The measured a₀ comes from 153 SPARC galaxies (McGaugh, Lelli & Schombert 2016).')},
        {id:'bestFit',mond:true,mode:'preset',target:'bestFitWrap',gesture:'click',tag:'Turn on',watch:['chiBadge:Watch χ²','mlStat:M/L','tiltStat:Tilt'],keepWatch:true,title:'Give both their best shot',
         text:'Three inputs are uncertain for every galaxy: the stars’ mass-to-light ratio (their mass per unit of light), the distance and the tilt. This switch lets each model move them, but every step away from the usual value costs points, and none can go past 3 times its published uncertainty.',
         action:'Turn on Best realistic fits (blue box). Watch χ², M/L and tilt change.'},
        // Watching the simulation: these steps run inside fullscreen (fs), where the tour card follows.
        {id:'fsEnter',given:['toggleFullscreen'],nfw:true,viewPanel:true,target:'toggleFullscreen',gesture:'click',tag:'1 · Fullscreen',also:['fsPlay:2 · Play'],freeCamera:true,title:'Now watch it happen',
         checks:{toggleFullscreen:tutorialIsFullscreen,fsPlay:()=>playing},doneText:'Fullscreen and playing: watch for as long as you like, then press Next.',
         text:'The 3D view follows hundreds of test stars moving under the model’s gravity for a billion years. If it runs jerkily, untick High-quality visuals in Settings (the gear, top right).',
         action:'1. Press Fullscreen: the tour comes too. 2. Press ▶ Play (or Space).'},
        {id:'fsClean',given:['toggleGas','toggleHalo'],fs:true,viewPanel:true,target:'toggleGas',tag:'1 · Gas off',also:['toggleHalo:2 · Halo off'],gesture:'click',freeCamera:true,title:'Clear the stage',
         text:'The blue haze is cold gas. The purple cloud marks the halo so you can see it; dark matter, if it exists, would give out no light at all.',
         action:'1. Switch off Gas. 2. Switch off Halo.',
         checks:{toggleGas:()=>!gasCloud.visible,toggleHalo:()=>haloHidden||mondMode||Number(massSlider.value)===0},doneText:'Clear view: everything left is a test star.'},
        {id:'fsOrbits',given:['toggleOrbits','fsPlay'],fs:true,viewPanel:true,target:'viewFaceOn',tag:'1 · Face-on',also:['toggleOrbits:2 · Orbits on','fsPlay:3 · Play'],gesture:'click',freeCamera:()=>!tutorialLatched.viewFaceOn,title:'Look down on the disk',
         text:'Face-on, you look straight down on the disk. Each line traces one star’s path, and they’re near-perfect circles because each star starts with exactly the speed the gravity at its radius needs.',
         action:'1. Press Face-on. 2. Switch on Orbits. 3. Press ▶ Play.',
         checks:{viewFaceOn:()=>controls.goal.phi<0.3,toggleOrbits:()=>orbitLines.visible,fsPlay:()=>playing||tutorialPlayedMyr>0},doneText:'Circles everywhere: gravity and orbital speed are in balance.'},
        {id:'fsRace',fs:true,nfw:true,marks:['race'],target:'fsPlay',gesture:'click',tag:'2 · Play',checks:{fsPlay:()=>tutorialFlags.prediction!=null&&playing},title:'Which star laps more?',
         predict:{question:`Predict first: over the next ${TOUR_RACE_MYR} million years, which ringed star will finish more laps?`,options:['Inner star','Outer star','About the same'],answer:0,
           // The race needs TOUR_RACE_MYR of clock: too near the end of the timeline, it starts again from 0 Myr.
           onPick:()=>{if(simTime>SIM_TOTAL_TIME_MYR-TOUR_RACE_MYR)onSliderInput(0);tutorialPlayedMyr=0;tutorialWatchLast=raceStartMyr=simTime;}},
         text:'The two ringed stars orbit at similar speeds, but the outer one is about four times further from the centre.',
         action:'Press ▶ Play and watch the lap counts on the two ringed stars.',
         done:()=>tutorialFlags.prediction!=null&&tutorialPlayedMyr>=TOUR_RACE_MYR,
         doneText:()=>tutorialFlags.prediction===0?'You called it: at similar speeds, the inner star’s much shorter lap means it laps far more often. This is differential rotation.':'The inner star wins. At similar speeds, the outer star’s lap (2πr) is about four times longer, so the inner star finishes several laps for each of the outer star’s. This is differential rotation.'},
        {id:'fsTilt',fs:true,viewPanel:true,marks:['tilt'],target:'viewEdgeOn',tag:'1 · Edge-on',also:['fsPlay:2 · Keep playing'],gesture:'click',title:'Turn it on its side',
         text:'Edge-on, the disk is a thin line. The ringed star bobs above and below it as it orbits.',
         action:'1. Press Edge-on. 2. Press ▶ Play and watch the ringed star’s height.',
         checks:{viewEdgeOn:()=>edgeOn(controls.goal.phi),fsPlay:()=>playing&&tutorialPlayedMyr>=TOUR_BOB_WATCH_MYR},doneText:'Up, down, up: one bob per lap here, because this model’s pull is spherical. In a real, flat disk, the disk’s own pull makes stars bob faster than they orbit.'},
        {id:'fsTrack',fs:true,target:'fsTrack',gesture:'click',tag:'Type a number',title:'Follow any star',
         checks:{fsTrack:()=>trackedStar>=0},doneText:'Tracked: its label shows its laps, its speed, and its distance from the centre (its height above the disk when edge-on).',
         text:'Every star has a number: star 1 starts nearest the centre. A ringed star shows its laps, speed and distance as it orbits.',
         action:'Type a star number in the Star # box.'},
        {id:'fsEscape',given:['toggleEjection'],fs:true,nfw:true,viewPanel:true,marks:['escaper'],ring:true,target:'toggleEjection',tag:'1 · Ejection line on',also:['fsMassSlider:2 · Drag to 0','fsRestart:3 · Restart'],
         checks:{toggleEjection:()=>ejectionLineShown,fsMassSlider:()=>Number(massSlider.value)===0,fsRestart:()=>tutorialFlags.restart0},gesture:'click',watch:['escape-counter:Ejected count'],title:'Pull the halo away',
         predict:{question:'Predict first: if the halo vanished, what would the outer stars do?',options:['Fly outwards and escape','Fall in towards the centre','Keep orbiting as before'],answer:0},
         text:'A star that crosses the red circle (1.5 × the galaxy’s visible edge) counts as ejected. The stars start on orbits balanced by the visible matter and the halo together.',
         action:'1. Switch on Ejection line. 2. Drag Halo mass to 0. 3. Press Restart and watch the ringed star.',
         done:prev=>{const k=firstEscaper();return Number(massSlider.value)===0&&k>=0&&prev<escapeTimeByStar[k]&&simTime>=escapeTimeByStar[k];},doneText:()=>tutorialCalled(0,'the outer stars move too fast for the visible matter’s gravity alone to hold them, so they fly outwards and escape.')},
        {id:'fsFullHalo',fs:true,nfw:true,halo:true,viewPanel:true,target:'fsRestart',gesture:'click',tag:'1 · Restart',also:['viewFullHalo:2 · Full halo'],title:'Put the halo back, and step back',
         checks:{fsRestart:()=>tutorialFlags.restartHalo,viewFullHalo:()=>tutorialFlags.fullHalo},doneText:'Zoomed out: the whole visible galaxy is that bright speck, deep inside its halo.',
         text:'With the halo restored, the stars stay bound. The sphere marks the halo’s edge, r₂₀₀; the bright speck at its centre is the entire visible galaxy.',
         action:'1. Press Restart: the stars stay put. 2. Press Full halo to zoom out.'},
        {id:'galaxies',mode:'preset',target:'galaxyMenu',gesture:'click',tag:'Choose a galaxy',watch:['galaxyProfile:Its profile'],keepWatch:true,title:'Try another galaxy',
         text:'Each galaxy has its own measured speeds and mass model. The profile card (yellow box) gives its type, its distance and how its visible mass splits between stars and gas.',
         action:'Open the Galaxy menu (blue box) and pick another galaxy.'},
        {id:'ml',mode:'preset',target:'mlInfoBtn',gesture:'click',tag:'Hover or tap',title:'How heavy are the stars?',
         text:'Telescopes measure light, not mass. The mass-to-light ratio converts one into the other, and its real uncertainty is why the best fits may vary it.',
         action:'Hover over (or tap) the ? in the blue box.'},
        {id:'scorecard',closing:true,target:'scoreChart',gesture:'look',tag:'Read along the rows',title:'How both ideas score',
         text:'Each row is a galaxy. Each dot shows how far an idea’s curve misses: further left is closer, in the green, yellow or red band. A filled dot uses standard values and a ring the best realistic fit. The last column says which idea fits best once tuned values are paid for.',
         action:'Read along the rows in the blue box, then press Next.'},
        {id:'finish',closing:true,target:'allGalaxies',gesture:'look',tag:'Read this',title:'What this does and doesn’t show',
         text:'A few galaxies are a small sample, so all 175 in SPARC are scored the same way. A close fit is consistent with an idea but doesn’t prove it: both models are simplified, the result depends on how the fits are done, and the rest of the evidence matters too (the next page).',
         action:'Read the bar in the blue box, then press Finish.'}
      ]},
      sandbox:{label:'Sandbox tutorial',steps:[
        {id:'sbIntro',mode:'custom',target:'sandboxGroups',gesture:'look',tag:'Your galaxy’s sliders',title:'Build your own galaxy',
         text:'Here you design the galaxy yourself: the mass of its stars and gas, and how they’re spread out.',
         action:'Look at the three groups of sliders in the blue box, then press Next.'},
        {id:'sbDisk',mode:'custom',target:'sbDiskMass',cardSlider:{sbDiskMass:'curvePlot'},gesture:'adjust',tag:'Drag both ways',watch:['massValue:Halo mass','curvePlot:Watch the cyan line'],title:'Make the disk heavier or lighter',
         text:'The disk is the flat, rotating part that holds most of the stars. In the dark matter picture, galaxies with more stars sit in more massive halos (Moster et al. 2013), so the halo mass follows.',
         action:'Drag Disk mass up and down. Watch the cyan line and Halo mass.'},
        {id:'sbSize',mode:'custom',partPause:true,cardRight:true,target:'sbDiskScale',cardSlider:{sbDiskScale:'curvePlot',sbTruncation:'orbitPlot'},tag:'1 · Drag',also:['sbTruncation:2 · Drag'],gesture:'adjust',
         checks:{sbDiskScale:()=>sbVal('sbDiskScale')!==tutorialStart.sbDiskScale,sbTruncation:()=>sbVal('sbTruncation')!==tutorialStart.sbTruncation},doneText:'Disk reshaped and edge moved.',title:'Spread the stars out',
         text:'The scale length sets how quickly the disk’s density fades outwards; the truncation radius is where it ends.',
         action:'1. Drag Scale length and watch the peak of the cyan line. 2. Drag Truncation radius and watch the 3D galaxy’s size.'},
        {id:'sbBulge',mode:'custom',target:'sbBulgeMass',cardSlider:{sbBulgeMass:'curvePlot'},gesture:'increase',watch:['curvePlot:Watch the left of the cyan line'],allow:['sbBulgeRadius'],title:'Add a bulge',
         text:'A bulge is a dense, roughly spherical concentration of stars at the centre. Its mass speeds up the innermost orbits.',
         action:'Drag Bulge mass above 0. Watch the left of the cyan line climb.'},
        {id:'sbGas',mode:'custom',target:'sbGasMass',cardSlider:{sbGasMass:'curvePlot'},gesture:'adjust',tag:'Drag both ways',watch:['curvePlot:Watch the right of the cyan line'],title:'Add the gas',
         text:'Here the gas disk is three times wider than the stars (real gas disks extend beyond the starlight), so it matters most far out.',
         action:'Drag Gas mass up and down. Watch the right of the cyan line.'},
        {id:'sbSummary',mode:'custom',target:'sandboxSummary',cardSlider:{sbDiskMass:'sandboxSummary'},cardSliderPhone:true,gesture:'look',watch:['sbHaloBaseline:Typical halo mass'],tag:'Watch the totals',also:['sbDiskMass:Drag this'],allow:['sandboxGroups'],title:'Check the totals',
         text:'You never set the dark matter directly: your galaxy gets the halo typical for its stellar mass (Moster et al. 2013).',
         action:'Drag Disk mass and watch Typical halo mass change.'},
        {id:'sbMond',mode:'custom',partPause:true,given:['optMond'],target:'optMond',gesture:'click',tag:'1 · Choose MOND',also:['sbDiskMass:2 · Drag right'],cardSlider:{sbDiskMass:'curvePlot'},watch:['curvePlot:Watch the gold zone'],title:'Where MOND steps in',
         // The default disk is already heavy enough for faint gold, so the part also needs a real drag to the right
         // (or the slider already at its top end).
         checks:{optMond:()=>mondMode,sbDiskMass:()=>mondMode&&mondFaintSomewhere()&&(sbVal('sbDiskMass')>tutorialStart.sbDiskMass||sbVal('sbDiskMass')>=Number(document.getElementById('sbDiskMass').max))},doneText:'Near a heavy disk’s centre gravity is strong, so MOND changes it only a little. Its boost grows further out.',
         text:'MOND boosts gravity everywhere, but only a little where gravity is strong. The weaker it gets, the bigger the boost, and the deeper the gold on the graph.',
         action:'1. Choose MOND. 2. Drag Disk mass to the right until the gold near the centre of the graph turns very faint.'},
        {id:'sbMondZone3d',mode:'custom',mond:true,viewPanel:true,cardRight:true,given:['toggleMondZone'],target:'toggleMondZone',gesture:'click',tag:'Switch on',title:'MOND in your galaxy',
         checks:{toggleMondZone:()=>mondMode&&mondZoneShown},doneText:'Dim in the middle, where your disk pulls hard, and deeper gold outwards, where MOND takes over.',
         text:'This puts the graph’s gold onto your galaxy. The deeper the gold, the more MOND boosts gravity there.',
         action:'Switch on Where MOND acts in the View panel.'},
        {id:'sbMonitor',mode:'custom',nfw:true,halo:true,target:'stabilityMonitor',gesture:'look',tag:'Look at the gauge',title:'Meet the halo shape monitor',
         text:`This monitor checks that your halo has a realistic shape, using its concentration c. The shaded band, c from ${STABLE_C_MIN} to ${STABLE_C_MAX}, is a rule of thumb from halos in computer simulations.`,
         action:'Look at the monitor (blue box) and find its marker. Is it inside the shaded band? Then press Next.'},
        {id:'sbStability',mode:'custom',nfw:true,halo:true,target:'scaleSlider',cardSlider:{scaleSlider:'stabilityMonitor'},tag:'Drag to each end',watch:['stabilityMonitor:Watch the marker','stabilityChip:Warning shows here'],gesture:'adjust',title:'Break the halo',
         text:'A very small or very large scale radius gives a halo unlike any found in simulations. The monitor turns red, but the simulation still runs.',
         action:'Drag Scale radius to one end until the monitor turns red.'},
        {id:'sbHalo',mode:'custom',nfw:true,target:'massSlider',cardSlider:{massSlider:'curvePlot'},tag:'1 · Drag',also:['applyObservedFit:2 · Reset'],watch:['curvePlot:Watch the orange line'],gesture:'decrease',
         checks:{massSlider:()=>Number(massSlider.value)!==tutorialStart.mass,applyObservedFit:()=>tutorialFlags.typical},doneText:'Halo back to typical. Try a heavy or light halo in fullscreen after the tour.',title:'Tune the halo yourself',
         text:'Halo mass runs from 0 to 5 × the typical halo. The stars start in balance with the typical one, so any other value unsettles them.',
         action:'1. Drag Halo mass low, then high. 2. Press Typical halo to reset it.'},
        {id:'sbFs',given:['toggleFullscreen'],mode:'custom',nfw:true,viewPanel:true,target:'toggleFullscreen',gesture:'click',tag:'1 · Fullscreen',also:['fsPlay:2 · Play'],freeCamera:true,title:'Watch your galaxy',
         checks:{toggleFullscreen:tutorialIsFullscreen,fsPlay:()=>playing},doneText:'Fullscreen and playing: watch for as long as you like, then press Next.',
         text:'Now watch your own galaxy evolve.',
         action:'1. Press Fullscreen: the tour comes too. 2. Press ▶ Play (or Space).'},
        {id:'sbOrbits',given:['toggleOrbits','toggleGas','toggleHalo','fsPlay'],fs:true,viewPanel:true,marks:['bulge'],target:'toggleOrbits',tag:'1 · Orbits on',also:['toggleGas:2 · Gas off','toggleHalo:3 · Halo off','fsPlay:4 · Play'],gesture:'click',freeCamera:true,title:'Two kinds of orbit',
         checks:{toggleOrbits:()=>orbitLines.visible,toggleGas:()=>!gasCloud.visible,toggleHalo:()=>haloHidden||Number(massSlider.value)===0,fsPlay:()=>playing||tutorialPlayedMyr>0},
         text:'Disk stars trace near-circles. Bulge stars (the ringed one) trace tangled loops, because the bulge is held up by its stars’ random motions, not by rotation.',
         action:'1. Switch on Orbits. 2. Switch off Gas. 3. Switch off Halo. 4. Press ▶ Play.',
         doneText:'Circles in the disk, a tangle in the bulge.'},
        {id:'sbFsEscape',given:['toggleEjection'],fs:true,nfw:true,viewPanel:true,marks:['escaper'],ring:true,target:'toggleEjection',tag:'1 · Ejection line on',also:['fsMassSlider:2 · Drag to 0','fsRestart:3 · Restart'],
         checks:{toggleEjection:()=>ejectionLineShown,fsMassSlider:()=>Number(massSlider.value)===0,fsRestart:()=>tutorialFlags.restart0},gesture:'click',watch:['escape-counter:Ejected count'],title:'Starve it of dark matter',
         text:'Remove the halo and the ringed star is the first your galaxy loses.',
         action:'1. Switch on Ejection line. 2. Drag Halo mass to 0. 3. Press Restart and watch the ringed star.',
         done:prev=>{const k=firstEscaper();return Number(massSlider.value)===0&&k>=0&&prev<escapeTimeByStar[k]&&simTime>=escapeTimeByStar[k];},doneText:'Lost: without dark matter, the visible matter can’t hold the outer stars.'}
      ]}
    };
    const tutorialWelcome=document.getElementById('tutorialWelcome'),tutorialCard=document.getElementById('tutorialCard');
    const tutorialTitle=document.getElementById('tutorialTitle'),tutorialProgress=document.getElementById('tutorialProgress');
    const tutorialText=document.getElementById('tutorialText'),tutorialTry=document.getElementById('tutorialTry');
    const tutorialBack=document.getElementById('tutorialBack'),tutorialNext=document.getElementById('tutorialNext');
    const tutorialMore=document.getElementById('tutorialMore');
    const tutorialLaunch=document.getElementById('tutorialLaunch');
    const tutorialSpotlight=document.getElementById('tutorialSpotlight');
    const tutorialProgressFill=document.getElementById('tutorialProgressFill');
    const tutorialFeedback=document.getElementById('tutorialFeedback');
    const visibleMatterOnly=document.getElementById('visibleMatterOnly');
    const sourceToggle=document.getElementById('sourceToggle');
    const tutorialTopbar=document.querySelector('.topbar'),tutorialBar=document.querySelector('.sim-stage .controls'),tutorialPlots=document.querySelector('.sim-stage .panel-grid');
    let tutorialTour='main',tutorialSteps=TOURS.main.steps,tutorialIndex=0,tutorialTarget=null,tutorialCompleted={};
    // The full guided tour (from the end of The two ideas) runs every tour in this order, one after the other.
    // Its closing cards (the Scorecard's table, then its notes) are held back until after the sandbox tour, so it ends on them.
    TOURS.closing={label:'Wrapping up',steps:TOURS.main.steps.filter(s=>s.closing)};
    const FULL_TOUR=['main','sandbox','closing'];let tutorialFull=false;
    const tourSteps=(tour,full)=>full&&tour==='main'?TOURS.main.steps.filter(s=>!s.closing):TOURS[tour].steps;
    let tutorialLastMass=0,tutorialLastScale=0,tutorialLastTime=0,tutorialDrag=null,tutorialShortcutUnlocked=false,tutorialBlockTarget=null,tutorialAimTarget=null,tutorialCarryTarget=null;
    const tutorialStep=()=>tutorialSteps[tutorialIndex];
    // Multi-part steps: checks maps each ringed control to a test of whether its part is done. A part, once done,
    // stays done for that card; its ring disappears and the pointer moves on to the next part.
    // tutorialStale: when a card opens with every part already true (an earlier card was skipped, so the page is
    // already in this card's end state), a part only counts once it has been undone and redone on this card, so a
    // skipped card never earns praise for nothing. Holds the ids seen false since the card opened (false = not stale).
    // A card already in its end state when it opens (a switch already on, MOND already chosen) ticks at once; it does not
    // then move on by itself, so there is time to read it. 'At once' = within TOUR_OPEN_DONE_MS of the card opening.
    const TOUR_OPEN_DONE_MS=1500;let tutorialShownAt=0;
    let tutorialSbSeen={}; // sandbox slider id -> [lowest, highest] since the card opened (sandboxBothWays)
    let tutorialFlags={},tutorialLatched={},tutorialStart={},tutorialCheckSig='',tutorialStale=null;
    // step.given: parts that count as done when already true as the card opens (MOND already chosen, orbit lines
    // already on, already playing), so a card never asks for a switch to be undone just to be redone. step.partPause: when a part is done, its ring turns green and
    // fades before the next part appears (tutorialPartHold holds the done part's id until then).
    let tutorialPartHold=null,tutorialPartHoldTimer=0;
    function holdTutorialPart(id){
      clearTimeout(tutorialPartHoldTimer);tutorialPartHold=id;
      if(id)tutorialPartHoldTimer=setTimeout(()=>{tutorialPartHold=null;refreshTutorialGuidance();},TUTORIAL_RING_FADE_MS);
    }
    const sbVal=id=>{const el=document.getElementById(id);return el?Number(el.value):0;};
    function tutorialResetChecks(){
      tutorialFlags={};tutorialLatched={};tutorialCheckSig='';tutorialStale=null;holdTutorialPart(null);
      tutorialSbSeen={};tutorialStart={mass:Number(massSlider.value),scale:Number(scaleSlider.value),sbGasMass:sbVal('sbGasMass'),fitOff:galaxyMode==='preset'&&!mondMode&&shownRedChi>=tutorialChiGoal(),haloChi:!mondMode&&Number.isFinite(shownRedChi)?shownRedChi:null,sbDiskMass:sbVal('sbDiskMass'),sbDiskScale:sbVal('sbDiskScale'),sbTruncation:sbVal('sbTruncation')};
    }
    function tutorialUpdateChecks(){
      const step=tutorialStep();
      if(!step.checks||tutorialCard.hidden||tutorialBlocker())return;
      if(tutorialStale===null){
        (step.given||[]).forEach(id=>{if(step.checks[id]())tutorialLatched[id]=true;});
        const rest=Object.keys(step.checks).filter(id=>!tutorialLatched[id]);
        tutorialStale=rest.length&&rest.every(id=>step.checks[id]())?{}:false;
      }
      const before=step.partPause&&!tutorialPartHold?tutorialCurrentAim(step):null;
      for(const id in step.checks){
        const ok=step.checks[id]();
        if(tutorialStale&&!ok)tutorialStale[id]=true;
        // A part only counts once the slider (or finger) is let go, so its ring never moves on mid-drag;
        // this check runs every frame, so it latches on the first frame after release.
        if(!tutorialHolding&&!tutorialLatched[id]&&ok&&(!tutorialStale||tutorialStale[id]))tutorialLatched[id]=true;
      }
      const sig=Object.keys(tutorialLatched).join();
      if(sig===tutorialCheckSig)return;
      tutorialCheckSig=sig;
      const allDone=Object.keys(step.checks).every(id=>tutorialLatched[id]);
      if(allDone)holdTutorialPart(null);else if(before&&tutorialLatched[before.id])holdTutorialPart(before.id);
      if(!step.done&&allDone)completeTutorialAction(step.id,step.doneText,!!step.fs||tutorialIsFullscreen());
      renderTutorialTry();
      updateTutorialSpotlight();
    }
    // The control to point at now: the first part not yet done (null once every part is done).
    function tutorialCurrentAim(step){
      if(tutorialCompleted[step.id]&&step.checks||tutorialPartHold)return null;
      // A predict-first card points at its answer buttons (on the card) before anything else.
      if(step.predict&&tutorialFlags.prediction==null)return{id:'tutorialChoices',label:'1 · Predict',gesture:'click'};
      const first={id:step.target,label:step.tag,gesture:step.gesture};
      if(!step.checks)return first;
      const parts=[first,...(step.also||[]).map(e=>{const k=e.indexOf(':'),id=k<0?e:e.slice(0,k),el=document.getElementById(id);
        // A slider part labelled 'Drag to 0' points left to 0, 'Drag right' points right; any other slider part either way.
        const label=k<0?'':e.slice(k+1),range=el&&el.matches('input[type=range]');
        return{id,label,gesture:range?(/\bto 0\b/.test(label)?'zero':/\bright\b/.test(label)?'increase':'adjust'):'click'};})];
      return parts.find(p=>!tutorialLatched[p.id])||null;
    }
    // Slider steps whose result shows far from the slider (the sandbox sliders sit above the plots): the card carries a
    // copy of every slider the card uses, and the page scrolls to what the current part's slider changes.
    // step.cardSlider maps a slider id to the id of the view to watch. tutorialSliderId: the current part's slider.
    const tutorialSliders=document.getElementById('tutorialSliders');
    let tutorialSliderId=null,tutorialSliderSig='';
    // The card's copy of a real slider (null when the card does not carry one).
    const tutorialCopy=id=>id&&!tutorialSliders.hidden?tutorialSliders.querySelector(`input[data-real="${id}"]`):null;
    // cardSliderPhone: the copy is only needed on a phone, where the slider and what it changes are far apart.
    const tutorialCarriesSliders=step=>!tutorialCard.hidden&&!!step.cardSlider&&!tutorialBlocker()&&!(step.cardSliderPhone&&!tutorialPhone());
    function tutorialCardSliderId(){
      const step=tutorialStep();
      if(!tutorialCarriesSliders(step))return null;
      // A card with no parts whose ring is on something else (the totals) still carries its slider.
      const aim=tutorialCurrentAim(step),keys=Object.keys(step.cardSlider);
      const id=tutorialPartHold||(aim?(step.cardSlider[aim.id]||step.checks?aim.id:keys[0]):keys.pop()),real=step.cardSlider[id]&&document.getElementById(id);
      if(!real)return null;
      return id;
    }
    // scroll: glide to the new view when the part (and so the slider) changes.
    function syncTutorialSlider(scroll){
      const step=tutorialStep(),ids=tutorialCarriesSliders(step)?Object.keys(step.cardSlider).filter(id=>document.getElementById(id)):[];
      // The copies are rebuilt only when the card's set of sliders changes, and never mid-drag.
      if(ids.join()!==tutorialSliderSig&&!(tutorialHolding&&tutorialSliderSig)){
        tutorialSliderSig=ids.join();tutorialSliders.hidden=!ids.length;
        tutorialSliders.replaceChildren(...ids.map(id=>{
          const real=document.getElementById(id),box=document.createElement('div');
          box.className='tutorial-slider';
          box.innerHTML=`<label for="tutorialCopy-${id}"><span>${real.labels[0].querySelector('span').innerHTML}</span><output for="tutorialCopy-${id}"></output></label><input id="tutorialCopy-${id}" type="range" autocomplete="off" data-real="${id}">`;
          const input=box.querySelector('input');['max','min','step'].forEach(k=>{input[k]=real[k];});
          return box;
        }));
      }
      const id=tutorialCardSliderId();
      if(id!==tutorialSliderId&&!(tutorialHolding&&tutorialSliderId)){
        tutorialSliderId=id; // never swap mid-drag
        if(scroll)scrollTutorialTarget(true);
      }
      tutorialSliders.querySelectorAll('input').forEach(copy=>{
        const real=document.getElementById(copy.dataset.real),shown=real.labels[0].querySelector('output').textContent,out=copy.labels[0].querySelector('output');
        if(copy.value!==real.value)copy.value=real.value;
        if(out.textContent!==shown)out.textContent=shown;
      });
    }
    // A copy drives its real slider, so every listener (the model, the tour's checks) runs as if it moved itself.
    const tutorialRealOf=copy=>copy&&copy.dataset&&copy.dataset.real?document.getElementById(copy.dataset.real):null;
    tutorialSliders.addEventListener('input',e=>{
      const real=tutorialRealOf(e.target);if(!real)return;
      real.value=e.target.value;real.dispatchEvent(new Event('input',{bubbles:true}));
      syncTutorialSlider();
    });
    tutorialSliders.addEventListener('change',e=>{const real=tutorialRealOf(e.target);if(real)real.dispatchEvent(new Event('change',{bubbles:true}));});
    tutorialSliders.addEventListener('pointerdown',()=>tutorialSpotlight.classList.add('is-interacting'));
    // Watch steps finish by themselves: each render checks the step's done() test (camera angle, layers, play time).
    let tutorialPlayedMyr=0,tutorialWatchLast=0,tutorialScaleSeen=[0,0]; // [value when the card opened, lowest since]
    // 'Drag the scale radius both ways' needs a real move each way, so the small jump when the thumb is first
    // grabbed off-centre never counts as the second direction.
    const TOUR_SCALE_MOVE_KPC=2;
    const tutorialScaleDown=([start,min])=>min<start&&min<=Math.max(Number(scaleSlider.min),start-TOUR_SCALE_MOVE_KPC)||start<=Number(scaleSlider.min);
    function tutorialWatchTick(){
      if(tutorialCard.hidden)return;
      const prev=tutorialWatchLast;
      if(simTime>prev)tutorialPlayedMyr+=simTime-prev;
      else if(simTime<prev)raceStartMyr=simTime; // the clock went back (Restart, or a drag): the race's lap counts start again from here
      tutorialWatchLast=simTime;
      const step=tutorialStep();
      // Watch steps never count down: the viewer keeps watching and presses Next when ready.
      if(step.done&&!tutorialCompleted[step.id]&&!tutorialBlocker()&&step.done(prev))completeTutorialAction(step.id,typeof step.doneText==='function'?step.doneText():step.doneText,true,!!step.predict&&tutorialFlags.prediction!==step.predict.answer);
    }
    // What has to change on the page before this step's own action can be done (null when nothing is in the way).
    function tutorialBlocker(){
      const blocker=tutorialPageBlocker();
      if(!blocker)return null;
      // Fullscreen hides the page, so anything to fix there means leaving fullscreen first (Esc, or the button in View).
      if(tutorialIsFullscreen()&&!orbitPlot.contains(blocker.target)){
        const viewClosed=viewPanel.classList.contains('collapsed');
        return{target:viewClosed?viewToggle:fsBtn,gesture:'click',say:`Leave fullscreen first: press Esc${viewClosed?' (or open View and press Fullscreen)':' or Fullscreen'}. Then: ${blocker.say}`};
      }
      return blocker;
    }
    function tutorialPageBlocker(){
      const step=tutorialStep(),fullscreen=tutorialIsFullscreen();
      if(!step.fs&&fullscreen&&!orbitPlot.contains(document.getElementById(step.target))&&!/^(fsEnter|sbFs)$/.test(step.id)){
        const viewClosed=viewPanel.classList.contains('collapsed');
        return{target:viewClosed?viewToggle:fsBtn,gesture:'click',say:'Leave fullscreen first: press Esc. '};
      }
      const stepPage=pageOf(document.getElementById(step.target));
      if(stepPage&&stepPage!==activePage)return{target:pageLink(stepPage),gesture:'click',say:`Go back to the ${(pageLink(stepPage).querySelector('.nav-long')||pageLink(stepPage)).textContent.replace(/^The /,'')} page first (top menu). `};
      if(step.mode&&step.mode!==galaxyMode){
        return{target:sourceToggle.querySelector(`input[value=${step.mode}]`).parentElement,gesture:'click',
          say:step.mode==='custom'?'Switch to Custom Sandbox first. ':'Switch back to Preset Galaxies first. '};
      }
      if(step.nfw&&mondMode){
        return{target:document.getElementById('optNfw'),gesture:'click',
          say:step.halo?'Choose Dark matter halo first; MOND doesn’t use one.':'Choose Dark matter halo first. '};
      }
      if(step.mond&&!mondMode)return{target:document.getElementById('optMond'),gesture:'click',say:'Choose MOND first. '};
      // Page settings come first: fixing them needs the page, so fullscreen is asked for last.
      if(step.fs&&!fullscreen){
        const viewClosed=viewPanel.classList.contains('collapsed');
        return{target:viewClosed?viewToggle:fsBtn,gesture:'click',say:viewClosed?'Open View in the 3D panel and press Fullscreen first. ':'Press Fullscreen first. '};
      }
      // 'Put the halo back': the stars only stay bound with (nearly) the fitted halo, so ask for that, not just any halo.
      if(step.id==='fsFullHalo'&&Number(massSlider.value)<TOUR_HALO_BACK_FRACTION*DEFAULTS.massT)
        return{target:fullscreen?fsMass:massSlider,gesture:'increase',say:`Drag Halo mass back up to the fitted halo, about ${Number(DEFAULTS.massT).toFixed(2)} × 10¹² M☉ first. `};
      if(step.halo&&Number(massSlider.value)===0)return{target:fullscreen?fsMass:massSlider,gesture:'increase',say:'Increase halo mass above 0 first so there’s a halo to see.'};
      if(step.viewPanel&&viewPanel.classList.contains('collapsed'))return{target:viewToggle,gesture:'click',say:'Open View first. '};
      return null;
    }
    // The fitting goal: a Close fit, or for a galaxy whose published halo fit can't reach one, within
    // TUTORIAL_FIT_SLACK of that fit's reduced χ², so the goal is always reachable with the two sliders.
    const TUTORIAL_FIT_SLACK=1.25;
    let tutorialGoalCache=null;
    function tutorialChiGoal(){
      if(tutorialGoalCache&&tutorialGoalCache.galaxy===activeGalaxy)return tutorialGoalCache.goal;
      const score=scoreGalaxy(activeGalaxy),fitRed=reducedChi(score.chi.nfwStd,score.pointCount,score.k.nfwStd);
      tutorialGoalCache={galaxy:activeGalaxy,goal:Math.max(CLOSE_FIT_RED_CHI,fitRed*TUTORIAL_FIT_SLACK)};
      return tutorialGoalCache.goal;
    }
    // Add the halo back is done once the model reaches TUTORIAL_REACH_FRACTION of the measured speeds,
    // averaged over the outer third of the points (where the gap is).
    const TUTORIAL_REACH_FRACTION=0.9;
    function tutorialOuterReached(){
      if(!shownModelKms)return false;
      let model=0,measured=0;
      for(let i=Math.floor(obsV.length*2/3);i<obsV.length;i++){model+=shownModelKms[i];measured+=obsV[i];}
      return model>=TUTORIAL_REACH_FRACTION*measured;
    }
    function tutorialInstruction(){
      const step=tutorialStep();
      if(step.id==='puzzle'&&!tutorialCompleted.puzzle){const n=[0,1,2].filter(i=>tutorialFlags['scan'+i]).length;if(n)return step.action+` (${n} of 3 stretches covered)`;}
      // The last card can leave the fit off already (a packed or spread-out halo); then part 1 only asks for a drag.
      if(step.id==='fit'&&tutorialStart.fitOff&&!tutorialLatched.massSlider){
        return step.action.replace(/^1\. [^.]*\./,'1. The fit is already off after the last card: drag Halo mass and watch χ² in the yellow box change.');
      }
      if(step.id==='fit'&&tutorialChiGoal()>CLOSE_FIT_RED_CHI){
        const goal=tutorialChiGoal().toFixed(1);
        return step.action.replace('the yellow box no longer reads Close fit',`χ²ᵣ (the second number in the yellow box) rises above ${goal}`)
          .replace('the yellow box reads Close fit',`χ²ᵣ drops below ${goal}, close to the best the published fit manages for this galaxy`);
      }
      // Break the halo: with a heavy halo only the small end of the slider leaves the band, so say so at the other end.
      if(step.id==='sbStability'&&!tutorialCompleted.sbStability){
        const v=Number(scaleSlider.value),atEnd=v<=Number(scaleSlider.min)||v>=Number(scaleSlider.max),state=stabilityReport().state;
        if(atEnd&&state!=='diffuse'&&state!=='dense')return step.action+' Still in the band at this end: try the other end.';
      }
      // Disk and gas: once one direction is done, say which is left.
      if((step.id==='sbDisk'||step.id==='sbGas')&&!tutorialCompleted[step.id]){
        const dir=tutorialFlags[step.target+'Dir'];
        if(dir&&dir.down!==dir.up)return step.action+` Now drag it ${dir.up?'down':'up'} too.`;
      }
      // Test a rival idea: the halo's score disappears once MOND is chosen, so the card keeps it for the comparison.
      if(step.id==='mond'&&tutorialStart.haloChi!=null)return step.action+` Your halo’s χ²ᵣ: ${tutorialStart.haloChi.toFixed(1)}.`;
      if(step.id==='removeHalo'){
        if(tutorialShortcutUnlocked)return 'Compare the orange line with the white points on the right. (The new Visible matter only button is a shortcut back to 0.)';
        if(Number(massSlider.value)===0)return 'Halo mass is already 0: drag it right, then back to 0.';
      }
      return step.action;
    }
    // Which numbered part of the action the viewer is on: the first part not yet done (the last part once all are).
    function tutorialPartIndex(step,count){
      if(tutorialCompleted[step.id])return count-1;
      if(step.checks){const i=tutorialPartHold?Object.keys(step.checks).indexOf(tutorialPartHold):Object.keys(step.checks).findIndex(id=>!tutorialLatched[id]);return i<0?count-1:Math.min(i,count-1);}
      if(step.id==='haloShape')return tutorialScaleDown(tutorialScaleSeen)?1:0;
      return 0;
    }
    // "First:" line for anything in the way, then the action; "1. … 2. …" actions show one part at a time,
    // keeping its number, and the next part appears once that one is done.
    let tutorialPartKey='';
    // Splits a "1. … 2. … 3. …" action at its own numbers, taken in order, so a value in the text
    // ("Drag Halo mass to 0. 3. Press Restart") is never mistaken for the start of a part.
    function tutorialParts(action){
      if(!/^1\.\s/.test(action))return[action];
      const parts=[];let rest=action;
      for(let n=2;;n++){const k=rest.indexOf(` ${n}. `);if(k<0)break;parts.push(rest.slice(0,k));rest=rest.slice(k+1);}
      parts.push(rest);
      return parts;
    }
    function renderTutorialTry(){
      const blocker=tutorialBlocker(),action=tutorialInstruction();
      tutorialTry.replaceChildren();
      if(blocker){const first=document.createElement('strong');first.className='tutorial-first';first.textContent='First: '+blocker.say.replace(/\s+first\b/gi,'').trim();tutorialTry.appendChild(first);}
      const step=tutorialStep();
      if(step.predict&&!blocker){
        const pick=tutorialFlags.prediction;
        if(pick==null){tutorialTry.append(tutorialPredictionPrompt(step.predict));return;}
        const note=document.createElement('span');note.className='tutorial-prediction';note.textContent='Your prediction: '+step.predict.options[pick];tutorialTry.appendChild(note);
      }
      const head=document.createElement('strong');head.textContent=blocker?'Then: ':'Instructions: ';tutorialTry.appendChild(head);
      const parts=tutorialParts(action);
      if(parts.length>1){
        const i=tutorialPartIndex(tutorialStep(),parts.length),list=document.createElement('ol'),li=document.createElement('li');
        // A new part fades in, so the instruction never just jumps.
        const partKey=tutorialStep().id+':'+i;
        if(tutorialPartKey&&partKey!==tutorialPartKey&&tutorialPartKey.startsWith(tutorialStep().id+':')){tutorialTry.classList.remove('part-in');void tutorialTry.offsetWidth;tutorialTry.classList.add('part-in');}
        tutorialPartKey=partKey;
        list.start=i+1;li.textContent=parts[i].replace(/^\d\.\s/,'');list.appendChild(li);
        if(i<parts.length-1){const more=document.createElement('span');more.className='tutorial-more-parts';more.textContent=`Part ${i+1} of ${parts.length}: the next part appears when this one is done.`;tutorialTry.appendChild(list);tutorialTry.appendChild(more);return;}
        tutorialTry.appendChild(list);
      }else tutorialTry.appendChild(document.createTextNode(action));
    }
    // A predict-first question: the step's controls stay locked (and the race paused) until it is answered.
    function tutorialPredictionPrompt(predict){
      const box=document.createElement('div'),q=document.createElement('strong'),row=document.createElement('div');
      // The ring goes round the question and its answers together (box), so it is clear what is being asked.
      q.textContent=predict.question;row.className='tutorial-choices';box.id='tutorialChoices';
      predict.options.forEach((label,i)=>{const b=document.createElement('button');b.type='button';b.textContent=label;
        b.addEventListener('click',()=>{
          if(predict.onPick)predict.onPick();
          tutorialFlags.prediction=i;refreshTutorialGuidance();});row.appendChild(b);});
      box.append(q,row);return box;
    }
    function refreshTutorialGuidance(){
      if(tutorialCard.hidden)return;
      renderTutorialTry();
      syncTutorialSlider(true);
      updateTutorialSpotlight();
    }
    // A gentle eased glide (our own animation, so it is smooth in every browser), about 0.6 to 1.1 s depending on
    // distance. A wheel, touch or key press from the viewer stops it at once.
    let tutorialGlide=0;
    function tutorialGlideTo(y){
      cancelAnimationFrame(tutorialGlide);
      const from=window.scrollY,dist=y-from;if(Math.abs(dist)<2)return;
      const dur=Math.min(1100,600+Math.abs(dist)*.25),t0=performance.now();
      const ease=t=>t<.5?4*t*t*t:1-Math.pow(-2*t+2,3)/2;
      const stop=()=>{cancelAnimationFrame(tutorialGlide);['wheel','touchstart','keydown'].forEach(t=>window.removeEventListener(t,stop));};
      ['wheel','touchstart','keydown'].forEach(t=>window.addEventListener(t,stop,{passive:true}));
      (function step(now){
        const t=Math.min(1,(now-t0)/dur);
        window.scrollTo({top:from+dist*ease(t),behavior:'instant'});
        if(t<1)tutorialGlide=requestAnimationFrame(step);else stop();
      })(t0);
    }
    function scrollTutorialTarget(smooth){
      const step=tutorialStep(),blocker=tutorialBlocker();
      const view=!blocker&&tutorialSliderId&&document.getElementById(step.cardSlider[tutorialSliderId]);
      const target=blocker?blocker.target:view||(step.scroll&&innerWidth>960?document.getElementById(step.scroll):tutorialTarget);
      if(tutorialTopbar.contains(target))return; // the top menu is always in view
      const y=window.scrollY,clear=tutorialTopbar.offsetHeight+16; // the gap kept between the top menu and the control
      // A slider comes into view with its label and value (its whole .control), not just its track.
      const boxTop=el=>(el.closest('.control')||el).getBoundingClientRect().top;
      // The other things the card rings (to use or to watch), in the order the step lists them.
      const extras=blocker?[]:tutorialRingList(step).map(r=>document.getElementById(r.id)).filter(el=>el&&el.getClientRects().length);
      // Anything ringed just above the control (the M/L and tilt tiles beside the best-fit switch) comes with it.
      const targetTop=boxTop(target);
      let top=Math.min(targetTop,...extras.map(boxTop).filter(t=>t<targetTop&&t>targetTop-TUTORIAL_NEAR_PX))+y-clear;
      // Sliders and plots: line the slider bar up under the top bar so as much as possible of the plots it changes is in view.
      const anchor=document.getElementById('controlsAnchor'),inPlots=tutorialPlots.contains(target);
      if(tutorialBar&&innerWidth>960&&!document.fullscreenElement&&(tutorialBar.contains(target)||inPlots)){
        top=anchor.getBoundingClientRect().top+y-56;
        // A target in the plots (e.g. the halo numbers): scroll on until it is in view, but no further than keeps the bar
        // on screen. scrollPad leaves room below for boxes that open on hover (the halo cards' explainers).
        const low=inPlots?target:null;
        if(low){const r=low.getBoundingClientRect(),need=r.bottom+y-innerHeight+16+(step.scrollPad||0);if(need>top)top=Math.min(need,r.top+y-64-tutorialBar.offsetHeight);}
      }
      // Phones: when the control (or what its card slider changes) and everything else the card rings fit between the
      // top menu and the tour card together, scroll so they are all in view at once.
      if(tutorialPhone()&&!blocker){
        const els=[view||target,...extras.filter(el=>!(step.cardSlider&&step.cardSlider[el.id]))],box=el=>(el.closest('.control')||el).getBoundingClientRect();
        const spanTop=Math.min(...els.map(el=>box(el).top))+y,spanBottom=Math.max(...els.map(el=>box(el).bottom))+y;
        const room=innerHeight-tutorialCard.offsetHeight-20-clear;
        if(spanBottom-spanTop<=room)top=spanTop-clear;
      }
      if(smooth)tutorialGlideTo(Math.max(0,top));else window.scrollTo({top:Math.max(0,top),behavior:'auto'});
    }
    // Once whatever was in the way has been sorted out (or something new is), bring the right control into view.
    function tutorialRecheck(){
      if(tutorialCard.hidden)return;
      const blocker=tutorialBlocker(),target=blocker?blocker.target:null;
      if(target!==tutorialBlockTarget){
        tutorialBlockTarget=target;
        if(!tutorialIsFullscreen())scrollTutorialTarget();
      }
      refreshTutorialGuidance();
    }
    // A new galaxy resets the halo sliders and the timeline, so resync what the tutorial last saw.
    document.addEventListener('galaxychange',()=>{
      tutorialLastMass=Number(massSlider.value);
      tutorialLastScale=Number(scaleSlider.value);
      tutorialLastTime=Number(timeSlider.value);
      refreshTutorialGuidance();
    });
    // Opening or closing the sandbox panel moves the page content, so re-aim the tutorial pointer.
    document.addEventListener('galaxymodechange',()=>{
      tutorialLaunch.textContent=TOURS[galaxyMode==='custom'?'sandbox':'main'].label;
      tutorialRecheck();
    });
    // noAuto: no countdown, so the viewer can watch the simulation and press Next when ready.
    // A word of praise before each 'done' message, taken in turn so it varies from card to card.
    const TUTORIAL_PRAISE=['Nice work!','Great!','Spot on!','Well done!','Brilliant!','Perfect!'];
    // A wrong prediction is the one place the tour gives negative feedback: orange 'Not quite.', no tick, no green.
    const tutorialMissed={};
    function showTutorialFeedback(text,missed){
      tutorialFeedbackText.textContent='';
      tutorialFeedback.classList.toggle('is-missed',!!missed);
      if(missed){tutorialFeedbackText.append(Object.assign(document.createElement('b'),{textContent:'Not quite.'}),' '+text);return;}
      const cut=text.indexOf('!')+1;
      tutorialFeedbackText.append(Object.assign(document.createElement('b'),{textContent:'✓ '+text.slice(0,cut)}),text.slice(cut));
    }
    // Done while a slider is still held: wait until it is let go, so the viewer can keep dragging and watching.
    let tutorialPending=null;
    // missed: a wrong prediction (no praise, no tick, orange instead of green).
    function completeTutorialAction(id,message,noAuto,missed){
      if(tutorialCard.hidden||tutorialStep().id!==id||tutorialCompleted[id])return;
      // A predict-first card: its own message says whether the prediction was right, and a wrong one waits for Next.
      const step=tutorialStep();
      if(step.predict){
        if(tutorialFlags.prediction==null)return;
        missed=tutorialFlags.prediction!==step.predict.answer;
        if(step.doneText)message=typeof step.doneText==='function'?step.doneText():step.doneText;
        if(missed)noAuto=true;
      }
      if(tutorialHolding){tutorialPending=[id,message,noAuto,missed];return;}
      tutorialPending=null;
      tutorialMissed[id]=!!missed;
      tutorialCompleted[id]=missed?message:TUTORIAL_PRAISE[tutorialIndex%TUTORIAL_PRAISE.length]+' '+message;
      tutorialFeedback.hidden=false;
      showTutorialFeedback(tutorialCompleted[id],missed);
      tutorialCard.classList.remove('is-celebrating');void tutorialCard.offsetWidth;if(!missed)tutorialCard.classList.add('is-celebrating');
      if(!noAuto&&performance.now()-tutorialShownAt>TOUR_OPEN_DONE_MS)startTutorialAuto();
      tutorialSpotlight.classList.toggle('is-missed',!!missed);
      tutorialSpotlight.classList.remove('is-revisit');tutorialSpotlight.classList.add('is-complete');
      updateTutorialNextGate();
    }
    // The 'press Fullscreen' steps cannot be skipped with Next: the steps after them need fullscreen.
    function updateTutorialNextGate(){
      const step=tutorialStep(),gated=/^(fsEnter|sbFs)$/.test(step.id)&&!tutorialIsFullscreen();
      tutorialNext.disabled=gated;
      tutorialNext.title=gated?'Press Fullscreen to carry on':'';
    }
    const tutorialPhone=()=>matchMedia('(max-width:600px)').matches;
    function tutorialIsFullscreen(){return !!nativeFsElement()||orbitPlot.classList.contains('fullscreen-active');}
    // Keeps the highlight glued to its control when the control or the page changes size without a scroll or window
    // resize: a hover box opening inside it, a <details> section expanding above it, the sandbox panel appearing.
    // ResizeObserver runs after layout and before paint, so a ring is re-fitted in the same frame its control grows
    // (the χ² badge widening as its numbers get longer), never a frame or more later.
    const spotlightResize=window.ResizeObserver?new ResizeObserver(()=>{if(!tutorialCard.hidden){updateTutorialSpotlight();positionTutorialAlso();}}):null;
    if(spotlightResize)spotlightResize.observe(document.body);
    // When a part of a card is done and the main ring moves on, a green copy stays where it was and fades slowly.
    // Each ghost is kept with its control, so it follows the control if the page shifts while it fades.
    let tutorialGhosts=[],tutorialAimId=null; // tutorialAimId: the part the main ring is on
    function leaveTutorialGhost(){
      const prev=tutorialAimTarget;
      if(!prev||!tutorialLatched[tutorialAimId]||tutorialSpotlight.hidden||calmMotion())return;
      const ghost=document.createElement('div');
      ghost.className='tutorial-also is-leaving'+(tutorialSpotlight.classList.contains('is-fixed')?' is-fixed':'');ghost.setAttribute('aria-hidden','true');
      ['left','top','width','height','borderRadius','clipPath'].forEach(k=>{ghost.style[k]=tutorialSpotlight.style[k];});
      tutorialSpotlight.parentElement.appendChild(ghost);
      tutorialGhosts.push([ghost,prev]);
      setTimeout(()=>ghost.remove(),TUTORIAL_RING_FADE_MS);
    }
    function updateTutorialSpotlight(){
      if(tutorialCard.hidden){tutorialSpotlight.hidden=true;positionTutorialAlso(true);return;}
      positionTutorialAlso();
      const step=tutorialStep(),blocker=tutorialBlocker(),aim=blocker?null:tutorialCurrentAim(step);
      // noRing: a card about a whole section (the last one) gets no box or dimming, which would cover most of the page.
      if(step.noRing&&!blocker){tutorialSpotlight.hidden=true;return;}
      // A many-part card just finished: the ring stays on the last part so it can turn green and fade out slowly.
      const finished=!blocker&&!aim&&tutorialCompleted[step.id]&&tutorialAimTarget&&tutorialAimTarget.isConnected&&!tutorialSpotlight.classList.contains('is-revisit');
      // Every ringed part is done but the card still waits on something unringed (Score your fit's χ² goal): the last
      // part still turns green and fades like the others, then the main ring goes.
      if(!blocker&&!aim&&!finished){
        if(tutorialAimTarget){leaveTutorialGhost();tutorialAimTarget=null;tutorialAimId=null;}
        tutorialSpotlight.hidden=true;return;
      }
      let target=finished?tutorialAimTarget:blocker?blocker.target:tutorialCopy(aim.id)||document.getElementById(aim.id),gesture=finished?'click':blocker?blocker.gesture:aim.gesture;
      if(gesture==='switch'&&!finished){
        target=document.getElementById('optMond');gesture='click';
      }
      // A new control to aim at brings the pointer back; it fades again once the user's mouse reaches it.
      if(target!==tutorialAimTarget||!finished&&!blocker&&aim.id!==tutorialAimId){
        leaveTutorialGhost();
        if(spotlightResize){if(tutorialAimTarget)spotlightResize.unobserve(tutorialAimTarget);spotlightResize.observe(target);}
        const carried=target===tutorialCarryTarget;
        tutorialAimTarget=target;tutorialAimId=!blocker&&aim?aim.id:null;
        if(!carried){tutorialSpotlight.classList.remove('is-reached','is-arriving');void tutorialSpotlight.offsetWidth;tutorialSpotlight.classList.add('is-arriving');}
      }
      tutorialCarryTarget=null;
      tutorialSpotlight.classList.toggle('in-card',tutorialCard.contains(target));
      dodgeTutorialBox(target);
      const rect=tutorialSpotRect(target),pad=4;
      tutorialSpotLast=rectKey(rect);
      if(!fitTutorialRing(tutorialSpotlight,target)){tutorialSpotlight.hidden=true;return;}
      tutorialSpotlight.hidden=false;
      tutorialSpotlight.classList.toggle('is-click',gesture==='click');
      tutorialSpotlight.classList.toggle('is-look',gesture==='look');
      const tag=document.getElementById('tutorialTag'),label=blocker||!aim?'':tutorialTagNumber(aim.label);
      if(tag.textContent!==label)tag.textContent=label;
      let fromX=rect.width*.5,toX=fromX,fromY=rect.height*.5,toY=fromY;
      if(gesture==='scan'){fromX=rect.width*.55;toX=rect.width*.82;fromY=toY=rect.height*.43;}
      if(gesture==='drag'){fromX=rect.width*.35;toX=rect.width*.62;fromY=rect.height*.5;toY=rect.height*.42;}
      // zero: slide to the left end; decrease / increase: slide left / right; adjust: slide whichever way has more room.
      // The ring also holds the slider's label row, so the pointer is placed on the slider track itself.
      if(gesture==='zero'||gesture==='decrease'||gesture==='increase'||gesture==='adjust'){
        const fraction=(Number(target.value)-Number(target.min))/(Number(target.max)-Number(target.min));
        const track=target.getBoundingClientRect(),x0=track.left-rect.left;
        fromX=x0+8+(track.width-16)*fraction;
        const destination=gesture==='zero'?0:gesture==='decrease'?Math.max(0,Math.min(.45,fraction-.2)):gesture==='increase'?Math.min(1,Math.max(.55,fraction+.2)):(fraction>.5?.2:.8);
        toX=x0+8+(track.width-16)*destination;
        fromY=toY=track.top-rect.top+track.height/2;
      }
      tutorialSpotlight.style.setProperty('--from-x',(fromX+pad-2)+'px');
      tutorialSpotlight.style.setProperty('--to-x',(toX+pad-2)+'px');
      tutorialSpotlight.style.setProperty('--from-y',(fromY+pad-2)+'px');
      tutorialSpotlight.style.setProperty('--to-y',(toY+pad-2)+'px');
    }
    // An info box the highlighted control opens (the M/L ? box) must never sit under the card: if it would, the card
    // moves to the other side of the screen and stays there for the rest of that card.
    let tutorialDodged=false; // moved aside once on this card already (never flips back and forth)
    function dodgeTutorialBox(target){
      if(tutorialDodged||tutorialIsFullscreen()||innerWidth<=600||tutorialCard.contains(target))return;
      const card=tutorialCard.getBoundingClientRect();
      const hit=[...target.querySelectorAll('[aria-expanded="true"][aria-controls]'),...(target.matches('[aria-expanded="true"][aria-controls]')?[target]:[])]
        .map(btn=>document.getElementById(btn.getAttribute('aria-controls'))).filter(pop=>pop&&!pop.hidden)
        .some(pop=>{const p=pop.getBoundingClientRect();return p.width&&p.left<card.right&&p.right>card.left&&p.top<card.bottom&&p.bottom>card.top;});
      if(hit){tutorialDodged=true;tutorialCard.classList.toggle('on-left');}
    }
    // The control plus anything it has opened (an info box from a ? button, a halo card's explainer), so the
    // highlight grows to cover a box that expands out of it.
    // A slider's <output> stretches to fill its label row, so measure the number text itself.
    // A slider is ringed together with its label row (its name and value) and its description, so the box shows what is being changed;
    // the tour card's own slider is ringed round its whole panel.
    const tutorialSliderLabel=el=>el.matches('input[type=range]')&&el.id?document.querySelector(`label[for="${el.id}"]`):null;
    const tutorialRingBox=el=>el&&el.closest?el.closest('.tutorial-slider')||el:el;
    // The collapsed View panel is clipped down to its "View" pill in the corner (see fitViewPill), so its toggle,
    // whose button still spans the panel's width, is ringed as that pill.
    function tutorialViewPill(el){
      const panel=el.id==='viewToggle'&&el.closest('.view-panel.collapsed');
      if(!panel)return null;
      const p=panel.getBoundingClientRect(),cs=getComputedStyle(panel);
      const w=parseFloat(cs.getPropertyValue('--pill-w'))||84,h=parseFloat(cs.getPropertyValue('--pill-h'))||32;
      return{left:p.right-w,top:p.top,right:p.right,bottom:p.top+h,width:w,height:h};
    }
    function tutorialBaseRect(target){
      if(tutorialRingBox(target)!==target)return tutorialRingBox(target).getBoundingClientRect();
      const pill=tutorialViewPill(target);
      if(pill)return pill;
      let r=target.getBoundingClientRect();
      if(target.tagName==='OUTPUT'&&target.textContent.trim()){const range=document.createRange();range.selectNodeContents(target);r=range.getBoundingClientRect();}
      const label=tutorialSliderLabel(target);
      if(!label)return r;
      // The slider's own description lines (.control-help) in its .control join the box too. They are measured every
      // frame like the rest, so the box grows or shrinks with any change to their wording.
      const control=target.closest('.control');
      const parts=[label,...(control?[...control.children].filter(el=>el.matches('.control-help')):[])].filter(el=>el.getClientRects().length).map(el=>el.getBoundingClientRect());
      if(!parts.length)return r;
      const left=Math.min(r.left,...parts.map(p=>p.left)),top=Math.min(r.top,...parts.map(p=>p.top)),right=Math.max(r.right,...parts.map(p=>p.right)),bottom=Math.max(r.bottom,...parts.map(p=>p.bottom));
      return{left,top,right,bottom,width:right-left,height:bottom-top};
    }
    function tutorialSpotRect(target){
      const r=tutorialBaseRect(target);
      let left=r.left,top=r.top,right=r.right,bottom=r.bottom;
      const openers=[...target.querySelectorAll('[aria-expanded="true"][aria-controls]')];
      if(target.matches('[aria-expanded="true"][aria-controls]'))openers.push(target);
      const grow=pop=>{
        const p=pop.getBoundingClientRect();
        if(!p.width||!p.height)return;
        left=Math.min(left,p.left);top=Math.min(top,p.top);right=Math.max(right,p.right);bottom=Math.max(bottom,p.bottom);
      };
      // Only a box that opens right beside the control joins its ring. A box that opens further away (the M/L ? box,
      // which drops below both stat tiles) would stretch the ring over controls it has nothing to do with.
      const beside=pop=>{const p=pop.getBoundingClientRect();return p.left<=r.right+TUTORIAL_BESIDE_PX&&p.right>=r.left-TUTORIAL_BESIDE_PX&&p.top<=r.bottom+TUTORIAL_BESIDE_PX&&p.bottom>=r.top-TUTORIAL_BESIDE_PX;};
      openers.forEach(btn=>{const pop=document.getElementById(btn.getAttribute('aria-controls'));if(pop&&!pop.hidden&&beside(pop))grow(pop);});
      // An open drop-down list inside the control (the Galaxy menu) is part of it too.
      target.querySelectorAll('[role="listbox"]:not([hidden])').forEach(grow);
      return{left,top,right,bottom,width:right-left,height:bottom-top};
    }
    // A ring whose control has scrolled under the top menu is cut off at that edge, so no highlight is ever drawn over
    // the menu. Returns how far down the page is covered.
    function tutorialCoverBottom(el){
      if(tutorialIsFullscreen()||tutorialTopbar.contains(el))return 0;
      return tutorialTopbar.getBoundingClientRect().bottom;
    }
    // Parts of the page that stay put on screen while it scrolls; a ring on them is fixed too (see .is-fixed).
    const TUTORIAL_SCREEN_FIXED='.topbar,.tutorial-card,.tutorial-done,.fullscreen-active';
    // Fits a ring round its control (with any box the control has opened); false when the control is off screen.
    function fitTutorialRing(ring,el){
      const r=el&&el.getClientRects().length?tutorialSpotRect(el):null;
      if(!r||!r.width||r.bottom<0||r.top>innerHeight||r.right<0||r.left>innerWidth)return false;
      // The ring is border-box, so it sits exactly pad px outside the control on every side, with matching corners.
      const pad=4,radius=parseFloat(getComputedStyle(tutorialRingBox(el)).borderTopLeftRadius)||0;
      const fixed=tutorialIsFullscreen()||!!el.closest(TUTORIAL_SCREEN_FIXED),dx=fixed?0:scrollX,dy=fixed?0:scrollY;
      ring.classList.toggle('is-fixed',fixed);
      // Edges snap to whole screen pixels: a ring sitting between pixels re-draws its border and glow slightly
      // differently whenever the control shifts a fraction, which shows as shimmer while a slider is dragged.
      const snap=v=>Math.round(v*devicePixelRatio)/devicePixelRatio,L=snap(r.left-pad+dx),T=snap(r.top-pad+dy);
      const width=snap(r.right+pad+dx)-L,height=snap(r.bottom+pad+dy)-T;
      if(ring.style.left!==L+'px')ring.style.left=L+'px';if(ring.style.top!==T+'px')ring.style.top=T+'px';
      if(ring.style.width!==width+'px')ring.style.width=width+'px';if(ring.style.height!==height+'px')ring.style.height=height+'px';
      // Corners follow the control itself, not a box it has opened (a round ? button with its square info box).
      const pill=tutorialViewPill(el);
      ring.style.borderRadius=Math.max(TUTORIAL_RING_MIN_RADIUS_PX,(pill?pill.height/2:Math.min(radius,el.getBoundingClientRect().height/2))+pad)+'px';
      clipTutorialRing(ring,el,{left:r.left-pad,top:r.top-pad,right:r.right+pad,bottom:r.bottom+pad});
      return true;
    }
    /* Pop-ups the visitor opens (info boxes, the galaxy list, the View and slider panels) always sit above the tour's
       rings: a ring is cut away wherever one covers it, and wherever the top menu does. A pop-up that is part of the
       ring's own control (inside it, or taken into its box) is left alone. Settings is lifted above it all instead. */
    const TUTORIAL_POPUPS='#mlExplainer,#tiltExplainer,#starsExplainer,#haloRadiusHelp,#haloScaleHelp,#haloConcentrationHelp,#galaxyMenuList,#viewPanel,#fsSliders';
    const TUTORIAL_RING_GLOW_PX=40; // room kept round a ring for its glow
    const tutorialPopupShown=el=>{if(!el.getClientRects().length)return false;const cs=getComputedStyle(el);return cs.visibility!=='hidden'&&parseFloat(cs.opacity)>0.05;};
    // The open pop-ups and their boxes, measured once a frame and shared by every ring and the dim layer (searching
    // the page and reading styles for each ring every frame took most of the tour's time, and made the page lag).
    const tutorialPopupEls=[];
    let tutorialPopupFrame=null,tutorialPopupList=[];
    function tutorialShownPopups(){
      const frame=document.timeline.currentTime;
      if(frame!==tutorialPopupFrame){
        tutorialPopupFrame=frame;
        if(!tutorialPopupEls.length||tutorialPopupEls.some(el=>!el.isConnected))tutorialPopupEls.splice(0,Infinity,...document.querySelectorAll(TUTORIAL_POPUPS));
        tutorialPopupList=tutorialPopupEls.filter(tutorialPopupShown).map(pop=>[pop,pop.getBoundingClientRect()]);
      }
      return tutorialPopupList;
    }
    function tutorialPopupRects(el,box){
      return tutorialShownPopups().filter(([pop])=>!pop.contains(el)&&!el.contains(pop))
        .map(([,p])=>p).filter(p=>!(p.left>=box.left-1&&p.right<=box.right+1&&p.top>=box.top-1&&p.bottom<=box.bottom+1));
    }
    function clipTutorialRing(ring,el,box){
      const g=TUTORIAL_RING_GLOW_PX,L=box.left-g,T=box.top-g,R=box.right+g,B=box.bottom+g,cover=tutorialCoverBottom(el);
      const cuts=tutorialPopupRects(el,box).concat(cover>T?[{left:L,top:T,right:R,bottom:cover}]:[])
        .map(p=>({l:Math.max(L,p.left),t:Math.max(T,p.top),r:Math.min(R,p.right),b:Math.min(B,p.bottom)})).filter(p=>p.l<p.r&&p.t<p.b);
      let clip='';
      if(cuts.length){
        // The covered area as non-overlapping grid cells, so the even-odd rule cuts each place once even where pop-ups overlap.
        const xs=[...new Set(cuts.flatMap(c=>[c.l,c.r]))].sort((a,b)=>a-b),ys=[...new Set(cuts.flatMap(c=>[c.t,c.b]))].sort((a,b)=>a-b);
        const rect=(l,t,r,b)=>`M${(l-box.left).toFixed(1)} ${(t-box.top).toFixed(1)}H${(r-box.left).toFixed(1)}V${(b-box.top).toFixed(1)}H${(l-box.left).toFixed(1)}Z`;
        let d=rect(L,T,R,B);
        for(let j=0;j<ys.length-1;j++)for(let i=0;i<xs.length-1;i++){
          const cx=(xs[i]+xs[i+1])/2,cy=(ys[j]+ys[j+1])/2;
          if(cuts.some(c=>cx>c.l&&cx<c.r&&cy>c.t&&cy<c.b))d+=rect(xs[i],ys[j],xs[i+1],ys[j+1]);
        }
        clip=`path(evenodd,'${d}')`;
      }
      if(ring.style.clipPath!==clip)ring.style.clipPath=clip;
    }
    // Dashed rings on the other controls a card names (hidden while something else has to be fixed first).
    // One ring per control id, so a ring whose part is done can fade out where it is instead of vanishing.
    const tutorialAlsoRings=new Map();
    function positionTutorialAlso(hideAll){
      const step=tutorialSteps[tutorialIndex];
      const aim=step&&!hideAll&&!tutorialCard.hidden?tutorialCurrentAim(step):null;
      // Rings go once their part is done, or once the whole card is done; the part being pointed at has the main ring.
      // A watched value inside the main ring (the number in the slider's own label row) needs no ring of its own.
      const aimLabel=aim&&!tutorialCopy(aim.id)&&document.getElementById(aim.id)?tutorialSliderLabel(document.getElementById(aim.id)):null;
      // step.keepWatch: the watch rings stay after the card is done, as the values they ring change only then.
      const done=step&&tutorialCompleted[step.id],off=hideAll||tutorialCard.hidden||!step||tutorialBlocker();
      const list=off||done&&!step.keepWatch?[]:tutorialRingList(step).filter(r=>(done?r.watch:!tutorialLatched[r.id])&&!(aim&&aim.id===r.id)&&!(r.watch&&aimLabel&&aimLabel.contains(document.getElementById(r.id))));
      // A slider the card carries is ringed twice, on the card's copy and on the real slider, so it is clear they are
      // the same control. Each ring has a key (the real one's is 'real:' + its id) and remembers its part (id) and element.
      const ids=[],withReal=(r,key)=>{const copy=tutorialCopy(r.id),real=document.getElementById(r.id);
        ids.push({...r,key:key+r.id,el:copy||real});if(copy)ids.push({...r,key:'real:'+key+r.id,el:real});};
      list.forEach(r=>withReal(r,''));
      if(aim&&tutorialCopy(aim.id))ids.push({id:aim.id,key:'real:'+aim.id,el:document.getElementById(aim.id),label:tutorialTagNumber(aim.label),watch:false});
      // Every slider part done but the card still waits (Score your fit's 'fine-tune both'): all its sliders stay ringed.
      if(!off&&!done&&step.cardSlider&&step.checks&&!tutorialPartHold&&Object.keys(step.cardSlider).every(id=>tutorialLatched[id]))
        Object.keys(step.cardSlider).forEach(id=>withReal({id,label:'',watch:false},'tune:'));
      const keep=new Set(ids.map(item=>item.key)),cardKey=tutorialTour+tutorialIndex;
      const still=hideAll||tutorialCard.hidden||calmMotion();
      tutorialAlsoRings.forEach((ring,key)=>{
        if(keep.has(key))return;
        const id=ring.dataset.part;
        // Only a part actually done on this card turns green and fades where it is (earned), and the next part's ring
        // cross-fades into the main ring (handover). Anything else (a new card, a skipped card, something in the way,
        // the tour ending) clears at once, so no ring is left floating over a spot the page has scrolled away from.
        const earned=ring.dataset.card===cardKey&&step&&(tutorialLatched[id]||tutorialCompleted[step.id]);
        const handover=!earned&&aim&&aim.id===id&&ring.dataset.card===cardKey;
        // A ring on its way out still follows its control, so it never hangs where the control used to be when the
        // page shifts under it (the slider bar shrinking in MOND mode, a heading wrapping).
        if(!(earned||handover)||still||ring.hidden||!fitTutorialRing(ring,ring.tutorialEl)){ring.remove();tutorialAlsoRings.delete(key);return;}
        const cls=handover?'is-handover':'is-leaving';
        if(!ring.classList.contains(cls)){ring.classList.add(cls);setTimeout(()=>{ring.remove();if(tutorialAlsoRings.get(key)===ring)tutorialAlsoRings.delete(key);},handover?TUTORIAL_HANDOVER_MS:TUTORIAL_RING_FADE_MS);}
      });
      tutorialGhosts=tutorialGhosts.filter(([ghost,el])=>ghost.isConnected&&(!still&&fitTutorialRing(ghost,el)||(ghost.remove(),false)));
      // While the control being pointed at has a box open over the page (the Galaxy menu's list), rings on anything
      // the box covers are hidden, so no ring is drawn across it.
      const aimEl=aim?document.getElementById(aim.id):null,open=aimEl?tutorialSpotRect(aimEl):null,shut=aimEl?tutorialBaseRect(aimEl):null;
      const box=open&&(open.width>shut.width+1||open.height>shut.height+1)?open:null;
      const underBox=el=>{if(!box||aimEl.contains(el))return false;const r=el.getBoundingClientRect();return r.left<box.right&&r.right>box.left&&r.top<box.bottom&&r.bottom>box.top;};
      ids.forEach(item=>{
        let ring=tutorialAlsoRings.get(item.key);
        const el=item.el;
        // A box the last card also had on this control carries over as it is (no restart); one already fading
        // green from that card is replaced by a fresh one.
        if(ring&&ring.dataset.card!==cardKey){if(/is-leaving|is-handover/.test(ring.className)){ring.remove();ring=null;}else ring.dataset.card=cardKey;}
        if(!ring){ring=document.createElement('div');ring.dataset.card=cardKey;ring.setAttribute('aria-hidden','true');ring.appendChild(document.createElement('span')).className='tutorial-tag';tutorialAlsoRings.set(item.key,ring);if(spotlightResize&&el)spotlightResize.observe(el);}
        ring.dataset.part=item.id;ring.tutorialEl=el;
        const cls='tutorial-also'+(item.watch?' is-watch':'')+(el&&tutorialCard.contains(el)?' in-card':'');if(ring.className!==cls)ring.className=cls;if(ring.firstChild.textContent!==item.label)ring.firstChild.textContent=item.label;
        if(ring.parentElement!==tutorialSpotlight.parentElement)tutorialSpotlight.parentElement.appendChild(ring);
        ring.hidden=!fitTutorialRing(ring,el)||underBox(el);
      });
    }
    // A step's extra rings: also = other controls to use (blue), watch = things to watch (yellow).
    // Each entry is 'elementId' or 'elementId:Label'.
    function tutorialRingList(step){
      const parse=(entry,watch)=>{const k=entry.indexOf(':');return{id:k<0?entry:entry.slice(0,k),label:k<0||watch?'':tutorialTagNumber(entry.slice(k+1)),watch};};
      return[...(step.also||[]).map(e=>parse(e,false)),...(step.watch||[]).map(e=>parse(e,true))];
    }
    // Only the step number of a tag such as '2 · Halo off' is shown on screen; the words are notes for this file.
    const tutorialTagNumber=t=>((t||'').match(/^(\d)\s·/)||[])[1]||'';
    const rectKey=r=>[r.left,r.top,r.width,r.height].map(v=>Math.round(v*2)).join();
    // Every frame, re-measure the control and re-fit the ring if it has moved or changed size (an expanding box,
    // a layout shift above it, a CSS transition), so the highlight always hugs it.
    let tutorialSpotLast='';
    // Locks: while a card is open, only the controls it names (or the one that clears what is in the way) can be
    // used, so a stray click cannot undo the step. Always free: playback speed, info (?) buttons and their boxes,
    // and the tour card. Locked controls are made inert (no clicks, keys or focus) and dimmed, then set free again
    // when the tour ends. inert is used instead of disabled, so the page's own disabled states are left alone.
    const TUTORIAL_LOCKABLE='input,select,button,textarea,a[href]';
    const TUTORIAL_ALWAYS_FREE='[data-speed],[aria-controls][aria-expanded],.ml-close,summary';
    const tutorialLockScopes=[document.querySelector('.page[data-page="simulator"]'),document.querySelector('.topbar')].filter(Boolean);
    // On a freeCamera card the camera buttons are free too, so the view can be reset, turned or pulled back.
    const TUTORIAL_CAMERA_BUTTONS=['viewReset','viewFaceOn','viewEdgeOn','viewFullHalo'];
    let tutorialLockKey=null;
    // step.freeCamera: the 3D view can be dragged, zoomed and turned as normal on this card (a function: only while true).
    const tutorialFreeCamera=step=>!!step&&(typeof step.freeCamera==='function'?step.freeCamera():!!step.freeCamera);
    function tutorialAllowed(){
      if(tutorialCard.hidden)return null;
      const step=tutorialStep(),blocker=tutorialBlocker();
      if(!blocker&&step.predict&&tutorialFlags.prediction==null)return[];
      const ids=blocker?[]:[step.target,...tutorialRingList(step).filter(r=>!r.watch).map(r=>r.id),...(step.allow||[]),...(tutorialFreeCamera(step)?TUTORIAL_CAMERA_BUTTONS:[])];
      return[...(blocker?[blocker.target]:[]),...ids.map(id=>document.getElementById(id))].filter(Boolean).map(el=>el.closest('label')||el);
    }
    function applyTutorialLocks(){
      const freeCamera=tutorialFreeCamera(tutorialCard.hidden?null:tutorialStep());
      const roots=tutorialAllowed(),key=roots&&roots.map(el=>el.id||el.className).join('|')+'|'+tutorialIndex+tutorialTour+freeCamera;
      if(key===tutorialLockKey)return;
      tutorialLockKey=key;
      controls.enabled=!roots||freeCamera;
      tutorialLockScopes.forEach(scope=>scope.querySelectorAll(TUTORIAL_LOCKABLE).forEach(el=>{
        const unit=el.closest('label')||el;
        if(tutorialCard.contains(unit))return;
        // The tour's own launch button (beside the Model setup heading) is always locked while a tour runs.
        const locked=!!roots&&(unit===tutorialLaunch||!unit.matches(TUTORIAL_ALWAYS_FREE)&&!unit.closest('#mlExplainer,#tiltExplainer,#starsExplainer,#settingsPanel')&&!roots.some(r=>r.contains(unit)||unit.contains(r)));
        if(unit.inert!==locked)unit.inert=locked;
        unit.classList.toggle('tutorial-locked',locked);
      }));
    }
    // Cuts a rounded hole in the dim layer for the main ring, each visible extra ring, and every control the card
    // names (with any info box it has opened), so parts already done and text to read stay bright too. Holes are
    // drawn into a mask, so where two overlap (an opened info box over the next card) they still stay clear.
    const tutorialDim=document.getElementById('tutorialDim'),tutorialDimHoles=document.getElementById('tutorialDimHoles');
    let tutorialDimLast='';
    function updateTutorialDim(){
      const on=!tutorialCard.hidden&&(!tutorialSpotlight.hidden||tutorialPartHold)&&!tutorialSpotlight.classList.contains('is-revisit')&&!tutorialIsFullscreen();
      tutorialDim.classList.toggle('is-on',on);
      tutorialDim.classList.toggle('is-done',tutorialSpotlight.classList.contains('is-complete'));
      if(!on)return;
      // Like the rings, a hole stops at the top menu when its control has scrolled under it.
      // The dim layer covers the whole page and scrolls with it, so holes are in page coordinates too.
      const pageHeight=Math.max(innerHeight,Math.ceil(document.body.getBoundingClientRect().bottom+scrollY))+'px';
      if(tutorialDim.style.height!==pageHeight)tutorialDim.style.height=pageHeight;
      const holes=[],step=tutorialStep(),pad=4;
      const cutHole=(el,r,k)=>{const cut=Math.max(0,tutorialCoverBottom(el)-r.top);if(cut<r.height)holes.push([{left:r.left+scrollX,top:r.top+cut+scrollY,width:r.width,height:r.height-cut},k]);};
      cutHole(tutorialAimTarget,tutorialSpotlight.getBoundingClientRect(),parseFloat(tutorialSpotlight.style.borderRadius)||0);
      tutorialAlsoRings.forEach(ring=>{if(!ring.hidden&&ring.isConnected&&ring.tutorialEl)cutHole(ring.tutorialEl,ring.getBoundingClientRect(),parseFloat(ring.style.borderRadius)||0);});
      if(!tutorialBlocker())[step.target,...tutorialRingList(step).map(r=>r.id)].forEach(id=>{
        const el=document.getElementById(id);
        if(!el||!el.getClientRects().length)return;
        const r=tutorialSpotRect(el);
        cutHole(el,{left:r.left-pad,top:r.top-pad,width:r.width+2*pad,height:r.height+2*pad},TUTORIAL_RING_MIN_RADIUS_PX);
      });
      // Open pop-ups stay bright too (the always-open View and slider panels follow the dim like the rest of the page).
      tutorialShownPopups().forEach(([pop,r])=>{
        if(pop.id!=='viewPanel'&&pop.id!=='fsSliders')cutHole(pop,r,parseFloat(getComputedStyle(pop).borderTopLeftRadius)||0);
      });
      // Whole pixels, so a control shifting a fraction of a pixel does not rebuild the mask (and re-draw the dim) every frame.
      const html=holes.map(([r,k])=>`<rect x="${Math.round(r.left)}" y="${Math.round(r.top)}" width="${Math.round(r.width)}" height="${Math.round(r.height)}" rx="${Math.round(Math.min(k,r.width/2,r.height/2))}"/>`).join('');
      if(html!==tutorialDimLast){tutorialDimLast=html;tutorialDimHoles.innerHTML=html;}
    }
    // Phones in fullscreen: the View panel and the halo slider panel would cover most of the 3D view, so while the tour
    // is open they show only the rows holding a control the card names (a row's heading goes with it). Everything
    // comes back when the card moves on, fullscreen ends or the tour closes.
    let tutorialTrimKey='';
    function trimTutorialPanels(){
      const on=!tutorialCard.hidden&&tutorialPhone()&&tutorialIsFullscreen();
      const step=on?tutorialStep():null,blocker=on?tutorialBlocker():null;
      const named=on?[blocker&&blocker.target,...(blocker?[]:[step.target,...tutorialRingList(step).map(r=>r.id)].map(id=>document.getElementById(id)))].filter(Boolean):[];
      const key=on?named.map(el=>el.id).join():'';
      if(key===tutorialTrimKey)return;
      tutorialTrimKey=key;
      const fs=document.getElementById('fsSliders');
      const rows=[...viewPanel.children].filter(el=>el!==viewToggle&&!el.matches('.view-label')).concat([...fs.querySelectorAll(':scope > :not(.fs-row), .fs-row > *')].filter(el=>el.tagName!=='LABEL'));
      rows.forEach(row=>{
        const hide=on&&!named.some(el=>row===el||row.contains(el));
        row.classList.toggle('tutorial-trim',hide);
        // A row's heading (the View panel's labels, the slider's label) sits just before it.
        const head=row.previousElementSibling;
        if(head&&(head.matches('.view-label')||head.tagName==='LABEL'))head.classList.toggle('tutorial-trim',hide);
      });
    }
    // A value the card says to watch that is off screen or under the card (χ² above the graph while the model cards
    // sit below it; the M/L and tilt tiles or the halo mass far up the page) is copied live onto the card, so it can
    // be read without scrolling.
    const TUTORIAL_READOUTS={
      chiBadge:{label:'Fit',value:el=>el.innerText.replace(/\s+/g,' ').trim()},
      mlStat:{label:'M/L',value:el=>[...el.querySelectorAll('.stat-value b')].map(b=>b.textContent).join(' / ')},
      tiltStat:{label:'Tilt',value:()=>document.getElementById('tiltValue').textContent},
      massValue:{label:'Halo mass',value:el=>el.textContent.trim()}
    };
    const tutorialReadout=document.getElementById('tutorialReadout');let tutorialReadoutKey='';
    function syncTutorialReadout(){
      // Not while the page glides to a new card: a watched value scrolling past would flash its copy on and off.
      if(document.body.classList.contains('tutorial-swapping'))return;
      const step=tutorialStep(),card=tutorialCard.getBoundingClientRect(),top=tutorialCoverBottom(tutorialCard);
      const offScreen=el=>{if(!el.getClientRects().length)return false;const r=el.getBoundingClientRect();
        return r.top<top||r.bottom>innerHeight||r.bottom>card.top&&r.top<card.bottom&&r.right>card.left&&r.left<card.right;};
      const items=!tutorialBlocker()?tutorialRingList(step).filter(r=>r.watch&&TUTORIAL_READOUTS[r.id]).map(r=>[r.id,document.getElementById(r.id)]).filter(([,el])=>el&&offScreen(el)):[];
      const key=items.map(([id,el])=>id+'='+TUTORIAL_READOUTS[id].value(el)).join('|');
      if(key===tutorialReadoutKey)return;
      tutorialReadoutKey=key;tutorialReadout.hidden=!items.length;
      tutorialReadout.replaceChildren(...items.map(([id,el])=>{const chip=document.createElement('span');chip.append(Object.assign(document.createElement('b'),{textContent:TUTORIAL_READOUTS[id].label}),TUTORIAL_READOUTS[id].value(el));return chip;}));
    }
    (function trackTutorialSpot(){
      if(!tutorialCard.hidden){tutorialUpdateChecks();syncTutorialSlider(true);syncTutorialReadout();}
      else if(!tutorialReadout.hidden){tutorialReadout.hidden=true;tutorialReadoutKey='';}
      applyTutorialLocks();
      trimTutorialPanels();
      const missedStep=tutorialCard.hidden?null:tutorialStep();
      document.body.classList.toggle('tutorial-missed',!!missedStep&&!!missedStep.predict&&tutorialFlags.prediction!=null&&tutorialFlags.prediction!==missedStep.predict.answer);
      // updateTutorialSpotlight re-fits the other rings itself, so they are fitted once a frame, not twice.
      if(!tutorialCard.hidden&&tutorialAimTarget&&rectKey(tutorialSpotRect(tutorialAimTarget))!==tutorialSpotLast)updateTutorialSpotlight();
      else{
        positionTutorialAlso();
        if(!tutorialSpotlight.hidden&&tutorialAimTarget){
          const st=tutorialSpotlight.style,fixed=tutorialSpotlight.classList.contains('is-fixed'),left=parseFloat(st.left)-(fixed?0:scrollX),top=parseFloat(st.top)-(fixed?0:scrollY);
          clipTutorialRing(tutorialSpotlight,tutorialAimTarget,{left,top,right:left+parseFloat(st.width),bottom:top+parseFloat(st.height)});
        }
      }
      updateTutorialDim();
      requestAnimationFrame(trackTutorialSpot);
    })();
    function syncTutorialFullscreen(){
      const fullscreen=tutorialIsFullscreen();
      const parent=fullscreen?orbitPlot:document.body;
      if(tutorialCard.parentElement!==parent)parent.appendChild(tutorialCard);
      if(tutorialSpotlight.parentElement!==parent)parent.appendChild(tutorialSpotlight);
      if(tutorialCard.hidden)return;
      updateTutorialNextGate();
      tutorialRecheck();
    }
    function showTutorialStep(){
      const step=tutorialStep(),lastStep=tutorialIndex===tutorialSteps.length-1;
      const backHadFocus=document.activeElement===tutorialBack;
      tutorialLastMass=Number(massSlider.value);
      tutorialLastScale=Number(scaleSlider.value);
      tutorialScaleSeen=[tutorialLastScale,tutorialLastScale];
      tutorialLastTime=Number(timeSlider.value);
      tutorialDrag=null;
      // A box still showing on the control the new card starts on stays put instead of replaying its arrival.
      tutorialCarryTarget=!tutorialSpotlight.hidden&&!tutorialSpotlight.classList.contains('is-complete')?tutorialAimTarget:null;
      tutorialAimTarget=null;tutorialAimId=null;
      tutorialResetChecks();tutorialShownAt=performance.now();
      tutorialTarget=document.getElementById(step.target);
      // Phones: a card that uses the View panel opens it, so there is no extra toggle to find on a small screen.
      if(tutorialPhone()&&(step.viewPanel||step.fs)&&viewPanel.classList.contains('collapsed'))viewToggle.click();
      if(pageOf(tutorialTarget))showPage(pageOf(tutorialTarget),{scroll:false});
      const blocker=tutorialBlocker();
      tutorialBlockTarget=blocker?blocker.target:null;
      const part=tutorialFull?`Part ${FULL_TOUR.indexOf(tutorialTour)+1} of ${FULL_TOUR.length} · `:'';
      tutorialProgress.textContent=`${part}${TOURS[tutorialTour].label} · ${tutorialIndex+1} / ${tutorialSteps.length}`;
      tutorialProgressFill.style.width=`${100*(tutorialIndex+1)/tutorialSteps.length}%`;
      tutorialTitle.textContent=step.title;
      tutorialText.textContent=step.text;
      renderTutorialTry();
      syncTutorialSlider();
      tutorialFeedback.hidden=!tutorialCompleted[step.id];
      showTutorialFeedback(tutorialCompleted[step.id]||'',tutorialMissed[step.id]);
      tutorialCard.classList.remove('is-celebrating');
      stopTutorialAuto();
      // Back on a card already done: no green glow replayed; the ring is simply not shown.
      tutorialSpotlight.classList.toggle('is-complete',!!tutorialCompleted[step.id]);
      tutorialSpotlight.classList.toggle('is-revisit',!!tutorialCompleted[step.id]);
      document.getElementById('tutorialContent').scrollTop=0;
      tutorialBack.disabled=tutorialIndex===0;
      const nextTour=tutorialFull&&FULL_TOUR[FULL_TOUR.indexOf(tutorialTour)+1];
      tutorialNext.textContent=lastStep?(nextTour?`Next: ${TOURS[nextTour].label}`:'Finish'):'Next';
      updateTutorialNextGate();
      tutorialMore.hidden=!(lastStep&&tutorialTour==='main'&&!nextTour);
      tutorialCard.classList.toggle('on-left',innerWidth>960&&!step.cardRight);tutorialDodged=false;
      setStarMarks(step.marks);
      // The ejection steps pull the camera back far enough to frame the ring, so the escaping star stays in view.
      if(step.ring&&tutorialIsFullscreen())controls.flyTo({phi:0.35,radius:ejectionRadius*4,target:[0,0,0],rate:2.4});
      tutorialPlayedMyr=0;tutorialWatchLast=raceStartMyr=simTime;
      if(step.predict&&playing)setPlaying(false);
      syncTutorialFullscreen();
      if(tutorialBack.disabled&&backHadFocus)tutorialNext.focus({preventScroll:true});
      if(!tutorialIsFullscreen()){
        scrollTutorialTarget();
      }
      // The old card's live copies go with it; the new card's are added once the page settles.
      tutorialReadout.hidden=true;tutorialReadoutKey='';
      updateTutorialSpotlight();
      fitTutorialCard(); // sized now, so the card doesn't widen a frame after it starts to slide in
    }
    // full: run every tour in FULL_TOUR from this one on (the guided tour from the puzzle page).
    function startTutorial(tour,full){
      if(tutorialWelcome.open)tutorialWelcome.close();
      tourOffered=true;
      tutorialTour=TOURS[tour]?tour:'main';
      tutorialFull=!!full;
      if(tutorialTour==='sandbox'&&galaxyMode!=='custom')setGalaxyMode('custom');
      tutorialSteps=tourSteps(tutorialTour,tutorialFull);
      stopTutorialAuto();clearTimeout(tutorialSwitchTimer);tutorialCard.classList.remove('leave','leave-side');endTutorialSwap();
      tutorialIndex=0;
      tutorialCompleted={};
      // In the main tour the Visible matter only shortcut is revealed by the step that sets the halo to zero.
      visibleMatterOnly.hidden=tutorialTour==='main'&&!tutorialShortcutUnlocked;
      document.body.classList.add('tutorial-active');
      tutorialCard.hidden=false;
      showTutorialStep();
      tutorialTitle.focus({preventScroll:true});
    }
    // After the step's action is done (and any slider let go), a 10 s countdown moves to the next card. It pauses while a mouse button or
    // finger is held down (mid-drag), and pressing it goes straight on.
    const tutorialFeedbackText=document.getElementById('tutorialFeedbackText'),tutorialAuto=document.getElementById('tutorialAuto');
    const tutorialAutoNum=document.getElementById('tutorialAutoNum'),tutorialAutoRing=document.getElementById('tutorialAutoRing');
    const TUTORIAL_AUTO_MS=10000,TUTORIAL_RING=2*Math.PI*7;
    let tutorialAutoLeft=0,tutorialAutoLast=0,tutorialAutoFrame=0,tutorialHolding=false,tutorialSwitchTimer=0;
    function startTutorialAuto(){
      stopTutorialAuto();
      if(tutorialIndex>=tutorialSteps.length-1)return;
      tutorialAutoLeft=TUTORIAL_AUTO_MS;tutorialAutoLast=performance.now();
      tutorialAutoNum.textContent=String(Math.ceil(TUTORIAL_AUTO_MS/1000));tutorialAutoRing.style.strokeDashoffset='0';
      tutorialAuto.hidden=false;
      tutorialAutoFrame=requestAnimationFrame(tickTutorialAuto);
    }
    function stopTutorialAuto(){cancelAnimationFrame(tutorialAutoFrame);tutorialAutoFrame=0;tutorialAuto.hidden=true;}
    function tickTutorialAuto(now){
      const dt=Math.min(100,Math.max(0,now-tutorialAutoLast));tutorialAutoLast=now;
      if(!tutorialHolding&&!document.hidden)tutorialAutoLeft-=dt;
      tutorialAuto.classList.toggle('is-paused',tutorialHolding);
      if(tutorialAutoLeft<=0){stopTutorialAuto();goTutorialStep(tutorialIndex+1,1);return;}
      tutorialAutoNum.textContent=String(Math.ceil(tutorialAutoLeft/1000));
      tutorialAutoRing.style.strokeDashoffset=String(TUTORIAL_RING*(1-tutorialAutoLeft/TUTORIAL_AUTO_MS));
      tutorialAutoFrame=requestAnimationFrame(tickTutorialAuto);
    }
    tutorialAuto.addEventListener('click',()=>goTutorialStep(tutorialIndex+1,1));
    window.addEventListener('pointerdown',e=>{tutorialHolding=!tutorialCard.contains(e.target)||!!tutorialRealOf(e.target);},{capture:true,passive:true});
    // Still using the controls (another drag, a key press on a slider): the countdown starts again from 10 s,
    // so a card never moves on while the viewer is mid-experiment.
    ['pointerdown','input'].forEach(type=>window.addEventListener(type,e=>{
      if(tutorialAutoFrame&&!tutorialCard.contains(e.target)&&e.target.closest&&e.target.closest('input,button,select'))tutorialAutoLeft=TUTORIAL_AUTO_MS;
    },{capture:true,passive:true}));
    ['pointerup','pointercancel'].forEach(type=>window.addEventListener(type,()=>{
      tutorialHolding=false;
      if(tutorialPending){const pending=tutorialPending;tutorialPending=null;setTimeout(()=>completeTutorialAction(...pending),250);}
    },{capture:true,passive:true}));
    // Card-to-card animation: dir is 1 going forward, -1 going back.
    function goTutorialStep(index,dir){
      if(index<0||index>=tutorialSteps.length||tutorialCard.hidden)return;
      stopTutorialAuto();clearTimeout(tutorialSwitchTimer);
      if(calmMotion()){endTutorialSwap();tutorialIndex=index;showTutorialStep();return;}
      const sideChange=!tutorialIsFullscreen()&&(innerWidth>960&&!tutorialSteps[index].cardRight)!==tutorialCard.classList.contains('on-left');
      tutorialCard.classList.remove('enter','enter-side','leave','leave-side');
      tutorialCard.style.setProperty('--dir',dir);
      tutorialCard.classList.add(sideChange?'leave-side':'leave','is-switching');
      clearTimeout(tutorialScrollTimer);tutorialScrollTimer=setTimeout(()=>tutorialCard.classList.remove('is-switching'),TUTORIAL_SWITCH_MS);
      // The old card's highlights fade out with its text (a ring the next card keeps on the same control stays).
      const next=tutorialSteps[index],nextIds=[next.target,...Object.keys(next.cardSlider||{})];
      tutorialSpotlight.classList.toggle('is-kept',!!tutorialAimTarget&&nextIds.some(id=>tutorialAimTarget===document.getElementById(id)||tutorialAimTarget===tutorialCopy(id)));
      document.body.classList.add('tutorial-swapping');
      const token=++tutorialSwapToken;
      tutorialSwitchTimer=setTimeout(()=>{
        tutorialCard.classList.remove('leave','leave-side');
        tutorialIndex=index;showTutorialStep();
        void tutorialCard.offsetWidth;
        tutorialCard.classList.add(sideChange?'enter-side':'enter');
        revealTutorialHighlights(token);
      },sideChange?460:440);
    }
    // The new card's highlights arrive once the page has finished gliding to them, not while it is still moving.
    let tutorialSwapToken=0;
    function revealTutorialHighlights(token){
      const t0=performance.now();let lastY=scrollY,still=0;
      (function wait(now){
        if(token!==tutorialSwapToken)return;
        still=scrollY===lastY?still+1:0;lastY=scrollY;
        if(now-t0<TUTORIAL_REVEAL_MIN_MS||still<3&&now-t0<TUTORIAL_REVEAL_MAX_MS){requestAnimationFrame(wait);return;}
        endTutorialSwap();
        if(!tutorialSpotlight.hidden&&!tutorialSpotlight.classList.contains('is-kept')){tutorialSpotlight.classList.remove('is-arriving');void tutorialSpotlight.offsetWidth;tutorialSpotlight.classList.add('is-arriving');}
        tutorialSpotlight.classList.remove('is-kept');
      })(t0);
    }
    function endTutorialSwap(){tutorialSwapToken++;document.body.classList.remove('tutorial-swapping');}
    function endTutorial(){
      stopTutorialAuto();clearTimeout(tutorialSwitchTimer);tutorialCard.classList.remove('enter','enter-side','leave','leave-side');endTutorialSwap();
      tutorialTarget=null;
      tutorialCard.hidden=true;
      syncTutorialSlider();
      tutorialSpotlight.hidden=true;
      visibleMatterOnly.hidden=false;
      tutorialSpotlight.classList.remove('is-interacting');
      document.body.classList.remove('tutorial-active');
      setStarMarks([]);applyTutorialLocks();
      (tutorialIsFullscreen()?fsBtn:tutorialLaunch).focus({preventScroll:true});
    }
    ['pointerdown','pointermove','pointerup','wheel','dblclick','contextmenu'].forEach(type=>tutorialCard.addEventListener(type,e=>e.stopPropagation(),{passive:true}));
    document.addEventListener('fullscreenchange',syncTutorialFullscreen);
    document.addEventListener('webkitfullscreenchange',syncTutorialFullscreen);
    // The animated pointer only shows the way. Once the mouse (or a finger) reaches the highlighted control it fades
    // out and stays hidden for that step, so it never keeps sliding about while the user is working.
    // Listening on window in the capture phase sees the pointer even over the graphs, which stop their own events.
    function tutorialPointerReach(e){
      if(tutorialCard.hidden||tutorialSpotlight.hidden||!tutorialAimTarget)return;
      const r=tutorialAimTarget.getBoundingClientRect(),x=e.clientX,y=e.clientY;
      if(x<r.left-6||x>r.right+6||y<r.top-6||y>r.bottom+6)return;
      tutorialSpotlight.classList.add('is-reached');
      // Spot the puzzle needs all three stretches of the graph's right half (where the gap is) to be visited.
      if(tutorialStep().id==='puzzle'&&x>r.left+r.width*.5)tutorialFlags['scan'+Math.min(2,Math.floor((x-r.left-r.width*.5)/(r.width/6)))]=true;
      if(e.type==='pointerdown')completeTutorialAction('sbMonitor','Found it. Next, push the marker out of the band.');
    }
    window.addEventListener('pointermove',tutorialPointerReach,{capture:true,passive:true});
    window.addEventListener('pointerdown',tutorialPointerReach,{capture:true,passive:true});
    // Capture also catches scrolling inside panels, not just the page.
    window.addEventListener('scroll',updateTutorialSpotlight,{capture:true,passive:true});
    window.addEventListener('resize',updateTutorialSpotlight);
    // Every card should show all its text without scrolling. When it does not fit (mostly in fullscreen, where the
    // view buttons above it limit its height), the card widens step by step so the text wraps into fewer lines.
    // Phones keep their full-width card and scroll as a last resort.
    const TUTORIAL_CARD_MAX_WIDTH_PX=540,TUTORIAL_CARD_WIDEN_STEP_PX=40,TUTORIAL_CARD_SIDE_CLEARANCE_PX=290,TUTORIAL_CARD_PANEL_GAP_PX=12;
    const tutorialContentBox=document.getElementById('tutorialContent');
    function fitTutorialCard(){
      if(tutorialCard.hidden)return;
      tutorialCard.style.width='';tutorialCard.style.maxHeight='';
      if(innerWidth<=700)return;
      const overflows=()=>tutorialContentBox.scrollHeight>tutorialContentBox.clientHeight+1;
      const maxWidth=Math.min(TUTORIAL_CARD_MAX_WIDTH_PX,innerWidth-TUTORIAL_CARD_SIDE_CLEARANCE_PX);
      let width=tutorialCard.offsetWidth;
      while(overflows()&&width<maxWidth){
        width=Math.min(maxWidth,width+TUTORIAL_CARD_WIDEN_STEP_PX);
        tutorialCard.style.width=width+'px';
      }
      // Still too long in fullscreen (short screens): grow upwards into the gap below the view buttons.
      if(overflows()&&tutorialIsFullscreen()){
        const room=tutorialCard.getBoundingClientRect().bottom-tutorialViewPanel.getBoundingClientRect().bottom-TUTORIAL_CARD_PANEL_GAP_PX;
        if(room>tutorialCard.offsetHeight)tutorialCard.style.maxHeight=room+'px';
      }
    }
    const tutorialViewPanel=document.getElementById('viewPanel');
    if(window.ResizeObserver){const fitWatch=new ResizeObserver(fitTutorialCard);[tutorialContentBox,tutorialContentBox.firstElementChild,tutorialFeedback,tutorialViewPanel].forEach(el=>fitWatch.observe(el));}
    window.addEventListener('resize',fitTutorialCard);
    // Scrolled right away from the highlighted control (and anything else the card names)? Once the page stops
    // moving, glide back to it so the viewer never loses their place. Never while a finger or button is held down.
    let tutorialSnapTimer=0;
    const tutorialOnScreen=el=>{if(!el||!el.getClientRects().length)return false;const r=el.getBoundingClientRect();return r.bottom>40&&r.top<innerHeight-40;};
    function tutorialSnapBack(){
      if(tutorialCard.hidden||tutorialIsFullscreen())return;
      if(tutorialHolding){tutorialSnapTimer=setTimeout(tutorialSnapBack,600);return;}
      const step=tutorialStep(),blocker=tutorialBlocker();
      const els=blocker?[blocker.target]:[tutorialTarget,...tutorialRingList(step).map(r=>document.getElementById(r.id))];
      if(!els[0]||!els[0].getClientRects().length||els.some(tutorialOnScreen))return;
      scrollTutorialTarget(true);
      tutorialSpotlight.classList.remove('is-arriving','is-reached');void tutorialSpotlight.offsetWidth;tutorialSpotlight.classList.add('is-arriving');
    }
    window.addEventListener('scroll',()=>{
      if(tutorialCard.hidden)return;
      clearTimeout(tutorialSnapTimer);tutorialSnapTimer=setTimeout(tutorialSnapBack,1200);
    },{passive:true});
    // Slider dock: while less than SLIDER_DOCK_MIN_VISIBLE of the slider bar is on screen, the quick-controls box shows in
    // the 3D view (CSS: laptops and tablets only, never during a tour), so the sliders stay in reach beside both figures.
    const SLIDER_DOCK_MIN_VISIBLE=0.6;
    (()=>{const bar=document.querySelector('.sim-stage .controls'),plot=document.getElementById('orbitPlot');
      if(!bar||!plot||!window.IntersectionObserver)return;
      new IntersectionObserver(([entry])=>plot.classList.toggle('slider-dock',entry.intersectionRatio<SLIDER_DOCK_MIN_VISIBLE),
        {threshold:[0,SLIDER_DOCK_MIN_VISIBLE,1],rootMargin:'-56px 0px 0px 0px'}).observe(bar);})();
    const sandboxInputs=SANDBOX_SLIDERS.map(slider=>slider.input);
    // The "before" line: the curve is copied as a slider is grabbed (or first nudged from the keyboard), shown once it
    // moves, and cleared CURVE_GHOST_HOLD_MS after it is let go, or at once when the galaxy or model changes.
    const curveGhostSliders=[massSlider,scaleSlider,...sandboxInputs];
    let curveGhostArmed=false,curveGhostTimer=0,curveGhostFadeFrame=0;
    // Eases the band's opacity to `to` over ms, then calls done. A Plotly.restyle per frame redrew the whole chart
    // (15-25 ms each), which made slider drags stutter, so each frame sets the band's SVG group opacity directly and
    // keeps the trace's own opacity in step for the chart's next full redraw.
    function fadeCurveGhost(to,ms,done){
      cancelAnimationFrame(curveGhostFadeFrame);
      const plot=document.getElementById('curvePlot'),trace=plot.data[plot.data.length-1],from=curveGhost.fade,t0=performance.now();
      if(calmMotion())ms=0;
      (function step(now){
        const t=ms?Math.min(1,(now-t0)/ms):1;
        curveGhost.fade=trace.opacity=from+(to-from)*t*(2-t);
        const group=plot.querySelector('.tracecurveGhost'); // Plotly names each trace's group 'trace' + its uid
        if(group)group.style.opacity=curveGhost.fade;
        if(t<1)curveGhostFadeFrame=requestAnimationFrame(step);else if(done)done();
      })(t0);
    }
    // Puts the copied line into the band's trace, still transparent. This full restyle costs ~30 ms, so it runs as the
    // slider is grabbed, before anything moves, rather than on the first step of the drag.
    function loadCurveGhost(){
      const plot=document.getElementById('curvePlot'),t=curveGhostTrace(); // restyle reads an array as one value per trace, so each data array is wrapped
      Plotly.restyle(plot,{visible:true,opacity:curveGhost.fade,x:[t.x],y:[t.y],text:[t.text],'line.color':t.line.color,'textfont.color':t.textfont.color},[plot.data.length-1]);
    }
    function setCurveGhost(on){
      const plot=document.getElementById('curvePlot'),ghost=plot.data[plot.data.length-1];
      if(!on){cancelAnimationFrame(curveGhostFadeFrame);curveGhost.leaving=false;curveGhost.visible=false;curveGhost.fade=0;Plotly.restyle(plot,{visible:false,opacity:0},[plot.data.length-1]);return;}
      // Not loaded on grab: re-grabbed while the old band was fading out, or the chart was rebuilt since.
      if(curveGhost.leaving||ghost.visible!==true)loadCurveGhost();
      curveGhost.leaving=false;curveGhost.visible=true;
      fadeCurveGhost(1,CURVE_GHOST_FADE_IN_MS);
    }
    // gently: fade out (after the hold); otherwise (new galaxy or model) clear at once.
    function clearCurveGhost(gently){
      clearTimeout(curveGhostTimer);curveGhostArmed=false;
      if(!curveGhost.visible)return;
      if(gently===true){curveGhost.leaving=true;fadeCurveGhost(0,CURVE_GHOST_FADE_OUT_MS,()=>setCurveGhost(false));}
      else setCurveGhost(false);
    }
    function armCurveGhost(e){
      const slider=tutorialRealOf(e.target)||e.target;
      if(!curveGhostSliders.includes(slider)||e.type==='keydown'&&curveGhost.visible&&!curveGhost.leaving)return;
      const halo=slider===massSlider||slider===scaleSlider,line=document.getElementById('curvePlot').data[halo?3:1];
      curveGhost.x=line.x.slice();curveGhost.y=line.y.slice();curveGhost.rgb=halo?'255,174,92':'95,208,224';
      clearTimeout(curveGhostTimer);curveGhostArmed=true;
      if(!curveGhost.visible){curveGhost.fade=0;loadCurveGhost();}
    }
    window.addEventListener('pointerdown',armCurveGhost,{capture:true,passive:true});
    window.addEventListener('keydown',armCurveGhost,{capture:true,passive:true});
    curveGhostSliders.forEach(slider=>{
      slider.addEventListener('input',()=>{if(curveGhostArmed&&(!curveGhost.visible||curveGhost.leaving))setCurveGhost(true);clearTimeout(curveGhostTimer);});
      slider.addEventListener('change',()=>{clearTimeout(curveGhostTimer);curveGhostTimer=setTimeout(()=>clearCurveGhost(true),CURVE_GHOST_HOLD_MS);});
    });
    ['galaxychange','galaxymodechange'].forEach(type=>document.addEventListener(type,clearCurveGhost));
    document.getElementById('mondToggle').addEventListener('change',clearCurveGhost);
    [massSlider,scaleSlider,...sandboxInputs].forEach(slider=>{
      slider.addEventListener('pointerdown',()=>tutorialSpotlight.classList.add('is-interacting'));
      slider.addEventListener('change',updateTutorialSpotlight);
    });
    // The stability step is done once the halo sliders have pushed the concentration outside the realistic range.
    function checkStabilityStep(){
      const state=stabilityReport().state;
      if(state==='diffuse'||state==='dense')completeTutorialAction('sbStability','Warning shown: this halo is outside the range seen in simulated halos.');
    }
    massSlider.addEventListener('input',()=>{
      const value=Number(massSlider.value);
      const crossedZero=(value===0)!==(tutorialLastMass===0);
      if(!mondMode){
        if(!tutorialCard.hidden&&tutorialTour==='main'&&value===0&&!tutorialShortcutUnlocked){
          tutorialShortcutUnlocked=true;
          visibleMatterOnly.hidden=false;
          visibleMatterOnly.classList.add('tutorial-reveal');
        }
        if(value===0)completeTutorialAction('removeHalo','Halo removed: the orange line now shows visible matter only.');
        checkStabilityStep();
      }
      tutorialLastMass=value;
      if(crossedZero)refreshTutorialGuidance();
    });
    // Scrolling waits until the slider is released, so the page never jumps mid-drag.
    massSlider.addEventListener('change',tutorialRecheck);
    // 'MOND's one dial': part 1 is done once a0 reaches the left end of its track (about ten times below the measured value).
    mondA0Slider.addEventListener('input',()=>{if(Number(mondA0Slider.value)<=Number(mondA0Slider.min)+TOUR_A0_LOW_DEX)tutorialFlags.a0Low=true;});
    mondA0Slider.addEventListener('change',tutorialRecheck);
    scaleSlider.addEventListener('input',()=>{
      const value=Number(scaleSlider.value);
      if(!mondMode&&value!==tutorialLastScale){
        // 'Move the scale radius both ways': done once it has gone at least TOUR_SCALE_MOVE_KPC left of where the
        // card started (or the track's left end), then that far back right from the lowest point (or the right end).
        tutorialScaleSeen[1]=Math.min(tutorialScaleSeen[1],value);
        const down=tutorialScaleDown(tutorialScaleSeen),up=down&&(value-tutorialScaleSeen[1]>=TOUR_SCALE_MOVE_KPC||value>=Number(scaleSlider.max));
        if(down&&up)completeTutorialAction('haloShape','Both ways: the same mass, arranged differently.');
        else if(down&&tutorialStep().id==='haloShape')renderTutorialTry();
        checkStabilityStep();
      }
      tutorialLastScale=value;
    });
    document.querySelectorAll('#haloMetrics .halo-metric').forEach(metric=>{
      metric.addEventListener('explainerread',()=>{tutorialFlags[metric.id]=true;});
    });
    visibleMatterOnly.addEventListener('click',()=>{
      if(!mondMode)completeTutorialAction('removeHalo','Halo removed: the orange line now shows visible matter only.');
      tutorialLastMass=Number(massSlider.value);
      tutorialRecheck();
    });
    document.getElementById('applyObservedFit').addEventListener('click',()=>{
      tutorialFlags.typical=true;
      tutorialLastMass=Number(massSlider.value);
      tutorialLastScale=Number(scaleSlider.value);
      tutorialRecheck();
    });
    timeSlider.addEventListener('input',()=>{tutorialLastTime=Number(timeSlider.value);});
    // Opening View, or a layer or camera button, can clear what a step was waiting for.
    viewToggle.addEventListener('click',tutorialRecheck);
    ['toggleGas','toggleHalo','toggleOrbits','toggleEjection','toggleMondZone','viewFaceOn','viewEdgeOn','viewReset'].forEach(id=>document.getElementById(id).addEventListener('click',()=>{requestRender();refreshTutorialGuidance();}));
    fullHaloBtn.addEventListener('click',()=>{tutorialFlags.fullHalo=true;});
    // Restart (fullscreen corner panel): back to 0 Myr and play, so a new halo can be watched from the start.
    document.getElementById('fsRestart').addEventListener('click',()=>{tutorialFlags[Number(massSlider.value)===0?'restart0':'restartHalo']=true;onSliderInput(0);setPlaying(true);});
    document.getElementById('mlInfoBtn').addEventListener('explainerread',()=>completeTutorialAction('ml','Explainer read.'));
    // 'Drag Disk (or Gas) mass up and down': done once it has moved at least TOUR_BOTH_WAYS_FRACTION of the track each way
    // from where the card started (or reached that end of the track).
    const TOUR_BOTH_WAYS_FRACTION=0.05;
    function sandboxBothWays(input){
      const v=Number(input.value),lo=Number(input.min),hi=Number(input.max),start=tutorialStart[input.id]??v,move=(hi-lo)*TOUR_BOTH_WAYS_FRACTION;
      const seen=tutorialSbSeen[input.id]||(tutorialSbSeen[input.id]=[start,start]);
      seen[0]=Math.min(seen[0],v);seen[1]=Math.max(seen[1],v);
      return{down:start<=lo||seen[0]<start&&seen[0]<=Math.max(lo,start-move),up:start>=hi||seen[1]>start&&seen[1]>=Math.min(hi,start+move)};
    }
    const SANDBOX_STEP_FEEDBACK={
      sbDiskMass:['sbDisk','Disk mass changed: the typical halo followed it.'],
      sbGasMass:['sbGas','Gas mass changed: the curve moves most far out, where the gas reaches beyond the stars.']
    };
    sandboxInputs.forEach(input=>input.addEventListener('input',()=>{
      const feedback=SANDBOX_STEP_FEEDBACK[input.id];
      if(feedback&&!tutorialCard.hidden&&tutorialStep().id===feedback[0]){
        const dir=tutorialFlags[input.id+'Dir']=sandboxBothWays(input);
        if(dir.down&&dir.up)completeTutorialAction(feedback[0],feedback[1]);else renderTutorialTry();
      }
      if(input.id==='sbBulgeMass'&&Number(input.value)>0)completeTutorialAction('sbBulge','Bulge added: the inner orbits speed up.');
      completeTutorialAction('sbSummary','Totals updated: the typical halo follows the mass of the stars.');
    }));
    window.addEventListener('pointerup',()=>tutorialSpotlight.classList.remove('is-interacting'));
    window.addEventListener('pointercancel',()=>tutorialSpotlight.classList.remove('is-interacting'));
    mondToggle.addEventListener('change',()=>{
      if(mondMode)completeTutorialAction('mond',tutorialStart.haloChi!=null
        ?`MOND chosen. Compare its χ²ᵣ in the yellow box with your halo’s ${tutorialStart.haloChi.toFixed(1)}. Plain MOND tunes nothing to this galaxy; the halo tuned two values.`
        :'MOND selected: no halo, modified gravity instead.');
      tutorialRecheck();
    });
    bestFitToggle.addEventListener('change',()=>{
      if(bestFitToggle.checked)completeTutorialAction('bestFit','Best fits on: each model has re-tuned the mass-to-light ratio, distance and tilt, paying points for each step away from SPARC’s values.');
    });
    document.getElementById('tutorialStart').addEventListener('click',()=>startTutorial('main'));
    document.getElementById('tutorialWelcomeSkip').addEventListener('click',()=>tutorialWelcome.close());
    tutorialLaunch.addEventListener('click',()=>startTutorial(galaxyMode==='custom'?'sandbox':'main'));
    document.getElementById('fullTourButton').addEventListener('click',()=>{if(galaxyMode==='custom')setGalaxyMode('preset');startTutorial('main',true);});
    // Chose to explore without the tour at the end of The two ideas: the Simulator doesn't offer it again.
    document.getElementById('exploreAlone').addEventListener('click',()=>{tourOffered=true;});
    document.getElementById('tutorialSkip').addEventListener('click',endTutorial);
    tutorialBack.addEventListener('click',()=>{if(tutorialIndex>0)goTutorialStep(tutorialIndex-1,-1);});
    tutorialNext.addEventListener('click',()=>{
      if(tutorialIndex===tutorialSteps.length-1){
        const nextTour=tutorialFull&&FULL_TOUR[FULL_TOUR.indexOf(tutorialTour)+1];
        if(!nextTour){endTutorial();showTutorialDone();return;}
        // The sandbox tour ends in fullscreen but Wrapping up is on the page: leave fullscreen first, and start the
        // next tour only once the exit has finished, so it never opens half-way through the switch.
        if(!tutorialIsFullscreen()||TOURS[nextTour].steps[0].fs){startTutorial(nextTour,true);return;}
        let started=false;const go=()=>{if(started)return;started=true;startTutorial(nextTour,true);};
        if(nativeFsElement()){document.addEventListener('fullscreenchange',()=>requestAnimationFrame(go),{once:true});setTimeout(go,600);}
        toggleFullscreen();
        if(!nativeFsElement())go();
        return;
      }
      goTutorialStep(tutorialIndex+1,1);
    });
    // Finishing a tour (Finish on its last card, not Skip) shows a short "Tutorial complete" celebration. It sits inside
    // the 3D view when that is fullscreen, so it is never hidden behind it, and closes on its button, a click outside
    // it, Esc, or by itself after TUTORIAL_DONE_MS.
    const tutorialDone=document.getElementById('tutorialDone'),TUTORIAL_DONE_MS=9000;let tutorialDoneTimer=0;
    function showTutorialDone(){
      (tutorialIsFullscreen()?orbitPlot:document.body).appendChild(tutorialDone);
      tutorialDone.classList.remove('is-leaving');tutorialDone.hidden=false;
      document.getElementById('tutorialDoneClose').focus({preventScroll:true});
      clearTimeout(tutorialDoneTimer);tutorialDoneTimer=setTimeout(closeTutorialDone,TUTORIAL_DONE_MS);
    }
    function closeTutorialDone(){
      if(tutorialDone.hidden||tutorialDone.classList.contains('is-leaving'))return;
      clearTimeout(tutorialDoneTimer);tutorialDone.classList.add('is-leaving');
      setTimeout(()=>{tutorialDone.hidden=true;tutorialDone.classList.remove('is-leaving');},calmMotion()?0:400);
    }
    document.getElementById('tutorialDoneClose').addEventListener('click',closeTutorialDone);
    tutorialDone.addEventListener('click',e=>{if(e.target===tutorialDone)closeTutorialDone();});
    document.addEventListener('keydown',e=>{if(e.key==='Escape'&&!tutorialDone.hidden){e.stopPropagation();closeTutorialDone();}},{capture:true});
    // The main tour's last step offers the sandbox tour; pressing it opens the Custom Sandbox.
    tutorialMore.addEventListener('click',()=>startTutorial('sandbox'));
    // Left/Right arrows: move between tour cards while the tour is open; otherwise, in fullscreen only, step the
    // simulation time by ARROW_TIME_STEP_MYR (hold to scrub).
    // While the tour is open, Left/Right always turn the card, even when the last control used (a slider, the Galaxy
    // menu, a button) still has focus; only a box being typed in keeps them. Up/Down still move a focused slider.
    // Runs in the capture phase so the focused control never sees the key as well.
    const ARROW_TIME_STEP_MYR=50;
    document.addEventListener('keydown',e=>{
      if(e.altKey||e.ctrlKey||e.metaKey||e.shiftKey)return;
      if(e.key!=='ArrowLeft'&&e.key!=='ArrowRight')return;
      const el=e.target instanceof Element?e.target:null;
      const dir=e.key==='ArrowRight'?1:-1;
      if(!tutorialCard.hidden){
        if(el&&el.closest('textarea,[contenteditable]:not([contenteditable="false"]),input:not([type=range],[type=checkbox],[type=radio],[type=button],[type=submit])'))return;
        e.preventDefault();e.stopPropagation();
        if(!e.repeat)(dir>0?tutorialNext:tutorialBack).click();
        return;
      }
      if(el&&el.closest('input,select,textarea,button,a,summary,[contenteditable]:not([contenteditable="false"]),[role="slider"],[role="radio"]'))return;
      if(tutorialIsFullscreen()){
        e.preventDefault();
        onSliderInput(simTime+dir*ARROW_TIME_STEP_MYR);
      }
    },true);
    // The tour is offered the first time the Simulator page opens in each page load (a refresh or new tab offers it
    // again; Will's choice), not over the opening story. Nothing is stored between visits.
    let tourOffered=false;
    document.addEventListener('pagechange',e=>{
      tutorialRecheck();
      if(e.detail.page==='simulator'&&!tourOffered&&tutorialCard.hidden){tourOffered=true;tutorialWelcome.showModal();}
    });
    followHash(location.hash);
  </script>
</body>
</html>
"""


def join_names(names: list[str]) -> str:
    """Join names for prose: 'A', 'A and B', 'A, B and C'."""
    if len(names) < 2:
        return "".join(names)
    return ", ".join(names[:-1]) + " and " + names[-1]


def tuned_count_text(galaxies: list[dict[str, Any]], model: str, fit_key: str) -> str:
    """k for one best fit across the presets, e.g. '5 (6 for NGC 7331)'. Matches tunedCount (page JS)."""
    counts = {g["name"]: MODEL_TUNED_VALUES[model] + g["best_fit"][fit_key]["tuned_settings"] for g in galaxies}
    usual = max(set(counts.values()), key=list(counts.values()).count)
    others = sorted({k for k in counts.values() if k != usual})
    extra = "; ".join(f"{k} for {join_names([n for n, c in counts.items() if c == k])}" for k in others)
    return f"{usual} ({extra})" if extra else str(usual)


def galaxy_images() -> dict[str, dict[str, str]]:
    """Each preset's photo as a WebP data URI and its survey, keyed by SPARC id; a preset with no photo is left out.

    The page shows them at 118 px, so they are shrunk to GALAXY_PHOTO_PX (sharp on 2x screens) to keep the page light.
    The originals in GALAXY_IMAGE_DIR are not changed.
    """
    images = {}
    for preset in GALAXY_PRESETS:
        path = GALAXY_IMAGE_DIR / f"{preset.sparc_id}.jpg"
        if path.is_file():
            with Image.open(path) as photo:
                photo = photo.convert("RGB")
                photo.thumbnail((GALAXY_PHOTO_PX, GALAXY_PHOTO_PX), Image.LANCZOS)
                buffer = io.BytesIO()
                photo.save(buffer, "WEBP", quality=GALAXY_PHOTO_QUALITY, method=6)
            images[preset.sparc_id] = {
                "src": "data:image/webp;base64," + base64.b64encode(buffer.getvalue()).decode("ascii"),
                "survey": preset.photo_survey,
            }
    return images


def aic_example_html(galaxies: list[dict[str, Any]]) -> str:
    """Method's worked AIC example: the default galaxy's two best realistic fits, from the same numbers as the Scorecard."""
    fits = next(g for g in galaxies if g["id"] == DEFAULT_PRESET.sparc_id)["best_fit"]
    halo, mond = fits["nfw"], fits["mond"]
    k_halo, k_mond = AIC_OWN_VALUES["nfw"], AIC_OWN_VALUES["mond"]
    aic_halo = halo["chi2"] + halo["penalty"] + 2 * k_halo
    aic_mond = mond["chi2"] + mond["penalty"] + 2 * k_mond
    gap = abs(aic_mond - aic_halo)
    winner = "The halo" if aic_halo < aic_mond else "MOND"
    strength = "decisively" if gap > AIC_STRONG_GAP else ("narrowly" if gap >= AIC_TIE_GAP else "too close to call")
    return (f"<p><b>Example.</b> {escape(DEFAULT_PRESET.name)}, best realistic fits. Halo: \\(\\chi^2\\) {halo['chi2']:.1f} + "
            f"\\(P\\) {halo['penalty']:.1f} + {2 * k_halo} = {aic_halo:.1f}. MOND: {mond['chi2']:.1f} + {mond['penalty']:.1f} + "
            f"{2 * k_mond} = {aic_mond:.1f}. {winner} is {gap:.1f} points lower, so it wins {strength}.</p>")


def main() -> None:
    if not SPARC_PATH.is_file():
        raise FileNotFoundError(f"Missing SPARC table: {SPARC_PATH}")

    galaxy_info = load_galaxy_info()
    galaxies = [build_galaxy_record(preset, galaxy_info) for preset in GALAXY_PRESETS]
    galaxies_js = render_galaxies_js(galaxies)
    GALAXIES_JS_PATH.write_text(galaxies_js, encoding="utf-8")
    payload = {
        "upsilon_disk": UPSILON_DISK,
        "upsilon_bulge": UPSILON_BULGE,
        "default_galaxy_id": DEFAULT_PRESET.sparc_id,
        "stable_concentration": list(STABLE_CONCENTRATION),
        "galaxy_images": galaxy_images(),
        "model_tuned_values": MODEL_TUNED_VALUES,
        "aic_gaps": [AIC_TIE_GAP, AIC_STRONG_GAP],
        "all_sparc": all_sparc_scores(galaxies),
        "particle_model": {
            "base_count": BASE_STAR_COUNT,
            "min_count": MIN_STAR_COUNT,
            "max_count": MAX_STAR_COUNT,
            "count_exponent": STAR_COUNT_EXPONENT,
            "ejection_factor": EJECTION_RADIUS_FACTOR,
            "softening_kpc": list(SOFTENING_RANGE_KPC),
        },
    }
    html = HTML_TEMPLATE.replace(
        "__DATA_JSON__",
        json.dumps(payload, separators=(",", ":"), allow_nan=False).replace("</", "<\\/"),
    )
    # The deployed site is index.html alone, so the galaxies.js code is inlined into it.
    html = html.replace("__GALAXIES_JS__", galaxies_js.replace("</", "<\\/"))
    html = html.replace("__DEFAULT_GALAXY_NAME__", escape(DEFAULT_PRESET.name))
    html = html.replace(
        "__GALAXY_NAMES__", escape(join_names([preset.name for preset in GALAXY_PRESETS]))
    )
    html = html.replace("__FRAME_MAX__", "1000")
    html = html.replace("__PLOTLY_URL__", PLOTLY_URL)
    html = html.replace("__MOND_FORMULA_ROWS__", mond_formula_table(galaxies, galaxy_info))
    html = html.replace("__K_NFW_FIT__", escape(tuned_count_text(galaxies, "nfw", "nfw")))
    html = html.replace("__K_MOND_FIT__", escape(tuned_count_text(galaxies, "mondBest", "mond")))
    html = html.replace("__FIT_LIMIT_SIGMA__", f"{FIT_LIMIT_SIGMA:g}")
    html = html.replace("__AIC_EXAMPLE__", aic_example_html(galaxies))
    # Method's limits table, from the same constants the fits use.
    ml_spread = 10 ** (FIT_LIMIT_SIGMA * UPSILON_SCATTER_DEX)
    c_spread = 10 ** (FIT_LIMIT_SIGMA * HALO_CONCENTRATION_SCATTER_DEX)
    html = html.replace("__ML_DISK_RANGE__", f"{UPSILON_DISK / ml_spread:.2f} to {UPSILON_DISK * ml_spread:.2f}")
    html = html.replace("__ML_BULGE_RANGE__", f"{UPSILON_BULGE / ml_spread:.2f} to {UPSILON_BULGE * ml_spread:.2f}")
    html = html.replace("__C_RANGE__", f"{1 / c_spread:.1f} to {c_spread:.1f}")
    OUTPUT_PATH.write_text(html, encoding="utf-8")
    write_snapshot(HTML_TEMPLATE)  # the wording, for Will's site text editor
    size_mb = OUTPUT_PATH.stat().st_size / (1024 * 1024)
    print(f"Generated {OUTPUT_PATH.name} ({size_mb:.2f} MiB) and {GALAXIES_JS_PATH.name}")
    print(f"Embedded {len(galaxies)} SPARC galaxies; site text in {SNAPSHOT_PATH.relative_to(BASE_DIR)}")
    for galaxy in galaxies:
        std, nfw, mond = (galaxy["best_fit"][key] for key in ("nfw_standard", "nfw", "mond"))
        print(
            f"  {galaxy['name']}: {len(galaxy['rotation']['radius_kpc'])} points; "
            f"NFW standard M200={std['m200_msun']:.3g} Msun, rs={std['scale_radius_kpc']:.1f} kpc, chi2={std['chi2']:.1f}; "
            f"NFW best M200={nfw['m200_msun']:.3g} Msun, rs={nfw['scale_radius_kpc']:.1f} kpc, chi2={nfw['chi2']:.1f}; "
            f"MOND a0={mond['a0_ms2']:.3g}, chi2={mond['chi2']:.1f}"
        )


if __name__ == "__main__":
    main()