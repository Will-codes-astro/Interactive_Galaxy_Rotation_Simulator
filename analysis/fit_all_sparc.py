"""Score every SPARC galaxy with the site's own models and fits: the Scorecard's "All 175 galaxies" panel.

For each of SPARC's 175 galaxies this runs exactly what the site runs for its four presets (the generator's
fit_nfw, fit_mond and _chi_squared, with the same realistic limits) and records chi-squared, N, k and
chi2_r = chi2 / (N - k) for five models:

    visible        visible matter only, SPARC's standard M/L, distance and tilt (k = 0)
    mond_plain     MOND at the measured a0 with the standard values (k = 0)
    nfw_standard   NFW halo fitted with the standard values (k = 2)
    nfw            NFW best realistic fit (k = 2 + settings tuned)
    mond           MOND best realistic fit (k = 1 + settings tuned)

A galaxy with N - k <= 0 has no chi2_r for that model (too few points for the values tuned).

The summary gives, per model, the median chi2_r and how many galaxies score close (< 2), rough (2-10) or poor
(> 10), for the whole sample and for groups by Hubble type and by stellar mass. The median is used, not the mean:
chi2_r runs from below 1 to over 1000, so a mean is set by the few worst galaxies (both are written, so the
difference can be seen). Group edges are presentation choices, not published classes (see docs/PHYSICS.md).

Galaxies are only scored, never shown in the 3D view. Output: results/sparc_all_fits.json, read by the generator.
Run from the project root (about 3 minutes on 8 cores): python analysis/fit_all_sparc.py
"""

import json
import statistics
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

from sparc_data import ROOT, load_galaxy_info, load_table

sys.path.insert(0, str(ROOT))
import generate_interactive_html as site  # noqa: E402  (needs ROOT on the path)

OUTPUT_PATH = ROOT / 'results' / 'sparc_all_fits.json'
MODELS = ('visible', 'mond_plain', 'nfw_standard', 'nfw', 'mond')
# Verdict cut-offs: the site's own rule of thumb (fitVerdict in the page): close below 2, poor above 10.
CLOSE_BELOW = 2.0
POOR_ABOVE = 10.0
# Stellar mass is estimated as STELLAR_ML x L[3.6], the rough estimate the galaxy profile card uses (it ignores the
# bulge's higher M/L). Group edges in Msun: a presentation choice, one decade apart.
STELLAR_ML = site.UPSILON_DISK
MASS_GROUPS = (
    ('dwarf', 'Dwarf', 'under 0.5 billion Suns of stars', 0.0, 0.5e9),
    ('small', 'Small', '0.5 to 5 billion', 0.5e9, 5e9),
    ('medium', 'Medium', '5 to 50 billion', 5e9, 50e9),
    ('giant', 'Giant', 'over 50 billion', 50e9, float('inf')),
)
# Hubble type T from SPARC Table 1 (0 = S0, 1 = Sa ... 10 = Im, 11 = BCD), grouped (a presentation choice).
TYPE_GROUPS = (
    ('early', 'Big-bulge spirals', 'S0 to Sb', 0, 3),
    ('late', 'Loose spirals', 'Sbc to Sd', 4, 7),
    ('irregular', 'Irregulars and dwarfs', 'Sdm, Sm, Im and BCD', 8, 11),
)
# SPARC's quality flag: 1 high, 2 medium, 3 low (Lelli, McGaugh & Schombert 2016, Table 1).
LOW_QUALITY_FLAG = 3


def score_galaxy(name):
    """All five models' chi-squared for one galaxy, as the site would score it."""
    info = load_galaxy_info()[name.upper()]
    rotation = site.load_sparc_galaxy(name)['rotation']
    n = len(rotation['radius_kpc'])
    standard = [lo for lo, _ in site._standard_settings(info)]
    a0 = site.MOND_A0_MEASURED_MS2
    # Never shown on the sliders, so the halo search is the wider published one and nothing is snapped.
    nfw_standard = site.fit_nfw(rotation, info, site._standard_settings(info), display=False)
    nfw = site.fit_nfw(rotation, info, display=False)
    mond = site.fit_mond(rotation, info)
    fits = {
        'visible': (site._chi_squared(rotation, info, standard, lambda v, r: v), site.MODEL_TUNED_VALUES['visible'], {}, 0.0),
        'mond_plain': (site._chi_squared(rotation, info, standard, lambda v, r: site._mond_velocity(v, r, a0)),
                       site.MODEL_TUNED_VALUES['mond'], {}, 0.0),
        'nfw_standard': (nfw_standard['chi2'], site.MODEL_TUNED_VALUES['nfw'], nfw_standard['at_limit'], nfw_standard['penalty']),
        'nfw': (nfw['chi2'], site.MODEL_TUNED_VALUES['nfw'] + nfw['tuned_settings'], nfw['at_limit'], nfw['penalty']),
        'mond': (mond['chi2'], site.MODEL_TUNED_VALUES['mondBest'] + mond['tuned_settings'], mond['at_limit'], mond['penalty']),
    }
    scores = {}
    for model, (chi2, k, at_limit, penalty) in fits.items():
        scores[model] = {
            'chi2': round(chi2, 3),
            'penalty': round(penalty, 3),  # points paid for moving values from their typical ones (added to AIC)
            'k': k,
            'chi2_r': round(chi2 / (n - k), 4) if n > k else None,
            'at_limit': sorted(at_limit),
        }
    return {
        'name': name,
        'hubble_type': int(info.hubble_type),
        'stellar_mass_msun': round(STELLAR_ML * info.lum_36_1e9_lsun * 1e9, -6),
        'quality': int(info.quality_flag),
        'n_points': n,
        'scores': scores,
    }


def verdict_counts(values):
    return {
        'close': sum(v < CLOSE_BELOW for v in values),
        'rough': sum(CLOSE_BELOW <= v <= POOR_ABOVE for v in values),
        'poor': sum(v > POOR_ABOVE for v in values),
    }


def summarise(galaxies):
    """Median and mean chi2_r and verdict counts per model, for a list of scored galaxies."""
    out = {'galaxies': len(galaxies)}
    for model in MODELS:
        values = [g['scores'][model]['chi2_r'] for g in galaxies if g['scores'][model]['chi2_r'] is not None]
        out[model] = {
            'scored': len(values),
            'median_chi2_r': round(statistics.median(values), 3) if values else None,
            'mean_chi2_r': round(statistics.fmean(values), 3) if values else None,
            'counts': verdict_counts(values),
            'any_at_limit': sum(bool(g['scores'][model]['at_limit']) for g in galaxies),
            'at_limit_by_value': dict(sorted(Counter(name for g in galaxies for name in g['scores'][model]['at_limit']).items())),
        }
    return out


def main():
    names = sorted({row.name for row in load_table()})
    with ProcessPoolExecutor() as pool:
        galaxies = list(pool.map(score_galaxy, names))
    groups = {
        'type': [{'id': gid, 'label': label, 'detail': detail,
                  **summarise([g for g in galaxies if lo <= g['hubble_type'] <= hi])}
                 for gid, label, detail, lo, hi in TYPE_GROUPS],
        'mass': [{'id': gid, 'label': label, 'detail': detail,
                  **summarise([g for g in galaxies if lo <= g['stellar_mass_msun'] < hi])}
                 for gid, label, detail, lo, hi in MASS_GROUPS],
    }
    result = {
        'about': 'Every SPARC galaxy scored with the site\'s models and fits. Made by analysis/fit_all_sparc.py; '
                 'model results, not measurements. See docs/PHYSICS.md.',
        'settings': {
            'method': site.FIT_METHOD,
            'close_below': CLOSE_BELOW,
            'poor_above': POOR_ABOVE,
            'stellar_ml': STELLAR_ML,
        },
        'summary': {
            'all': summarise(galaxies),
            'without_low_quality': summarise([g for g in galaxies if g['quality'] != LOW_QUALITY_FLAG]),
            'groups': groups,
        },
        'galaxies': galaxies,
    }
    OUTPUT_PATH.write_text(json.dumps(result, indent=1) + '\n', encoding='utf-8')
    all_ = result['summary']['all']
    print(f'Scored {all_["galaxies"]} galaxies -> {OUTPUT_PATH.relative_to(ROOT)}')
    for model in MODELS:
        s = all_[model]
        print(f'  {model:13} median chi2_r {s["median_chi2_r"]:>8}  mean {s["mean_chi2_r"]:>9}  '
              f'close/rough/poor {s["counts"]["close"]}/{s["counts"]["rough"]}/{s["counts"]["poor"]}  '
              f'(scored {s["scored"]}, a value at a limit in {s["any_at_limit"]})')


if __name__ == '__main__':
    main()
