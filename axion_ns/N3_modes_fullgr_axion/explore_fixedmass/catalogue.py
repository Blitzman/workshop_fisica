"""Catalogue of the CompOSE stars of this folder (S1 contract, index of stored stars; lab notebook section 25).

The CompOSE star tables are not stored: a star is fixed by its EOS, nu_a and central pressure, and S1 rebuilds it in one shot (theta_c is
shot as usual), about 5 s instead of the Brent search on the mass (10-17 stars). This writes compose_stars.json from fmode.jsonl (no
axion) and pilot.jsonl (condensate): key 'EOS|nu_a|M' (nu_a = 0 without axion), value p_c (MeV fm^-3) and, for the record, M_total,
R and theta_c. fmode.py and pilot.py read it and skip the search when the key is there (--search forces it).
Usage: catalogue.py   (well under a second)
"""
import json
from pathlib import Path
HERE = Path(__file__).resolve().parent
FILE = HERE / 'compose_stars.json'


def key(eos, nu, mass):
    return f'{eos}|{0.0 if nu is None else float(nu):g}|{mass:.1f}'


def load():
    return json.load(open(FILE))['stars'] if FILE.exists() else {}


def main():
    stars = {}
    for l in open(HERE / 'fmode.jsonl'):
        r = json.loads(l)
        if r.get('kind') == 'compose' and 'p_c' in r:
            stars[key(r['eos'], None, round(r['M_msun'], 1))] = {'p_c': r['p_c'], 'M_total_msun': r['M_msun'], 'R_km': r['R_km']}
    for l in open(HERE / 'pilot.jsonl'):
        r = json.loads(l)
        if r.get('condensate') and 'p_c' in r:
            stars[key(r['eos'], r['nu_a'], r.get('mass', 1.4))] = {'p_c': r['p_c'], 'M_total_msun': r['M_total_msun'], 'R_km': r['R_km'],
                                                                   'theta_c': r['theta_c']}
    json.dump({'note': 'CompOSE stars (S1 compose.py, SLy4 outer crust, PCHIP, breaks with junction conditions) by EOS|nu_a (kHz, 0 = no '
                       'axion)|M_total (Msun); rebuild with StarLogP(nu_a or None, p0=p_c, eos=compose.load(EOS), p_frac=surface_p_frac)',
               'stars': dict(sorted(stars.items()))}, open(FILE, 'w'), indent=1)
    print(f'{len(stars)} stars -> {FILE.name}')


if __name__ == '__main__':
    main()
