"""Work plan step 5 (lab notebook section 16): full-GR l = 2 f-mode at fixed mass, for the universal relations.

  * no axion: the six CompOSE EOSs (S1 compose.py, breaks with junction conditions) at M = 1.2, 1.4, 1.6, 1.8 M_sun, p_c by Brent on the mass
    as explore_compose/scan.py; f by Muller (dyn = False), seeded from the 1.4 M_sun root of scan_noaxion.jsonl scaled with sqrt(M/R^3);
  * the S1 fixed-mass stars (`python -m S1_star_background.run --fixed-mass 1.4`, outputs_fixedmass/): analytic BSk26 without axion
    (control) and with the condensate for each nu_a, f with delta theta (dyn) and background only (bg), seeded from N3's committed
    p_c = 100 roots (outputs/modes_axion.csv, read only).
Numba integrator (lab notebook section 11). Usage: fmode.py [--procs N] [--search] > fmode.jsonl   (about 1 minute on 12 cores)
"""
import argparse, csv, json, sys, tempfile, time
from multiprocessing import get_context
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np
from scipy.optimize import brentq
from common.star_table import StarTable
from N3_modes_fullgr_axion import modes as MD
from N3_modes_fullgr_axion.systems import compile_flat, load_ext
from N3_modes_fullgr_axion.tables import LaurentTables
from S1_star_background import compose as CP, star as S
from S1_star_background.export import write_eos, write_star
from S1_star_background.star_logp import StarLogP
import catalogue as CAT

MASSES = (1.2, 1.4, 1.6, 1.8)
FM = ROOT / 'S1_star_background' / 'outputs_fixedmass'
SCAN = {r['eos']: r for r in (json.loads(l) for l in open(HERE.parent / 'explore_compose' / 'scan_noaxion.jsonl') if l.startswith('{'))}
N3REF = {float(r['nu_a_kHz']): r for r in csv.DictReader(open(HERE.parent / 'outputs' / 'modes_axion.csv')) if r['mode'] == 'f'}
FLAT = None
CATALOGUE = {}                                         # compose_stars.json (catalogue.py): skip the mass search when present


def x_of(M, R):
    return np.sqrt((M / 1.4) / (R / 10) ** 3)


def find(st, tabs, guess, dyn):
    for k in (1.0, 0.97, 1.03, 0.94, 1.06):
        try:
            z = MD.find_mode(st, tabs, guess * k, dyn=dyn)
            if abs(z.real / guess - 1) < 0.15 and z.imag < 0:
                return [z.real, z.imag, guess * k]
        except RuntimeError:
            continue
    return None


def compose_job(name, M):
    t0 = time.time()
    eos = CP.load(name)
    star = lambda q: StarLogP(None, p0=q, eos=eos, p_frac=CP.surface_p_frac(eos, q))
    k = CAT.key(name, None, M)
    p0 = CATALOGUE[k]['p_c'] if k in CATALOGUE else brentq(lambda q: star(q).M_stop / S.MSUN - M, 5, 1500, xtol=1e-8, rtol=1e-10)
    d = Path(tempfile.mkdtemp())
    write_eos(d, 'test', eos)
    write_star(d, star(p0), 'star', 'test')
    st = StarTable(d / f'eos_{eos.name}.csv', d / 'star.csv')
    tabs = LaurentTables(st, *FLAT)
    s = SCAN[name]
    f14 = s['roots'][0][0]
    a = 0.78 / 1.635                                     # seed: nu_f(1.4) scaled along an AK-shaped line a + x
    guess = f14 * (a + x_of(st.M / S.MSUN, st.R)) / (a + x_of(s['M_msun'], s['R_km']))
    return {'kind': 'compose', 'eos': name, 'nu_a': None, 'p_c': p0, 'M_msun': st.M / S.MSUN, 'R_km': st.R,
            'f_bg': find(st, tabs, guess, False), 'seconds': round(time.time() - t0, 1)}


def s1_job(tag):
    t0 = time.time()
    st = StarTable(FM / 'eos_bsk26.csv', FM / f'{tag}.csv')
    tabs = LaurentTables(st, *FLAT)
    nu = st.nu_a if st.nu_a else None
    res = {'kind': 's1_bsk26', 'eos': 'BSk26 (analytic)', 'nu_a': nu, 'tag': tag, 'M_msun': st.Mt / S.MSUN, 'M_R_msun': st.M / S.MSUN,
           'R_km': st.R, 'theta_c': st.thc if nu else None}
    if nu is None:
        res['f_bg'] = find(st, tabs, float(N3REF[6.0]['gr0_re_kHz']), False)
    else:
        ref = N3REF[nu]
        res['f_dyn'] = find(st, tabs, float(ref['cp_re_kHz']), True)
        res['f_bg'] = find(st, tabs, float(ref['bg_re_kHz']), False)
    res['seconds'] = round(time.time() - t0, 1)
    return res


def run(job):
    try:
        return compose_job(*job[1:]) if job[0] == 'c' else s1_job(job[1])
    except Exception as e:                                   # report, do not hide
        return {'job': list(map(str, job)), 'error': repr(e)}


def main():
    global FLAT
    ap = argparse.ArgumentParser()
    ap.add_argument('--procs', type=int, default=12)
    ap.add_argument('--search', action='store_true', help='ignore compose_stars.json and search p_c on the mass')
    args = ap.parse_args()
    global CATALOGUE
    CATALOGUE = {} if args.search else CAT.load()
    MD.use_integrator('numba')
    FLAT = compile_flat(load_ext(ROOT / 'D2_derive_nonradial' / 'outputs')[0])
    man = json.load(open(FM / 'manifest.json'))['extra']
    tags = ['star_m14_noaxion'] + [f'star_m14_nua{k}' for k in man['stars'] if k != 'noaxion']
    jobs = [('s', t) for t in tags] + [('c', n, M) for n in CP.NAMES for M in MASSES]
    with get_context('fork').Pool(args.procs) as pool:
        for r in pool.imap_unordered(run, jobs):
            print(json.dumps(r), flush=True)


if __name__ == '__main__':
    main()
