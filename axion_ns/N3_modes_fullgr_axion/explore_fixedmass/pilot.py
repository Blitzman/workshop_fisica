"""Matched pilot (lab notebook section 24): condensed CompOSE stars at total mass 1.4 Msun and their coupled f-mode.

EOSs BSK26 (tabulated, control against the analytic S1 star), DD2, SLY4, APR; nu_a = 4, 6, 10 kHz. S1 StarLogP with the CompOSE EOS
(SLy4 outer crust, PCHIP, breaks with junction conditions, lab notebook sections 10-12); p_c by Brent on M_total (tail energy
included), as fixed_mass.py; f with delta theta (dyn = True) by Muller with N3's Numba integrator, as fmode.py.
Usage: pilot.py [--procs N] [--only EOS:NU,...] >> pilot.jsonl ; then pilot.py --analyse  ->  pilot.md
Exploratory, not part of N3's contract. Preliminary.
"""
import argparse, json, runpy, sys, tempfile, time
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

EOSS = ('BSK26', 'DD2', 'SLY4', 'APR')
NUS = (4.0, 6.0, 10.0)
MASS = 1.4
ORD = {d['eos']: d for d in (json.loads(l) for l in open(HERE / 'fmode.jsonl'))
       if d['kind'] == 'compose' and abs(d['M_msun'] - MASS) < 1e-6}
FLAT = None


def find(st, tabs, guess):
    for k in (1.0, 0.97, 1.03, 0.94, 1.06, 1.10):
        try:
            z = MD.find_mode(st, tabs, guess * k, dyn=True)
            if abs(z.real / guess - 1) < 0.15 and z.imag < 0:
                return [z.real, z.imag, guess * k]
        except RuntimeError:
            continue
    return None


def job(arg):
    name, nu = arg
    t0, trials = time.time(), [0]
    eos = CP.load(name)
    star = lambda q: StarLogP(nu, p0=q, eos=eos, p_frac=CP.surface_p_frac(eos, q))
    out = {'eos': name, 'nu_a': nu}

    def f(q):
        trials[0] += 1
        return star(q).M_total / S.MSUN - MASS
    try:
        p_ord = ORD[name]['p_c']                       # the condensate lowers M at fixed p_c (section 12), so walk p_c up
        lo, flo = p_ord, f(p_ord)
        for hi in (p_ord * 1.15, p_ord * 1.35, p_ord * 1.7, p_ord * 2.2, p_ord * 3):
            fhi = f(hi)
            if flo * fhi < 0:
                break
            lo, flo = hi, fhi
        else:
            return {**out, 'error': 'mass not bracketed'}
        p0 = brentq(f, lo, hi, xtol=1e-7, rtol=1e-12)
    except ValueError as e:                            # StarLogP: no condensate with theta_c >= 0.3
        return {**out, 'condensate': False, 'error': repr(e)}
    sa = star(p0)
    d = Path(tempfile.mkdtemp())
    write_eos(d, 'pilot', eos)
    write_star(d, sa, 'star', 'pilot')
    st = StarTable(d / f'eos_{eos.name}.csv', d / 'star.csv')
    tabs = LaurentTables(st, *FLAT)
    o = ORD[name]
    guess = o['f_bg'][0] * 1.06                    # analytic BSk26 at 1.4 Msun: f rises 3.5-9 % with the condensate (section 16)
    out.update(condensate=True, p_c=p0, M_total_msun=st.Mt / S.MSUN, M_R_msun=st.M / S.MSUN, R_km=st.R, theta_c=st.thc,
               r_breaks_km=list(map(float, st.r_breaks)), decay_mismatch=sa.decay_mismatch, trials=trials[0],
               f_dyn=find(st, tabs, guess), seconds=round(time.time() - t0, 1))
    return out


def run(arg):
    try:
        return job(arg)
    except Exception as e:                             # report, do not hide
        return {'eos': arg[0], 'nu_a': arg[1], 'error': repr(e)}


def analyse():
    J = runpy.run_path(str(HERE / 'joint.py'), run_name='joint_lib')      # fits and inversion of section 21 (rewrites joint.*)
    recs = [json.loads(l) for l in open(HERE / 'pilot.jsonl') if l.startswith('{')]
    an = {r['nu_a']: r for r in (json.loads(l) for l in open(HERE / 'fmode.jsonl')) if r['kind'] == 's1_bsk26' and r.get('f_dyn')}
    eos = J['eos']
    L = ['# Matched pilot at 1.4 Msun (lab notebook section 24), preliminary', '',
         'Residuals (percent) against fits that leave the star\'s own EOS out (BSK26 and the analytic BSk26: the BSk family out).', '',
         '| EOS | nu_a | M_total | M(R) | R (km) | theta_c | nu_f (kHz) | tau_f (ms) | dnu | dtau | dtau given nu, M | Mahalanobis | M, R inverted |',
         '|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    Cinv = J['Cinv']
    rows = [('BSk26 analytic', r['nu_a'], {'M_total_msun': r['M_msun'], 'M_R_msun': r['M_R_msun'], 'R_km': r['R_km'], 'theta_c': r['theta_c'],
                                           'f_dyn': r['f_dyn']}) for nu, r in sorted(an.items()) if nu in NUS]
    rows += [(r['eos'], r['nu_a'], r) for r in sorted(recs, key=lambda r: (EOSS.index(r['eos']), r['nu_a']))]
    for name, nu, r in rows:
        if r.get('error') or not r.get('f_dyn'):
            L.append(f"| {name} | {nu:g} | {r.get('error', 'no f root')} |" + ' |' * 11)
            continue
        out = np.isin(eos, ['BSK22', 'BSK24', 'BSK26'] if 'BSK26' in name.upper() else [name])
        p = J['fit'](~out)
        n, t = r['f_dyn'][0], J['tau_ms'](r['f_dyn'][1])
        m, R = r['M_total_msun'], r['R_km']
        res = J['resid'](p, n, t, m, R)
        v = np.array([res['dnu'], res['dtau']])
        mi, ri = J['invert'](p, n, t)
        inv = f'{mi:.3f}, {ri:.3f}' + ('' if J['inside'](mi, ri) else ' (outside grid)') if np.isfinite(mi) else 'no solution'
        L.append(f"| {name} | {nu:g} | {m:.6f} | {r['M_R_msun']:.4f} | {R:.3f} | {r['theta_c']:.3f} | {n:.4f} | {t:.2f} | "
                 f"{100*res['dnu']:+.1f} | {100*res['dtau']:+.1f} | {100*res['dtau_given_nu_M']:+.1f} | {np.sqrt(v @ Cinv @ v):.1f} | {inv} |")
    L += ['', 'Ordinary controls at 1.4 Msun (fmode.jsonl): ' + '; '.join(f"{k} R = {v['R_km']:.3f} km, nu_f = {v['f_bg'][0]:.4f} kHz, "
          f"tau_f = {J['tau_ms'](v['f_bg'][1]):.2f} ms" for k, v in ORD.items() if k in EOSS)]
    (HERE / 'pilot.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


def main():
    global FLAT
    ap = argparse.ArgumentParser()
    ap.add_argument('--procs', type=int, default=12)
    ap.add_argument('--only', default=None, help='EOS:NU,... (e.g. SLY4:4)')
    ap.add_argument('--analyse', action='store_true')
    args = ap.parse_args()
    if args.analyse:
        return analyse()
    MD.use_integrator('numba')
    FLAT = compile_flat(load_ext(ROOT / 'D2_derive_nonradial' / 'outputs')[0])
    jobs = ([(e, float(n)) for e, n in (x.split(':') for x in args.only.split(','))] if args.only
            else [(e, n) for e in EOSS for n in NUS])
    with get_context('fork').Pool(min(args.procs, len(jobs))) as pool:
        for r in pool.imap_unordered(run, jobs):
            print(json.dumps(r), flush=True)


if __name__ == '__main__':
    main()
