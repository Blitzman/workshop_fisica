"""S1: BSk26 stars at fixed gravitational mass, with and without the condensate:  python -m S1_star_background.run --fixed-mass 1.4

For the universal-relation study (work plan step 5; lab notebook section 16). The central pressure is found by Brent on the mass, as in
benchmark.py for the LMI polytrope. The mass held fixed is the total gravitational mass: M_total (m at r_end, field energy of the tail
included) for a star with the condensate, M_stop for the star without axion (they are equal there). Each p_c trial shoots theta_c as usual.

Writes into outputs_fixedmass/ (NOT tracked by git; about 0.8 MB per star):
    eos_bsk26.csv, star_m<M>_noaxion.csv and star_m<M>_nua<nu>.csv (+ .meta.json), e.g. star_m14_nua6.csv for M = 1.4,
    manifest.json (p_c, M, M_total, R, theta_c per star; nu_a for which no condensate exists at that mass).
The main outputs/ of S1 are not touched.
"""
import time
from multiprocessing import get_context
from pathlib import Path

from scipy.optimize import brentq

from common import artifacts as A
from common.checks import Timer, report

from . import star as S
from .export import write_eos, write_star
from .star_logp import StarLogP

MODULE = 'S1_star_background'
P_BRACKET = (100.0, 80.0, 60.0, 40.0, 20.0)       # p_c (MeV fm^-3) walked from 100 DOWN until the mass changes sign (the condensate
P_UP = (160.0, 300.0)                            # vanishes at low p_c, so the walk stops at the first p_c without one); then up


def mtag(mass):
    return f'm{mass:g}'.replace('.', '')


def name_of(mass, nu):
    return f'star_{mtag(mass)}_' + ('noaxion' if nu is None else f'nua{nu:g}')


def _mass(nu, p0, kw):
    st = StarLogP(nu, p0=p0, **kw)
    return (st.M_total if nu else st.M_stop) / S.MSUN


def _solve(job):
    nu, mass, kw, out_dir, tol = job
    t0, n = time.time(), [0]

    def f(p0):
        n[0] += 1
        return _mass(nu, p0, kw) - mass
    try:
        lo, flo = P_BRACKET[0], f(P_BRACKET[0])
        for hi in (P_BRACKET[1:] if flo > 0 else P_UP):
            fhi = f(hi)
            if flo * fhi < 0:
                break
            lo, flo = hi, fhi
        else:
            return {'nu': nu, 'error': f'mass {mass} not bracketed in p_c {P_BRACKET + P_UP}'}
        p0 = brentq(f, lo, hi, xtol=1e-7, rtol=1e-12)
    except ValueError as e:                              # StarLogP: no condensate with theta_c >= 0.3 at some trial p_c
        return {'nu': nu, 'error': f'the condensate (theta_c >= 0.3) disappears before M reaches {mass} (last p_c tried with one: '
                                   f'{lo:g} MeV fm^-3, M - {mass} = {flo:+.4f}): {e}'}
    st = StarLogP(nu, p0=p0, **kw)
    name = name_of(mass, nu)
    meta, d = write_star(out_dir, st, name, MODULE, tol=tol)
    row = {'p0_MeV_fm3': p0, 'M_msun': st.M_stop / S.MSUN, 'M_total_msun': st.M_total / S.MSUN, 'R_km': st.R_stop,
           'trials': n[0], 'seconds': round(time.time() - t0, 1), 'interp_max_err': d['interp_max_err']}
    if nu:
        row.update({'theta_c': st.thc, 'delta_c': st.delta_c, 'decay_mismatch': st.decay_mismatch})
    return {'nu': nu, 'name': name, 'row': row}


def run_fixed_mass(out_dir, mass, nus, kw, tol, procs):
    out_dir, tm = Path(out_dir), Timer()
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / '.gitignore').write_text('*\n!.gitignore\n')
    write_eos(out_dir, MODULE)
    jobs = [(nu, mass, kw, out_dir, tol) for nu in [None] + sorted(nus)]
    with get_context('fork').Pool(max(1, min(procs, len(jobs)))) as pool:
        got = pool.map(_solve, jobs)
    stars, missing, arts = {}, {}, [out_dir / 'eos_bsk26.csv']
    for g in got:
        key = 'noaxion' if g['nu'] is None else f'{g["nu"]:g}'
        if 'error' in g:
            missing[key] = g['error']
            print(f'  {key}: {g["error"]}', flush=True)
            continue
        stars[key] = g['row']
        arts.append(out_dir / f'{g["name"]}.csv')
        r = g['row']
        print(f'  {key}: p_c={r["p0_MeV_fm3"]:.6f} M={r["M_msun"]:.6f} M_total={r["M_total_msun"]:.8f} R={r["R_km"]:.4f} '
              f'trials={r["trials"]} ({r["seconds"]} s)', flush=True)
    mkey = lambda r: r['M_total_msun']
    worst_m = max((abs(mkey(r) - mass) for r in stars.values()), default=float('nan'))
    worst_i = max((r['interp_max_err'] for r in stars.values()), default=float('nan'))
    res = [(f'Estrellas a masa fija M = {mass:g} M_sun: {len(stars)} de {len(jobs)} (peor |M - {mass:g}| = {worst_m:.1e} M_sun)',
            'noaxion' in stars and worst_m < 1e-7, '; '.join(f'{k}: {v}' for k, v in missing.items())),
           (f'Tablas de estado: la spline reproduce la solución dentro de {tol:g} (peor {worst_i:.1e})', worst_i <= tol, '')]
    report(f'S1 masa fija ({mass:g} M_sun)', res)
    A.write_manifest(out_dir / 'manifest.json', MODULE + '_fixed_mass', artifacts=arts, checks=res, seconds=tm.seconds(),
                     extra={'mass_msun': mass, 'mass_definition': 'M_total (m at r_end) with the condensate; M_stop without axion',
                            'stars': stars, 'missing': missing, 'nu_a_list': sorted(nus)})
    print(f'S1 fixed mass done in {tm.seconds()} s', flush=True)
    return res
