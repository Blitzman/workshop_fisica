"""S1: benchmark stars from the literature, for consumers that check against published modes:  python -m S1_star_background.run --benchmark

  * star_lmi: the polytrope p = kappa eps^2 (eps = energy density, kappa = 1.3346e5 cgs) of 1.4 M_sun of Lindblom, Mendell and Ipser
    (1997, gr-qc/9704046) Table I, R = 14.45 km. The same construction as tests/test_lmi_polytrope.py (polytrope_energy, StarLogP, write_star),
    with p_c found by Brent on the mass. Used by N5 (energy balance of the l = 2 f-mode).

Writes eos_polytrope_kappa133460.csv and star_lmi.csv (+ .meta.json) into the output folder, and benchmark_manifest.json. The main outputs of S1
(BSk26 and the axion stars) are not touched.
"""
from pathlib import Path

from scipy.optimize import brentq

from common import artifacts as A
from common.checks import Timer, report

from . import star as S
from .eos_table import polytrope_energy
from .export import write_eos, write_star
from .star_logp import StarLogP

MODULE = 'S1_star_background'
LMI = {'kappa_cgs': 1.3346e5, 'M_msun': 1.4, 'R_km': 14.45}


def run_benchmark(out_dir, tol):
    out_dir, tm = Path(out_dir), Timer()
    eos = polytrope_energy(LMI['kappa_cgs'], S.KGEO)
    p0 = brentq(lambda q: StarLogP(None, p0=q, eos=eos).M_stop / S.MSUN - LMI['M_msun'], 30, 100, xtol=1e-10, rtol=1e-12)
    st = StarLogP(None, p0=p0, eos=eos)
    write_eos(out_dir, MODULE, eos)
    meta, dense = write_star(out_dir, st, 'star_lmi', MODULE, tol=tol)
    M, R = st.M_stop / S.MSUN, st.R_stop
    res = [(f'LMI (1997) polytrope: M = {M:.6f} M_sun, R = {R:.4f} km (paper: 1.4, 14.45 km)',
            abs(M - LMI['M_msun']) < 1e-6 and abs(R - LMI['R_km']) < 0.005, f'p_c = {p0:.10g} MeV/fm^3'),
           (f'Tabla de estado: la spline reproduce la solución dentro de {tol:g} (error {dense["interp_max_err"]:.1e})',
            dense['interp_max_err'] <= tol, '')]
    report('S1 benchmark: estrellas de la literatura', res)
    A.write_manifest(out_dir / 'benchmark_manifest.json', MODULE + '_benchmark',
                     artifacts=[out_dir / f'eos_{eos.name}.csv', out_dir / 'star_lmi.csv'], checks=res, seconds=tm.seconds(),
                     extra={'star_lmi': {'p0_MeV_fm3': p0, 'M_msun': M, 'R_km': R}})
    return res
