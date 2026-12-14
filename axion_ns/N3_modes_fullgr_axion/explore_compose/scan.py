"""N3 (no axion, l = 2, Numba) on the CompOSE stars of 1.4 M_sun: |A_in| scan on real nu in [1, 12] kHz, Muller from every local minimum.
Usage: scan.py NAME [NAME ...] > scan_noaxion.jsonl (one JSON line per EOS; the 2026-12-14 output is scan_noaxion.jsonl)."""
import json, sys, time, tempfile
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import numpy as np
from scipy.optimize import brentq
from common.star_table import StarTable
from N3_modes_fullgr_axion import modes as MD
from N3_modes_fullgr_axion.systems import compile_flat, load_ext
from N3_modes_fullgr_axion.tables import LaurentTables
from S1_star_background import compose as CP, star as S
from S1_star_background.export import write_eos, write_star
from S1_star_background.star_logp import StarLogP

ROOT = HERE.parents[1]
MD.use_integrator('numba')
flat = compile_flat(load_ext(ROOT / 'D2_derive_nonradial' / 'outputs')[0])
d = Path(tempfile.mkdtemp())
star = lambda eos, q: StarLogP(None, p0=q, eos=eos, p_frac=CP.surface_p_frac(eos, q))
grid = np.arange(1.0, 12.0 + 1e-9, 0.02)
for name in sys.argv[1:]:
    t0 = time.time()
    eos = CP.load(name)
    p0 = brentq(lambda q: star(eos, q).M_stop / S.MSUN - 1.4, 5, 300, xtol=1e-8, rtol=1e-10)
    write_eos(d, 'test', eos)
    write_star(d, star(eos, p0), f'star_{name}', 'test')
    st = StarTable(d / f'eos_{eos.name}.csv', d / f'star_{name}.csv')
    tabs = LaurentTables(st, *flat)
    amp = np.array([abs(MD.incoming(st, tabs, MD.omega_of(nu), 2, dyn=False)) for nu in grid])
    mins = [grid[k] for k in range(1, len(grid) - 1) if amp[k] < amp[k - 1] and amp[k] < amp[k + 1]]
    roots = []
    for g in mins:
        try:
            z = MD.find_mode(st, tabs, g, dyn=False)
        except Exception as e:                                   # report, do not hide
            print(f'  {name}: Muller from {g:.2f} failed: {e}', flush=True)
            continue
        if 0.9 < z.real < 12.5 and not any(abs(z - q) < 1e-6 for q in roots):
            roots.append(z)
    roots.sort(key=lambda z: z.real)
    xM, xR = st.M / S.MSUN / 1.4, st.R / 10
    res = {'eos': name, 'p_c_MeV_fm3': p0, 'R_km': st.R, 'M_msun': st.M / S.MSUN, 'r_breaks_km': st.r_breaks,
           'f_AK98_kHz': 0.78 + 1.635 * np.sqrt(xM / xR**3), 'minima_kHz': mins, 'roots': [[z.real, z.imag] for z in roots],
           'seconds': round(time.time() - t0, 1)}
    print(json.dumps(res), flush=True)
