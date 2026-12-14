"""N3 with the axion condensate on the CompOSE stars: nu_a = 6 kHz, p_c of the no-axion 1.4 M_sun star; f and p1 seeded from the no-axion roots,
dyn = True (axion perturbations) and dyn = False (background only). Usage: axion.py NAME [NAME ...] > axion_raw.jsonl; then p1bg.py."""
import json, sys, time, tempfile
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import numpy as np
from common.star_table import StarTable
from N3_modes_fullgr_axion import modes as MD
from N3_modes_fullgr_axion.systems import compile_flat, load_ext
from N3_modes_fullgr_axion.tables import LaurentTables
from S1_star_background import compose as CP, star as S
from S1_star_background.export import write_eos, write_star
from S1_star_background.star_logp import StarLogP

NU_A = 6.0
ROOT = HERE.parents[1]
D = HERE
MD.use_integrator('numba')
flat = compile_flat(load_ext(ROOT / 'D2_derive_nonradial' / 'outputs')[0])
rows = {r['eos']: r for r in (json.loads(l) for l in open(D / 'scan_noaxion.jsonl') if l.startswith('{'))}
tmp = Path(tempfile.mkdtemp())
for name in sys.argv[1:]:
    t0 = time.time()
    row = rows[name]
    p0 = row['p_c_MeV_fm3']
    eos = CP.load(name)
    sa = StarLogP(NU_A, p0=p0, eos=eos, p_frac=CP.surface_p_frac(eos, p0))
    write_eos(tmp, 't', eos)
    write_star(tmp, sa, f'a_{name}', 't')
    st = StarTable(tmp / f'eos_{eos.name}.csv', tmp / f'a_{name}.csv')
    tabs = LaurentTables(st, *flat)
    t1 = time.time()
    res = {'eos': name, 'nu_a': NU_A, 'p_c': p0, 'M_msun': st.M / S.MSUN, 'R_km': st.R, 'R0_km': row['R_km'], 'theta_c': st.thc,
           'r_breaks_km': st.r_breaks, 'decay_mismatch': sa.decay_mismatch, 't_star_s': round(t1 - t0, 1)}
    for mode, (re0, im0) in zip(('f', 'p1'), row['roots'][:2]):
        for dyn in (True, False):
            z, seed = None, None
            for k in (1.0, 1.04, 1.08, 1.15):                     # the condensate raises f and p1 (SLy4: +7 %, +14 %)
                try:
                    z, seed = MD.find_mode(st, tabs, re0 * k, dyn=dyn), re0 * k
                    break
                except RuntimeError:
                    continue
            res[f'{mode}_{"dyn" if dyn else "bg"}'] = None if z is None else [z.real, z.imag, seed]
        res[f'{mode}_noaxion'] = [re0, im0]
    res['t_modes_s'] = round(time.time() - t1, 1)
    print(json.dumps(res), flush=True)
