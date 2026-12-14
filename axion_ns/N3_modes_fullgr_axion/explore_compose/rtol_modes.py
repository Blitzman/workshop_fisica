"""SLy4 axion star (nu_a = 6, p_c of the no-axion 1.4 M_sun star) at S1 rtol 1e-8 and 1e-11: f and p1, dyn and bg."""
import sys, time, tempfile
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from common.star_table import StarTable
from N3_modes_fullgr_axion import modes as MD
from N3_modes_fullgr_axion.systems import compile_flat, load_ext
from N3_modes_fullgr_axion.tables import LaurentTables
from S1_star_background import compose as CP
from S1_star_background.export import write_eos, write_star
from S1_star_background.star_logp import StarLogP
MD.use_integrator('numba')
flat = compile_flat(load_ext(HERE.parents[1] / 'D2_derive_nonradial' / 'outputs')[0])
tmp = Path(tempfile.mkdtemp()); p0 = 84.75725892666057; eos = CP.load('SLY4'); write_eos(tmp, 't', eos)
res = {}
for rtol in (1e-8, 1e-11):
    t = time.time()
    sa = StarLogP(6.0, p0=p0, eos=eos, p_frac=CP.surface_p_frac(eos, p0), rtol=rtol)
    write_star(tmp, sa, f's{rtol:g}', 't')
    st = StarTable(tmp / f'eos_{eos.name}.csv', tmp / f's{rtol:g}.csv'); tabs = LaurentTables(st, *flat)
    res[rtol] = {f'{m}_{"dyn" if d else "bg"}': MD.find_mode(st, tabs, g, dyn=d) for m, g in (('f', 2.07), ('p1', 7.2)) for d in (True, False)}
    print(f'rtol {rtol:g}: mismatch {sa.decay_mismatch:+.1e}, M {sa.M_stop / 1.4766:.6f} R {st.R:.6f} ({time.time() - t:.0f} s)', flush=True)
for k in res[1e-8]:
    a, b = res[1e-8][k], res[1e-11][k]
    print(f'{k:7s} 1e-8: {a.real:.7f} {a.imag:+.4e}   1e-11: {b.real:.7f} {b.imag:+.4e}   dRe {b.real / a.real - 1:+.1e}  dIm {b.imag / a.imag - 1:+.1e}')
