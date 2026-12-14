"""Background-only p1 of the axion stars, reseeded at the coupled p1 (the no-axion seed wandered to ~11 kHz for BSK22, BSK24, DD2).
Usage: p1bg.py BSK22 BSK24 DD2 (reads axion_raw.jsonl, writes axion.jsonl)."""
import json, sys, tempfile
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
D = HERE
MD.use_integrator('numba')
flat = compile_flat(load_ext(HERE.parents[1] / 'D2_derive_nonradial' / 'outputs')[0])
rows = {r['eos']: r for r in (json.loads(l) for l in open(D / 'axion_raw.jsonl') if l.startswith('{'))}
tmp = Path(tempfile.mkdtemp())
for name in sys.argv[1:]:
    r = rows[name]; p0 = r['p_c']; eos = CP.load(name); write_eos(tmp, 't', eos)
    write_star(tmp, StarLogP(6.0, p0=p0, eos=eos, p_frac=CP.surface_p_frac(eos, p0)), f'a{name}', 't')
    st = StarTable(tmp / f'eos_{eos.name}.csv', tmp / f'a{name}.csv'); tabs = LaurentTables(st, *flat)
    seed = r['p1_dyn'][0]
    z = MD.find_mode(st, tabs, seed, dyn=False)
    r['p1_bg'] = [z.real, z.imag, seed]
    print(f'{name}: p1_bg {z.real:.4f} {z.imag:+.3e} (seed {seed:.3f}); p1_dyn {r["p1_dyn"][0]:.4f}', flush=True)
with open(D / 'axion.jsonl', 'w') as f:
    for r in rows.values():
        f.write(json.dumps(r) + '\n')
