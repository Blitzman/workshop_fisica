"""Eigenfunctions of the N3 roots (no axion, l = 2): W (xi^r = e^{-lambda/2} r^{l-1} W) across the star, its nodes, and where the motion sits.
Same integration as modes.basis (SciPy DOP853, segments cut at the breaks), with t_eval; the two seeds are combined with X(R) = 0 as in modes.incoming."""
import json, sys, tempfile
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import numpy as np
from scipy.integrate import solve_ivp
from common.star_table import StarTable
from N3_modes_fullgr_axion import modes as MD
from N3_modes_fullgr_axion.systems import compile_flat, load_ext
from N3_modes_fullgr_axion.tables import LaurentTables
from S1_star_background import compose as CP
from S1_star_background.export import write_eos, write_star
from S1_star_background.star_logp import StarLogP

ROOT = HERE.parents[1]
D = HERE
flat = compile_flat(load_ext(ROOT / 'D2_derive_nonradial' / 'outputs')[0])
rows = [json.loads(l) for l in open(D / 'scan_noaxion.jsonl') if l.startswith('{')]
tmp = Path(tempfile.mkdtemp())
L = 2
out = []
for row in rows:
    name, p0 = row['eos'], row['p_c_MeV_fm3']
    eos = CP.load(name)
    write_eos(tmp, 't', eos)
    write_star(tmp, StarLogP(None, p0=p0, eos=eos, p_frac=CP.surface_p_frac(eos, p0)), f's_{name}', 't')
    st = StarTable(tmp / f'eos_{eos.name}.csv', tmp / f's_{name}.csv')
    tabs = LaurentTables(st, *flat)
    r1, R = 0.5, st.R
    segs = tabs.segments(r1, R)
    rcc, rdrip = st.r_breaks
    print(f'{name}: R = {R:.3f} km, crust-core break {rcc:.3f} km, drip {rdrip:.3f} km', flush=True)
    for re_, im_ in row['roots']:
        om = MD.omega_of(complex(re_, im_))
        ys, rs = [], []
        for K0, W0 in ((1.0, 0.0), (0.0, 1.0)):
            y = MD.center(st, om, L, K0, W0, 0.0, 1e-3)[:4]
            y = solve_ivp(tabs.rhs_int(om, (0, 1, 2, 3), 'i0'), (1e-3, r1), y, method='DOP853', rtol=1e-10, atol=1e-15).y[:, -1]
            atol = 1e-15 * np.max(np.abs(y))
            R_all, Y_all = [], []
            for g, a, b in segs:
                te = np.linspace(a, b, 4000 if g == 'i0' else 3000)
                s = solve_ivp(tabs.rhs_int(om, (0, 1, 2, 3), g), (a, b), y, method='DOP853', rtol=1e-10, atol=atol, t_eval=te)
                y = s.y[:, -1]
                R_all.append(s.t); Y_all.append(s.y)
            rs = np.concatenate(R_all); ys.append(np.concatenate(Y_all, axis=1))
        c = np.array([ys[1][3, -1], -ys[0][3, -1]])                    # X(R) = 0
        Y = c[0] * ys[0] + c[1] * ys[1]
        W = Y[2]
        W = W / W[np.argmax(np.abs(W))]
        realness = np.abs(W.imag).max()
        Wr = W.real
        nodes = int(np.sum(np.sign(Wr[1:]) * np.sign(Wr[:-1]) < 0))
        nodes_core = int(np.sum((np.sign(Wr[1:]) * np.sign(Wr[:-1]) < 0) & (rs[1:] < rcc)))
        ep = np.array([sum(st.bg(x)[:2]) for x in rs])                   # eps + p
        wt = ep * rs**(2 * L) * np.abs(W)**2
        tot = np.trapezoid(wt, rs)
        f_crust = np.trapezoid(np.where(rs >= rcc, wt, 0), rs) / tot
        f_outer = np.trapezoid(np.where(rs >= rdrip, wt, 0), rs) / tot
        rmax = rs[np.argmax(np.abs(W) * rs**(L - 1))]
        out.append({'eos': name, 're': re_, 'im': im_, 'nodes': nodes, 'nodes_core': nodes_core, 'f_crust': f_crust, 'f_outer': f_outer, 'r_max_xi': rmax,
                    'imag_W': realness})
        print(f'  {re_:8.4f} {im_:+.2e}  nodes {nodes:2d} (core {nodes_core:2d})  radial weight in crust {f_crust:6.3f}, beyond drip {f_outer:6.3f}, '
              f'max |xi^r| at r = {rmax:.3f}  (max |Im W| {realness:.1e})', flush=True)
json.dump(out, open(D / 'eigen_noaxion.json', 'w'), indent=1)          # printed table: eigen_noaxion.txt
