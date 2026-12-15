"""Eigenfunctions of the axion-star roots (nu_a = 6 kHz, l = 2): f and p1, with delta theta (dyn) and background only (bg), from axion.jsonl.

The seeds and their combination are those of modes.incoming: dyn, three seeds (K, W, delta theta) combined by the cross product of X(R) and of
delta theta' - L delta theta at r_m; bg, two seeds (K, W) with X(R) = 0. The combination coefficients come from modes.basis (Numba); the profiles are
the same seeds integrated again with SciPy and t_eval, segment by segment across the breaks. Diagnostics, inside the star:
  nodes      sign changes of Re W (xi^r = e^{-lambda/2} r^{l-1} W), W normalised at its maximum, and how many lie in the core (r < crust-core break);
  crust      share of the radial fluid weight (eps + p) r^{2l} |W|^2 beyond the crust-core break (as eigen.py);
  fluid      E_fluid / (E_fluid + E_axion) (printed as the axion share 1 - fluid) with E_fluid = int (eps + p) e^{3 lambda - Phi} |xi^r|^2 r^2 dr and E_axion = int f_a^2 e^{lambda - Phi}
             |delta theta|^2 r^2 dr (N4's fluid_fraction weights; radial motion only, interior only; 1 for bg, where delta theta = 0);
  th_nodes   sign changes of Re delta theta inside the star (dyn).
Usage: eigen_axion.py NAME [NAME ...]  (writes eigen_axion.txt and eigen_axion.json for the EOSs given)."""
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

L = 2
NU_A = 6.0
MD.use_integrator('numba')
flat = compile_flat(load_ext(HERE.parents[1] / 'D2_derive_nonradial' / 'outputs')[0])
rows = {r['eos']: r for r in (json.loads(l) for l in open(HERE / 'axion.jsonl') if l.startswith('{'))}
tmp = Path(tempfile.mkdtemp())
lines, out = [], []


def say(s):
    print(s, flush=True)
    lines.append(s)


def coefficients(st, tabs, om, dyn):
    rm = MD.matching_radius(st)
    B = MD.basis(st, tabs, om, L, dyn=dyn, rm=rm)
    c1 = np.array([b[0] for b in B])
    if dyn:
        Lx = MD.exterior_L(st, L, om, r_stop=rm) - L / rm
        return np.cross(c1, np.array([b[1][3] - Lx * b[1][2] for b in B]))
    return np.array([c1[1], -c1[0]])


def profiles(st, tabs, om, dyn):
    keep = None if dyn else (0, 1, 2, 3)
    seeds = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0)] + ([(0.0, 0.0, 1.0)] if dyn else [])
    r1, segs = 0.5, tabs.segments(0.5, st.R)
    Ys = []
    for K0, W0, T0 in seeds:
        y = MD.center(st, om, L, K0, W0, T0, 1e-3)
        if keep:
            y = y[list(keep)]
        y = solve_ivp(tabs.rhs_int(om, keep, segs[0][0]), (1e-3, r1), y, method='DOP853', rtol=1e-10, atol=1e-15).y[:, -1]
        atol = 1e-15 * np.max(np.abs(y))
        R_all, Y_all = [], []
        for g, a, b in segs:
            te = np.linspace(a, b, 4000 if g == segs[0][0] else 3000)
            s = solve_ivp(tabs.rhs_int(om, keep, g), (a, b), y, method='DOP853', rtol=1e-10, atol=atol, t_eval=te)
            y = s.y[:, -1]
            R_all.append(s.t)
            Y_all.append(s.y)
        rs = np.concatenate(R_all)
        Ys.append(np.concatenate(Y_all, axis=1))
    return rs, Ys


for name in sys.argv[1:]:
    row = rows[name]
    p0 = row['p_c']
    eos = CP.load(name)
    write_eos(tmp, 't', eos)
    write_star(tmp, StarLogP(NU_A, p0=p0, eos=eos, p_frac=CP.surface_p_frac(eos, p0)), f'a_{name}', 't')
    st = StarTable(tmp / f'eos_{eos.name}.csv', tmp / f'a_{name}.csv')
    tabs = LaurentTables(st, *flat)
    rcc = st.r_breaks[0]
    say(f'{name}: R = {st.R:.3f} km, crust-core break {rcc:.3f} km, drip {st.r_breaks[1]:.3f} km')
    for key in ('f_bg', 'f_dyn', 'p1_bg', 'p1_dyn'):
        re_, im_ = row[key][:2]
        dyn = key.endswith('dyn')
        om = MD.omega_of(complex(re_, im_))
        c = coefficients(st, tabs, om, dyn)
        rs, Ys = profiles(st, tabs, om, dyn)
        Y = sum(ci * y for ci, y in zip(c, Ys))
        W = Y[2] / Y[2][np.argmax(np.abs(Y[2]))]
        Wr = W.real
        cross = np.sign(Wr[1:]) * np.sign(Wr[:-1]) < 0
        nodes, nodes_core = int(cross.sum()), int((cross & (rs[1:] < rcc)).sum())
        B = np.array([st.bg(x) for x in rs])
        ep, Phi, lam = B[:, 0] + B[:, 1], B[:, 8], B[:, 9]
        wt = ep * rs**(2 * L) * np.abs(W)**2
        crust = np.trapezoid(np.where(rs >= rcc, wt, 0), rs) / np.trapezoid(wt, rs)
        xi = np.exp(-lam / 2) * rs**(L - 1) * Y[2]
        Ef = np.trapezoid(ep * np.exp(3 * lam - Phi) * np.abs(xi)**2 * rs**2, rs)
        if dyn:
            th = Y[4]
            Ea = np.trapezoid(st.fa2 * np.exp(lam - Phi) * np.abs(th)**2 * rs**2, rs)
            thr = (th / th[np.argmax(np.abs(th))]).real
            th_nodes = int(np.sum(np.sign(thr[1:]) * np.sign(thr[:-1]) < 0))
        else:
            Ea, th_nodes = 0.0, None
        fluid = Ef / (Ef + Ea)
        out.append({'eos': name, 'mode': key, 're': re_, 'im': im_, 'nodes': nodes, 'nodes_core': nodes_core, 'crust': crust, 'fluid': fluid,
                    'th_nodes': th_nodes, 'max_im_W': float(np.abs(W.imag).max())})
        say(f'  {key:7s} {re_:8.4f} {im_:+.2e}  nodes {nodes:2d} (core {nodes_core:2d})  crust weight {crust:6.3f}  axion share {1 - fluid:.1e}'
            + (f'  delta-theta nodes {th_nodes}' if dyn else '') + f'  (max |Im W| {np.abs(W.imag).max():.1e})')
(HERE / 'eigen_axion.txt').write_text('\n'.join(lines) + '\n')
json.dump(out, open(HERE / 'eigen_axion.json', 'w'), indent=1)
