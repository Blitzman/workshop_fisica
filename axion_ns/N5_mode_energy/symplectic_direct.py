"""Lab notebook section 28 (D1): the symplectic energy and flux built directly from D3's L2, with no surface term.

  e_s = 1/2 sum_X (X_t pi_X - X d_t pi_X),       pi_X  = dL2/dX_t
  f_s = 1/2 sum_X (X_t Pi_X - X d_t Pi_X),       Pi_X  = dL2/dX_r
obey d_t e_s + d_r f_s = 0 on solutions and do not change when a total derivative d_r B(X, X) or d_t C(X, X) is added to L2
(--symbolic checks this with generic coefficients). Reads only D3's second_order_lagrangian (not its E, F or s artifacts).
The mode is computed as flux.py does (same functions); the direct integral of e_s is compared with flux.py's E_s (continuous at R),
and f_s with F_s.
Usage: python -m N5_mode_energy.symplectic_direct --star ... --guess ... --label ...   (about 80 s)  |  --symbolic (a few seconds)
Writes outputs_structure/direct_<label>.json. Preliminary.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import cumulative_simpson

from common import artifacts as A
from common.checks import Timer
from common.modulo import Rules
from common.star_table import StarTable

from . import energy as EN
from . import modes as MD
from . import systems as SY
from .flux import cp_of, exterior_fields, exterior_profile
from .run import HERE, LL, flat_functions
from .tables import LaurentTables

FIELDS, dt_name, direct_terms = EN.FIELDS, EN.dt_name, EN.direct_terms


def symbolic_check():
    """e_s is unchanged by L2 -> L2 + d_r B(X, X) + d_t C(X, X) (B, C symmetric, coefficients generic functions of r)."""
    t, rr = sp.symbols('t r')
    X = [sp.Function(n)(t, rr) for n in ('u', 'v')]
    a = [[sp.Function(f'a{i}{j}')(rr) for j in range(2)] for i in range(2)]
    b = [[sp.Function(f'b{min(i, j)}{max(i, j)}')(rr) for j in range(2)] for i in range(2)]
    c = [[sp.Function(f'c{min(i, j)}{max(i, j)}')(rr) for j in range(2)] for i in range(2)]
    q = lambda M, P, Q: sum(M[i][j] * P[i] * Q[j] for i in range(2) for j in range(2))
    Xt, Xr = [x.diff(t) for x in X], [x.diff(rr) for x in X]
    L0 = q(a, Xt, Xt) + q(a, Xr, X) + q(a, X, X)                    # a generic first-order quadratic Lagrangian
    L1 = L0 + sp.diff(q(b, X, X), rr) + sp.diff(q(c, X, X), t)

    def es(L):
        pis = [sp.diff(L, x.diff(t)) for x in X]
        return sp.expand(sum(Xt[i] * pis[i] - X[i] * sp.diff(pis[i], t) for i in range(2)) / 2)
    d_es = sp.simplify(es(L1) - es(L0))
    # control: the Noether density E = sum X_t pi - L does change
    En = lambda L: sum(Xt[i] * sp.diff(L, Xt[i]) for i in range(2)) - L
    d_en = sp.simplify(sp.expand(En(L1) - En(L0)))
    return d_es, d_en


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--symbolic', action='store_true')
    ap.add_argument('--star')
    ap.add_argument('--guess', type=complex)
    ap.add_argument('--label')
    ap.add_argument('--out', default=str(HERE / 'outputs_structure'))
    ap.add_argument('--n-ext', type=int, default=1200)
    for m, sub in (('d0', 'D0_derive_action'), ('d2', 'D2_derive_nonradial'), ('d3', 'D3_derive_energy')):
        ap.add_argument(f'--{m}-dir', default=str(HERE.parent / sub / 'outputs'))
    args = ap.parse_args(argv)
    if args.symbolic:
        d_es, d_en = symbolic_check()
        print(f'e_s change under total derivatives: {d_es}')
        print(f'Noether E change (control, must be nonzero): {"nonzero" if d_en != 0 else "ZERO"}')
        return
    tm = Timer()
    d0, d2, d3 = (Path(getattr(args, f'{m}_dir')) for m in ('d0', 'd2', 'd3'))
    star = Path(args.star)
    eos = star.parent / 'eos_bsk26.csv'
    rules = Rules(A.load_equations(d0 / 'background.eq.json', expect_name='background').eq)
    ext, _ = SY.load_ext(d2)
    L2art = A.load_equations(d3 / 'second_order_lagrangian.eq.json', expect_name='second_order_lagrangian').eq
    Eart = A.load_equations(d3 / 'canonical_energy.eq.json', expect_name='canonical_energy').eq
    Sart = A.load_equations(d3 / 'symplectic_energy.eq.json', expect_name='symplectic_energy').eq
    L2 = {tuple(k.split('/', 1)): v for k, v in L2art.items()}
    dt = direct_terms(L2)
    pseudo = {f'{p}/{m}': c for (p, m), c in dt['e'].items()}
    pseudo.update({f'flux:{p}/{m}': c for (p, m), c in dt['f'].items()})
    fd = SY.lambdify_energy({k: v for k, v in SY.energy_symbolic(pseudo, {}).items() if k != 'S'})
    fn = SY.lambdify_energy(SY.energy_symbolic(Eart, Sart))
    fi, fe = flat_functions(ext)
    alg = SY.lambdify_algebraic(SY.algebraic_symbolic(ext))
    xb = SY.extra_background(rules)
    print(f'  symbolic ready ({tm.seconds()} s): {len(dt["e"])} e_s and {len(dt["f"])} f_s monomials', flush=True)

    st = StarTable(eos, star)
    dyn = bool(st.nu_a)
    tabs = LaurentTables(st, fi, fe, ell=LL)
    nu = MD.find_mode(st, tabs, args.guess, dyn=dyn)
    om = MD.omega_of(nu)
    rm = MD.matching_radius(st) if dyn else st.rend
    c = MD.combination(st, tabs, om, LL, dyn=dyn, rm=rm if dyn else None)

    def extend(fv):
        for X in FIELDS:
            if X in fv:
                fv[X + '_tt'] = -om ** 2 * fv[X]
                fv[X + '_rt'] = -1j * om * fv[X + '_r']
        return fv
    rs_i, reg, Y_i = EN.profiles(st, tabs, om, LL, dyn, c)
    B_i = EN.background_on(st, rs_i)
    cp_i, _, _ = cp_of(st, B_i[10])
    Bx_i = (*B_i, *xb(rs_i, *B_i, cp_i), cp_i)
    fv_i = extend(EN.fields(tabs, om, rs_i, reg, Y_i, Bx_i, alg))
    rs_e, Y_e, dY_e = exterior_profile(st, tabs, om, Y_i[:, -1], rm, args.n_ext)
    zero = np.zeros_like(rs_e)
    B_e = EN.background_on(st, rs_e) if dyn else EN.background_arrays(
        st, rs_e, np.full_like(rs_e, st.M), zero, 0.5 * np.log(1 - 2 * st.M / rs_e) - st.Phi_shift, zero, zero)
    Bx_e = (*B_e, *xb(rs_e, *B_e, zero), zero)
    fv_e = exterior_fields(om, rs_e, Y_e, dY_e, Bx_e, alg)
    for X in ('W', 'calV'):
        for s_ in ('_tt', '_rt'):
            fv_e[X + s_] = zero.astype(complex)
    fv_e = extend(fv_e)
    fluid = lambda mono: any(t.split('_')[0] in ('W', 'calV') for t in mono.split('*'))
    drop = lambda F: {k: {pm: g for pm, g in d.items() if not fluid(pm[1])} for k, d in F.items()}

    Di, De = EN.densities(fd, rs_i, Bx_i, fv_i), EN.densities(drop(fd), rs_e, Bx_e, fv_e)
    Ni, Ne = EN.densities(fn, rs_i, Bx_i, fv_i), EN.densities(drop(fn), rs_e, Bx_e, fv_e)
    # direct: E_s(<r) = int e_s dr from r0, continuous across R by construction (no surface term); f_s(r) absolute
    Ed_i = cumulative_simpson(Di['E'], x=rs_i, initial=0.0)
    Ed_e = Ed_i[-1] + cumulative_simpson(De['E'], x=rs_e, initial=0.0)
    # N5 (flux.py): Noether + surface term, continuous at R by the step removal
    EN_i = cumulative_simpson(Ni['E'], x=rs_i, initial=0.0)
    s0, F0 = Ni['S'][0], Ni['F'][0]
    ES_i = EN_i + Ni['S'] - s0
    FS_i = Ni['F'] - F0 - 2 * om.imag * (Ni['S'] - s0)
    EN_e = EN_i[-1] + cumulative_simpson(Ne['E'], x=rs_e, initial=0.0)
    ES_e = EN_e + Ne['S'] - s0
    FS_e = Ne['F'] - F0 - 2 * om.imag * (Ne['S'] - s0)
    step = ES_e[0] - ES_i[-1]
    ES_e_cont = ES_e - step
    fd_i, fd_e = Di['F'] - Di['F'][0], De['F'] - Di['F'][0]
    m = rs_i >= 0.2 * st.R
    rel = lambda a, b: float(np.nanmax(np.abs(a / b - 1)))
    bal = lambda E, F: 2 * abs(om.imag) * E / F
    res = {'label': args.label, 'nu_kHz': [nu.real, nu.imag], 'R_km': st.R, 'r_m_km': rm,
           'monomials': {'e_s': len(dt['e']), 'f_s': len(dt['f'])},
           'E_direct_vs_N5_inside_max_rel_r>=0.2R': rel(Ed_i[m], ES_i[m]),
           'E_direct_vs_N5_continuous_outside_max_rel': rel(Ed_e, ES_e_cont),
           'E_direct_vs_N5_as_written_outside_at_R+': float(Ed_e[0] / ES_e[0] - 1),
           'N5_step_at_R_rel': float(step / ES_i[-1]),
           'F_direct_vs_N5_inside_max_rel_r>=0.2R': rel(fd_i[m], FS_i[m]),
           'F_direct_vs_N5_outside_max_rel': rel(fd_e, FS_e),
           'F_direct_jump_at_R_rel': float((fd_e[0] - fd_i[-1]) / fd_i[-1]),
           'direct_balance': {'max_dev_inside_0.2R': float(np.nanmax(np.abs(bal(Ed_i, fd_i)[m] - 1))),
                              'max_dev_exterior': float(np.nanmax(np.abs(bal(Ed_e, fd_e) - 1))),
                              'at_r_m': float(bal(Ed_e[-1], fd_e[-1]))},
           'f_s_at_r0_over_f_s_rm': float(Di['F'][0] / De['F'][-1]),
           'seconds': tm.seconds()}
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / f'direct_{args.label}.json').write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
