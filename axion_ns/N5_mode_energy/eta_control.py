"""Lab notebook section 28 (D2): the eta = 0 control from the action, against the block-scaled control of N6 (sections 15-17).

Variational control: L2(eta) multiplies by eta the monomials of D3's L2 that mix the axion with the metric or the fluid. At eta = 0
the Euler-Lagrange equations separate into GR + fluid with delta theta = 0 and the pure Klein-Gordon equation of delta theta on the
condensed background (all metric and fluid perturbations zero), each with its own conserved symplectic energy.
From the axion-only monomials, L_a = c_tt T_t^2 + c_rr T_r^2 + c_r0 T_r T + c_00 T^2, the KG equation for e^{-i w t} is
    T'' = alpha T' + beta T,   alpha = -c_rr'/c_rr,   beta = (2 c_00 - c_r0' + 2 w^2 c_tt) / (2 c_rr).
N6's control keeps the diagonal blocks of the reduced matrix y' = A y at eta = 1; its scalar block (rows T, T') is compared with
(alpha, beta) radius by radius, inside the star and in the condensate tail.
Usage: python -m N5_mode_energy.eta_control [--star ...] [--nu 10]   (about 1 min). Writes outputs_structure/eta_control.json. Preliminary.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import sympy as sp

from common import artifacts as A
from common.checks import Timer
from common.notation import r
from common.modulo import Rules
from common.star_table import StarTable

from . import energy as EN
from . import modes as MD
from . import systems as SY
from .run import HERE, LL, family, flat_functions
from .tables import LaurentTables


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--star', default=str(HERE.parent / 'S1_star_background' / 'outputs_fixedmass' / 'star_m14_nua4.csv'))
    ap.add_argument('--nu', type=float, default=10.0, help='real frequency (kHz) of the comparison')
    for m, sub in (('d0', 'D0_derive_action'), ('d2', 'D2_derive_nonradial'), ('d3', 'D3_derive_energy')):
        ap.add_argument(f'--{m}-dir', default=str(HERE.parent / sub / 'outputs'))
    ap.add_argument('--out', default=str(HERE / 'outputs_structure'))
    args = ap.parse_args(argv)
    tm = Timer()
    d0, d2, d3 = (Path(getattr(args, f'{m}_dir')) for m in ('d0', 'd2', 'd3'))
    L2 = A.load_equations(d3 / 'second_order_lagrangian.eq.json', expect_name='second_order_lagrangian').eq

    # 1. sectors of L2(eta): the monomials that mix the axion with another family carry eta; at eta = 0 nothing mixes
    fams = {k: family(k.split('/', 1)[1]) for k in L2}
    cross = sorted(k for k, f in fams.items() if 'axion' in f and f != 'axion')
    eta0 = [k for k in L2 if k not in cross]
    mixed_at_0 = [k for k in eta0 if 'axion' in fams[k] and fams[k] != 'axion']
    sector = {'monomials': len(L2), 'scaled_by_eta': cross, 'axion_only': sorted(k for k in L2 if fams[k] == 'axion'),
              'mixed_left_at_eta0': mixed_at_0}

    # 2. pure KG operator from the axion-only monomials
    c = {'T_t*T_t': 0, 'T_r*T_r': 0, 'T_r*T': 0, 'T*T': 0}
    for k in sector['axion_only']:
        mono = k.split('/', 1)[1]
        c[mono] = c[mono] + L2[k]
    unknown = [m for m in c if m not in ('T_t*T_t', 'T_r*T_r', 'T_r*T', 'T*T')]
    assert not unknown, unknown
    w = sp.Symbol('w')
    ctt, crr, cr0, c00 = c['T_t*T_t'], c['T_r*T_r'], c['T_r*T'], c['T*T']
    alpha = -sp.diff(crr, r) / crr
    beta = (2 * c00 - sp.diff(cr0, r) + 2 * w ** 2 * ctt) / (2 * crr)
    rules = Rules(A.load_equations(d0 / 'background.eq.json', expect_name='background').eq)
    xb = SY.extra_background(rules)
    argsym = (r, *SY.BG, *SY.EXTRA)
    fa_, fb_ = (sp.lambdify((w, *argsym), SY.to_numeric2(e.subs(SY.Rs, 1)).subs(SY.mN, 0), 'numpy', cse=True) for e in (alpha, beta))
    print(f'  symbolic ready ({tm.seconds()} s): {len(cross)} monomials scaled by eta, {len(sector["axion_only"])} axion-only', flush=True)

    # 3. N6's scalar block (reduced matrix at eta = 1) on the star
    ext, _ = SY.load_ext(d2)
    fi, fe = flat_functions(ext)
    star = Path(args.star)
    st = StarTable(star.parent / 'eos_bsk26.csv', star)
    tabs = LaurentTables(st, fi, fe, ell=LL)
    om = MD.omega_of(complex(args.nu, 0.0))
    rows = []
    rin = np.linspace(0.05 * st.R, 0.999 * st.R, 60)
    rout = np.linspace(st.R * 1.001, MD.matching_radius(st), 40)
    for where, rs, n, f in (('in', rin, 6, tabs.rhs_int(om, None, 'i')), ('out', rout, 4, tabs.rhs_ext(om))):
        B = EN.background_on(st, rs)
        cp = np.zeros_like(rs) if where == 'out' else __import__('N5_mode_energy.flux', fromlist=['cp_of']).cp_of(st, B[10])[0]
        Xx = xb(rs, *B, cp)
        al = np.asarray(fa_(om, rs, *B, *Xx, cp), complex) * np.ones_like(rs)
        be = np.asarray(fb_(om, rs, *B, *Xx, cp), complex) * np.ones_like(rs)
        for j, x in enumerate(rs):
            Am = np.column_stack([f(x, e) for e in np.eye(n, dtype=complex)])
            iT, iP = n - 2, n - 1
            rows.append({'where': where, 'r_km': float(x), 'theta0': float(B[7][j]),
                         'A_TT': complex(Am[iT, iT]), 'A_TP': complex(Am[iT, iP]),
                         'alpha_KG': complex(al[j]), 'A_PP': complex(Am[iP, iP]),
                         'beta_KG': complex(be[j]), 'A_PT': complex(Am[iP, iT]),
                         'rel_alpha': float(abs(Am[iP, iP] - al[j]) / max(abs(al[j]), 1e-300)),
                         'rel_beta': float(abs(Am[iP, iT] - be[j]) / max(abs(be[j]), 1e-300))})
    ser = lambda z: [z.real, z.imag]
    out = {'star': star.name, 'nu_kHz': args.nu, 'sector': sector, 'seconds': tm.seconds(),
           'max_rel': {w_: {k: float(max(q[k] for q in rows if q['where'] == w_)) for k in ('rel_alpha', 'rel_beta')} for w_ in ('in', 'out')},
           'rows': [{k: (ser(v) if isinstance(v, complex) else v) for k, v in q.items()} for q in rows]}
    Path(args.out).mkdir(parents=True, exist_ok=True)
    (Path(args.out) / 'eta_control.json').write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ('sector', 'max_rel', 'seconds')}, indent=1))
    for q in rows[::8]:
        print(f"  {q['where']:3s} r = {q['r_km']:7.3f}  theta0 = {q['theta0']:.3e}  A_TT {q['A_TT']:.3g} A_TP {q['A_TP']:.3g}  "
              f"alpha: A {q['A_PP']:.4g} KG {q['alpha_KG']:.4g}  beta: A {q['A_PT']:.4g} KG {q['beta_KG']:.4g}  rel {q['rel_alpha']:.1e} {q['rel_beta']:.1e}")


if __name__ == '__main__':
    main()
