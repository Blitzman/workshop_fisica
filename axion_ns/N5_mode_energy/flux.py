"""Step 4 (LAB_NOTEBOOK §19): energy balance and GW / axion flux split of a weakly damped l = 2 mode of an S1 star (with or without
the axion condensate), with the symplectic energy of D3.

As run.py (the LMI benchmark), with three additions:
  - d c_s0^2 / dp of a tabulated EOS from the same ln eps(ln p) spline that gives c_s0^2 to the mode equations:
        c_s^2 = p / (eps e1),  d c_s^2/dp = c_s^2 (1 - e1 - e2 / e1) / p,   e1 = d ln eps / d ln p, e2 = d e1 / d ln p
    (exactly 1/eps for p = kappa eps^2). The published BSk26 fits do not satisfy the first law exactly (common.star_table: mismatch
    ~1e-3); the balance is an identity of the equations actually solved, so the derivative of the table is the consistent choice.
  - the mode outside the star: (H1, K, dtheta, dtheta') continued from R with N5's exterior system (W = X = V = 0) up to the
    matching radius r_m = R + 0.7 (r_end - R), where the scalar condition of `modes.combination` is imposed;
  - the symplectic flux F_s(r) split by field family (metric, axion, fluid and cross terms) at radii in the condensate tail. Beyond
    the condensate the metric-axion cross terms vanish with theta_0 and F_s = F_GW + F_axion; the split is read where it is constant.

Energy and flux (lab notebook section 28): the direct symplectic density e_s = 1/2 sum (X_t pi - X d_t pi) and flux
f_s = 1/2 sum (X_t Pi^r - X d_t Pi^r) from D3's L2, with no surface term; E_s(<r) = int e_s dr is continuous at R. The earlier
Noether + surface-term route (E_N(<r) + s(r) - s(r0)) is kept as a diagnostic ('balance_noether_route'): its integrated Noether
density cancels against s and loses about 1e-3 to quadrature where the structure changes fast.
Writes one JSON per mode (--out). --profile (lab notebook section 27) also writes outputs_flux/profiles/<label>.npz with the radial
balance, E_s, F_s, the displacements and the symplectic energy by field family, and adds a 'structure' block to the JSON with the
Newtonian-form inertia I_N and quadrupole overlap Q_N at the common normalisation xi^r(R). Numerics are unchanged.
Preliminary; not externally validated with the axion.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp

from common import artifacts as A
from common.checks import Timer
from common.modulo import Rules
from common.star_table import StarTable

from . import energy as EN
from . import modes as MD
from . import systems as SY
from .run import HERE, LL, family, flat_functions
from .tables import LaurentTables


def cp_of(st, p_geo):
    """d c_s0^2 / dp (geometric units) from the EOS table spline, 0 outside the star."""
    KG = st.KGEO
    p_geo = np.asarray(p_geo, float)
    inside = p_geo / KG > st.eosv.p_min * 1.0001
    pm = np.where(inside, p_geo / KG, st.eosv.p_min * 2)
    lp = np.log(pm)
    le = st.eosv._le
    e1, e2 = le(lp, 1), le(lp, 2)
    cs2 = pm / np.exp(le(lp)) / e1
    return np.where(inside, cs2 * (1 - e1 - e2 / e1) / np.where(inside, p_geo, 1.0), 0.0), cs2, inside


def exterior_profile(st, tabs, om, yR6, rm, n=1200, rtol=1e-10):
    """(rs, Y 6 x n, dY 6 x n) on [R, rm] from the exterior state (H1, K, dtheta, dtheta') at R; W = X = 0."""
    rs = np.linspace(st.R, rm, n)
    f = tabs.rhs_ext(om)
    y0 = np.array([yR6[0], yR6[1], yR6[4], yR6[5]], complex)
    s = MD._ok(solve_ivp(f, (st.R, rm), y0, method='DOP853', rtol=rtol, atol=1e-40 + 1e-14 * np.max(np.abs(y0)), t_eval=rs))
    Y = np.zeros((6, n), complex)
    Y[[0, 1, 4, 5]] = s.y
    dY = np.zeros_like(Y)
    for j in range(n):
        dY[[0, 1, 4, 5], j] = f(rs[j], s.y[:, j])
    return rs, Y, dY


def exterior_fields(om, rs, Y, dY, B, alg):
    args = (rs, om, *B, *Y, *dY)
    H0, H0r = (np.asarray(alg[k](*args), complex) * np.ones_like(rs) for k in ('H0', 'H0_r'))
    H1, K, W, X, T, Tp = Y
    z = np.zeros_like(rs, complex)
    v = {'H0': H0, 'Htr': -1j * om * H1, 'H2': H0, 'K': K, 'W': z, 'calV': z, 'T': T}
    out = dict(v)
    out.update({k + '_t': -1j * om * val for k, val in v.items()})
    out.update({'H0_r': H0r, 'H2_r': H0r, 'K_r': dY[1], 'W_r': z, 'calV_r': z, 'T_r': Tp, 'Htr_r': -1j * om * dY[0]})
    return out


def profile(out, label, st, om, rs_i, fv_i, B_i, den_i, ES_i, FS_i, rs_e, den_e, ES_e, FS_e, rat):
    """Section 27: radial profiles (npz) and the Newtonian-form structure diagnostics, at the normalisation xi^r(R) = 1.
    D3 convention: xi^r = e^{-lambda} W/r rY, xi^theta = -calV/r^2 d_theta rY, rY = (r/R)^2 P_2. Physical radial and tangential
    amplitudes xi_r = W (r/R)^2 / r, xi_h = -calV (r/R)^2 / r. eps: the fluid energy density e0 - x V of the background (as N3/N5).
    Q_N = l int eps r^(l+1) (xi_r + (l+1) xi_h) dr,  I_N = int eps r^2 (|xi_r|^2 + l(l+1) |xi_h|^2) dr  (coordinate r).
    Symplectic energy by field family: int e_s,fam dr (direct density, section 28), continuous at R."""
    ell, r = LL, rs_i
    lam = B_i[3]
    xiR = abs(np.exp(-lam[-1]) * fv_i['W'][-1] / st.R)                    # coordinate xi^r(R), as 'normalisation'
    xr = fv_i['W'] * (r / st.R) ** 2 / r / xiR
    xh = -fv_i['calV'] * (r / st.R) ** 2 / r / xiR
    eps = B_i[9] - B_i[5] * B_i[16]
    from scipy.integrate import simpson
    Q = ell * simpson(eps * r ** (ell + 1) * (xr + (ell + 1) * xh), x=r)
    I = simpson(eps * r ** 2 * (np.abs(xr) ** 2 + ell * (ell + 1) * np.abs(xh) ** 2), x=r)

    def fams(den, rs):
        acc = {}
        for (kind, part, mono), val in den['parts'].items():
            if kind == 'E':
                acc[family(mono)] = acc.get(family(mono), np.zeros_like(rs)) + val
        return acc
    fi_, fe_ = fams(den_i, rs_i), fams(den_e, rs_e)
    Ef_i = {k: cumulative_simpson(v, x=rs_i, initial=0.0) for k, v in fi_.items()}
    Ef_e = {k: (Ef_i[k][-1] if k in Ef_i else 0.0) + cumulative_simpson(v, x=rs_e, initial=0.0) for k, v in fe_.items()}
    n2 = xiR ** 2
    pr = out / 'profiles'
    pr.mkdir(exist_ok=True)
    arrays = {'r_in': rs_i, 'ratio_in': rat(ES_i, FS_i), 'E_s_in': ES_i / n2, 'F_s_in': FS_i / n2, 'xi_r': xr, 'xi_h': xh, 'eps': eps,
              'p': B_i[10], 'r_out': rs_e, 'ratio_out': rat(ES_e, FS_e), 'E_s_out': ES_e / n2, 'F_s_out': FS_e / n2}
    arrays.update({f'E_s_in_{k}': v / n2 for k, v in Ef_i.items()})
    arrays.update({f'E_s_out_{k}': v / n2 for k, v in Ef_e.items()})
    np.savez_compressed(pr / f'{label}.npz', **arrays)
    w = om.real
    return {'xi_R_km': float(xiR), 'Q_N': [float(Q.real), float(Q.imag)], 'abs_Q_N': float(abs(Q)), 'I_N': float(I),
            'E_s_over_xi2': float(ES_i[-1] / n2), 'L_over_xi2': float(FS_e[-1] / n2),
            'E_s_over_half_w2_I': float(ES_i[-1] / n2 / (0.5 * w ** 2 * I)), 'L_over_w6_Q2': float(FS_e[-1] / n2 / (w ** 6 * abs(Q) ** 2)),
            'E_s_family_fraction_at_R': {k: float(v[-1] / ES_i[-1]) for k, v in Ef_i.items()},
            'note': 'Newtonian-form diagnostics in Regge-Wheeler gauge (section 27); ratios between stars only.'}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--star', required=True, help='S1 star csv')
    ap.add_argument('--eos', default=None, help='S1 EOS csv (default eos_bsk26.csv beside the star)')
    ap.add_argument('--guess', type=complex, required=True, help='mode frequency guess, kHz')
    ap.add_argument('--label', required=True)
    ap.add_argument('--out', default=str(HERE / 'outputs_flux'))
    ap.add_argument('--n-ext', type=int, default=1200)
    ap.add_argument('--profile', action='store_true', help='also write the radial profiles and the structure block (section 27)')
    for m, sub in (('d0', 'D0_derive_action'), ('d2', 'D2_derive_nonradial'), ('d3', 'D3_derive_energy')):
        ap.add_argument(f'--{m}-dir', default=str(HERE.parent / sub / 'outputs'))
    args = ap.parse_args(argv)
    tm = Timer()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    d0, d2, d3 = (Path(getattr(args, f'{m}_dir')) for m in ('d0', 'd2', 'd3'))
    star = Path(args.star)
    eos = Path(args.eos) if args.eos else star.parent / 'eos_bsk26.csv'

    rules = Rules(A.load_equations(d0 / 'background.eq.json', expect_name='background').eq)
    ext, _ = SY.load_ext(d2)
    Eart = A.load_equations(d3 / 'canonical_energy.eq.json', expect_name='canonical_energy').eq
    Sart = A.load_equations(d3 / 'symplectic_energy.eq.json', expect_name='symplectic_energy').eq
    L2art = A.load_equations(d3 / 'second_order_lagrangian.eq.json', expect_name='second_order_lagrangian').eq
    fi, fe = flat_functions(ext)
    alg = SY.lambdify_algebraic(SY.algebraic_symbolic(ext))
    xb = SY.extra_background(rules)
    fn = SY.lambdify_energy(SY.energy_symbolic(Eart, Sart))                     # Noether + surface term (diagnostic since section 28)
    fd = SY.lambdify_energy({k: v for k, v in SY.energy_symbolic(EN.direct_pseudo_artifact(L2art), {}).items() if k != 'S'})
    print(f'  symbolic ready ({tm.seconds()} s)', flush=True)

    st = StarTable(eos, star)
    dyn = bool(st.nu_a)
    tabs = LaurentTables(st, fi, fe, ell=LL)
    nu = MD.find_mode(st, tabs, args.guess, dyn=dyn)
    om = MD.omega_of(nu)
    print(f'  {args.label}: nu = {nu.real:.9f} {nu.imag:+.6e}i kHz ({tm.seconds()} s)', flush=True)
    rm = MD.matching_radius(st) if dyn else st.rend      # the exterior table of an ordinary star ends at r_end = R + 5 km
    c = MD.combination(st, tabs, om, LL, dyn=dyn, rm=rm if dyn else None)

    # interior
    rs_i, reg, Y_i = EN.profiles(st, tabs, om, LL, dyn, c)
    B_i = EN.background_on(st, rs_i)
    cp_i, cs2_i, inside = cp_of(st, B_i[10])
    cs_dev = float(np.max(np.abs(cs2_i[inside] - B_i[11][inside]) / B_i[11][inside]))
    X_i = xb(rs_i, *B_i, cp_i)
    fv_i = EN.extend_fields(EN.fields(tabs, om, rs_i, reg, Y_i, (*B_i, *X_i, cp_i), alg), om)
    den_i = EN.densities(fn, rs_i, (*B_i, *X_i, cp_i), fv_i)
    dir_i = EN.densities(fd, rs_i, (*B_i, *X_i, cp_i), fv_i)

    # exterior (condensate tail, or vacuum for the ordinary star)
    rs_e, Y_e, dY_e = exterior_profile(st, tabs, om, Y_i[:, -1], rm, args.n_ext)
    zero = np.zeros_like(rs_e)
    if dyn:
        B_e = EN.background_on(st, rs_e)
    else:            # vacuum Schwarzschild outside (the table's Phi is unshifted: Phi_table = ln(1 - 2M/r)/2 - Phi_shift)
        B_e = EN.background_arrays(st, rs_e, np.full_like(rs_e, st.M), zero, 0.5 * np.log(1 - 2 * st.M / rs_e) - st.Phi_shift,
                                   zero, zero)
    X_e = xb(rs_e, *B_e, zero)
    fv_e = EN.extend_fields(exterior_fields(om, rs_e, Y_e, dY_e, (*B_e, *X_e, zero), alg), om)
    # outside the fluid fields vanish identically; their coefficients divide by the density (NaN there), so drop those terms
    fluid = lambda mono: any(t.split('_')[0] in ('W', 'calV') for t in mono.split('*'))
    fn_e = {k: {pm: g for pm, g in d.items() if not fluid(pm[1])} for k, d in fn.items()}
    den_e = EN.densities(fn_e, rs_e, (*B_e, *X_e, zero), fv_e)
    dir_e = EN.densities({k: {pm: g for pm, g in d.items() if not fluid(pm[1])} for k, d in fd.items()}, rs_e, (*B_e, *X_e, zero), fv_e)
    bad = {k: int(np.sum(~np.isfinite(v))) for k, v in fv_e.items() if np.sum(~np.isfinite(v))}

    # Noether route (diagnostic): E_s(<r) = E_N(<r) + s(r) - s(r0);  F_s(r) - F_s(r0) = F(r) - F(r0) - 2 Im w (s(r) - s(r0))
    EN_i = cumulative_simpson(den_i['E'], x=rs_i, initial=0.0)
    EN_e = EN_i[-1] + cumulative_simpson(den_e['E'], x=rs_e, initial=0.0)
    s0, F0 = den_i['S'][0], den_i['F'][0]

    def pair(den, EN_):
        ES = EN_ + den['S'] - s0
        FS = den['F'] - F0 - 2 * om.imag * (den['S'] - s0)
        return ES, FS
    ES_i, FS_i = pair(den_i, EN_i)
    ES_e, FS_e = pair(den_e, EN_e)
    rat = lambda ES, FS: 2 * ES * abs(om.imag) / FS
    # At R the fluid fields end. The fluid part of s(R-) has no counterpart outside, so E_s as written steps by -s_fluid(R-) while
    # F_s stays continuous (checked: jump_F). With a continuous flux the balance needs a continuous energy, so outside we use
    # E_s(<r) = E_s(<R-) + [E_N(<r) - E_N(<R)] + s_out(r) - s_out(R+), and report the step that is removed.
    jump_E = float((ES_e[0] - ES_i[-1]) / ES_i[-1])
    jump_F = float((FS_e[0] - FS_i[-1]) / FS_i[-1])
    ES_e = ES_e - (ES_e[0] - ES_i[-1])
    noether = {'at_r_m': float(rat(ES_e[-1], FS_e[-1])), 'max_dev_inside_0.2R': float(np.nanmax(np.abs(rat(ES_i, FS_i)[rs_i >= 0.2 * st.R] - 1))),
               'max_dev_exterior': float(np.nanmax(np.abs(rat(ES_e, FS_e) - 1))), 'jump_at_R': {'E_s': jump_E, 'F_s': jump_F}}
    EsN_R = ES_i[-1]
    # direct route (section 28, used from here on): E_s(<r) = int e_s dr, F_s(r) = f_s(r) - f_s(r0); no surface term, E_s continuous at R
    ES_i = cumulative_simpson(dir_i['E'], x=rs_i, initial=0.0)
    ES_e = ES_i[-1] + cumulative_simpson(dir_e['E'], x=rs_e, initial=0.0)
    FS_i, FS_e = dir_i['F'] - dir_i['F'][0], dir_e['F'] - dir_i['F'][0]
    noether['E_s_R_noether_over_direct'] = float(EsN_R / ES_i[-1])

    # family split of F_s at radii outside
    fr = [0.0, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0]
    splits = []
    for t in fr:
        j = min(int(round(t * (len(rs_e) - 1))), len(rs_e) - 1)
        sp_ = {}
        for (kind, part, mono), val in dir_e['parts'].items():
            if kind != 'F':
                continue
            fam = family(mono)
            d = val[j]
            sp_[fam] = sp_.get(fam, 0.0) + float(d)
        tot = sum(sp_.values())
        splits.append({'r_km': float(rs_e[j]), 'theta0': float(B_e[7][j]) if dyn else 0.0, 'F_s': float(FS_e[j]),
                       'tau_ratio': float(rat(ES_e[j], FS_e[j])),
                       'fractions': {k: v / tot for k, v in sorted(sp_.items())}})
    res = {
        'label': args.label, 'star': str(star.name), 'nu_a_kHz': st.nu_a, 'M_km': st.M, 'Mt_km': st.Mt, 'R_km': st.R,
        'nu_kHz': [nu.real, nu.imag], 'tau_ms': 1e3 / (2 * np.pi * abs(nu.imag) * 1e3),
        'r_m_km': rm, 'cs2_table_vs_background_max_rel': cs_dev, 'nonfinite_exterior_fields': bad,
        'balance': {'at_R': float(rat(ES_i[-1], FS_i[-1])), 'at_r_m': float(rat(ES_e[-1], FS_e[-1])),
                    'max_dev_inside_0.2R': float(np.nanmax(np.abs(rat(ES_i, FS_i)[rs_i >= 0.2 * st.R] - 1))),
                    'max_dev_exterior': float(np.nanmax(np.abs(rat(ES_e, FS_e) - 1))),
                    'E_s_R_over_E_s_rm': float(ES_i[-1] / ES_e[-1]),
                    'F_s_jump_at_R': float((FS_e[0] - FS_i[-1]) / FS_i[-1]),
                    'method': 'direct symplectic density and flux from L2 (section 28)'},
        'balance_noether_route': noether,
        'flux_split_outside': splits,
        # common normalisation (lab notebook section 22): surface radial displacement xi^r(R) = e^{-lambda(R)} W(R)/R
        'normalisation': {'W_R': [float(Y_i[2, -1].real), float(Y_i[2, -1].imag)],
                          'xi_R_km': float(abs(np.sqrt(1 - 2 * st.M / st.R) * Y_i[2, -1] / st.R)),
                          'E_s_R': float(ES_i[-1].real), 'F_s_rm': float(FS_e[-1].real),
                          'E_s_over_xi2': float(ES_i[-1].real / abs(np.sqrt(1 - 2 * st.M / st.R) * Y_i[2, -1] / st.R) ** 2),
                          'F_s_over_xi2': float(FS_e[-1].real / abs(np.sqrt(1 - 2 * st.M / st.R) * Y_i[2, -1] / st.R) ** 2)},
        'seconds': tm.seconds(),
        'note': 'Flux fractions are of the direct symplectic flux density f_s at r, by field family; '
                'cross families (e.g. axion-metric) vanish with theta_0. Preliminary.'}
    if args.profile:
        res['structure'] = profile(out, args.label, st, om, rs_i, fv_i, B_i, dir_i, ES_i, FS_i, rs_e, dir_e, ES_e, FS_e, rat)
    (out / f'{args.label}.json').write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in ('nu_kHz', 'tau_ms', 'balance', 'cs2_table_vs_background_max_rel', 'nonfinite_exterior_fields')}, indent=1))
    for s_ in splits:
        print(f"  r = {s_['r_km']:8.2f} km  theta0 = {s_['theta0']:.2e}  tau_ratio = {s_['tau_ratio']:.6f}  "
              + '  '.join(f'{k} {v:+.4e}' for k, v in s_['fractions'].items()), flush=True)


if __name__ == '__main__':
    main()
