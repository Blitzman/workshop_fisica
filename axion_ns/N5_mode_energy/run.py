"""N5 entry point:  python -m N5_mode_energy.run [--out DIR] [--*-dir DIR]

Energy balance of the l = 2 f-mode of the Lindblom, Mendell and Ipser (1997) polytrope (the benchmark of the lab notebook, section 13):
the mode is found with N3's solver (copied), D3's energies are evaluated on its eigenfunction, and

    tau_bal(r) = 2 E(<r) / (F(r) - F(r0))     must equal   1/|Im w|   at every r   (D3's conservation law, energy.py)

for the symplectic energy E_s = E + d_r s (the energy of N5, positive) and for the Noether energy E (contains - d_r s; reported too).

Reads : D0 outputs/background.eq.json           background equations (higher background derivatives)
        D2 outputs/fullgr_extended.eq.json      mode system (H0, V algebraic)
        D3 outputs/canonical_energy.eq.json     E and F (Noether)
           outputs/symplectic_energy.eq.json    surface term s (E_s = E + d_r s, F_s = F - d_t s)
        S1 outputs/eos_polytrope_kappa133460.csv, star_lmi.csv   (python -m S1_star_background.run --benchmark)
        R  outputs/literature_modes.ref.json    LMI97 Table I
Writes: outputs/lmi_balance.json   the mode, tau_bal at R and in the star, the symplectic energy by part and family, checks
        outputs/lmi_profile.csv    r, E_s(<r), F_s(r) - F_s(r0), tau_bal(r) |Im w| (symplectic and Noether), E(<r) Noether
        outputs/manifest.json
"""
import argparse
import json
from pathlib import Path

import numpy as np
import sympy as sp

from common import artifacts as A
from common.checks import Timer, report
from common.modulo import Rules
from common.notation import r as rS, w as wS, l as lS
from common.star_table import StarTable

from . import energy as EN
from . import modes as MD
from . import systems as SY
from .tables import LaurentTables

MODULE = 'N5_mode_energy'
HERE = Path(__file__).resolve().parent
LL = 2
EOS_NAME = 'polytrope_kappa133460'


def flat_functions(ext):
    args = (rS, wS, lS, *SY.BG)
    fi = sp.lambdify(args, list(SY.interior_matrix_symbolic(ext)), 'numpy', cse=True)
    fe = sp.lambdify(args, list(SY.exterior_matrix_symbolic(ext)), 'numpy', cse=True)
    return fi, fe


def family(mono):
    fam = {'H0': 'metric', 'Htr': 'metric', 'H2': 'metric', 'K': 'metric', 'W': 'fluid', 'calV': 'fluid', 'T': 'axion'}
    return '-'.join(sorted({fam[s.split('_')[0]] for s in mono.split('*')}))


def main(argv=None):
    ap = argparse.ArgumentParser()
    for m, sub in (('d0', 'D0_derive_action'), ('d2', 'D2_derive_nonradial'), ('d3', 'D3_derive_energy'), ('s1', 'S1_star_background'),
                   ('r', 'R_paper_refs')):
        ap.add_argument(f'--{m}-dir', default=str(HERE.parent / sub / 'outputs'))
    ap.add_argument('--out', default=str(HERE / 'outputs'))
    args = ap.parse_args(argv)
    out, tm = Path(args.out), Timer()
    out.mkdir(parents=True, exist_ok=True)
    d0, d2, d3, s1, rd = (Path(getattr(args, f'{m}_dir')) for m in ('d0', 'd2', 'd3', 's1', 'r'))

    paths = [d0 / 'background.eq.json', d2 / 'fullgr_extended.eq.json', d3 / 'canonical_energy.eq.json',
             s1 / f'eos_{EOS_NAME}.csv', s1 / 'star_lmi.csv', rd / 'literature_modes.ref.json', d3 / 'symplectic_energy.eq.json']
    for p_ in paths:
        if not p_.exists():
            raise FileNotFoundError(f'{p_} not found' + (' (python -m S1_star_background.run --benchmark)' if p_.parent == s1 else ''))
    inputs = [A.input_record(p_) for p_ in paths]
    rules = Rules(A.load_equations(paths[0], expect_name='background').eq)
    ext, _ = SY.load_ext(d2)
    Eart = A.load_equations(paths[2], expect_name='canonical_energy').eq
    Sart = A.load_equations(paths[6], expect_name='symplectic_energy').eq
    lmi = json.loads(paths[5].read_text())['LMI97']

    print('  symbolic: matrices, algebraic H0 and V with their derivatives, energy ...', flush=True)
    fi, fe = flat_functions(ext)
    alg = SY.lambdify_algebraic(SY.algebraic_symbolic(ext))
    xb = SY.extra_background(rules)
    fn = SY.lambdify_energy(SY.energy_symbolic(Eart, Sart))
    print(f'  ({tm.seconds()} s)', flush=True)

    st = StarTable(paths[3], paths[4])
    tabs = LaurentTables(st, fi, fe, ell=LL)
    unit = np.sqrt(st.M / st.R**3)
    ref = lmi['l'][str(LL)]
    nu = MD.find_mode(st, tabs, MD.kHz(ref['re_w'] * unit), dyn=False)
    om = MD.omega_of(nu)
    wn = om / unit
    print(f'  mode: w = {wn.real:.6f} {wn.imag:+.4e} sqrt(M/R^3)  (LMI: {ref["re_w"]}, -{ref["im_w"]})  ({tm.seconds()} s)', flush=True)

    c = MD.combination(st, tabs, om, LL, dyn=False)
    rs, regions, Y = EN.profiles(st, tabs, om, LL, False, c)
    B = EN.background_on(st, rs)
    e0, pr, cs0 = B[9], B[10], B[11]
    inside = pr > 0
    cp = np.where(inside, 1 / np.where(e0 > 0, e0, 1.0), 0.0)        # p = kappa eps^2: c_s^2 = 2 kappa eps, d c_s^2 / dp = 1/eps (exact)
    poly_ok = float(np.max(np.abs(cs0[inside] - 2 * pr[inside] / e0[inside]) / cs0[inside]))
    X = xb(rs, *B, cp)
    Bx = (*B, *X, cp)
    fv = EN.fields(tabs, om, rs, regions, Y, (*B, *X, cp), alg)
    dens = EN.densities(fn, rs, Bx, fv)
    bl = EN.balance(rs, dens, om)
    rS, rN = bl['tau_sympl'] * abs(om.imag), bl['tau_noether'] * abs(om.imag)        # = 1 if the balance holds
    tau_lmi = 1 / (ref['im_w'] * unit)
    iR = len(rs) - 1
    band = rs >= 0.2 * st.R
    devS, devN = (float(np.nanmax(np.abs(x[band] - 1))) for x in (rS, rN))
    ES = bl['E_sympl']
    Etot = float(ES[iR])
    # where the local density E_s = E + s' is negative (not a requirement: positivity is a statement about the total energy)
    iM = int(np.argmax(ES))
    neg_layer = {'max_at_r_over_R': float(rs[iM] / st.R), 'max_over_total_minus_1': float(ES[iM] / Etot - 1),
                 'negative_steps_below_r_max': int(np.sum(np.diff(ES[:iM + 1]) < -1e-12 * Etot))}

    # symplectic energy at R by part and by family: Int E(term) dr + s(term)(R) - s(term)(r0)  (trapezoid rule for the terms)
    parts, fams = {}, {}
    for (kind, part, mo), val in dens['parts'].items():
        if kind == 'F':
            continue
        tot = float(np.trapezoid(val, rs)) if kind == 'E' else float(val[iR] - val[0])
        parts[part] = parts.get(part, 0.0) + tot
        fams[family(mo)] = fams.get(family(mo), 0.0) + tot
    kin = sum(float(np.trapezoid(v, rs)) for (k_, p_, m_), v in dens['parts'].items()
              if k_ == 'E' and p_ == 'fluid' and m_ in ('W_t*W_t', 'calV_t*calV_t'))

    res = report('N5: balance de energía del modo f de LMI (1997)', [
        (f'mode = LMI Table I: w = {wn.real:.6f}, |Im| {abs(wn.imag):.4e} (5e-5 in Re, 2 % in Im)',
         abs(wn.real - ref['re_w']) <= 5e-5 and abs(abs(wn.imag) / ref['im_w'] - 1) < 0.02, ''),
        (f'polytrope: c_s^2 = 2 p / eps on the table (so d c_s^2/dp = 1/eps), max relative deviation {poly_ok:.1e}', poly_ok < 1e-6, ''),
        (f'symplectic: tau_bal(R) = 2 E_s(<R) / F_s(R) = {bl["tau_sympl"][iR]:.6e} km vs 1/|Im w| = {bl["tau_exact"]:.6e} km '
         f'(ratio {rS[iR]:.6f}; 1e-3)', abs(rS[iR] - 1) < 1e-3, ''),
        (f'symplectic: tau_bal(R) vs LMI published 1/|Im w| = {tau_lmi:.6e} km (ratio {bl["tau_sympl"][iR] / tau_lmi:.4f}; 2 %)',
         abs(bl['tau_sympl'][iR] / tau_lmi - 1) < 0.02, ''),
        (f'symplectic: balance inside the star, max |tau_bal(r) |Im w| - 1| = {devS:.2e} for r >= 0.2 R (1e-3)', devS < 1e-3, ''),
        (f'symplectic energy positive: E_s(<R) = {Etot:.6e} > 0 (normalisation arbitrary)', Etot > 0,
         f'E_s(<r) is largest at r = {rs[iM] / st.R:.4f} R, {neg_layer["max_over_total_minus_1"]:.1e} above E_s(<R)'),
        (f'Noether (same mode): tau_bal(R) ratio {rN[iR]:.6f}, inside max deviation {devN:.2e} (1e-3); '
         f'E(<R) / E_s(<R) = {bl["E_noether"][iR] / Etot:.3f} (the surface term, not checked)', abs(rN[iR] - 1) < 1e-3 and devN < 1e-3, ''),
    ])
    summary = {
        'star': {'M_km': st.M, 'R_km': st.R, 'M_msun': st.M / 1.476625, 'eos': EOS_NAME},
        'mode': {'nu_kHz': [nu.real, nu.imag], 'w_sqrtMR3': [wn.real, wn.imag], 'lmi': ref},
        'tau_km': {'symplectic_R': float(bl['tau_sympl'][iR]), 'noether_R': float(bl['tau_noether'][iR]),
                   'exact_1_over_Im_w': float(bl['tau_exact']), 'lmi': float(tau_lmi)},
        'max_dev_inside_0.2R': {'symplectic': devS, 'noether': devN},
        'noether_over_symplectic_R': float(bl['E_noether'][iR] / Etot),
        'symplectic_density_negative_layer': neg_layer,
        'energy_by_part': {k: v / Etot for k, v in parts.items()}, 'energy_by_family': {k: v / Etot for k, v in fams.items()},
        'fluid_kinetic_fraction': kin / Etot,
        'note': 'energies: symplectic E_s, as fractions of E_s(<R) (terms by the trapezoid rule; E_s(<R) by cumulative Simpson). '
                'fluid_kinetic_fraction ~ 1/2 for a fluid oscillator (the form on Re X plus the form on Im X counts the kinetic and '
                'potential amplitudes once each).',
        'checks': [{'name': n_, 'ok': bool(ok)} for n_, ok, _ in res]}
    (out / 'lmi_balance.json').write_text(json.dumps(summary, indent=1))
    A.save_table(out / 'lmi_profile.csv', {'r_km': rs, 'Es_in': ES, 'Fs_minus_F0': bl['F_sympl'],
                                           'tau_ratio_sympl': np.nan_to_num(rS, nan=0.0), 'E_noether_in': bl['E_noether'],
                                           'tau_ratio_noether': np.nan_to_num(rN, nan=0.0)},
                 name='lmi_profile', units={'r_km': 'km', 'Es_in': 'arb', 'Fs_minus_F0': 'arb', 'tau_ratio_sympl': '1',
                                            'E_noether_in': 'arb', 'tau_ratio_noether': '1'},
                 descriptions={'r_km': 'radius', 'Es_in': 'symplectic energy E_s(<r) from r0 = 1e-3 km (D3), angle-integrated',
                               'Fs_minus_F0': 'symplectic flux F_s(r) - F_s(r0)',
                               'tau_ratio_sympl': '2 E_s(<r) |Im w| / (F_s(r) - F_s(r0)); 1 if the balance holds (0 where undefined)',
                               'E_noether_in': 'Noether energy E(<r) (D3 canonical_energy)',
                               'tau_ratio_noether': '2 E(<r) |Im w| / (F(r) - F(r0))'},
                 parameters={'mode_w_sqrtMR3': [wn.real, wn.imag]}, module=MODULE, script='run.py')
    A.write_manifest(out / 'manifest.json', MODULE, artifacts=[out / 'lmi_balance.json', out / 'lmi_profile.csv'], checks=res,
                     seconds=tm.seconds(), inputs=inputs)
    print(f'  symplectic energy by part: {json.dumps({k: round(v, 4) for k, v in summary["energy_by_part"].items()})}', flush=True)
    print(f'  by family: {json.dumps({k: round(v, 4) for k, v in summary["energy_by_family"].items()})}', flush=True)
    print(f'  fluid kinetic fraction {kin / Etot:.4f}', flush=True)
    print(f'N5 done in {tm.seconds()} s', flush=True)
    return res


if __name__ == '__main__':
    main()
