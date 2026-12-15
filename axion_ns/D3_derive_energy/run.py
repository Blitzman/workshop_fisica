"""D3 entry point:  python -m D3_derive_energy.run [--d0-dir DIR] [--d2-dir DIR] [--out DIR] [--no-pdf]

Reads : D0 outputs/background.eq.json        (background rules, for the comparison with D2)
        D2 outputs/fullgr_linear.eq.json     (linear equations; the Euler-Lagrange equations of L2 must reproduce them)
Writes: outputs/second_order_lagrangian.eq.json   L2 of the action of D0, polar l = 2, by part (grav, pole, field, fluid)
        outputs/canonical_energy.eq.json          energy density E and flux F (d_t E + d_r F = 0), by part
        outputs/symplectic_energy.eq.json         surface term s: symplectic energy E_s = E + d_r s, flux F_s = F - d_t s
        outputs/manifest.json
The derivation itself reads nothing; D0 and D2 are read only by the checks.
"""
import argparse

import sympy as sp
from pathlib import Path

from common import artifacts as A
from common.checks import Timer, report
from common.pdf import pdf_from_artifact

from . import checks as C
from . import derive as DV
from . import display as DS

MODULE = 'D3_derive_energy'
HERE = Path(__file__).resolve().parent

CONV = ('Fields (real, functions of t and r): H0, Htr, H2, K, W, calV, T with g_tt = e^{2Phi0}(1 + H0 rY), '
        'g_tr = r Htr rY, g_rr = -e^{2lambda0}(1 - H2 rY), g_AB = -r^2(1 - K rY) Omega_AB, a = a0 + f_a T rY, '
        'xi^r = e^{-lambda0} W/r rY, xi^theta = -calV/r^2 d_theta rY, rY = (r/R)^2 P_2(cos theta). For e^{-i w t} modes '
        'Htr = -i w H1 and T = delta theta (D2 convention). Key "part/m": coefficient (function of r) of the monomial m '
        '(products of X, X_t, X_r), after the angular integral (Int P_2^2 dOmega = 4 pi/5). Signature (+,-,-,-), G explicit.')


DISPLAY_NOTE = (r"Display form (the JSON artifact holds the raw coefficients): $\epsilon$, $p$, $(\epsilon+p) = n_0\,"
                r"\partial\epsilon/\partial n$, $c_s^2$ from $dp/dn = c_s^2(\epsilon+p)/n_0$, $p' = dp/dr$, $m^*$, "
                r"$m^{*\prime}$, $m^{*\prime\prime}$ = $m^*(a_0)$ and its derivatives; no field equation is used. Each form "
                r"was checked to equal the raw coefficient. $c[\dot X\,Y']$ is the coefficient of $\partial_t X\,\partial_r Y$.")


def _lhs(key):
    """LaTeX 'coefficient of the monomial' for the PDF: [X_t Y_r] -> c[\\dot X Y']."""
    def one(s):
        nm, _, d = s.partition('_')
        base = {'calV': r'\mathcal{V}', 'Htr': r'H_{tr}', 'H0': 'H_0', 'H2': 'H_2'}.get(nm, nm)
        return {'t': r'\dot{%s}' % base, 'r': base + "'"}.get(d, base)
    m = key.split('/', 1)[1]
    return r'c\left[' + r'\,'.join(one(s) for s in m.split('*')) + r'\right]'


def _entries(D, what):
    ent = {}
    for p in DV.PARTS:
        for k, c in D[p].items():
            ent[f'{p}/{k}'] = {'expr': c, 'label': f'{what}, part {p}', 'note': DV.classify(k), 'form': 'value'}
    return ent


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--d0-dir', default=str(HERE.parent / 'D0_derive_action' / 'outputs'))
    ap.add_argument('--d2-dir', default=str(HERE.parent / 'D2_derive_nonradial' / 'outputs'))
    ap.add_argument('--out', default=str(HERE / 'outputs'))
    ap.add_argument('--no-pdf', action='store_true')
    args = ap.parse_args(argv)
    out, tm = Path(args.out), Timer()
    b_path, f_path = Path(args.d0_dir) / 'background.eq.json', Path(args.d2_dir) / 'fullgr_linear.eq.json'
    B = A.load_equations(b_path, expect_name='background')
    FL = A.load_equations(f_path, expect_name='fullgr_linear')
    inputs = [A.input_record(b_path), A.input_record(f_path)]

    print('  second-order Lagrangian ...', flush=True)
    Q, n_bg = DV.second_order_lagrangian()
    E, F = {}, {}
    for p in DV.PARTS:
        E[p], F[p] = DV.canonical_energy(Q[p])
    Sf = {p: DV.surface_term(Q[p]) for p in DV.PARTS}
    print(f'  monomials: L2 {sum(map(len, Q.values()))}, E {sum(map(len, E.values()))}, F {sum(map(len, F.values()))}'
          f', s {sum(map(len, Sf.values()))}  ({tm.seconds()} s)', flush=True)

    res = report('D3: segundo orden de la acción y energía canónica',
                 C.background_check(n_bg) + C.d2_checks(Q, FL.eq, B.eq) + C.pole_checks(Q)
                 + C.conservation_check(Q, E, F) + C.symplectic_check(Q, E, Sf) + C.thorne_check(E))
    # readable forms for the PDFs, each checked against the raw coefficient by substituting the definitions back
    print('  readable forms for the PDFs ...', flush=True)
    raw = {**{f'L/{p}/{k}': c for p in DV.PARTS for k, c in Q[p].items()},
           **{f'E/{p}/{k}': c for p in DV.PARTS for k, c in E[p].items()},
           **{f'F/{p}/{k}': c for p in DV.PARTS for k, c in F[p].items()},
           **{f'S/{p}/{k}': c for p in DV.PARTS for k, c in Sf[p].items()}}
    shown = {k: DS.readable(c) for k, c in raw.items()}
    bad = [k for k in raw if not DS.check(raw[k], shown[k])]
    k0 = 'E/fluid/T*T'
    res += report('D3: formas legibles (solo PDF)', [
        (f'readable forms = raw coefficients ({len(raw)} entries, definitions substituted back)', not bad, f'failures {bad}'),
        ('control: the check rejects a wrong form (m* treated as constant in E/fluid/T*T)',
         not DS.check(raw[k0], sp.S(0)), '')])
    checks = [{'name': n_, 'ok': ok} for n_, ok, _ in res]
    arts = []
    pre = {'second_order_lagrangian': 'L', 'canonical_energy': 'E', 'symplectic_energy': 'S'}
    for name, D, title, what in [
            ('second_order_lagrangian', {p: Q[p] for p in DV.PARTS},
             'Second-order Lagrangian of polar l = 2 perturbations, from the action', 'L2'),
            ('canonical_energy', None, 'Canonical energy density and flux of polar l = 2 perturbations', None),
            ('symplectic_energy', {p: Sf[p] for p in DV.PARTS}, 'Surface term of the symplectic energy of polar l = 2 perturbations',
             'surface term s')]:
        if name == 'symplectic_energy':
            ent = {'surface:' + k: v for k, v in _entries(D, what).items()}
            desc = ('s = 1/2 sum_X X dL2/dX_r (keys "surface:part/m"). Symplectic energy density E_s = E + d_r s and flux '
                    'F_s = F - d_t s (E, F: canonical_energy), so d_t E_s + d_r F_s = 0 on solutions. Identically, '
                    'E_s = 1/2 sum_X (X_t dL2/dX_t - X d_t dL2/dX_t) - 1/2 sum_X X EL_X: on solutions the symplectic form, '
                    'without the total derivative - d_r s that the Noether density E contains (checks). For a complex mode with '
                    'growth e^{2 Im(w) t} of quadratic quantities: E_s(<r) = E(<r) + s(r) - s(r0), F_s = F - 2 Im(w) s, '
                    'quadratic forms evaluated as sum c Re(conj(x) y). ' + CONV)
        elif D is None:
            ent = {**_entries(E, 'energy density E'), **{'flux:' + k: v for k, v in _entries(F, 'flux F').items()}}
            desc = ('E = sum_X dL2/dX_t X_t - L2 (keys "part/m"), F = sum_X dL2/dX_r X_t (keys "flux:part/m"), with '
                    'd_t E + d_r F = 0 on solutions. For a complex mode X the conserved real quantity is E[Re X] + E[Im X] '
                    '= sum c Re(conj(x) y). Note: classification of each monomial by field families. ' + CONV)
        else:
            ent = _entries(D, what)
            desc = ('L2 = sum over parts and monomials; its Euler-Lagrange equations reproduce the D2 linear equations '
                    '(checks). Part "pole": boundary term of the Gamma-Gamma Lagrangian at theta = 0, pi. ' + CONV)
        meta = A.save_equations(out / f'{name}.eq.json', name, ent, title=title, kind='derived', description=desc,
                                module=MODULE, script='run.py', inputs=[], checks=checks)
        arts.append(out / f'{name}.eq.json')
        if not args.no_pdf:
            def disp(k):
                if k.startswith('flux:'):
                    return shown[f'F/{k[5:]}']
                return shown[f'S/{k[8:]}'] if k.startswith('surface:') else shown[f'{pre[name]}/{k}']
            pr = pdf_from_artifact(out / f'{name}.pdf', meta, {k: disp(k) for k in ent}, per_line=2, max_terms=30,
                                   lhs={k: _lhs(k) for k in ent}, preface=DISPLAY_NOTE)
            print(f'  pdf {name}: ok={pr["ok"]}', flush=True)
            if pr['ok']:
                arts.append(out / f'{name}.pdf')
    A.write_manifest(out / 'manifest.json', MODULE, artifacts=arts, checks=res, seconds=tm.seconds(), inputs=inputs)
    print(f'D3 done in {tm.seconds()} s', flush=True)
    return res


if __name__ == '__main__':
    main()
