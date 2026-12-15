"""N5: numerical functions of the mode system (copied from N3) and of the D3 canonical energy.

* `load_ext`, `to_numeric`, `_linear`, `interior_matrix_symbolic`, `exterior_matrix_symbolic` are N3's (N3_modes_fullgr_axion/systems.py,
  copied: modules never import each other). Interior state y = (H1, K, W, X, dtheta, dtheta'); H0 and V are algebraic.
* New here:
  - `algebraic_symbolic`: H0 and V as functions of y, and their r-derivatives. The derivative is symbolic: d/dr of the algebraic relation, with
    the state derivatives left as symbols (filled numerically from y' = A y). Background first derivatives are N3's symbols (BG); the few
    higher ones that appear (EXTRA: Phi0''', lambda0'', n0'', theta0'') are symbols whose values come from the background equations of D0
    (common.modulo.Rules, as D2 uses them; `extra_background`). Nothing is differentiated numerically. (Substituting the background equations
    into the expressions instead gave 1.7 million operations for V'.)
  - `energy_symbolic`: the coefficients of D3's energy density E and flux F (canonical_energy.eq.json) and of the surface term s of the
    symplectic energy (symplectic_energy.eq.json) in the same symbols.
Everything is lambdified on each run (stage initial: no compiled cache).
"""
import sympy as sp

from common import artifacts as A
from common.notation import (r, w, l, G, V, mstar, mN, eps0, dth, a0, n0, Phi0, lam0, d, fa, Xf, X_def, dn, Vt, H0, H1, H2, K, W, Rs)

# background symbols, in this order in the numerical functions (N3's order: background.background_arrays returns them)
BG = sp.symbols('bP bP1 bP2 bL bL1 x x1 th th1 e0 pr cs0 fa Mst M1 M2 Vv V1 V2')
(bP, bP1, bP2, bL, bL1, x, x1, th, th1, e0, pr, cs0, faS, Mst, M1, M2, Vv, V1, V2) = BG


def load_ext(d2_dir):
    """The extended system from D2's artifact: dict key -> expression, and the input record."""
    path = f'{d2_dir}/fullgr_extended.eq.json'
    art = A.load_equations(path, expect_name='fullgr_extended')
    return dict(art.eq), A.input_record(path)


def to_numeric(e):
    """Background functions -> symbols. eps0'(n) = (eps0 + p)/n (first law) and eps0''(n) = (dp/dn)/n with dp/dn = (eps0 + p) c_s0^2 / n."""
    e = e.doit()
    dpdn = (e0 + pr) * cs0 / x
    rep = [(sp.Derivative(eps0(n0), (n0, 2)), dpdn / x), (sp.Derivative(eps0(n0), n0), (e0 + pr) / x), (eps0(n0), e0),
           (sp.Derivative(mstar(a0), (a0, 2)), M2 / faS**2), (sp.Derivative(mstar(a0), a0), M1 / faS), (mstar(a0), mN + Mst),
           (sp.Derivative(V(a0), (a0, 2)), V2 / faS**2), (sp.Derivative(V(a0), a0), V1 / faS), (V(a0), Vv),
           (sp.Derivative(Phi0, (r, 2)), bP2), (sp.Derivative(Phi0, r), bP1), (sp.Derivative(lam0, r), bL1),
           (sp.Derivative(a0, r), faS * th1), (sp.Derivative(n0, r), x1)]
    for k, v in rep:
        e = e.subs(k, v)
    return e.subs({Phi0: bP, lam0: bL, a0: faS * th, n0: x, G: 1, fa: faS})


def _linear(eqs, ys, dys, alg):
    """Matrix A with dys = A ys from linear equations; `alg` = [(eq, var)] algebraic constraints, in order."""
    sol = {}
    for eq, var in alg:
        sol[var] = sp.solve(eq.subs(sol), var)[0]
    rows = []
    for eq, dy in zip(eqs, dys):
        if isinstance(eq, int):                     # identity row: (y_j)' = y_eq
            rows.append([1 if k == eq else 0 for k in range(len(ys))])
            continue
        eq = sp.expand(eq.subs(sol))
        c = eq.coeff(dy)
        rest = sp.expand(eq - c * dy)
        rows.append([sp.expand(-rest.coeff(y) / c) for y in ys])
        left = sp.expand(rest - sum(rest.coeff(y) * y for y in ys))
        if left != 0:
            raise ValueError(f'nonlinear term or unsolved variable: {left.free_symbols}')
    return sp.Matrix(rows)


def _states(funcs):
    return {f: sp.Symbol(f'S{i}') for i, f in enumerate(funcs)}


def interior_matrix_symbolic(ext):
    dn_of = sp.solve(Xf - X_def, dn)[0]
    E = {k: to_numeric(v.subs(dn, dn_of)) for k, v in ext.items()}
    S = _states([d(dth, 2), d(H1), d(K), d(W), d(Xf), d(dth), H0, Vt, H1, K, W, Xf, dth])
    E = {k: v.subs(S) for k, v in E.items()}
    ys = [S[H1], S[K], S[W], S[Xf], S[dth], S[d(dth)]]
    dys = [S[d(H1)], S[d(K)], S[d(W)], S[d(Xf)], S[d(dth)], S[d(dth, 2)]]
    eqs = [E["H1'"], E["K'"], E["W'"], E["X'"], 5, E['KG']]
    return _linear(eqs, ys, dys, [(E['H0'], S[H0]), (E['V'], S[Vt])])


def exterior_matrix_symbolic(ext):
    zero = {x: 0, e0: 0, pr: 0, x1: 0}
    E = {}
    for k in ("H1'", "K'", 'KG', 'H0'):
        e = to_numeric(ext[k].subs({W: 0, Xf: 0, Vt: 0, dn: 0}).doit())
        E[k] = sp.expand(e.subs(zero))
    S = _states([d(dth, 2), d(H1), d(K), d(dth), H0, H1, K, dth])
    E = {k: v.subs(S) for k, v in E.items()}
    ys = [S[H1], S[K], S[dth], S[d(dth)]]
    dys = [S[d(H1)], S[d(K)], S[d(dth)], S[d(dth, 2)]]
    eqs = [E["H1'"], E["K'"], 3, E['KG']]
    return _linear(eqs, ys, dys, [(E['H0'], S[H0])])


# ---------------------------------------------------------------------------------------------------- new in N5
Y = sp.symbols('y0:6')            # (H1, K, W, X, dtheta, dtheta')
DY = sp.symbols('dy0:6')          # their r-derivatives (from y' = A y)
EXTRA = sp.symbols('bP3 bL2 x2 th2 cp')     # third derivative of Phi0, second of lambda0, x (n0) and theta0; d c_s0^2 / dp
(bP3, bL2, x2, th2, cp) = EXTRA


def to_numeric2(e, expand=True):
    """to_numeric plus the higher background derivatives as the symbols EXTRA (their values: extra_background).
    The third EOS derivative is written with cp = d c_s0^2 / dp (first law): eps0'''(n) = d/dn [(eps0 + p) c_s0^2 / n^2]
    = (eps0 + p) c_s0^2 [c_s0^2 + (eps0 + p) cp - 1] / n^3; it is substituted before to_numeric (which would match the second derivative inside).
    m_N: it enters only through eps = eps0 + n (m* - m_N) and to_numeric maps m*(a0) -> m_N + Mst, so whatever m_N is left is identically zero
    (terms over unequal denominators that expand does not combine); it is set to 0 (spot-checked numerically by the run: check_mN)."""
    e = e.doit()
    e = e.subs(sp.Derivative(eps0(n0), (n0, 3)), (e0 + pr) * cs0 * (cs0 + (e0 + pr) * cp - 1) / x**3)
    e = e.subs(sp.Derivative(Phi0, (r, 3)), bP3).subs(sp.Derivative(lam0, (r, 2)), bL2)
    e = e.subs(sp.Derivative(n0, (r, 2)), x2).subs(sp.Derivative(a0, (r, 2)), fa * th2)
    e = to_numeric(e)
    e = sp.expand(e) if expand else e
    left = [f for f in e.atoms(sp.Function) if isinstance(f, sp.core.function.AppliedUndef)] + list(e.atoms(sp.Derivative))
    if left:
        raise ValueError(f'unreduced background functions {left[:5]}')
    return e


def check_mN(e, args, n=3, seed=1):
    """The m_N dependence of e vanishes: e(m_N = 0) = e(m_N = 1.7) at n random points of the other arguments (relative 1e-9)."""
    import random
    if not e.has(mN):
        return True
    f = sp.lambdify((mN, *args), e, 'numpy', cse=True)
    rnd = random.Random(seed)
    for _ in range(n):
        v = [rnd.uniform(0.3, 1.7) for _ in args]
        a, b = complex(f(0.0, *v)), complex(f(1.7, *v))
        if abs(a - b) > 1e-9 * max(abs(a), abs(b), 1e-300):
            return False
    return True


def extra_background(rules):
    """Function (r, *BG, cp) -> the first four EXTRA values (third derivative of Phi0, second of lambda0, x, theta0) from the background
    equations of D0 (common.modulo.Rules); cp (d c_s0^2 / dp) is an input: it is a property of the EOS (energy.cp_of)."""
    want = [rules.higher[sp.diff(Phi0, r, 3)], rules.higher[sp.diff(lam0, r, 2)], rules.higher[sp.diff(n0, r, 2)],
            rules.first[sp.diff(a0, r, 2)] / fa]
    exprs = [to_numeric2(e) for e in want]
    args = (r, *BG, cp)
    if not all(check_mN(e, args) for e in exprs):
        raise ValueError('m_N does not cancel in the background derivatives')
    return sp.lambdify(args, [e.subs(mN, 0) for e in exprs], 'numpy', cse=True)


def algebraic_symbolic(ext):
    """{'H0', 'V', 'H0_r', 'V_r'}: expressions in r, w, BG, EXTRA, Y (and DY for the derivatives), at l = 2. The derivatives are symbolic
    (chain rule), with the state derivatives as the symbols DY and the background derivatives as BG and EXTRA symbols."""
    dn_of = sp.solve(Xf - X_def, dn)[0]
    h0 = sp.solve(ext['H0'].subs(dn, dn_of).doit(), H0)[0]
    v = sp.solve(ext['V'].subs(dn, dn_of).doit().subs(H0, h0), Vt)[0]
    out = {}
    for name, e in (('H0', h0), ('V', v)):
        e = e.subs(l, 2)
        de = sp.diff(e, r)
        # state derivatives -> symbols: dtheta'' = (y5)' first, then H1', K', W', X' (dtheta' itself is the state y5, below)
        de = de.xreplace({sp.diff(dth, r, 2): DY[5]})
        de = de.xreplace({sp.diff(H1, r): DY[0], sp.diff(K, r): DY[1], sp.diff(W, r): DY[2], sp.diff(Xf, r): DY[3]})
        for nm, ex in ((name, e), (name + '_r', de)):
            ex = ex.xreplace({sp.diff(dth, r): Y[5]}).xreplace({H1: Y[0], K: Y[1], W: Y[2], Xf: Y[3], dth: Y[4]})
            out[nm] = to_numeric2(ex, expand=False)
    return out


def lambdify_algebraic(alg):
    args = (r, w, *BG, *EXTRA, *Y, *DY)
    bad = [k for k, v in alg.items() if not check_mN(v, args)]
    if bad:
        raise ValueError(f'm_N does not cancel in {bad}')
    return {k: sp.lambdify(args, v.subs(mN, 0), 'numpy', cse=True) for k, v in alg.items()}


def energy_symbolic(E_art, S_art):
    """{'E': {(part, monomial): coefficient}, 'F': {...}, 'S': {...}} from D3's canonical_energy (E, F) and symplectic_energy
    (surface term s) artifacts, in r, BG and EXTRA (R = 1, G = 1)."""
    out = {'E': {}, 'F': {}, 'S': {}}
    for key, c in [*E_art.items(), *S_art.items()]:
        kind, rest = ('F', key[5:]) if key.startswith('flux:') else ('S', key[8:]) if key.startswith('surface:') else ('E', key)
        part, mono = rest.split('/', 1)
        out[kind][(part, mono)] = to_numeric2(c.subs(Rs, 1))
    return out


def lambdify_energy(es):
    args = (r, *BG, *EXTRA)
    bad = [(kind, k) for kind, D in es.items() for k, c in D.items() if not check_mN(c, args)]
    if bad:
        raise ValueError(f'm_N does not cancel in {bad}')
    return {kind: {k: sp.lambdify(args, c.subs(mN, 0), 'numpy', cse=True) for k, c in D.items()} for kind, D in es.items()}
