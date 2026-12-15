"""D3 checks. Each returns (name, ok, detail) tuples for common.checks.report."""
import random

import sympy as sp

from common.modulo import Rules, symbolize
from common.notation import t, r, th, X, G, w, l, Phi0, lam0, n0, a0, eps_of, H0, H1, H2, K, W, Vt, dth, dn

from . import derive as DV


def _num_equal(a, b, seed, tol=1e-10):
    """a == b at a random point of every function/derivative atom (both sides share the atoms)."""
    a, b = sp.expand(sp.sympify(a).doit()), sp.expand(sp.sympify(b).doit())
    tot = a + b
    atoms = sorted(tot.atoms(sp.Derivative), key=lambda z: -sp.count_ops(z)) + list(tot.atoms(sp.core.function.AppliedUndef))
    rnd = random.Random(seed)
    rep = {at: sp.Float(rnd.uniform(.3, 1.7)) for at in atoms}
    rep2 = {s: sp.Float(rnd.uniform(.3, 1.7)) for s in tot.free_symbols}
    va, vb = [complex(sp.N(x.xreplace(rep).xreplace(rep2))) for x in (a, b)]
    return abs(va - vb) <= tol * max(abs(va), abs(vb), 1e-300), va, vb


def background_check(n_bg):
    return [('fluid with comoving coordinates: n = n0 on the background', n_bg == 0, f'n - n0 = {n_bg}')]


def _EL(L, f):
    return sp.diff(L, f) - sp.diff(sp.diff(L, sp.diff(f, t)), t) - sp.diff(sp.diff(L, sp.diff(f, r)), r)


def pole_checks(Q):
    """The Gamma-Gamma Lagrangian plus the polar term varies into sqrt(-g) G^{mu nu} (linearized), computed independently
    from the Ricci tensor of the same perturbed metric; and without the polar term it does not."""
    g, gi, sqrtg, Gam = DV._geometry()
    S = DV.S
    Ric = [[None] * 4 for _ in range(4)]
    for b in range(4):
        for d in range(b, 4):
            s = S(0)
            for a in range(4):
                s = s + Gam[a][d][b].diff(X[a]) - Gam[a][a][b].diff(X[d])
                for e in range(4):
                    s = s + Gam[a][a][e] * Gam[e][d][b] - Gam[a][d][e] * Gam[e][a][b]
            Ric[b][d] = Ric[d][b] = s
    Rs = S(0)
    for i in range(4):
        for j in range(4):
            if not gi[i][j].zero():
                Rs = Rs + gi[i][j] * Ric[i][j]
    Gdn = [[Ric[i][j] - g[i][j] * Rs * sp.Rational(1, 2) for j in range(4)] for i in range(4)]

    def Gup(i, j):
        s = S(0)
        for a in range(4):
            for b in range(4):
                if not gi[i][a].zero() and not gi[j][b].zero():
                    s = s + gi[i][a] * gi[j][b] * Gdn[a][b]
        return s

    ang = lambda e: sp.integrate(sp.expand(e) * 2 * sp.pi, (th, 0, sp.pi))
    with_pole = DV.as_expr({**Q['grav']}) + DV.as_expr(Q['pole'])
    without = DV.as_expr(Q['grav'])
    q = DV.q
    out = []
    for nm, (i, j), wgt in [('H0', (0, 0), sp.exp(2 * Phi0)), ('H2', (1, 1), sp.exp(2 * lam0)), ('Htr', (0, 1), 2 * r)]:
        target = ang((sqrtg * Gup(i, j)).c[1] * wgt * DV.rl * DV.P2) / (16 * sp.pi * G)
        ok1, va, vb = _num_equal(_EL(with_pole, q[nm]), target, seed=11)
        ok2, vc, _ = _num_equal(_EL(without, q[nm]), target, seed=11)
        out.append((f'gravity + polar term: EL({nm}) = linearized sqrt(-g) G^{{mu nu}} (random point)', ok1,
                    f'{va.real:.12g} vs {vb.real:.12g}'))
        out.append((f'control: without the polar term EL({nm}) differs', not ok2, f'{vc.real:.6g} vs {vb.real:.6g}'))
    return out


HARM = None


def d2_checks(Q, FL, bg):
    """Euler-Lagrange equations of L2 = (single background factor) x the D2 linear equations (l = 2, e^{-i w t})."""
    rules = Rules(bg)
    L2 = sum((DV.as_expr(Q[p]) for p in DV.PARTS), sp.S(0))
    q = DV.q
    ex = sp.exp(-sp.I * w * t)
    harm = {q['H0']: H0 * ex, q['Htr']: -sp.I * w * H1 * ex, q['H2']: H2 * ex, q['K']: K * ex, q['W']: W * ex,
            q['calV']: Vt * ex, q['T']: dth * ex}
    dn_sol = sp.solve(FL['BAR'], dn)[0]
    EQ = {k: sp.expand(v.subs(dn, dn_sol).doit().subs(l, 2)) for k, v in FL.items() if k != 'BAR'}
    fields = [H0, H1, H2, K, W, Vt, dth]

    def coeffs(expr):
        expr = sp.expand(rules.reduce(sp.expand(expr)))
        atoms = [sp.diff(f, r, k) for f in fields for k in range(4)]
        rep = {a_: sp.Symbol(f'F{i}') for i, a_ in enumerate(atoms)}
        e = sp.expand(expr.xreplace({a_: rep[a_] for a_ in reversed(atoms)}))
        return {s: e.coeff(s) for s in rep.values() if e.coeff(s) != 0}

    out = []
    for nm, key in [('T', 'KG'), ('W', 'FLUID_r'), ('calV', 'FLUID_th'), ('H0', 'Ett'), ('H2', 'Err'), ('Htr', 'Etr'),
                    ('K', 'Eang')]:
        el = coeffs(sp.expand(sp.simplify(_EL(L2, q[nm]).subs(harm).doit() / ex)))
        cs = coeffs(EQ[key])
        k0 = next(iter(cs))
        c = sp.simplify(el.get(k0, 0) / cs[k0])
        ok = c != 0 and set(el) == set(cs) and all(
            sp.simplify(sp.together(symbolize(sp.expand(el[k] - c * cs[k])))) == 0 for k in cs)
        out.append((f'EL({nm}) = c * D2 {key}', ok, f'c = {c}'))
    return out


def conservation_check(Q, E, F):
    """d_t E + d_r F = - sum_q q_t EL_q identically (time domain, arbitrary fields): the flux is the right one."""
    q = DV.q
    L2 = sum((DV.as_expr(Q[p]) for p in DV.PARTS), sp.S(0))
    Ee = sum((DV.as_expr(E[p]) for p in DV.PARTS), sp.S(0))
    Fe = sum((DV.as_expr(F[p]) for p in DV.PARTS), sp.S(0))
    res = sp.diff(Ee, t) + sp.diff(Fe, r) + sum(sp.diff(q[nm], t) * _EL(L2, q[nm]) for nm in DV.FIELDS)
    ok, va, vb = _num_equal(res, sp.S(0), seed=7, tol=1e-9)
    ok2 = ok and _num_equal(res, sp.S(0), seed=8, tol=1e-9)[0]
    return [('energy conservation: d_t E + d_r F + sum q_t EL_q = 0 (two random points)', ok2, f'residual {abs(va):.2e}')]


def thorne_check(E):
    """Fluid kinetic energy = Thorne (1969) eq. (5): 1/2 Int (rho + p) e^{(lambda-nu)/2} [...]; in our variables the
    coefficients of W_t^2 and calV_t^2 are (2 pi/5) and (12 pi/5) (eps + p) e^{lambda0 - Phi0} (r/R)^4, no W_t calV_t."""
    Ns = sp.Symbol('N_s')
    ep = (Ns * sp.diff(eps_of(Ns, a0), Ns)).subs(Ns, n0)
    base = ep * sp.exp(lam0 - Phi0) * DV.rl**2
    Ef = E['fluid']
    out = []
    for key, fac in [('W_t*W_t', sp.Rational(2, 5) * sp.pi), ('calV_t*calV_t', sp.Rational(12, 5) * sp.pi)]:
        d = sp.simplify(Ef.get(key, 0) - fac * base)
        out.append((f'fluid kinetic {key} = Thorne (1969) eq. (5)', d == 0, f'difference {d}'))
    out.append(('no W_t*calV_t cross term', 'W_t*calV_t' not in Ef and 'calV_t*W_t' not in Ef, ''))
    return out


def symplectic_check(Q, E, Sf):
    """E + d_r s = 1/2 sum_q (q_t P_t - q d_t P_t) - 1/2 sum_q q EL_q identically (P_t = dL2/dq_t; time domain, arbitrary
    fields), with two deliberate mutations of s that the comparison must reject (s -> 0; s with its largest grav monomial dropped)."""
    q = DV.q
    L2 = sum((DV.as_expr(Q[p]) for p in DV.PARTS), sp.S(0))
    Ee = sum((DV.as_expr(E[p]) for p in DV.PARTS), sp.S(0))
    Pt = {nm: sp.diff(L2, sp.diff(q[nm], t)) for nm in DV.FIELDS}
    rhs = sum((sp.diff(q[nm], t) * Pt[nm] - q[nm] * sp.diff(Pt[nm], t) - q[nm] * _EL(L2, q[nm])) for nm in DV.FIELDS) / 2

    def resid(S_):
        se = sum((DV.as_expr(S_[p]) for p in DV.PARTS), sp.S(0))
        return Ee + sp.diff(se, r) - rhs

    ok = all(_num_equal(resid(Sf), sp.S(0), seed=sd, tol=1e-9)[0] for sd in (11, 12))
    big = max(Sf['grav'], key=lambda k: sp.count_ops(Sf['grav'][k]))
    m1 = {p: {} for p in DV.PARTS}
    m2 = {p: ({k: v for k, v in Sf[p].items() if k != big} if p == 'grav' else Sf[p]) for p in DV.PARTS}
    rej = [not _num_equal(resid(m), sp.S(0), seed=13, tol=1e-9)[0] for m in (m1, m2)]
    return [('symplectic energy: E + d_r s = 1/2 sum (q_t P_t - q d_t P_t) - 1/2 sum q EL_q (two random points)', ok, ''),
            (f'controls: the comparison rejects s = 0 and s without grav/{big}', all(rej), f'rejected {rej}')]
