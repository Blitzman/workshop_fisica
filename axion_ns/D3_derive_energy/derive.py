"""D3: second-order action and canonical energy of polar l = 2 perturbations, from the action of D0.

The action is that of D0 (restated here; D0 writes no action artifact):

    S = Int d^4x sqrt(-g) [ -R/(16 pi G) + 1/2 g^{mu nu} d_mu a d_nu a - V(a) - eps(n, a) ],

with the fluid written with comoving (Lagrangian) coordinates phi^A(x), as in Brown, CQG 10, 1579 (1993): the number
current is J^mu = F(phi) eps^{mu nu rho sigma} d_nu phi^r d_rho phi^th d_sigma phi^ph / sqrt(-g), so n = |J| and baryon
number is conserved identically. Perturbations (signature +---, convention of D2 / Lindblom-Detweiler):

    g_tt = e^{2Phi}(1 + H0 rY), g_tr = r Htr rY, g_rr = -e^{2lam}(1 - H2 rY), g_AB = -r^2 (1 - K rY) Omega_AB,
    a = a0 + f_a T rY,   phi^r = r - e^{-lam} W/r rY,   phi^th = th + calV/r^2 d_th(rY),   rY = (r/R)^2 P_2(cos th),

where H0, Htr, H2, K, W, calV, T are real functions of (t, r). For e^{-i w t} modes: Htr = -i w H1, T = delta theta, and
the rest as in D2 (H0, H2, K, W, calV). The l = 2, m = 0 harmonic is P_2 (not normalized; Int P_2^2 dOmega = 4 pi / 5).

Everything is expanded to second order with a truncated series in eta. Gravity uses the Landau-Lifshitz Gamma-Gamma
Lagrangian; the divergence it drops has a theta component sqrt(-g) w^theta proportional to cos(theta) at the poles,
so its boundary value [sqrt(-g) w^theta]_0^pi is added back ('pole'). The angular integral is analytic.
Result: L2 = sum over parts of sum_m c_m(r) m, with m a quadratic monomial in (q, q_t, q_r).
"""
import sympy as sp

from common.notation import t, r, th, X, G, V, eps_of, Phi0, lam0, a0, n0, fa, Rs

LL = 2
FIELDS = ('H0', 'Htr', 'H2', 'K', 'W', 'calV', 'T')
FAMILY = {'H0': 'metric', 'Htr': 'metric', 'H2': 'metric', 'K': 'metric', 'W': 'fluid', 'calV': 'fluid', 'T': 'axion'}
PARTS = ('grav', 'pole', 'field', 'fluid')

q = {nm: sp.Function('q_' + nm)(t, r) for nm in FIELDS}          # internal time-domain fields
cth = sp.cos(th)
P2 = (3 * cth**2 - 1) / 2
dP2 = sp.diff(P2, th)
rl = (r / Rs)**LL


class S:
    """Truncated series c0 + c1 eta + c2 eta^2."""

    def __init__(self, a, b=0, c=0):
        self.c = [sp.sympify(a), sp.sympify(b), sp.sympify(c)]

    def zero(self):
        return all(x == 0 for x in self.c)

    def __add__(s, o):
        o = o if isinstance(o, S) else S(o)
        return S(*[x + y for x, y in zip(s.c, o.c)])
    __radd__ = __add__

    def __neg__(s):
        return S(*[-x for x in s.c])

    def __sub__(s, o):
        return s + (-(o if isinstance(o, S) else S(o)))

    def __mul__(s, o):
        if not isinstance(o, S):
            return S(*[x * o for x in s.c])
        a, b = s.c, o.c
        return S(a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[1] * b[1] + a[2] * b[0])
    __rmul__ = __mul__

    def diff(s, x):
        return S(*[sp.diff(y, x) for y in s.c])

    def func(s, f0, d1, d2):
        """f(series) from f(c0), f'(c0), f''(c0)."""
        a = s.c
        return S(f0, d1 * a[1], d1 * a[2] + d2 * a[1]**2 / 2)

    def inv(s):
        a0_ = s.c[0]
        return s.func(1 / a0_, -1 / a0_**2, 2 / a0_**3)

    def sqrt(s, root):
        """root = sqrt(c0) > 0, given explicitly."""
        return s.func(root, 1 / (2 * root), -1 / (4 * root**3))


def _geometry():
    g0 = [sp.exp(2 * Phi0), -sp.exp(2 * lam0), -r**2, -r**2 * sp.sin(th)**2]
    h = {(0, 0): sp.exp(2 * Phi0) * q['H0'], (0, 1): r * q['Htr'], (1, 1): sp.exp(2 * lam0) * q['H2'],
         (2, 2): r**2 * q['K'], (3, 3): r**2 * sp.sin(th)**2 * q['K']}
    g = [[S(g0[i] if i == j else 0) for j in range(4)] for i in range(4)]
    hm = sp.zeros(4, 4)
    for (i, j), v in h.items():
        hm[i, j] = hm[j, i] = v * rl * P2
    for i in range(4):
        for j in range(4):
            if hm[i, j] != 0:
                g[i][j] = g[i][j] + S(0, hm[i, j])
    G0i = sp.diag(*[1 / x for x in g0])
    M1, M2 = -G0i * hm * G0i, G0i * hm * G0i * hm * G0i
    gi = [[S(G0i[i, j], M1[i, j], M2[i, j]) for j in range(4)] for i in range(4)]
    det = (g[0][0] * g[1][1] - g[0][1] * g[0][1]) * g[2][2] * g[3][3]
    sqrtg = (-det).sqrt(sp.exp(Phi0 + lam0) * r**2 * sp.sin(th))
    dg = [[[g[i][j].diff(X[k]) for k in range(4)] for j in range(4)] for i in range(4)]
    Gam = [[[None] * 4 for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(b, 4):
                s = S(0)
                for d in range(4):
                    if gi[a][d].zero():
                        continue
                    comb = dg[d][c][b] + dg[d][b][c] - dg[b][c][d]
                    if not comb.zero():
                        s = s + gi[a][d] * comb * sp.Rational(1, 2)
                Gam[a][b][c] = Gam[a][c][b] = s
    return g, gi, sqrtg, Gam


def lagrangian_series():
    """Second-order Lagrangian densities (before the angular integral) of each part, as S series."""
    g, gi, sqrtg, Gam = _geometry()
    # gravity: Landau-Lifshitz Gamma-Gamma form
    tr = [sum((Gam[m][l_][m] for m in range(4)), S(0)) for l_ in range(4)]
    GG = S(0)
    for i in range(4):
        for k in range(4):
            if gi[i][k].zero():
                continue
            s = S(0)
            for m in range(4):
                for l_ in range(4):
                    s = s + Gam[m][i][l_] * Gam[l_][k][m]
            for l_ in range(4):
                s = s - Gam[l_][i][k] * tr[l_]
            GG = GG + gi[i][k] * s
    L_grav = sqrtg * GG * (-1 / (16 * sp.pi * G))
    # theta component of the dropped divergence, sqrt(-g)(g^{ik} Gam^th_ik - g^{th k} Gam^l_kl), at the poles
    w = S(0)
    for i in range(4):
        for k in range(4):
            if not gi[i][k].zero():
                w = w + gi[i][k] * Gam[2][i][k]
    for k in range(4):
        if not gi[2][k].zero():
            for l_ in range(4):
                w = w - gi[2][k] * Gam[l_][k][l_]
    wc = sp.expand((sqrtg * w).c[2])
    pole = 2 * sp.pi * (sp.limit(wc, th, sp.pi) - sp.limit(wc, th, 0)) * (-1 / (16 * sp.pi * G))
    # axion field
    aS = S(a0, fa * rl * q['T'] * P2)
    da = [aS.diff(x) for x in X]
    kin = S(0)
    for i in range(4):
        for j in range(4):
            if not gi[i][j].zero():
                kin = kin + gi[i][j] * da[i] * da[j]
    L_field = sqrtg * (kin * sp.Rational(1, 2) - aS.func(V(a0), sp.diff(V(a0), a0), sp.diff(V(a0), a0, 2)))
    # fluid with comoving coordinates
    pr = S(r, -rl * sp.exp(-lam0) * q['W'] / r * P2)
    pt = S(th, rl * q['calV'] / r**2 * dP2)
    F0 = n0 * sp.exp(lam0) * r**2
    F = pr.func(F0, sp.diff(F0, r), sp.diff(F0, r, 2)) * pt.func(sp.sin(th), sp.cos(th), -sp.sin(th))
    e = [pr.diff(r) * pt.diff(th) - pr.diff(th) * pt.diff(r),
         pr.diff(th) * pt.diff(t) - pr.diff(t) * pt.diff(th),
         pr.diff(t) * pt.diff(r) - pr.diff(r) * pt.diff(t)]
    gee = S(0)
    for i in range(3):
        for j in range(3):
            if not g[i][j].zero():
                gee = gee + g[i][j] * e[i] * e[j]
    nS = F * gee.sqrt(sp.exp(Phi0)) * sqrtg.inv()
    n_bg = sp.simplify(nS.c[0] - n0)
    nS.c[0] = n0
    Ns, As = sp.symbols('N_s A_s')
    ef = eps_of(Ns, As)
    dn, dA = nS.c, aS.c
    at0 = {Ns: n0, As: a0}
    E1 = sp.diff(ef, Ns) * dn[1] + sp.diff(ef, As) * dA[1]
    E2 = (sp.diff(ef, Ns) * dn[2] + sp.diff(ef, As) * dA[2]
          + (sp.diff(ef, Ns, 2) * dn[1]**2 + 2 * sp.diff(ef, Ns, As) * dn[1] * dA[1] + sp.diff(ef, As, 2) * dA[1]**2) / 2)
    L_fluid = sqrtg * (-S(ef.subs(at0), E1.subs(at0), E2.subs(at0)))
    return {'grav': L_grav, 'field': L_field, 'fluid': L_fluid, 'pole': S(0, 0, pole)}, n_bg


# ------------------------------------------------------------------ monomials
def _usyms():
    U = {}
    for nm in FIELDS:
        U[sp.diff(q[nm], t)] = sp.Symbol(nm + '_t')
        U[sp.diff(q[nm], r)] = sp.Symbol(nm + '_r')
    for nm in FIELDS:
        U[q[nm]] = sp.Symbol(nm)
    return U


U = _usyms()
USYMS = list(U.values())
BACK = {v: k for k, v in U.items()}


def _ang(a, b):
    """2 pi Int_0^pi sin^a cos^b dth."""
    if b % 2:
        return 0
    return 2 * sp.pi * sp.gamma(sp.Rational(a + 1, 2)) * sp.gamma(sp.Rational(b + 1, 2)) / sp.gamma(sp.Rational(a + b + 2, 2))


def quadratic_form(expr, angular=True):
    """{monomial name: coefficient(r)} of the second-order density, integrated over angles if angular."""
    e = expr.subs(U)
    s_, c_ = sp.symbols('s_ c_')
    if angular:
        e = sp.expand(e.subs({sp.sin(th): s_, sp.cos(th): c_}))
        if e.has(th):
            raise ValueError('angular dependence not reduced to sin/cos')
        acc = 0
        for term in sp.Add.make_args(e):
            pw = term.as_powers_dict()
            a, b = int(pw.get(s_, 0)), int(pw.get(c_, 0))
            acc += term / (s_**a * c_**b) * _ang(a, b)
        e = acc
    out = {}
    for mon, coef in sp.Poly(sp.expand(e), *USYMS).terms():
        if sum(mon) != 2:
            raise ValueError(f'non-quadratic monomial {mon}')
        key = '*'.join(str(u) for u, k in zip(USYMS, mon) for _ in range(k))
        c = sp.simplify(coef)
        if c != 0:
            out[key] = c
    return out


def second_order_lagrangian():
    """{part: {monomial: coefficient}} and the background check value of n (must be 0)."""
    ser, n_bg = lagrangian_series()
    return {p: quadratic_form(ser[p].c[2], angular=(p != 'pole')) for p in PARTS}, n_bg


def mono(key):
    return sp.Mul(*[sp.Symbol(s) for s in key.split('*')])


def canonical_energy(Q):
    """Noether energy density E = sum_q dL/dq_t q_t - L and flux F = sum_q dL/dq_r q_t, so that
    d_t E + d_r F = 0 on solutions. Returned as {monomial: coefficient}, same keys convention."""
    E, F = {}, {}
    for key, c in Q.items():
        m = mono(key)
        nt = sum(1 for s in key.split('*') if s.endswith('_t'))
        if nt != 1:
            E[key] = E.get(key, 0) + (nt - 1) * c
        else:
            E[key] = E.get(key, 0)
        flux = sum(sp.diff(m, sp.Symbol(nm + '_r')) * sp.Symbol(nm + '_t') for nm in FIELDS)
        for mon, k in sp.Poly(sp.expand(c * flux), *USYMS).terms():
            fk = '*'.join(str(u) for u, kk in zip(USYMS, mon) for _ in range(kk))
            F[fk] = F.get(fk, 0) + k
    E = {k: sp.simplify(v) for k, v in E.items() if sp.simplify(v) != 0}
    F = {k: sp.simplify(v) for k, v in F.items() if sp.simplify(v) != 0}
    return E, F


def surface_term(Q):
    """s = 1/2 sum_q q dL/dq_r, as {monomial: coefficient}. With it the symplectic energy and flux are
    E_s = E + d_r s and F_s = F - d_t s (so d_t E_s + d_r F_s = d_t E + d_r F = 0 on solutions), and identically
    E_s = 1/2 sum_q (q_t dL/dq_t - q d_t dL/dq_t) - 1/2 sum_q q EL_q (Euler's theorem for the quadratic L; checks.symplectic_check):
    on solutions E_s is the symplectic form, with no total r-derivative, whereas the Noether density E contains - d_r s."""
    S_ = {}
    for key, c in Q.items():
        m = mono(key)
        dens = sp.Rational(1, 2) * sum(sp.Symbol(nm) * sp.diff(m, sp.Symbol(nm + '_r')) for nm in FIELDS)
        for mon, k in sp.Poly(sp.expand(c * dens), *USYMS).terms():
            fk = '*'.join(str(u) for u, kk in zip(USYMS, mon) for _ in range(kk))
            S_[fk] = S_.get(fk, 0) + k
    return {k: sp.simplify(v) for k, v in S_.items() if sp.simplify(v) != 0}


def as_expr(D):
    """sum of coefficient * monomial in terms of the internal time-domain fields."""
    return sp.Add(*[c * mono(k) for k, c in D.items()]).xreplace(BACK)


def classify(key):
    """'metric', 'fluid', 'axion', or a pair such as 'fluid-axion' (sorted) for a monomial."""
    fam = sorted({FAMILY[s.split('_')[0]] for s in key.split('*')})
    return '-'.join(fam)
