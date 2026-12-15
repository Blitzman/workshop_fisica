"""Readable form of the D3 coefficients, for the PDFs only (the JSON artifacts keep the exact raw coefficients).

Shorthand (on the background; no field equation is used):
    epsilon = eps0(n0) + n0 (m* - m_N),  p = n0 eps0'(n0) - eps0(n0),  (epsilon + p) = n0 d eps/dn,
    c_s^2 from dp/dn = n0 eps0''(n0) = c_s^2 (epsilon + p)/n0,
    p' = dp/dr = c_s^2 (epsilon + p) n0'/n0,  m*, m*', m*'' = m*(a0) and its a-derivatives.
Phi0', lambda0', a0' and V(a0) are kept as they are. Each coefficient is shown in the shorter of two forms (with or
without (epsilon + p) as a single symbol); `check` substitutes the definitions back and requires the raw coefficient.
"""
import sympy as sp

from common.modulo import symbolize
from common.notation import n0, a0, eps0, mstar, mN, r

EPS, P, CS2, MS, DMS, DDMS, PP = sp.symbols(r"epsilon p c_s^2 m^* m^{*\prime} m^{*\prime\prime} p'")
WSYM = sp.Symbol(r'(\epsilon+p)')
_x = sp.Dummy('x')
_D1 = sp.diff(eps0(_x), _x).subs(_x, n0)
_D2 = sp.diff(eps0(_x), _x, 2).subs(_x, n0)
_M1, _M2 = sp.diff(mstar(a0), a0), sp.diff(mstar(a0), a0, 2)


def _short(c):
    c = sp.expand(c).xreplace({sp.diff(n0, r): n0 * PP / (CS2 * (EPS + P))})
    c = c.xreplace({_D2: CS2 * (EPS + P) / n0**2}).xreplace({_D1: (EPS + P) / n0 - (MS - mN)})
    c = c.xreplace({_M2: DDMS}).xreplace({_M1: DMS})
    c = c.xreplace({eps0(n0): EPS - n0 * (MS - mN)}).xreplace({mstar(a0): MS})
    return sp.factor(sp.simplify(c))


def readable(c):
    a = _short(c)
    b = sp.factor(sp.simplify(a.subs(EPS, WSYM - P)))
    return b if sp.count_ops(b) < sp.count_ops(a) else a


def _back(d):
    """Undo the shorthand: definitions in terms of the raw model functions."""
    d = d.subs(WSYM, EPS + P)
    ep = n0 * (_D1 + mstar(a0) - mN)
    rep = {PP: CS2 * ep * sp.diff(n0, r) / n0}
    d = d.subs(rep)
    d = d.subs({CS2: n0**2 * _D2 / ep})
    d = d.subs({EPS: eps0(n0) + n0 * (mstar(a0) - mN), P: n0 * _D1 - eps0(n0)})
    return d.subs({DDMS: _M2, DMS: _M1, MS: mstar(a0)})


def check(raw, shown):
    """True if the readable form is the raw coefficient (exact)."""
    diff = sp.expand(_back(shown) - raw)
    return sp.simplify(sp.together(symbolize(diff))) == 0
