"""S1: an equation of state given as a table (n_b, eps, p) instead of the BSk26 analytic fits.

`TableEOS` is interchangeable with `bsk26.EOS` (attributes n, e, p, p_min; methods eps, nb, cs2 of p in MeV fm^-3) and builds the same
interpolants: cubic splines of ln eps and ln n against ln p, with c_s^2 = dp/deps from the eps(p) spline. Rows that do not increase in p are dropped,
as bsk26.EOS does. Consumers (common/star_table.py) rebuild exactly these splines from the table S1 writes, so S1 and its consumers see the same EOS.

`polytrope_energy` tabulates p = kappa eps^2 (eps = energy density; the convention of Lindblom-Mendell-Ipser 1997 and Yoshida-Kojima 1997) with
n_b from the first law d eps / d n = (eps + p) / n, normalised to eps / m_N at low density: n = eps / (m_N (1 + kappa eps)). Used only as a test.
`polytrope_jump` is the two-phase version with a density jump at constant pressure (Miniutti et al. 2003, eq. 10), also a test.
"""
import numpy as np
from scipy import constants as C
from scipy.interpolate import CubicSpline

from common.eos_interp import piecewise

from .bsk26 import M_N_MEV

G_CGS = C.G * 1e3                                       # cm^3 g^-1 s^-2


class TableEOS:
    def __init__(self, n, e, p, name, source='', piece=None, kinds=None):
        n, e, p = (np.asarray(a, float) for a in (n, e, p))
        ok = np.concatenate([[True], np.diff(p) > 0])
        self.n, self.e, self.p = n[ok], e[ok], p[ok]
        self.name, self.source = name, source
        lp = np.log(self.p)
        if piece is None:
            self.piece, self.kinds, self.breaks = None, None, np.array([])
            self._le = CubicSpline(lp, np.log(self.e))
            self._ln = CubicSpline(lp, np.log(self.n))
        else:
            self.piece, self.kinds = np.asarray(piece, int)[ok], list(kinds)
            pp, self.breaks = piecewise(lp, np.column_stack([np.log(self.e), np.log(self.n)]), self.piece, self.kinds)
            self._le = type(pp)(pp.c[..., 0], pp.x)
            self._ln = type(pp)(pp.c[..., 1], pp.x)
        self.p_min = self.p[0]

    def eps(self, p):
        return np.exp(self._le(np.log(p)))

    def nb(self, p):
        return np.exp(self._ln(np.log(p)))

    def cs2(self, p):
        return p / self.eps(p) / self._le(np.log(p), 1)


def polytrope_energy(kappa_cgs, KGEO, p_lo=1e-16, p_hi=1e4, N=4000):
    """p = kappa eps^2 with kappa in cgs (p in dyn cm^-2, eps / c^2 in g cm^-3); table in MeV fm^-3 for p in [p_lo, p_hi]."""
    kappa_km2 = kappa_cgs / G_CGS / 1e10                 # geometric: p_geo = (kappa / G) eps_geo^2, kappa / G in km^2
    k = kappa_km2 * KGEO                                 # (MeV fm^-3)^-1
    p = np.logspace(np.log10(p_lo), np.log10(p_hi), N)
    e = np.sqrt(p / k)
    n = e / (M_N_MEV * (1 + k * e))
    return TableEOS(n, e, p, name=f'polytrope_kappa{kappa_cgs:g}', source=f'p = kappa eps^2, kappa = {kappa_cgs:g} cgs (kappa / G = {kappa_km2:.6g} km^2)')


def polytrope_jump(kappa_km2, rho_d_cgs, jump, p_lo=1e-16, p_hi=1e4, N=4000):
    """Two-phase polytrope with a density discontinuity (Miniutti, Pons, Berti, Gualtieri & Ferrari 2003, MNRAS 338, 389, eq. 10), Gamma = 2:
    p = kappa eps^2 for eps < rho_d (kappa = K (1 + jump)^2, given in km^2) and p = K eps^2 for eps > rho_d (1 + jump); eps jumps from rho_d to
    rho_d (1 + jump) at p_t = kappa rho_d^2. n_b from the first law in each phase, with mu = (eps + p) / n continuous at p_t. Two pieces (cubic);
    the rows next to p_t sit at p_t exp(-+1e-9), so that the break of the piecewise interpolant is p_t."""
    from .star import KGEO
    k1 = kappa_km2 * KGEO                                # (MeV fm^-3)^-1
    k2 = k1 / (1 + jump)**2
    e_d = rho_d_cgs * (C.c * 1e2)**2 / (C.e * 1e13) * 1e-39      # g cm^-3 -> MeV fm^-3
    p_t = k1 * e_d**2
    p1 = np.logspace(np.log10(p_lo), np.log10(p_t) - 1e-9 / np.log(10), N)
    p2 = np.logspace(np.log10(p_t) + 1e-9 / np.log(10), np.log10(p_hi), N // 4)
    e1, e2 = np.sqrt(p1 / k1), np.sqrt(p2 / k2)
    n1 = e1 / (M_N_MEV * (1 + k1 * e1))
    mu = (e_d + p_t) / (e_d / (M_N_MEV * (1 + k1 * e_d)))
    e_u = e_d * (1 + jump)
    n2 = e2 / (1 + k2 * e2) * ((e_u + p_t) / mu) * (1 + k2 * e_u) / e_u
    piece = np.concatenate([np.zeros(N, int), np.ones(N // 4, int)])
    return TableEOS(np.concatenate([n1, n2]), np.concatenate([e1, e2]), np.concatenate([p1, p2]), name=f'polyjump_{rho_d_cgs:.3g}_{jump:g}',
                    source=f'Miniutti et al. 2003 eq. 10: Gamma = 2, K (1 + d)^2 = {kappa_km2:g} km^2, rho_d = {rho_d_cgs:g} g cm^-3, d = {jump:g}',
                    piece=piece, kinds=['cubic', 'cubic'])
