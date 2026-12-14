"""S1: an equation of state given as a table (n_b, eps, p) instead of the BSk26 analytic fits.

`TableEOS` is interchangeable with `bsk26.EOS` (attributes n, e, p, p_min; methods eps, nb, cs2 of p in MeV fm^-3) and builds the same
interpolants: cubic splines of ln eps and ln n against ln p, with c_s^2 = dp/deps from the eps(p) spline. Rows that do not increase in p are dropped,
as bsk26.EOS does. Consumers (common/star_table.py) rebuild exactly these splines from the table S1 writes, so S1 and its consumers see the same EOS.

`polytrope_energy` tabulates p = kappa eps^2 (eps = energy density; the convention of Lindblom-Mendell-Ipser 1997 and Yoshida-Kojima 1997) with
n_b from the first law d eps / d n = (eps + p) / n, normalised to eps / m_N at low density: n = eps / (m_N (1 + kappa eps)). Used only as a test.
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
