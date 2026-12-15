"""N5 (copied verbatim from N3_modes_fullgr_axion/tables.py). N3: Laurent-coefficient tables of the numerical matrices, built on the stored nodes of the star table.

A(r, w) = A_-1(r)/w^2 + A_0(r) + w^2 A_1(r) with real coefficient matrices that depend only on the star. They are evaluated EXACTLY at the nodes of the S1 table
(vectorised, three values of w^2 and a 3 x 3 solve) and interpolated with a cubic spline in r. What is tabulated is r^2 A (smooth at the regular singular
centre, where A has 1/r and 1/r^2 entries). One right-hand-side call then costs one spline lookup of the 3 n^2 columns plus a small complex combination
(about 10 us instead of about 520 us for the legacy bgvals + A). The nodes of the S1 table are uniform in ln p (dense in r near the surface), uniform in r
and geometric near the centre, so the coefficient tables inherit that resolution.

Piecewise EOS (break radii r_t in the star table): one interior table per phase, regions 'i0', 'i1', ... from the centre out ('i' alone when there is
no break). The node r_t ends one phase and starts the next; its coefficients are evaluated with the EOS of each side (ln p moved BREAK_SIDE into the
phase). The integration stops and restarts at r_t with the same state (modes.basis): with slow conversion (H1, K, W, X, delta theta, delta theta') are
continuous, and the matrices contain eps, n, c_s^2, Phi'' and dn/dr but no derivative of them, so nothing else happens at r_t.
"""
from bisect import bisect_right

import numpy as np

from .background import background_arrays
from common.star_table import _FastSpline

W_FIT = np.array([0.04, 0.12, 0.35])             # km^-1: three real frequencies for the Laurent fit
VINV = np.linalg.inv(np.column_stack([1 / W_FIT**2, np.ones(3), W_FIT**2]))
BREAK_SIDE = 1e-12                               # relative shift of p at a break node, into the phase being tabulated


def _entries(flat, n, st, r, state, w, ell):
    B = background_arrays(st, r, *state)
    vals = flat(r, w, ell, *B)
    out = np.empty((len(r), n * n))
    for j, v in enumerate(vals):
        out[:, j] = v
    return out


def _laurent(flat, n, st, r, state, ell):
    A3 = np.stack([_entries(flat, n, st, r, state, w, ell) for w in W_FIT])
    c = np.einsum('ij,jnk->ink', VINV, A3)
    return np.concatenate([c[0], c[1], c[2]], axis=1) * (r**2)[:, None]       # r^2 x [A_-1, A_0, A_1]


class LaurentTables:
    """Interior and exterior coefficient tables for one multipole (ell >= 2)."""

    def __init__(self, st, flat_i, flat_e, *, ell=2):
        if not isinstance(ell, (int, np.integer)) or ell < 2:
            raise ValueError(f'Expected an integer ell >= 2, got {ell!r}')
        self._ell = ell
        self.st = st
        c, i = st.cols, st.i_stop
        r = c['r_km']
        ri, ro = r[:i + 1], r[i:]
        state_o = (c['m_km'][i:], np.zeros(len(ro)), c['Phi'][i:], c['theta'][i:], c['thetap'][i:])
        self._Yo = _laurent(flat_e, 4, st, ro, state_o, ell)
        self.ri, self.ro = ri, ro
        cuts = list(getattr(st, 'i_breaks', []))
        ends = [0] + cuts + [i]
        self.regions = ['i'] if not cuts else [f'i{j}' for j in range(len(cuts) + 1)]
        self.r_edges = [float(r[a]) for a in ends]           # first node, break radii, R_stop
        self._tab = {}
        for name, a, b in zip(self.regions, ends[:-1], ends[1:]):
            p = np.exp(c['ln_p'][a:b + 1])
            if a > 0:
                p[0] *= 1 - BREAK_SIDE                       # outer side of the break below: the lower-pressure phase
            if b < i:
                p[-1] *= 1 + BREAK_SIDE                      # inner side of the break above
            state = (c['m_km'][a:b + 1], p, c['Phi'][a:b + 1], c['theta'][a:b + 1], c['thetap'][a:b + 1])
            self._tab[name] = (_laurent(flat_i, 6, st, r[a:b + 1], state, ell), r[a:b + 1])
        if not cuts:
            self._Yi = self._tab['i'][0]
        self._fs = {}

    @property
    def ell(self):
        return self._ell

    def _spline(self, region, n, keep):
        key = (region, keep)
        if key not in self._fs:
            Y, r = (self._Yo, self.ro) if region == 'o' else self._tab[region]
            kk = range(n) if keep is None else keep
            cols = [k * n * n + a * n + b for k in range(3) for a in kk for b in kk]
            fs = _FastSpline(r, Y[:, cols])
            fs.xl = fs.x.tolist()
            self._fs[key] = fs
        return self._fs[key]

    def _rhs(self, region, n, omega, keep):
        fs = self._spline(region, n, keep)
        m = n if keep is None else len(keep)
        w2 = omega**2
        iw2, q = 1 / w2, m * m
        xl, C, last = fs.xl, fs.c, fs.n - 2

        def f(rr, y):
            # the spline lookup of _FastSpline inlined (same interval, same Horner): bisect on a list is cheaper than np.searchsorted for one radius
            i = bisect_right(xl, rr) - 1
            i = 0 if i < 0 else (last if i > last else i)
            dx = rr - xl[i]
            c = C[i]
            c = ((c[0] * dx + c[1]) * dx + c[2]) * dx + c[3]
            return ((c[:q] * iw2 + c[q:2 * q] + c[2 * q:] * w2).reshape(m, m) @ y) / (rr * rr)
        return f

    def rhs_int(self, omega, keep=None, region='i'):
        return self._rhs(region, 6, omega, keep)

    def segments(self, r1, R):
        """[(region, a, b)] covering [r1, R] in order, cut at the break radii (r1 must lie in the first phase)."""
        if len(self.regions) == 1:
            return [('i', r1, R)]
        assert r1 < self.r_edges[1], 'the first break lies inside the centre segment'
        edges = [r1] + self.r_edges[1:-1] + [R]
        return [(g, a, b) for g, a, b in zip(self.regions, edges[:-1], edges[1:])]

    def rhs_ext(self, omega, keep=None):
        return self._rhs('o', 4, omega, keep)

    def mat_ext(self, rr, omega):
        c = self._spline('o', 4, None)(rr)
        return (c[:16] / omega**2 + c[16:32] + c[32:] * omega**2).reshape(4, 4) / (rr * rr)
