"""Step 2 (LAB_NOTEBOOK §17.2, H17.4): Stage 3 matching with the scalar channel open or closed.

The scalar exterior wave is e^{i k r} r^{i M (2 w^2 - ma^2)/k} (1 + O(1/r)), k^2 = w^2 - ma^2. Two branches:
  open   k = sqrt(w^2 - ma^2) (principal): the outgoing wave of `run.outgoing`, continued from real k > 0 above threshold;
  closed k = i sqrt(ma^2 - w^2) (principal), Im k > 0: the wave decaying at large r (quasi-bound), for Re w below threshold.
Both are analytic in w away from the cut of their own square root (closed: real w > ma; open: real w < ma). The same vacuum ODE
and asymptotic start serve both; along a ray with Im(k e^{i angle}) > 0 the wanted solution grows inwards and any admixture of
the other one decays inwards, so the start error is suppressed by about e^{-2 length}. The gravitational channel is always the
outgoing Zerilli wave.

`--end-fixed` normalises each column at a far endpoint that does not depend on w (needed for the argument principle).
"""
import argparse

import numpy as np
from scipy.integrate import solve_ivp

from common.star_table import StarTable

from .coupled import Problem, coefficients
from .run import ROOT, LaurentTables, matrices, modes


def kscalar(w, ma, branch):
    if branch == 'open':
        return np.sqrt(w * w - ma * ma + 0j)
    if branch == 'closed':
        return 1j * np.sqrt(ma * ma - w * w + 0j)
    raise ValueError(branch)


def vacuum_wave(w, mass, radius, angle, k, end, ma=None, rtol=1e-11):
    """(u, du/dr*) at radius of the Zerilli (ma None) or scalar wave e^{ikr*}..., normalised to u = 1 at s = end on the ray."""
    ray = np.exp(1j * np.deg2rad(angle))
    if (k * ray).imag <= 0 or not 0 < angle < 90:
        raise ValueError(f'k = {k} does not decay along the ray at angle {angle}')
    m = mass

    def rhs(s, y):
        r = radius + s * ray
        f = 1 - 2 * m / r
        if ma is None:
            v = f * (24 * r**3 + 24 * m * r * r + 36 * m * m * r + 18 * m**3) / (r**3 * (2 * r + 3 * m)**2)
        else:
            v = f * (ma * ma + 6 / r**2 + 2 * m / r**3)
        u, p = y
        return (ray / f * (p - 1j * k * u), ray / f * ((v - w * w) * u - 1j * k * p))

    p = 1j * k
    if ma is not None:
        p += 1j * m * ma**2 / (k * (radius + end * ray))
    sol = solve_ivp(rhs, (end, 0), [1 + 0j, p], method='DOP853', rtol=rtol, atol=1e-15)
    return modes._ok(sol).y[:, -1]


class Channel(Problem):
    def __init__(self, st, tabs, ext, angle=40, branch='open', length=40, w_ref=None, **kw):
        super().__init__(st, tabs, ext, angle, **kw)
        self.branch, self.length = branch, length
        self.fixed = None if w_ref is None else self.ends(w_ref)

    def ks(self, w):
        return [w] + ([kscalar(w, self.st.ma, self.branch)] if self.st.nu_a else [])

    def ends(self, w):
        ray = np.exp(1j * np.deg2rad(self.angle))
        return [self.length / (k * ray).imag for k in self.ks(w)]

    def launch(self, w, r):
        st, angle = self.st, self.angle
        ks, ends = self.ks(w), self.fixed or self.ends(w)
        f = 1 - 2 * st.Mt / r
        mass = st.Mt
        a = np.asarray(self.ext(r, w, 2, *coefficients(st, r, (mass, np.log(f) / 2, 0j, 0j)))).reshape(4, 4)
        h = r**4 / (2 * r + 3 * mass)
        j = h * np.array([-f, 1])
        dj = j * (4 / r - 2 / (2 * r + 3 * mass)) + h * np.array([-2 * mass / r**2, 0])
        z, dz = vacuum_wave(w, mass, r, angle, ks[0], ends[0])
        gw = np.linalg.solve(np.stack([j, f * (dj + j @ a[:2, :2])]), [z, dz])
        if not st.nu_a:
            return gw[:, None]
        u, du = vacuum_wave(w, mass, r, angle, ks[1], ends[1], st.ma)
        return np.array([[gw[0], 0], [gw[1], 0], [0, u / r**3], [0, (du / f - 3 * u / r) / r**3]])

    def exterior(self, w, scales):
        st = self.st
        cols = self.launch(w, self.radius(self.end))
        n = len(cols)
        q = np.array(self.ks(w))

        def rhs(x, flat):
            r = self.radius(x)
            a = np.asarray(self.ext(r, w, 2, *coefficients(st, r, self.state(x)))).reshape(4, 4)[:n, :n]
            y = flat.reshape(cols.shape)
            return (self.dr * (a @ y - y * (1j * q))).ravel()

        sol = solve_ivp(rhs, (self.end, self.offset), (cols * scales).ravel(), method='DOP853', rtol=1e-10, atol=1e-40)
        return modes._ok(sol).y[:, -1].reshape(cols.shape)


def report(pr, q):
    """Root diagnostics: smallest singular values of the normalised matrix and the scalar/metric amplitude split."""
    m = pr.match(modes.omega_of(q))
    a = m / np.linalg.norm(m, axis=1)[:, None]
    a /= np.linalg.norm(a, axis=0)
    _, s, vh = np.linalg.svd(a)
    c = vh[-1].conj() / np.linalg.norm(a, axis=0)        # coefficients of the unnormalised columns (up to row scaling)
    return {'sv': [float(x) for x in s[-2:]], 'amp_gw': float(abs(c[3])), 'amp_scalar': float(abs(c[4]))}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('seeds', type=complex, nargs='+', help='kHz')
    ap.add_argument('--nu-a', default='4')
    ap.add_argument('--branch', choices=['open', 'closed'], default='open')
    ap.add_argument('--angle', type=float, default=40)
    args = ap.parse_args(argv)
    folder = ROOT / 'S1_star_background/outputs'
    st = StarTable(folder / 'eos_bsk26.csv', folder / f'star_nua{args.nu_a}.csv')
    fn = matrices()
    pr = Channel(st, LaurentTables(st, *fn), fn[1], args.angle, args.branch)
    nu_t = modes.kHz(st.ma)
    print(f'nu_a = {args.nu_a} kHz, threshold Re nu = {nu_t:.4f} kHz, branch {args.branch}, angle {args.angle}', flush=True)
    for seed in args.seeds:
        def det(z):
            return np.linalg.det(pr.match(modes.omega_of(z)))
        q = modes.muller(det, seed * .999, seed * 1.001, seed, tol=1e-10)
        k = kscalar(modes.omega_of(q), st.ma, args.branch)
        print(f'seed {seed}: nu = {q:.10f} kHz  k_scalar = {k:.5f}/km  {report(pr, q)}', flush=True)


if __name__ == '__main__':
    main()
