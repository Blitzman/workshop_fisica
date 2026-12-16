"""Step 1 (LAB_NOTEBOOK §17.1, H17.2): count the zeros of the Stage 3 matching determinant inside rectangles of the nu plane.

Argument principle: the number of zeros inside a closed contour is the winding number of det M(w) / (2 pi), provided det M is
holomorphic inside and on the contour (here: no poles; omega = 0 and +-m_a are outside the region). The Stage 3 exterior column
of `coupled.launch` is normalised at a far endpoint that depends on |Im(k e^{i angle})|, which multiplies the column by a factor
that is not holomorphic in w. That does not move zeros, but it would spoil the count; here the far endpoint along each ray is
fixed per rectangle (computed from a reference frequency), so the normalisation is holomorphic. The ray angle is also fixed per
rectangle and must keep every outgoing wave decaying on the whole rectangle (checked).

The contour is sampled adaptively: an edge segment is bisected until consecutive values of det differ in argument by less than
max_step (default pi/4) and in log|det| by less than 2. The result is the rounded winding number and its distance from an integer.
"""
import argparse

import numpy as np
from scipy.integrate import solve_ivp

from common.star_table import StarTable

from . import coupled as CP
from .coupled import Problem, coefficients
from .run import ROOT, LaurentTables, matrices, modes


def outgoing_fixed(w, mass, radius, angle, end, ma=None):
    """run.outgoing with a fixed far endpoint s = end along the ray (holomorphic normalisation u(end) = 1)."""
    k = w if ma is None else np.sqrt(w * w - ma * ma + 0j)
    ray = np.exp(1j * np.deg2rad(angle))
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
    sol = solve_ivp(rhs, (end, 0), [1 + 0j, p], method='DOP853', rtol=1e-11, atol=1e-15)
    return modes._ok(sol).y[:, -1]


class Counting(Problem):
    """Problem with the outgoing columns normalised at fixed far endpoints (one per channel)."""

    def __init__(self, st, tabs, ext, angle, w_ref, length=40, **kw):
        super().__init__(st, tabs, ext, angle, **kw)
        ray = np.exp(1j * np.deg2rad(angle))
        ks = [w_ref] + ([np.sqrt(w_ref * w_ref - st.ma**2 + 0j)] if st.nu_a else [])
        self.ends = [length / (k * ray).imag for k in ks]

    def launch(self, w, r):
        st, angle = self.st, self.angle
        f = 1 - 2 * st.Mt / r
        mass = st.Mt
        state = (mass, np.log(f) / 2, 0j, 0j)
        a = np.asarray(self.ext(r, w, 2, *coefficients(st, r, state))).reshape(4, 4)
        h = r**4 / (2 * r + 3 * mass)
        j = h * np.array([-f, 1])
        dj = j * (4 / r - 2 / (2 * r + 3 * mass)) + h * np.array([-2 * mass / r**2, 0])
        z, dz = outgoing_fixed(w, mass, r, angle, self.ends[0])
        gw = np.linalg.solve(np.stack([j, f * (dj + j @ a[:2, :2])]), [z, dz])
        if not st.nu_a:
            return gw[:, None]
        u, du = outgoing_fixed(w, mass, r, angle, self.ends[1], st.ma)
        return np.array([[gw[0], 0], [gw[1], 0], [0, u / r**3], [0, (du / f - 3 * u / r) / r**3]])

    def exterior(self, w, scales):
        saved = CP.launch
        CP.launch = lambda w_, r_, mass, angle, ext, st: self.launch(w_, r_)
        try:
            return super().exterior(w, scales)
        finally:
            CP.launch = saved

    def det(self, nu):
        return np.linalg.det(self.match(modes.omega_of(nu)))


def check_contour(st, angle, corners):
    """Every outgoing wave decays along the ray on the rectangle (the corners bound the arguments)."""
    ray = np.exp(1j * np.deg2rad(angle))
    for nu in corners:
        w = modes.omega_of(nu)
        ks = [w] + ([np.sqrt(w * w - st.ma**2 + 0j)] if st.nu_a else [])
        if any((k * ray).imag <= 0 for k in ks) or w.real <= st.ma:
            raise ValueError(f'angle {angle} does not keep the waves decaying at nu = {nu}')


def winding(fun, corners, max_step=np.pi / 4, max_depth=12, log=print):
    """Winding number of fun along the closed polygon through corners (counter-clockwise), adaptively sampled."""
    total, nevals = 0.0, 0
    cache = {}

    def f(z):
        nonlocal nevals
        if z not in cache:
            cache[z] = fun(z)
            nevals += 1
        return cache[z]

    def edge(a, b, fa, fb, depth):
        d = np.angle(fb / fa)
        if (abs(d) < max_step and abs(np.log(abs(fb / fa))) < 2) or depth >= max_depth:
            if depth >= max_depth:
                log(f'  warning: max depth at {a} -> {b} (darg = {d:.3f})')
            return d
        m = (a + b) / 2
        fm = f(m)
        return edge(a, m, fa, fm, depth + 1) + edge(m, b, fm, fb, depth + 1)

    pts = list(corners) + [corners[0]]
    for a, b in zip(pts[:-1], pts[1:]):
        # start each edge with 4 pieces so that a full turn cannot hide between the end points
        sub = [a + (b - a) * t for t in np.linspace(0, 1, 5)]
        for p, q in zip(sub[:-1], sub[1:]):
            total += edge(p, q, f(p), f(q), 0)
    n = total / (2 * np.pi)
    log(f'  winding {n:.6f} -> {round(n)} zeros ({nevals} evaluations)')
    return round(n), abs(n - round(n)), nevals


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('rect', type=float, nargs=4, metavar=('RE0', 'RE1', 'IM0', 'IM1'),
                    help='rectangle in kHz: Re nu from RE0 to RE1, Im nu from IM0 to IM1 (IM negative)')
    ap.add_argument('--angle', type=float, default=60)
    ap.add_argument('--max-step', type=float, default=np.pi / 4)
    args = ap.parse_args(argv)
    folder = ROOT / 'S1_star_background/outputs'
    st = StarTable(folder / 'eos_bsk26.csv', folder / 'star_nua4.csv')
    re0, re1, im0, im1 = args.rect
    corners = [complex(re0, im0), complex(re1, im0), complex(re1, im1), complex(re0, im1)]   # counter-clockwise
    check_contour(st, args.angle, corners)
    fn = matrices()
    # reference: the corner with the smallest Im(k e^{i angle}), so that every ray is at least `length` e-folds long
    w_ref = modes.omega_of(min(corners, key=lambda z: (modes.omega_of(z) * np.exp(1j * np.deg2rad(args.angle))).imag))
    pr = Counting(st, LaurentTables(st, *fn), fn[1], args.angle, w_ref)
    print(f'rectangle Re [{re0}, {re1}] Im [{im0}, {im1}] kHz, angle {args.angle}', flush=True)
    winding(pr.det, corners, args.max_step, log=lambda s: print(s, flush=True))


if __name__ == '__main__':
    main()
