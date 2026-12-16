"""Step 2 test (LAB_NOTEBOOK §17.2, H17.3): closed scalar channel on a static star.

A massive test scalar (mass mu, l = 2) on the static background of the ordinary star (no axion). Regular at the centre; in the
exterior (Schwarzschild, mass M) the closed channel kappa = sqrt(mu^2 - w^2) > 0 is imposed by integrating the DECAYING solution
inwards from far away (stable: any admixture of the growing solution decays inwards). Bound states are the real w where the
Wronskian of the two vanishes. They are compared with the gravitational-atom levels of Baumann, Chia, Stout and ter Haar,
JCAP 12 (2019) 006, eqs. (2.28)-(2.29), for a non-rotating centre:
    E/mu = 1 - a^2/(2 n^2) - a^4/(8 n^4) + f_nl a^4 / n^3,   f_nl = -6/(2l+1) + 2/n,   a = M mu,
valid for a <~ 0.2 according to the authors; the next correction is O(a^6) here (the spin term vanishes).

Field equation (ds^2 = e^{2 Phi} dt^2 - e^{2 lambda} dr^2 - r^2 dOmega^2, phi = f(r) Y_lm e^{-i w t}):
    f' = e^{lambda - Phi} psi / r^2,   psi' = -e^{Phi + lambda} r^2 (w^2 e^{-2 Phi} - mu^2 - l(l+1)/r^2) f.
"""
import argparse
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from common.star_table import StarTable

from .run import ROOT

LL = 2


def metric(st, r):
    """(Phi, lambda) at r: the star table inside, Schwarzschild outside."""
    if r < st.R:
        m, _, phi, _, _ = st.y_at(r)
        return phi + st.Phi_shift, -0.5 * math.log(1 - 2 * m / r)     # the table's Phi is unshifted (S1 metadata Phi_shift)
    f = 1 - 2 * st.M / r
    return 0.5 * math.log(f), -0.5 * math.log(f)


def rhs(st, w, mu):
    def f(r, y):
        phi, lam = metric(st, r)
        return [math.exp(lam - phi) * y[1] / r**2,
                -math.exp(phi + lam) * r**2 * (w * w * math.exp(-2 * phi) - mu * mu - LL * (LL + 1) / r**2) * y[0]]
    return f


def regular(st, w, mu, rm, r0=1e-3, rtol=1e-12):
    phi, lam = metric(st, r0)
    y0 = [r0**LL, math.exp(phi - lam) * r0**2 * LL * r0**(LL - 1)]
    pts = [r0, st.R, rm] if rm > st.R else [r0, rm]
    y = y0
    for a, b in zip(pts[:-1], pts[1:]):                  # stop at the surface: the metric is only C^1 there
        s = solve_ivp(rhs(st, w, mu), (a, b), y, method='DOP853', rtol=rtol, atol=1e-300)
        if not s.success:
            raise RuntimeError(s.message)
        y = s.y[:, -1]
    return y


def decaying(st, w, mu, rm, depth=40.0, rtol=1e-12):
    """Decaying exterior solution integrated inwards from r_far, where the decaying branch is depth e-folds below r_m."""
    M = st.M
    kappa = math.sqrt(mu * mu - w * w)
    nu = M * (2 * w * w - mu * mu) / kappa               # Coulomb exponent of the Schwarzschild asymptotics
    rf = rm + depth / (2 * kappa)
    f0 = rf**(nu - 1)                                    # e^{-kappa r} dropped: an overall scale
    df = f0 * ((nu - 1) / rf - kappa)
    F = 1 - 2 * M / rf
    y0 = [f0, F * rf**2 * df]                            # psi = e^{Phi - lambda} r^2 f' = F r^2 f'
    s = solve_ivp(rhs(st, w, mu), (rf, rm), y0, method='DOP853', rtol=rtol, atol=1e-300)
    if not s.success:
        raise RuntimeError(s.message)
    return s.y[:, -1]


def wronskian(st, w, mu, rm):
    a, b = regular(st, w, mu, rm), decaying(st, w, mu, rm)
    return (a[0] * b[1] - a[1] * b[0]) / (math.hypot(*a) * math.hypot(*b))


def levels(alpha, n):
    f = -6 / (2 * LL + 1) + 2 / n
    return 1 - alpha**2 / (2 * n * n) - alpha**4 / (8 * n**4) + f * alpha**4 / n**3


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--alpha', type=float, nargs='+', default=[0.05, 0.1])
    ap.add_argument('--n', type=int, nargs='+', default=[3, 4, 5])
    ap.add_argument('--rm-factor', type=float, default=2.0, help='matching radius in units of R')
    args = ap.parse_args(argv)
    folder = ROOT / 'S1_star_background/outputs'
    st = StarTable(folder / 'eos_bsk26.csv', folder / 'star_noaxion.csv')
    print(f'star: M = {st.M:.6f} km, R = {st.R:.4f} km; Phi(R-) - ln F(R)/2 = {metric(st, st.R * (1 - 1e-9))[0] - 0.5 * math.log(1 - 2 * st.M / st.R):.2e}')
    rm = args.rm_factor * st.R
    for alpha in args.alpha:
        mu = alpha / st.M
        for n in args.n:
            e = levels(alpha, n)
            # bracket between the neighbouring Bohr levels
            lo = 1 - alpha**2 / (2 * (n - 0.5)**2)
            hi = min(1 - alpha**2 / (2 * (n + 0.5)**2), 1 - 1e-14)
            g = lambda x: wronskian(st, x * mu, mu, rm)
            x = brentq(g, lo, hi, xtol=1e-15, rtol=1e-15)
            d = (x - e) / alpha**4
            print(f'alpha = {alpha:.3f} n = {n}: E/mu = {x:.14f}   formula {e:.14f}   (E - formula)/(mu alpha^4) = {d:+.3e}'
                  f'   (alpha^2 = {alpha**2:.1e})', flush=True)


if __name__ == '__main__':
    main()
