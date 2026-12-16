"""N6 regular basis and Zerilli transformation from the N3 SciPy solver."""
import numpy as np
from scipy import constants as C
from scipy.integrate import solve_ivp

from .background import bgvals

CKMS = C.c / 1e3            # km/s
ATOL0 = 1e-15               # absolute tolerance on seeds of O(1) (H29: with 1e-40 the integrators choked on components that start at 0)


def kHz(omega):
    """omega in km^-1 -> nu in kHz."""
    return omega * CKMS / (2 * np.pi) / 1e3


def omega_of(nu_khz):
    return 2 * np.pi * nu_khz * 1e3 / CKMS


def _ok(sol):
    """H29: si solve_ivp no llega al final, se lanza (antes se tomaba s.y[:, -1] sin mirar status)."""
    if sol.status < 0:
        raise RuntimeError(f'solve_ivp: {sol.message}')
    return sol


def muller(f, z0, z1, z2, tol=1e-10, maxit=40):
    f0, f1, f2 = f(z0), f(z1), f(z2)
    for _ in range(maxit):
        h1, h2 = z1 - z0, z2 - z1
        d1, d2 = (f1 - f0) / h1, (f2 - f1) / h2
        a = (d2 - d1) / (h2 + h1)
        b = a * h2 + d2
        D = np.sqrt(b * b - 4 * f2 * a)
        den = b + D if abs(b + D) > abs(b - D) else b - D
        dz = -2 * f2 / den
        z0, z1, z2 = z1, z2, z2 + dz
        f0, f1, f2 = f1, f2, f(z2)
        if abs(dz) < tol * abs(z2):
            return z2
    raise RuntimeError('Muller no converge')


def center(st, omega, ll, K0, W0, T0, r0):
    """Conditions at the centre of the extended system: LD plus the axion corrections in X(0) and delta theta''(0) (leading order)."""
    b = bgvals(st, r0)
    P, xv, e0v, p, M1v, Vvv = b[0], b[5], b[9], b[10], b[14], b[16]
    eps = e0v + xv * b[13]
    if st.nu_a:
        xc = st.matter(st.p0 * st.KGEO, st.thc)[2]
        tpp0 = (4 * st.ma**2 / st.beta * (xc - 1) * st.g1(st.thc)) / 3
    else:
        tpp0 = 0.0
    H1 = (2 * ll * K0 + 16 * np.pi * (eps + p) * W0) / (ll * (ll + 1))
    X = (eps + p) * np.exp(P) * ((4 * np.pi / 3 * (eps + 3 * p) - omega**2 * np.exp(-2 * P) / ll) * W0 + K0 / 2)
    if st.nu_a:
        X += np.exp(P) * (xv * M1v * (T0 + tpp0 * W0) - 8 * np.pi / 3 * (eps + p) * Vvv * W0)
    return np.array([H1, K0, W0, X, T0, 0.0], dtype=complex)


def basis(st, tabs, omega, ll, dyn=True, r0=1e-3, r1=0.5, rtol=1e-10, rm=None, profiles=None, scalar_mix=1):
    """Regular solutions from the centre to R and their continuation outside to r_m. Returns [(X(R), y_exterior(r_m)) per seed]."""
    if ll != tabs.ell:
        raise ValueError(f'Mode ell={ll} does not match coefficient tables with ell={tabs.ell}')
    dyn = dyn and bool(st.nu_a)
    seeds = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0)] + ([(0.0, 0.0, 1.0)] if dyn else [])
    ki, ke = (None, None) if dyn else ((0, 1, 2, 3), (0, 1))
    R, rm = st.R, st.R if rm is None else rm
    segs = tabs.segments(r1, R)                      # [r1, R] cut at the EOS breaks: stop and restart there with the same state (tables.py)
    fis = {g: tabs.rhs_int(omega, ki, g) for g, _, _ in segs}
    fo = tabs.rhs_ext(omega, ke)
    def integrate(rhs, a, b, y, atol):
        sol = _ok(solve_ivp(rhs, (a, b), y, method='DOP853', rtol=rtol, atol=atol,
                            dense_output=profiles is not None))
        if profiles is not None:
            profiles[-1].append((a, b, sol.sol))
        return sol.y[:, -1]

    g0 = segs[0][0]
    out = []
    for K0, W0, T0 in seeds:
        y0 = center(st, omega, ll, K0, W0, T0, r0)
        if T0 and scalar_mix != 1:
            # Pure scalar seed. Only the pressure constraint mixes in T0.
            y0[3] *= scalar_mix
        if ki is not None:
            y0 = y0[list(ki)]
        if profiles is not None:
            profiles.append([])
        y1 = integrate(fis[g0], r0, r1, y0, ATOL0)
        atol1 = ATOL0 * np.max(np.abs(y1))
        yR = y1
        for g, a, b in segs:
            yR = integrate(fis[g], a, b, yR, atol1)
        yR6 = yR if ki is None else np.concatenate([yR, np.zeros(2, dtype=complex)])
        ye = np.array([yR6[0], yR6[1], yR6[4], yR6[5]]) if ke is None else np.array([yR6[0], yR6[1]])
        if rm > R:
            ye = integrate(fo, R, rm, ye, 1e-40)
        if ke is not None:
            ye = np.concatenate([ye, np.zeros(2, dtype=complex)])
        out.append((yR6[3], ye))
    return out


def zerilli(st, tabs, omega, ll, ye, rm):
    """(Z, dZ per tortoise radius) of the Zerilli wave built with (H1, K) at r_m (outside, no background axion)."""
    dy = tabs.mat_ext(rm, omega) @ ye
    M = st.y_at(rm)[0]
    nn = (ll - 1) * (ll + 2) / 2
    f = lambda x_: 1 - 2 * M / x_
    h1, k, dh1, dk = ye[0], ye[1], dy[0], dy[1]
    pref = rm**(ll + 2) / (nn * rm + 3 * M)
    dpref = pref * ((ll + 2) / rm - nn / (nn * rm + 3 * M))
    Z = pref * (k - f(rm) * h1)
    dZ = dpref * (k - f(rm) * h1) + pref * (dk - 2 * M / rm**2 * h1 - f(rm) * dh1)
    return Z, f(rm) * dZ
