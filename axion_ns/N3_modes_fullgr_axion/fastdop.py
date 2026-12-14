"""N3: optional compiled integrator (--integrator numba). SciPy's DOP853 re-implemented in Numba, with N3's right-hand sides inside the kernel.

It mirrors, for a complex state, max_step = inf and first_step = None, scipy/integrate/_ivp:
  - common.select_initial_step (order = error_estimator_order = 7),
  - rk.RungeKutta._step_impl (SAFETY 0.9, MIN_FACTOR 0.2, MAX_FACTOR 10, min_step = 10 |nextafter(t) - t|, factor <= 1 after a rejection),
  - rk.DOP853._estimate_error_norm (E5/E3 combination), rk.rk_step (12 stages + the FSAL evaluation), and the 'finished' test of OdeSolver.step.
The tableau is SciPy's own (imported). Only the order of the floating-point sums differs (loops instead of BLAS dot), so a single integration agrees with
solve_ivp to rounding while both take the same steps; the step-size control amplifies rounding into different step sequences in some interior segments
(the error estimate is a cancelling sum), which moves the roots within the noise of the method (lab notebook, section 8). About 24x faster per root;
the first call in a process compiles the kernels (about 4 s; `warmup()` before forking a pool). No on-disk JIT cache: Numba does not reuse it for kernels
that take a function argument.

Right-hand sides (the same arithmetic as the SciPy closures they replace):
  rhs_table    tables.LaurentTables._rhs     y' = [(C_-1/w^2 + C_0 + w^2 C_1)(r) y] / r^2, cubic spline as common.star_table._FastSpline
  rhs_zerilli  modes.zerilli_amplitudes      the Zerilli equation outside r_m
  rhs_scalar   modes.exterior_L (bgx, f)     the exterior Klein-Gordon equation for r > r_k (tail from the outer star spline, vacuum beyond r_end)
"""
import numpy as np
from numba import njit
from scipy.integrate._ivp import dop853_coefficients as DC

NS = DC.N_STAGES                                  # 12
A_ = np.ascontiguousarray(DC.A[:NS, :NS])
B_ = np.ascontiguousarray(DC.B)
C_ = np.ascontiguousarray(DC.C[:NS])
E3_ = np.ascontiguousarray(DC.E3)
E5_ = np.ascontiguousarray(DC.E5)
SAFETY, MIN_FACTOR, MAX_FACTOR = 0.9, 0.2, 10.0
ERR_EXP = -1.0 / 8.0


@njit(cache=False)
def _nrm2(x):
    s = 0.0
    for v in x:
        s += v.real * v.real + v.imag * v.imag
    return s


@njit(cache=False)
def integrate(f, p, t0, t1, y0, rtol, atol, ts):
    """Returns (status, y_end, nfev, nsteps); status 0 finished, -1 step too small. ts: the accepted radii are written there while it has room (empty: none)."""
    n = y0.shape[0]
    direction = 1.0 if t1 > t0 else -1.0
    y = y0.copy()
    fc = np.empty(n, np.complex128)
    f(t0, y, p, fc)
    nfev = 1
    L = abs(t1 - t0)
    # ---- select_initial_step
    scale = np.empty(n)
    for j in range(n):
        scale[j] = atol + abs(y[j]) * rtol
    d0 = np.sqrt(_nrm2(y / scale)) / np.sqrt(n)
    d1 = np.sqrt(_nrm2(fc / scale)) / np.sqrt(n)
    if d0 < 1e-5 or d1 < 1e-5:
        h0 = 1e-6
    else:
        h0 = 0.01 * d0 / d1
    h0 = min(h0, L)
    y1 = y + h0 * direction * fc
    f1 = np.empty(n, np.complex128)
    f(t0 + h0 * direction, y1, p, f1)
    nfev += 1
    d2 = np.sqrt(_nrm2((f1 - fc) / scale)) / np.sqrt(n) / h0
    if d1 <= 1e-15 and d2 <= 1e-15:
        h1 = max(1e-6, h0 * 1e-3)
    else:
        h1 = (0.01 / max(d1, d2)) ** (1.0 / 8.0)
    h_abs = min(100 * h0, h1, L)
    # ---- steps
    K = np.empty((NS + 1, n), np.complex128)
    ytmp = np.empty(n, np.complex128)
    y_new = np.empty(n, np.complex128)
    f_new = np.empty(n, np.complex128)
    err5 = np.empty(n, np.complex128)
    err3 = np.empty(n, np.complex128)
    t = t0
    nsteps = 0
    if t == t1:
        return 0, y, nfev, nsteps
    while True:
        min_step = 10 * abs(np.nextafter(t, direction * np.inf) - t)
        if h_abs < min_step:
            h_abs = min_step
        accepted = False
        rejected = False
        while not accepted:
            if h_abs < min_step:
                return -1, y, nfev, nsteps
            h = h_abs * direction
            t_new = t + h
            if direction * (t_new - t1) > 0:
                t_new = t1
            h = t_new - t
            h_abs = abs(h)
            for j in range(n):
                K[0, j] = fc[j]
            for s in range(1, NS):
                for j in range(n):
                    acc = 0j
                    for q in range(s):
                        acc += K[q, j] * A_[s, q]
                    ytmp[j] = y[j] + acc * h
                f(t + C_[s] * h, ytmp, p, K[s])
            for j in range(n):
                acc = 0j
                for q in range(NS):
                    acc += K[q, j] * B_[q]
                y_new[j] = y[j] + h * acc
            f(t + h, y_new, p, f_new)
            nfev += NS
            for j in range(n):
                K[NS, j] = f_new[j]
            for j in range(n):
                sc = atol + max(abs(y[j]), abs(y_new[j])) * rtol
                a5 = 0j
                a3 = 0j
                for q in range(NS + 1):
                    a5 += K[q, j] * E5_[q]
                    a3 += K[q, j] * E3_[q]
                err5[j] = a5 / sc
                err3[j] = a3 / sc
            e5 = _nrm2(err5)
            e3 = _nrm2(err3)
            if e5 == 0 and e3 == 0:
                en = 0.0
            else:
                en = abs(h) * e5 / np.sqrt((e5 + 0.01 * e3) * n)
            if en < 1:
                if en == 0:
                    factor = MAX_FACTOR
                else:
                    factor = min(MAX_FACTOR, SAFETY * en ** ERR_EXP)
                if rejected:
                    factor = min(1.0, factor)
                h_abs *= factor
                accepted = True
            else:
                h_abs *= max(MIN_FACTOR, SAFETY * en ** ERR_EXP)
                rejected = True
        t = t_new
        if nsteps < ts.shape[0]:
            ts[nsteps] = t
        nsteps += 1
        for j in range(n):
            y[j] = y_new[j]
            fc[j] = f_new[j]
        if direction * (t - t1) >= 0:
            return 0, y, nfev, nsteps


# ---------------------------------------------------------------- right-hand sides
@njit(cache=False)
def rhs_table(r, y, p, out):
    """N3 Laurent-table RHS: y' = [(C_-1/w^2 + C_0 + w^2 C_1)(r) y] / r^2, cubic spline lookup as common.star_table._FastSpline."""
    xs, Cf, iw2, w2, m = p
    nx = xs.shape[0]
    lo, hi = 0, nx
    while lo < hi:                         # searchsorted(xs, r, 'right')
        mid = (lo + hi) // 2
        if r < xs[mid]:
            hi = mid
        else:
            lo = mid + 1
    i = lo - 1
    if i < 0:
        i = 0
    elif i > nx - 2:
        i = nx - 2
    dx = r - xs[i]
    q = m * m
    rr = r * r
    for a in range(m):
        acc = 0j
        for b in range(m):
            k = a * m + b
            cm = ((Cf[i, 0, k] * dx + Cf[i, 1, k]) * dx + Cf[i, 2, k]) * dx + Cf[i, 3, k]
            c0 = ((Cf[i, 0, k + q] * dx + Cf[i, 1, k + q]) * dx + Cf[i, 2, k + q]) * dx + Cf[i, 3, k + q]
            c1 = ((Cf[i, 0, k + 2 * q] * dx + Cf[i, 1, k + 2 * q]) * dx + Cf[i, 2, k + 2 * q]) * dx + Cf[i, 3, k + 2 * q]
            acc += (cm * iw2 + c0 + c1 * w2) * y[b]
        out[a] = acc / rr


@njit(cache=False)
def rhs_zerilli(x, u, p, out):
    M, nn, w2, a3, a2, a1, a0, m3 = p
    fx = 1 - 2 * M / x
    vz = fx * (a3 * x**3 + a2 * x**2 + a1 * x + a0) / (x**3 * (nn * x + m3)**2)
    out[0] = u[1] / fx
    out[1] = -(w2 - vz) * u[0] / fx


_NOTRACE = np.empty(0)
STATS = {'calls': 0, 'nfev': 0, 'steps': 0}           # cumulative counters (diagnostics)


def run(f, p, t0, t1, y0, rtol, atol, what=''):
    """Integrate from t0 to t1; returns (y(t1), nfev, steps) and raises, as modes._ok, if the step size underflows."""
    st, y, nfev, ns = integrate(f, p, float(t0), float(t1), np.ascontiguousarray(y0, dtype=np.complex128), float(rtol), float(atol), _NOTRACE)
    STATS['calls'] += 1; STATS['nfev'] += nfev; STATS['steps'] += ns
    if st < 0:
        raise RuntimeError(f'fast DOP853 ({what}): required step size is less than spacing between numbers')
    return y, nfev, ns


def table_params(tabs, region, n, keep, omega):
    fs = tabs._spline(region, n, keep)
    m = n if keep is None else len(keep)
    w2 = complex(omega)**2
    return (fs.x, fs.c, 1 / w2, w2, m)


def zerilli_params(M, nn, omega):
    return (float(M), float(nn), complex(omega)**2, 2 * nn**2 * (nn + 1), 6 * nn**2 * M, 18 * nn * M**2, 18 * M**3, 3 * M)


@njit(cache=False)
def rhs_scalar(r, y, p, out):
    """Exterior Klein-Gordon equation of modes.exterior_L (the bgx/f pair) for r > r_k: tail from the outer star spline, vacuum beyond r_end."""
    xs, Cf, rend, Mt, Phi_shift, E0, fa2, beta, m2, L2, w2 = p
    if r < rend:
        nx = xs.shape[0]
        lo, hi = 0, nx
        while lo < hi:
            mid = (lo + hi) // 2
            if r < xs[mid]:
                hi = mid
            else:
                lo = mid + 1
        i = lo - 1
        if i < 0:
            i = 0
        elif i > nx - 2:
            i = nx - 2
        dx = r - xs[i]
        m = ((Cf[i, 0, 0] * dx + Cf[i, 1, 0]) * dx + Cf[i, 2, 0]) * dx + Cf[i, 3, 0]
        Phi = ((Cf[i, 0, 1] * dx + Cf[i, 1, 1]) * dx + Cf[i, 2, 1]) * dx + Cf[i, 3, 1]
        t = ((Cf[i, 0, 2] * dx + Cf[i, 1, 2]) * dx + Cf[i, 2, 2]) * dx + Cf[i, 3, 2]
        tp = ((Cf[i, 0, 3] * dx + Cf[i, 1, 3]) * dx + Cf[i, 2, 3]) * dx + Cf[i, 3, 3]
        g = np.sqrt(1 - beta * np.sin(t / 2)**2)
        F = 1 - 2 * m / r
        V = E0 * (1 - g)
        kin = fa2 * tp * tp / 2 * F
        dPhi = (m + 4 * np.pi * r**3 * (0.0 - V + kin)) / (r * r * F)
        dm = 4 * np.pi * r * r * (0.0 + V + kin)
        Phi = Phi + Phi_shift
        g2 = -beta * np.cos(t) / (4 * g) - beta**2 * np.sin(t)**2 / (16 * g**3)
        meff2 = -E0 * g2 / fa2
    else:
        m, dm = Mt, 0.0
        dPhi = m / (r * (r - 2 * m))
        Phi = 0.5 * np.log(1 - 2 * m / r)
        meff2 = m2
    dlam = (dm * r - m) / (r * (r - 2 * m))
    lam = -0.5 * np.log(1 - 2 * m / r)
    out[0] = y[1]
    out[1] = -(dPhi - dlam + 2 / r) * y[1] + np.exp(2 * lam) * (meff2 + L2 / r**2 - w2 * np.exp(-2 * Phi)) * y[0]


def scalar_params(st, l, omega):
    fo = st._fo
    return (fo.x, fo.c, float(st.rend), float(st.Mt), float(st.Phi_shift), float(st.E0), float(st.fa2), float(st.beta), float(st.ma**2),
            float(l * (l + 1)), complex(omega)**2)


def warmup():
    """Compile the three kernel specialisations (call before forking a pool so that the workers inherit them)."""
    xs = np.array([0.0, 1.0, 2.0])
    run(rhs_table, (xs, np.zeros((2, 4, 3)), 1 + 0j, 1 + 0j, 1), 0.5, 1.5, np.ones(1, complex), 1e-6, 1e-12)
    run(rhs_zerilli, zerilli_params(1.0, 2.0, 0.5 + 0j), 10.0, 11.0, np.ones(2, complex), 1e-6, 1e-12)
    run(rhs_scalar, (xs + 10, np.zeros((2, 4, 4)), 11.0, 1.0, 0.0, 1e-3, 1.0, 0.5, 0.01, 6.0, 0.25 + 0j), 13.0, 10.5, np.ones(2, complex), 1e-6, 1e-12)
