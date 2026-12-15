"""Paper II, Appendix A, in km. Open channels away from threshold only."""
import numpy as np
from scipy.integrate import solve_ivp


def outgoing_phase(w, mass, radius, length, ma=None):
    """Return (1, d ln u/dr*) for u = Z or r delta_theta, l=2."""
    if w.real <= (ma or 0) or w.imag > 0:
        raise ValueError('Phase rays require a damped open channel')
    k = w if ma is None else np.sqrt(w*w - ma*ma + 0j)
    ray = k.conjugate()/abs(k)
    end = length/abs(k)
    m = mass

    def potential(r, derivative=False):
        # Psi = sqrt(f) u removes the first derivative in ordinary radius.
        f = 1 - 2*m/r
        if ma is None:
            num = 24*r**3 + 24*m*r*r + 36*m*m*r + 18*m**3
            b = num/(r**3*(2*r+3*m)**2)
            if derivative:
                db = b*((72*r*r + 48*m*r + 36*m*m)/num - 3/r - 4/(2*r+3*m))
        else:
            b = ma*ma + 6/r**2 + 2*m/r**3
            if derivative:
                db = -12/r**3 - 6*m/r**4
        a = w*w + m*m/r**4
        h = 2*m/r**3 - b
        U = a/f**2 + h/f
        if not derivative:
            return U
        df = 2*m/r**2
        dU = (-4*m*m/r**5 - 2*a*df/f)/f**2 + (-6*m/r**4-db-h*df/f)/f
        return U, dU

    U, dU = potential(radius + end*ray, True)
    q = np.sqrt(U)
    if abs(q+k) < abs(q-k):
        q = -q

    def rhs(s, y):
        Q, dQ = y  # dQ/dr, not dQ/ds
        return ray*dQ, ray*(1.5*dQ*dQ/Q + 2*Q*(potential(radius+s*ray)-Q*Q))

    sol = solve_ivp(rhs, (end, 0), [q, dU/(2*q)], method='DOP853', rtol=1e-11, atol=1e-15)
    if not sol.success:
        raise RuntimeError(sol.message)
    Q, dQ = sol.y[:, -1]
    return 1, (1-2*m/radius)*(1j*Q-dQ/(2*Q)) - m/radius**2
