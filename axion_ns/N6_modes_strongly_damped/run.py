"""Exploratory polar l=2 resonances. Frequencies supplied in kHz unless --aks."""
import argparse
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from common import artifacts as A, compiled as C
from common.star_table import StarTable
from . import modes
from .phase import outgoing_phase
from .tables import LaurentTables

ROOT = Path(__file__).resolve().parents[1]


def matrices():
    """Read the verified D2 reduction used by N3. Never rebuild it here."""
    eq = A.load_equations(ROOT / 'D2_derive_nonradial/outputs/fullgr_extended.eq.json',
                          expect_name='fullgr_extended')
    n3 = ROOT / 'N3_modes_fullgr_axion'
    key = dict(equations=C.expr_hash(dict(eq.eq)),
               code=C.code_hash(n3 / 'systems.py', ROOT / 'common/notation.py'))

    def unavailable():
        raise RuntimeError('N6 requires an existing N3 cache')

    fn = C.compiled(n3 / 'compiled/extended.json', key, unavailable)
    return fn['interior'], fn['exterior']


def outgoing(w, mass, radius, angle, length, ma=None):
    """Vacuum pair (u, du/dr*) for Z or r times the physical scalar.

    Continue from positive real k above threshold. Remove a common exp(ik r*)
    from both components. The remaining scalar Coulomb phase has logarithmic
    derivative i M ma²/(k r) at leading order in 1/r.
    """
    if angle is None:
        return outgoing_phase(w, mass, radius, length, ma)
    k = w if ma is None else np.sqrt(w*w - ma*ma + 0j)
    ray = np.exp(1j*np.deg2rad(angle))
    if (k*ray).imag <= 0 or w.real <= (ma or 0) or not 0 < angle < 90:
        raise ValueError('Outside the open-channel decaying contour')
    end = length / (k*ray).imag
    m = mass

    def rhs(s, y):
        r = radius + s*ray
        f = 1 - 2*m/r
        if ma is None:
            v = f*(24*r**3 + 24*m*r*r + 36*m*m*r + 18*m**3)/(r**3*(2*r+3*m)**2)
        else:
            v = f*(ma*ma + 6/r**2 + 2*m/r**3)
        u, p = y
        return (ray/f*(p-1j*k*u), ray/f*((v-w*w)*u-1j*k*p))

    p = 1j*k
    if ma is not None:
        p += 1j*m*ma**2/(k*(radius+end*ray))
    sol = solve_ivp(rhs, (end, 0), [1+0j, p], method='DOP853', rtol=1e-11, atol=1e-15)
    return modes._ok(sol).y[:, -1]


def boundary(st, tabs, w, angle, length, fraction, profiles=None, endpoints=None):
    """Return matching rows and both terms of each radiation Wronskian."""
    if not 0 < fraction <= 1 or length <= 0:
        raise ValueError('Require 0 < fraction <= 1 and positive ray length')
    r = st.R + fraction*(st.rend-st.R) if st.nu_a else st.R
    seeds = modes.basis(st, tabs, w, 2, rm=r, profiles=profiles)
    x, y = zip(*seeds)
    if endpoints is not None:
        endpoints.extend(y)
    mass = st.y_at(r)[0]
    z, dz = np.array([modes.zerilli(st, tabs, w, 2, b, r) for b in y]).T
    u, p = outgoing(w, mass, r, angle, length)
    pairs = {'gw': (dz*u, z*p)}
    if st.nu_a:
        t, dt = np.array(y).T[2:]
        u, p = outgoing(w, mass, r, angle, length, st.ma)
        # r delta_theta is proportional to r^3 T in the l=2 LD basis.
        pairs['scalar'] = ((1-2*mass/r)*(dt+3*t/r)*u, t*p)
    return np.array([x] + [a-b for a, b in pairs.values()]), pairs


def search(st, tabs, guess, unit, angle=70, length=40, fraction=0.7):
    def determinant(q):
        mat, _ = boundary(st, tabs, q*unit, angle, length, fraction)
        return np.linalg.det(mat)

    q = modes.muller(determinant, guess*0.999, guess*1.001, guess, tol=1e-9)
    diagnose(st, tabs, q, unit, angle, length, fraction)
    return q


def diagnose(st, tabs, q, unit, angle, length, fraction):
    """Check each outgoing row on the null vector of the other rows."""
    mat, pairs = boundary(st, tabs, q*unit, angle, length, fraction)
    norms = np.linalg.norm(mat, axis=1)
    if not np.all(np.isfinite(norms) & (norms > 0)):
        raise ValueError('Degenerate boundary row')
    scaled = mat / norms[:, None]
    sv = np.linalg.svd(scaled, compute_uv=False)
    print(f'Candidate {q:.12g}, nu={modes.kHz(q*unit):.12g} kHz, sv={sv}')
    for j, (name, (a, b)) in enumerate(pairs.items(), start=1):
        if len(mat) == 2:
            c = np.array([scaled[0, 1], -scaled[0, 0]])
        else:
            c = np.cross(scaled[0], scaled[3-j])
        if np.linalg.norm(c) == 0:
            raise ValueError('Dependent constraints')
        c /= np.linalg.norm(c)
        wave = abs(a @ c) + abs(b @ c)
        rel = abs((a-b) @ c)/wave if wave else np.nan
        print(f'{name}: wave residual {rel:.3g}, row residual {abs(scaled[j] @ c):.3g}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    model = parser.add_mutually_exclusive_group()
    model.add_argument('--aks', type=Path, help='S1 model 4 folder, guesses in M omega')
    model.add_argument('--axion', action='store_true', help='4 kHz BSk26 condensate')
    parser.add_argument('--evaluate', action='store_true', help='check fixed frequencies without searching')
    method = parser.add_mutually_exclusive_group()
    method.add_argument('--angle', type=float, default=70)
    method.add_argument('--phase', action='store_true', help='Paper II rays and Q, length in radians')
    parser.add_argument('--length', type=float, default=40)
    match = parser.add_mutually_exclusive_group()
    match.add_argument('--fraction', type=float)
    match.add_argument('--offset', type=float, help='matching distance from R in units of 1/ma')
    parser.add_argument('seeds', type=complex, nargs='+')
    args = parser.parse_args()
    folder = args.aks or ROOT / 'S1_star_background/outputs'
    eos = folder / ('eos_polytrope_kappa66743.csv' if args.aks else 'eos_bsk26.csv')
    star = 'aks' if args.aks else ('nua4' if args.axion else 'noaxion')
    st = StarTable(eos, folder / f'star_{star}.csv')
    if args.phase:
        args.angle = None
    if args.offset is not None and not st.nu_a:
        parser.error('--offset requires --axion')
    if args.fraction is None:
        if st.nu_a and (args.phase or args.offset is not None):
            offset = 1 if args.offset is None else args.offset
            args.fraction = offset/(st.ma*(st.rend-st.R))
        else:
            args.fraction = 0.7
    if st.nu_a:
        print(f'rm = {st.R+args.fraction*(st.rend-st.R):.8f} km')
    tabs = LaurentTables(st, *matrices())
    unit = 1/st.M if args.aks else modes.omega_of(1)
    for guess in args.seeds:
        print('Seed', guess, flush=True)
        evaluate = diagnose if args.evaluate else search
        evaluate(st, tabs, guess, unit, args.angle, args.length, args.fraction)


if __name__ == '__main__':
    main()
