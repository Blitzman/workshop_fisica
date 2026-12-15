"""Interior complex eigenfunctions for 4 kHz candidates from the phase search."""
import argparse
from pathlib import Path

import numpy as np

from common.star_table import StarTable
from .run import ROOT, LaurentTables, boundary, matrices, modes


def profile(st, tabs, nu, offset, r):
    pieces = []
    fraction = offset / (st.ma*(st.rend-st.R))
    mat, _ = boundary(st, tabs, modes.omega_of(nu), None, 240, fraction, profiles=pieces)
    mat /= np.linalg.norm(mat, axis=1)[:, None]
    basis = np.empty((3, 3, len(r)), complex)
    for seed, segments in enumerate(pieces):
        for a, b, sol in segments:
            if a >= st.R:
                continue
            mask = (r >= a) & (r <= b)
            basis[seed][:, mask] = sol(r[mask])[[2, 4, 1]]
    mass = np.array([st.y_at(x)[0] for x in r])
    basis *= (r/st.R)**2
    basis[:, 0] *= np.sqrt(1-2*mass/r)/(r*st.R)

    # Both combinations enforce X(R)=0. Leave one radiation row out in turn.
    def combine(row):
        c = np.cross(mat[0], mat[row])
        c /= np.linalg.norm(c)
        y = np.einsum('s,sij->ij', c, basis)
        return y/y[1, -1], abs(mat[3-row] @ c)

    y, gw = combine(2)
    alt, scalar = combine(1)
    peak = np.max(abs(y), axis=1)
    print(offset, nu, 'rows', gw, scalar, 'peak', peak, 'r/R', r[abs(y).argmax(axis=1)]/st.R,
          'max disagreement/peak', np.max(abs(y-alt), axis=1)/peak, 'theta', st.y_at(st.R+offset/st.ma)[3])
    return y


def overlap(a, b, r):
    def inner(x, y):
        return abs(np.trapezoid(x.conj()*y, r, axis=1))
    return inner(a, b)/np.sqrt(inner(a, a)*inner(b, b))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--pair', nargs=3, action='append', required=True, metavar=('OFFSET', 'A', 'B'))
    args = parser.parse_args()
    folder = ROOT/'S1_star_background/outputs'
    st = StarTable(folder/'eos_bsk26.csv', folder/'star_nua4.csv')
    tabs = LaurentTables(st, *matrices())
    r = np.linspace(1e-3, st.R, 1501)
    offsets = np.array([float(d) for d, _, _ in args.pair])
    nu = np.array([[complex(a), complex(b)] for _, a, b in args.pair])
    data = np.array([[profile(st, tabs, q, d, r) for q in pair] for d, pair in zip(offsets, nu)])
    for i, pair in enumerate(data):
        print('A vs B', offsets[i], overlap(*pair, r))
        for j in range(i):
            for name, a, b in zip('AB', data[j], pair):
                print(name, offsets[j], offsets[i], overlap(a, b, r))
    np.savez(args.output, r=r, offsets=offsets, nu=nu, fields=data)


if __name__ == '__main__':
    main()
