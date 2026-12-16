"""Interior eigenfunctions of the Stage 3 boundary problem (physical coupling)."""
import argparse
from pathlib import Path

import numpy as np
from common.star_table import StarTable
from .coupled import Problem
from .run import ROOT, LaurentTables, matrices, modes


def reconstruct(problem, nu, r):
    """Use one complex normalization across all fields. Always impose X(R)."""
    st = problem.st
    w = modes.omega_of(nu)
    pieces = []
    seeds = modes.basis(st, problem.tabs, w, 2, rm=problem.rc, profiles=pieces)
    x, y = zip(*seeds)
    out = problem.exterior(w, 1)
    n = len(seeds)
    mat = np.vstack((np.r_[x, np.zeros(n-1)],
                     np.column_stack((np.array(y).T[:len(out)], -out))))
    mat /= np.linalg.norm(mat, axis=1)[:, None]
    scale = np.linalg.norm(mat, axis=0)
    mat /= scale
    basis = np.zeros((n, 6, len(r)), complex)
    for i, segments in enumerate(pieces):
        for a, b, sol in segments:
            if a >= st.R:
                continue
            mask = (a <= r) & (r <= b)
            data = sol(r[mask])
            basis[i, :len(data)][:, mask] = data
    # Fields in order H1, K, xi^r/R, X, delta theta, reduced T' times (r/R)^2.
    basis *= (r/st.R)**2
    mass = np.array([st.y_at(t)[0] for t in r])
    basis[:, 2] *= np.sqrt(1-2*mass/r)/(r*st.R)

    def combine(omit):
        _, _, vh = np.linalg.svd(np.delete(mat, omit, axis=0), full_matrices=True)
        v = vh[-1].conj()
        c = (v/scale)[:n]
        fields = np.einsum('s,sij->ij', c, basis)
        residual = abs(mat[omit] @ v)/(abs(mat[omit]) @ abs(v))
        return fields, residual

    y, first = combine(1)
    alt, second = combine(-1)
    # Anchor phase at peak K, with an alternate independent reconstruction.
    k = abs(y[1]).argmax()
    y /= y[1,k].copy()
    alt /= alt[1,k].copy()
    peak = abs(y).max(axis=1)
    err = np.max(abs(y-alt),axis=1)/np.where(peak>0,peak,1)
    print(nu,'held out',first,second,'xi,T,K peaks',peak[[2,4,1]],
          'errors',err[[2,4,1]],flush=True)
    return y, err, (first,second)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('roots', type=complex, nargs='+', help='complex kHz')
    parser.add_argument('--ordinary',action='store_true')
    parser.add_argument('--angle',type=float,default=40)
    parser.add_argument('--offset',type=float,default=0)
    folder = ROOT/'S1_star_background/outputs'
    args = parser.parse_args()
    st = StarTable(folder/'eos_bsk26.csv', folder/('star_noaxion.csv' if args.ordinary else 'star_nua4.csv'))
    fn = matrices()
    problem = Problem(st,LaurentTables(st,*fn),fn[1],args.angle,args.offset)
    r = np.linspace(1e-3,st.R,1501)
    y, err, res = zip(*(reconstruct(problem, q, r) for q in args.roots))
    np.savez(args.output, r=r, nu=args.roots, fields=y, disagreement=err, residuals=res)


if __name__ == '__main__':
    main()
