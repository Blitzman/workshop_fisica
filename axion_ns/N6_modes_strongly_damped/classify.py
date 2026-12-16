"""Diagnostic continuation of 4 kHz modes in reduced-system cross coupling."""
import argparse

import numpy as np
from common.star_table import StarTable
from .coupled import Problem
from .run import ROOT, LaurentTables, matrices, modes


def scaled(flat, n, eta):
    """Scale both directions between the last two entries and all others."""
    indices = [i*n+j for i in range(n) for j in range(n)
               if (i < n-2) != (j < n-2)]

    def matrix(*args):
        data = list(flat(*args))
        for i in indices:
            data[i] = eta*data[i]
        return data

    return matrix


class Control(Problem):
    """The star and the diagonal blocks remain fixed. Only eta=1 is physical."""
    def __init__(self, st, fn, eta):
        if not 0 <= eta <= 1:
            raise ValueError('Require 0 <= eta <= 1')
        self.eta = eta
        fi, fe = scaled(fn[0],6,eta), scaled(fn[1],4,eta)
        super().__init__(st,LaurentTables(st,fi,fe),fe)

    def match(self, w, scales=1):
        outside = self.exterior(w,scales)
        seeds = modes.basis(self.st,self.tabs,w,2,rm=self.rc,scalar_mix=self.eta)
        x, y = zip(*seeds)
        return np.vstack((np.r_[x,0,0],np.column_stack((np.array(y).T,-outside))))

    def follow(self, seed):
        def det(q):
            return np.linalg.det(self.match(modes.omega_of(q)))
        q = modes.muller(det,seed*.999,seed*1.001,seed,tol=1e-9)
        m = self.match(modes.omega_of(q))
        a = m/np.linalg.norm(m,axis=1)[:,None]
        a /= np.linalg.norm(a,axis=0)
        print(f'eta={self.eta} q={q:.13g} min={np.linalg.svd(a,compute_uv=False)[-1]:.3g}',flush=True)
        if self.eta == 0:
            # Rows X,H1,K,T,T' and columns K0,W0,T0,g,a.
            if np.any(m[:3,[2,4]]) or np.any(m[3:,[0,1,3]]):
                raise ValueError('Cross terms remain at zero coupling')
            for name, block in [('GR',a[:3,[0,1,3]]),('scalar',a[3:,[2,4]])]:
                print(name, np.linalg.svd(block,compute_uv=False),flush=True)
        return q


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('seed',type=complex)
    parser.add_argument('--levels',type=float,nargs='+',default=[.5,0.])
    args = parser.parse_args()
    folder = ROOT/'S1_star_background/outputs'
    st = StarTable(folder/'eos_bsk26.csv',folder/'star_nua4.csv')
    fn = matrices()
    q = args.seed
    for level in args.levels:
        q = Control(st,fn,level).follow(q)


if __name__ == '__main__':
    main()
