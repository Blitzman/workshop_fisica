"""N6 matching study. Supply previously computed offset 0.5, 1, 2 profiles as anchors."""
import argparse
import json
from pathlib import Path

import numpy as np

from common.star_table import StarTable
from .run import ROOT, LaurentTables, boundary, matrices, modes, search
from .profiles import profile, overlap


def diagnostics(st, tabs, q, d):
    f = d/(st.ma*(st.rend-st.R))
    states = []
    m, pairs = boundary(st, tabs, modes.omega_of(q), None, 240, f, endpoints=states)
    # Condition number of unit columns in (H1,K,T,T'/ma), before imposing X.
    y = np.array(states).T
    y[-1] /= st.ma
    y /= np.linalg.norm(y, axis=0)
    m /= np.linalg.norm(m, axis=1)[:, None]
    row = dict(offset=d, re=q.real, im=q.imag, theta=st.y_at(st.R+d/st.ma)[3],
               cond=np.linalg.cond(y), singular=np.linalg.svd(m, compute_uv=False).tolist())
    for j, (name, (a, b)) in enumerate(pairs.items(), 1):
        c = np.cross(m[0], m[3-j])
        c /= np.linalg.norm(c)
        row[name] = dict(wave=abs((a-b)@c)/(abs(a@c)+abs(b@c)), row=abs(m[j]@c),
                         cancellation=np.linalg.norm(a-b)/(np.linalg.norm(a)+np.linalg.norm(b)))
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('anchors', type=Path)
    parser.add_argument('branch', choices=['A','B'])
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    folder = ROOT/'S1_star_background/outputs'
    st = StarTable(folder/'eos_bsk26.csv', folder/'star_nua4.csv')
    tabs = LaurentTables(st, *matrices())
    data = np.load(args.anchors)
    i = 'AB'.index(args.branch)
    roots = dict(zip(data['offsets'], data['nu'][:, i]))
    fields = dict(zip(data['offsets'], data['fields'][:, i]))
    r = data['r']
    with args.output.open('x') as out:
        for d in (0.5, 1., 2., 0.75, 1.25, 1.5, 2.5, 3., 4., 5.):
            f = d/(st.ma*(st.rend-st.R))
            # Start each new search from the closest available radius (inner on ties).
            if d not in roots:
                start = min(roots, key=lambda a: (abs(a-d), a))
                print('offset', d, 'from', start, flush=True)
                try:
                    roots[d] = search(st, tabs, roots[start], modes.omega_of(1), None, 240, f)
                except (RuntimeError, ValueError) as err:
                    print('Failed', d, err, flush=True)
                    continue
                fields[d] = profile(st, tabs, roots[d], d, r)
            q = roots[d]
            row = diagnostics(st, tabs, q, d)
            row['overlap'] = overlap(fields[1.], fields[d], r).tolist()
            row['other'] = overlap(data['fields'][1, 1-i], fields[d], r).tolist()
            if d != 1.:  # direct control at 1 already measured
                try:
                    z = search(st, tabs, q, modes.omega_of(1), 70, 40, f)
                    row['direct'] = [z.real,z.imag]
                except (RuntimeError, ValueError) as err:
                    print('Direct failed', d, err, flush=True)
            print(json.dumps(row), file=out, flush=True)


if __name__ == '__main__':
    main()
