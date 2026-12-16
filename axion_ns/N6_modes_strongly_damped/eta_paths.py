"""Step 1 (LAB_NOTEBOOK §17.1, H17.1): follow one root continuously from the physical coupling (eta = 1) to decoupled sectors (eta = 0).

Uses classify.Control (both cross blocks of the reduced interior and exterior matrices and the T0 contribution to X0 scaled by
eta; the star and the diagonal blocks unchanged; only eta = 1 is physical). Adaptive steps in eta with a secant predictor: a step
is accepted when the converged root lies within `jump` of the prediction, measured in units of the last step's displacement
(plus an absolute floor), otherwise the step is halved. At eta = 0 the sector of the zero is read from the singular values of
the two diagonal blocks of the normalised matching matrix (the zero belongs to the block whose smallest singular value vanishes).
"""
import argparse
import json

import numpy as np

from common.star_table import StarTable

from .classify import Control
from .run import ROOT, matrices, modes


def solve(st, fn, eta, seed):
    c = Control(st, fn, eta)

    def det(q):
        return np.linalg.det(c.match(modes.omega_of(q)))
    q = modes.muller(det, seed * .999, seed * 1.001, seed, tol=1e-10)
    m = c.match(modes.omega_of(q))
    a = m / np.linalg.norm(m, axis=1)[:, None]
    a /= np.linalg.norm(a, axis=0)
    out = {'eta': eta, 'nu': [q.real, q.imag], 'smin': float(np.linalg.svd(a, compute_uv=False)[-1])}
    if eta == 0:
        out['gr'] = float(np.linalg.svd(a[:3, [0, 1, 3]], compute_uv=False)[-1])
        out['scalar'] = float(np.linalg.svd(a[3:, [2, 4]], compute_uv=False)[-1])
    return q, out


def follow(st, fn, seed, h0=0.1, hmin=1e-3, jump=0.5, floor=1e-3, log=print):
    q1, rec = solve(st, fn, 1.0, seed)
    path = [rec]
    log(json.dumps(rec))
    eta, h, q0, eta0 = 1.0, h0, None, None
    while eta > 0:
        e = max(eta - h, 0.0)
        pred = q1 if q0 is None else q1 + (q1 - q0) * (eta - e) / (eta0 - eta)
        scale = floor + (abs(q1 - q0) * (eta - e) / (eta0 - eta) if q0 is not None else 0.02)
        try:
            q, rec = solve(st, fn, e, pred)
            ok = abs(q - pred) < jump * scale + floor
        except RuntimeError:
            ok, q = False, None
        if not ok and h > hmin:
            h /= 2
            continue
        if not ok:
            raise RuntimeError(f'no continuous step below h = {hmin} at eta = {eta}')
        rec['h'] = eta - e
        path.append(rec)
        log(json.dumps(rec))
        q0, eta0, q1, eta = q1, eta, q, e
        h = min(h * 1.5, 0.2)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('seed', type=complex, help='root at eta = 1, kHz')
    ap.add_argument('--out', required=True)
    args = ap.parse_args(argv)
    folder = ROOT / 'S1_star_background/outputs'
    st = StarTable(folder / 'eos_bsk26.csv', folder / 'star_nua4.csv')
    fn = matrices()
    with open(args.out, 'w') as fh:
        def log(s):
            print(s, flush=True)
            fh.write(s + '\n')
            fh.flush()
        path = follow(st, fn, args.seed, log=log)
        end = path[-1]
        sector = 'scalar' if end['scalar'] < end['gr'] else 'gr+fluid'
        log(json.dumps({'summary': True, 'seed': [args.seed.real, args.seed.imag], 'steps': len(path) - 1,
                        'nu_eta0': end['nu'], 'sector': sector, 'smin_gr': end['gr'], 'smin_scalar': end['scalar']}))


if __name__ == '__main__':
    main()
