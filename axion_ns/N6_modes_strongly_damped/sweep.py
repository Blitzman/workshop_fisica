"""Step 3 (LAB_NOTEBOOK §18): follow modes of the coupled problem across nu_a with the Stage 3 exterior (closed.Channel).

One mode per call. Starting from a root at one star, the root is followed through the S1 stars in increasing (or decreasing)
nu_a; the seed at each star is the linear extrapolation in nu_a of the two previous roots. At each star:
  branch: by default the branch the mode starts on, kept throughout (--branch open|closed). For Im w < 0, w^2 - ma^2 stays in
          the lower half plane when Re w crosses ma, so the open (outgoing) branch continues analytically below threshold;
          the closed branch is a different sheet, the natural one only for nearly real w (e.g. the f-mode below threshold).
          --branch auto: open above threshold + margin, closed below - margin, both in between (diagnostic only);
  angle : the first of ANGLES with Im(k e^{i angle}) > tol |k| for both channels at the seed (outgoing waves decay on the ray).
Each accepted root is written as one JSON line with the smallest singular values of the normalised matching matrix and the
scalar/metric split of the null vector (amplitudes of the two exterior columns).
"""
import argparse
import json

import numpy as np

from common.star_table import StarTable

from .closed import Channel, kscalar, report
from .run import ROOT, LaurentTables, matrices, modes

STARS = [2.8, 3, 4, 5, 6, 7, 8, 10, 11, 12, 13, 15]
ANGLES = [40, 45, 35, 50, 30, 55, 60, 65, 70, 75, 80]


def name(nu):
    return f'{nu:g}'


def pick_angle(w, ma, branch, tol=0.15):
    for a in ANGLES:
        ray = np.exp(1j * np.deg2rad(a))
        ks = [w, kscalar(w, ma, branch)]
        if all((k * ray).imag > tol * abs(k) for k in ks):
            return a
    return None


def star(folders, nu_a, eos='eos_bsk26.csv'):
    """The star of this nu_a from the first folder that has it (with that folder's EOS table)."""
    for folder in folders:
        f = folder / f'star_nua{name(nu_a)}.csv'
        if f.exists():
            return StarTable(folder / eos, f)
    raise FileNotFoundError(f'no star_nua{name(nu_a)}.csv in {[str(x) for x in folders]}')


def root(folders, nu_a, seed, branch, fn):
    st = star(folders, nu_a)
    angle = pick_angle(modes.omega_of(seed), st.ma, branch)
    if angle is None:
        return {'nu_a': nu_a, 'branch': branch, 'error': 'no ray angle'}
    pr = Channel(st, LaurentTables(st, *fn), fn[1], angle, branch)

    def det(z):
        return np.linalg.det(pr.match(modes.omega_of(z)))
    try:
        q = modes.muller(det, seed * .999, seed * 1.001, seed, tol=1e-10)
        angle2 = pick_angle(modes.omega_of(q), st.ma, branch, tol=0.0)
        if angle2 is None or (modes.omega_of(q) * np.exp(1j * np.deg2rad(angle))).imag <= 0:
            raise RuntimeError('root left the region where the ray is valid')
        if abs(q - seed) > 0.5 * abs(seed.imag) + 1.0:
            raise RuntimeError(f'jumped from {seed} to {q}')
        return {'nu_a': nu_a, 'branch': branch, 'angle': angle, 'nu': [q.real, q.imag], 'seed': [seed.real, seed.imag],
                **report(pr, q)}
    except (RuntimeError, ValueError, np.linalg.LinAlgError) as e:
        return {'nu_a': nu_a, 'branch': branch, 'angle': angle, 'seed': [seed.real, seed.imag], 'error': str(e)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mode')
    ap.add_argument('seed', type=complex, help='root at --start, kHz')
    ap.add_argument('--start', type=float, default=4)
    ap.add_argument('--stars', type=float, nargs='+', default=STARS)
    ap.add_argument('--branch', choices=['open', 'closed', 'auto'], default='open')
    ap.add_argument('--margin', type=float, default=0.3, help='kHz around threshold where both branches are tried')
    ap.add_argument('--folder', default=None,
                    help='S1 output folder searched first; then S1 outputs/ and outputs_intermediate/ (the extra nu_a stars)')
    ap.add_argument('--out', required=True)
    args = ap.parse_args(argv)
    from pathlib import Path
    s1 = ROOT / 'S1_star_background'
    folder = ([Path(args.folder)] if args.folder else []) + [s1 / 'outputs', s1 / 'outputs_intermediate']
    fn = matrices()
    up = sorted(x for x in args.stars if x >= args.start)
    down = sorted((x for x in args.stars if x < args.start), reverse=True)
    with open(args.out, 'a') as fh:
        for seq in (up, [args.start] + down):
            hist = []
            for nu_a in seq:
                if hist and nu_a == args.start and seq is not up:
                    continue
                if len(hist) >= 2:
                    (x0, q0), (x1, q1) = hist[-2], hist[-1]
                    seed = q1 + (q1 - q0) * (nu_a - x1) / (x1 - x0)
                elif hist:
                    seed = hist[-1][1]
                else:
                    seed = args.seed
                d = seed.real - nu_a
                if args.branch != 'auto':
                    branches = [args.branch]
                else:
                    branches = ['open'] if d > args.margin else ['closed'] if d < -args.margin else ['open', 'closed']
                got = None
                for b in branches:
                    rec = {'mode': args.mode, **root(folder, nu_a, seed, b, fn)}
                    fh.write(json.dumps(rec) + '\n')
                    fh.flush()
                    print(json.dumps(rec), flush=True)
                    if 'nu' in rec and (got is None or args.branch != 'auto' or (b == 'open') == (rec['nu'][0] > nu_a)):
                        got = complex(*rec['nu'])
                if got is None:
                    print(f'{args.mode}: lost at nu_a = {nu_a}', flush=True)
                    break
                hist.append((nu_a, got))


if __name__ == '__main__':
    main()
