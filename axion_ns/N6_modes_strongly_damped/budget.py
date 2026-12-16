"""Numerical error budget of representative roots (LAB_NOTEBOOK §23). Usage: python -m N6_modes_strongly_damped.budget [--fine DIR] [--jobs N]

Each root is recomputed with the Stage 3 exterior (`closed.Channel`) under one change at a time:
  nominal  rtol 1e-10 (interior, coupled exterior), vacuum far wave 1e-11, x_end = 15, S1 star at its default background tolerance;
  rtol11   integration tolerances divided by 10;   rtol12   divided by 100;
  star11   S1 star regenerated with background rtol 1e-11 (DIR, default S1 outputs_rtol11/: same file names), which changes the interpolated background, the
           Laurent table nodes and the complex continuation of the equilibrium;
  end12    far endpoint x_end = 12.
Writes outputs_budget/budget.jsonl and budget.md. Preliminary.
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from common.star_table import StarTable

from . import closed
from .closed import Channel, kscalar
from .coupled import coefficients
from .run import ROOT, LaurentTables, matrices, modes

HERE = Path(__file__).resolve().parent
S1 = ROOT / 'S1_star_background'
FM, PC = 'outputs_fixedmass', 'outputs'
CASES = [  # label, folder, star, seed (kHz), branch, angle
    ('f_m14_noaxion', FM, 'star_m14_noaxion', 1.8967938 - 0.00079837j, 'open', 40),
    ('f_m14_nua4', FM, 'star_m14_nua4', 2.0714265 - 0.00109575j, 'closed', 40),
    ('f_m14_nua15', FM, 'star_m14_nua15', 1.9632073 - 0.00091665j, 'closed', 40),
    ('p1_nua4', PC, 'star_nua4', 7.1865255 - 0.00026154j, 'open', 40),
    ('p2_nua5', PC, 'star_nua5', 11.0954095 - 0.0127236j, 'open', 40),
    ('p2_nua11', PC, 'star_nua11', 11.4645419 - 0.0046101j, 'open', 40),
    ('p2_nua12', PC, 'star_nua12', 11.4885492 - 1.077e-6j, 'closed', 40),
    ('a0_nua4', PC, 'star_nua4', 10.1224575 - 3.8478493j, 'open', 40),
    ('a0_nua12', PC, 'star_nua12', 10.9657958 - 1.8340075j, 'open', 75),
    ('w1_nua4', PC, 'star_nua4', 11.1959883 - 6.8973782j, 'open', 45),
    ('w1_nua15', PC, 'star_nua15', 10.6041134 - 6.3843249j, 'open', 80),
    ('w5_nua4', PC, 'star_nua4', 46.3382371 - 11.1478288j, 'open', 40),
]
VARIANTS = ['nominal', 'rtol11', 'rtol12', 'star11', 'end12']


class Budget(Channel):
    """Channel with adjustable integration tolerances (defaults reproduce Channel)."""

    def __init__(self, *a, rtol=1e-10, vrtol=1e-11, **kw):
        self.rtol, self.vrtol = rtol, vrtol
        super().__init__(*a, **kw)

    def launch(self, w, r):
        orig = closed.vacuum_wave
        closed.vacuum_wave = lambda *x, **k: orig(*x, **k, rtol=self.vrtol)
        try:
            return super().launch(w, r)
        finally:
            closed.vacuum_wave = orig

    def exterior(self, w, scales):
        st = self.st
        cols = self.launch(w, self.radius(self.end))
        n = len(cols)
        q = np.array(self.ks(w))

        def rhs(x, flat):
            r = self.radius(x)
            a = np.asarray(self.ext(r, w, 2, *coefficients(st, r, self.state(x)))).reshape(4, 4)[:n, :n]
            y = flat.reshape(cols.shape)
            return (self.dr * (a @ y - y * (1j * q))).ravel()

        sol = solve_ivp(rhs, (self.end, self.offset), (cols * scales).ravel(), method='DOP853', rtol=self.rtol, atol=1e-40)
        return modes._ok(sol).y[:, -1].reshape(cols.shape)

    def match(self, w, scales=1):
        outside = self.exterior(w, scales)
        seeds = modes.basis(self.st, self.tabs, w, 2, rm=self.rc, rtol=self.rtol)
        x, y = zip(*seeds)
        rows = np.column_stack((np.array(y).T[:len(outside)], -outside))
        return np.vstack((np.r_[x, np.zeros(outside.shape[1])], rows))


def run(job):
    label, folder, star, seed, branch, angle, variant, fine = job
    base = Path(fine) if variant == 'star11' else S1 / folder
    st = StarTable(base / 'eos_bsk26.csv', base / f'{star}.csv')
    fn = matrices()
    kw = dict(rtol={'rtol11': 1e-11, 'rtol12': 1e-12}.get(variant, 1e-10),
              vrtol={'rtol11': 1e-12, 'rtol12': 1e-13}.get(variant, 1e-11))
    pr = Budget(st, LaurentTables(st, *fn), fn[1], angle, branch, end=12 if variant == 'end12' else 15, **kw)
    out = {'label': label, 'variant': variant, 'seed': [seed.real, seed.imag]}
    try:
        q = modes.muller(lambda z: np.linalg.det(pr.match(modes.omega_of(z))), seed * .999, seed * 1.001, seed, tol=1e-11)
        if st.nu_a:
            out.update(nu=[q.real, q.imag], **closed.report(pr, q))
        else:                                   # ordinary star: 3 x 3 matrix, no scalar column
            m = pr.match(modes.omega_of(q))
            a = m / np.linalg.norm(m, axis=1)[:, None]
            a /= np.linalg.norm(a, axis=0)
            out.update(nu=[q.real, q.imag], sv=[float(x) for x in np.linalg.svd(a, compute_uv=False)[-2:]])
    except Exception as e:                      # keep the budget going; record the failure
        out['error'] = repr(e)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--fine', default=str(S1 / 'outputs_rtol11'), help='folder with S1 stars at background rtol 1e-11 (same names as the nominal ones)')
    ap.add_argument('--jobs', type=int, default=10)
    ap.add_argument('--only', default=None, help='comma-separated labels')
    args = ap.parse_args(argv)
    cases = [c for c in CASES if not args.only or c[0] in args.only.split(',')]
    jobs = [(*c, v, args.fine) for c in cases for v in VARIANTS]
    out = HERE / 'outputs_budget'
    out.mkdir(exist_ok=True)
    recs = []
    with ProcessPoolExecutor(args.jobs) as ex, open(out / 'budget.jsonl', 'a') as fh:
        for rec in ex.map(run, jobs):
            fh.write(json.dumps(rec) + '\n')
            fh.flush()
            print(json.dumps(rec), flush=True)
            recs.append(rec)
    table(recs, out / 'budget.md')


def table(recs, path):
    by = {}
    for r in recs:
        by.setdefault(r['label'], {})[r['variant']] = r
    L = ['# Numerical error budget (LAB_NOTEBOOK §23), preliminary', '',
         'Changes relative to the nominal root, |d Re nu| / Re nu and |d Im nu| / |Im nu|, per variant; max over variants last.', '',
         '| root | nominal nu (kHz) | sv2 | ' + ' | '.join(VARIANTS[1:]) + ' | max Re | max Im |', '|' + '---|' * (len(VARIANTS) + 4)]
    for lab, v in by.items():
        n = v.get('nominal', {})
        if 'nu' not in n:
            L.append(f'| {lab} | failed | | | | | | | |')
            continue
        z0 = complex(*n['nu'])
        cells, mr, mi = [], 0, 0
        for var in VARIANTS[1:]:
            r = v.get(var, {})
            if 'nu' not in r:
                cells.append('failed')
                continue
            dz = complex(*r['nu']) - z0
            a, b = abs(dz.real) / abs(z0.real), abs(dz.imag) / abs(z0.imag)
            mr, mi = max(mr, a), max(mi, b)
            cells.append(f'{a:.1e} / {b:.1e}')
        L.append(f"| {lab} | {z0.real:.9f} {z0.imag:+.9f}i | {n['sv'][0]:.1e} | " + ' | '.join(cells) + f' | {mr:.1e} | {mi:.1e} |')
    path.write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
