"""S1: cold beta-equilibrated EOS tables from CompOSE (compose.obspm.fr), read into eos_table.TableEOS split into phases.

Files per EOS in inputs/compose/<NAME>/ (downloaded 2026-12-14): eos.nb, eos.thermo, eos.mr and, except APR, eos.compo. CompOSE 1D format:
eps = n_b m_n (Q7 + 1), p = Q1 n_b, with m_n the first number of eos.thermo.

Phases (decisions of 2026-12-14, lab notebook section 9): no interpolant uses rows on both sides of a transition.
  * eos.compo phase index: every change of phase (outer crust -> inner crust at neutron drip, crust -> core) starts a new piece.
  * crust-core jump near half nuclear density: the smallest raw dp/deps between consecutive rows with 0.03 < n_b < 0.12 fm^-3, taken as the
    transition when it is distinct (at most JUMP_RATIO times the next smallest). This is how APR (no eos.compo) is split, and it places
    SLy4's row 142, which eos.compo still lists with nuclei, after the jump. BSk22/24/26 and DD2 show no distinct jump: eos.compo alone.
  * kinds: 'pchip' for the outer crust (the piece below neutron drip, when eos.compo marks it), 'cubic' elsewhere.
"""
from pathlib import Path

import numpy as np

from .eos_table import TableEOS

DIR = Path(__file__).resolve().parent / 'inputs' / 'compose'
NAMES = ('BSK22', 'BSK24', 'BSK26', 'SLY4', 'DD2', 'APR')
JUMP_WINDOW = (0.03, 0.12)                              # fm^-3, about half the saturation density
JUMP_RATIO = 0.6
DRIP_P = 1e-3                                           # MeV fm^-3: a phase change below this pressure is neutron drip


def _numbers(path):
    return [l.split() for l in Path(path).read_text().splitlines() if l.strip()]


def read(name, d=DIR):
    """Rows of one table, increasing in p: dict of n, e, p, row index, compo phase index (or None)."""
    d = Path(d) / name
    nbl = [float(x[0]) for x in _numbers(d / 'eos.nb')]
    imin, nb = int(nbl[0]), np.array(nbl[2:])
    th = _numbers(d / 'eos.thermo')
    mn = float(th[0][0])
    T = np.array([[float(v) for v in r[:10]] for r in th[1:]])
    if np.ptp(T[:, 0]) or np.ptp(T[:, 2]):
        raise ValueError(f'{name}: more than one temperature or charge fraction')
    idx = T[:, 1].astype(int)
    n = nb[idx - imin]
    p, e = T[:, 3] * n, n * mn * (T[:, 9] + 1)
    ph = None
    if (d / 'eos.compo').exists():
        cph = {int(r[1]): int(r[3]) for r in _numbers(d / 'eos.compo')}
        ph = np.array([cph[i] for i in idx])
    o = np.argsort(n, kind='stable')                    # table order (increasing n_b); rows where p does not increase are dropped, as TableEOS
    keep, top = [], -np.inf                             # does (BSk26 rows 275/276 are not monotonic in p: sorting by p would invent a
    for k in o:                                         # negative slope that the jump search would take for the crust-core transition)
        if p[k] > top:
            keep.append(k)
            top = p[k]
    o = np.array(keep)
    return {'n': n[o], 'e': e[o], 'p': p[o], 'row': idx[o], 'phase': None if ph is None else ph[o], 'm_n': mn}


def crust_core_jump(n, e, p):
    """Index j of the jump (between rows j and j+1), or None when the smallest slope in the window is not distinct."""
    s = np.diff(p) / np.diff(e)
    w = np.where((n[:-1] > JUMP_WINDOW[0]) & (n[1:] < JUMP_WINDOW[1]))[0]
    if len(w) < 2:
        return None
    o = np.argsort(s[w])
    return int(w[o[0]]) if s[w[o[0]]] <= JUMP_RATIO * s[w[o[1]]] else None


def pieces(t):
    """Piece label per row (0, 1, ... increasing in p) and the kind of each piece."""
    n, e, p, ph = t['n'], t['e'], t['p'], t['phase']
    starts = set()
    if ph is not None:
        starts |= {int(i) + 1 for i in np.where(np.diff(ph) != 0)[0]}
    j = crust_core_jump(n, e, p)
    if j is not None:                                   # the jump replaces the compo crust-core change next to it
        starts = {s for s in starts if p[s - 1] < DRIP_P} | {j + 1}
    starts = sorted(starts)
    piece = np.zeros(len(p), int)
    for s in starts:
        piece[s:] += 1
    kinds = ['cubic'] * (len(starts) + 1)
    if ph is not None and starts and p[starts[0] - 1] < DRIP_P:
        kinds[0] = 'pchip'                              # outer crust
    return piece, kinds


def load(name, d=DIR):
    t = read(name, d)
    piece, kinds = pieces(t)
    src = f'CompOSE {name} (compose.obspm.fr), eos.nb/eos.thermo' + ('/eos.compo' if t['phase'] is not None else '')
    return TableEOS(t['n'], t['e'], t['p'], name=f'compose_{name.lower()}', source=src, piece=piece, kinds=kinds)
