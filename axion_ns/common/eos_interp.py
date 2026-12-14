"""common: interpolation of a tabulated EOS split into phases (decision of 2026-12-14, lab notebook section 9).

No interpolant uses rows from both sides of a phase transition (nuclei vs uniform matter): each piece (rows with the same `piece` label, consecutive
in p) gets its own interpolant of ln eps and ln n against ln p, 'cubic' (not-a-knot CubicSpline, as bsk26.EOS), 'pchip' (monotone, no overshoot:
used in every phase of the CompOSE tables, S1_star_background/compose.py) or 'linear' (straight lines between rows). Between the last row of one piece and the first row of the next,
the break is at the midpoint in ln p; below it the lower piece is extrapolated, above it the upper one, each linearly in (ln p, ln eps) and (ln p, ln n)
from the value and slope of its own end row (one-sided: a cubic extrapolated across a wide gap overshoots, e.g. DD2's crust-core gap, -5.6 % in eps
instead of -0.9 %). eps and n are therefore discontinuous at a break, and c_s^2 is one-sided (constant across each half of the gap). Breaks are put
at every phase change, neutron drip included (decision of 2026-12-14).

The result is one scipy PPoly per column on a single set of knots (each piece's knots plus the breaks), so a consumer can evaluate it with one
searchsorted and Horner, as common/star_table._EOS does. S1 (eos_table.TableEOS) and the consumers (common/star_table) both build it here.
A table without pieces is not handled here: it keeps the single CubicSpline of bsk26.EOS.
"""
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator, PPoly

KINDS = ('cubic', 'pchip', 'linear')


def _line(c, h):
    """Coefficients of the tangent line of the cubic c (about x0) at x0 + h, expanded about x0 + h."""
    s = _shift(c, h)
    return np.stack([np.zeros_like(s[0]), np.zeros_like(s[0]), s[2], s[3]])


def _shift(c, h):
    """Coefficients (4, ...) of a cubic in (x - x0), highest first, re-expanded about x0 + h."""
    a3, a2, a1, a0 = c
    return np.stack([a3, a2 + 3 * a3 * h, a1 + 2 * a2 * h + 3 * a3 * h**2, a0 + a1 * h + a2 * h**2 + a3 * h**3])


def piecewise(lp, Y, piece, kinds):
    """PPoly of the columns of Y (n, ncols) against lp (increasing), one interpolant per piece; kinds[k] is the kind of piece k.

    Returns (PPoly, breaks): breaks are the ln p of the transitions between pieces."""
    lp, Y, piece = np.asarray(lp, float), np.asarray(Y, float), np.asarray(piece, int)
    cut = np.where(np.diff(piece) != 0)[0] + 1
    groups = np.split(np.arange(len(lp)), cut)
    labels = [int(piece[g[0]]) for g in groups]
    if len(set(labels)) != len(labels):
        raise ValueError('each piece must be one run of consecutive rows')
    xs, cs, breaks = [], [], []
    for k, g in enumerate(groups):
        kind = kinds[labels[k]]
        if len(g) < 2 or kind not in KINDS:
            raise ValueError(f'piece {labels[k]}: {len(g)} rows, kind {kind!r}')
        if kind == 'linear':                        # straight segments between rows: slope (hence c_s^2) one-sided at each row
            x = lp[g]
            sl = np.diff(Y[g], axis=0) / np.diff(x)[:, None]
            c = np.stack([np.zeros_like(sl), np.zeros_like(sl), sl, Y[g][:-1]])
        else:
            f = (CubicSpline if kind == 'cubic' else PchipInterpolator)(lp[g], Y[g], axis=0)
            x, c = f.x, f.c
        if k > 0:                                   # bridge from the previous piece: [x_a, x_t] previous extrapolated, [x_t, x_b] this one
            xa, xb = xs[-1][-1], x[0]
            xt = 0.5 * (xa + xb)
            breaks.append(xt)
            cprev = cs[-1][:, -1]
            cs[-1] = np.concatenate([cs[-1], _line(cprev, xa - xs[-1][-2])[:, None]], axis=1)
            xs[-1] = np.append(xs[-1], xt)
            t0 = _line(c[:, 0], 0.0)                 # tangent at x_b, then re-expanded about x_t
            c = np.concatenate([_shift(t0, xt - xb)[:, None], c], axis=1)
            x = np.concatenate([[xt], x])
            xs[-1] = xs[-1][:-1]                    # xt now starts this piece's knot list
        xs.append(x)
        cs.append(c)
    return PPoly(np.concatenate(cs, axis=1), np.concatenate(xs)), np.array(breaks)
