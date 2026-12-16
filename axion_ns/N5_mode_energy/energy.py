"""N5: the canonical energy of a mode, evaluated on its eigenfunction.

A mode is X(r) e^{-i w t} with complex w. The real solutions Re and Im of it each satisfy D3's conservation law d_t E + d_r F = 0, so the
conserved real quantity of the complex mode is E[Re X] + E[Im X] = sum_m c_m(r) Re(conj(a) b) for each monomial m = a b, and likewise F.
At t = 0 the fields are D3's (Htr = -i w H1, H2 = H0, calV = V, T = delta theta; X_t = -i w X), their r-derivatives come from y' = A y and
from the symbolic derivatives of the algebraic H0 and V (systems.algebraic_symbolic). Since every quadratic quantity grows as e^{2 Im(w) t},

    2 Im(w) E(<r) + F(r) - F(r0) = 0     for every r,    i.e.   tau = 1/|Im w| = 2 E(<r) / (F(r) - F(r0)).

E(<r) = Int_{r0}^{r} E dr (cumulative Simpson on the nodes of the star table); r0 = 1e-3 km, the start of the integration.
"""
import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp

from . import modes as MD
from .background import background_arrays

R0, R1 = 1e-3, 0.5          # start of the centre series and end of the centre segment (km), as N3


def profiles(st, tabs, om, ll, dyn, c, rtol=1e-10, n_centre=200):
    """Mode y(r) = sum_i c_i y_i(r) on [R0, R]: the centre segment on n_centre points, then the nodes of the star table (and the break radii)."""
    keep = None if dyn else (0, 1, 2, 3)
    seeds = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0)] + ([(0.0, 0.0, 1.0)] if dyn else [])
    segs = tabs.segments(R1, st.R)
    rt = st.cols['r_km'][:st.i_stop + 1]
    grids = [np.geomspace(R0, R1, n_centre)]
    for _, a, b in segs:
        inner = rt[(rt > a) & (rt < b)]
        grids.append(np.concatenate([[a], inner, [b]]))
    Ys = []
    for K0, W0, T0 in seeds:
        y = MD.center(st, om, ll, K0, W0, T0, R0)
        if keep:
            y = y[list(keep)]
        parts = []
        s = MD._ok(solve_ivp(tabs.rhs_int(om, keep, segs[0][0]), (R0, R1), y, method='DOP853', rtol=rtol, atol=MD.ATOL0, t_eval=grids[0]))
        parts.append(s.y[:, :-1])
        y = s.y[:, -1]
        atol = MD.ATOL0 * np.max(np.abs(y))
        for (g, a, b), te in zip(segs, grids[1:]):
            s = MD._ok(solve_ivp(tabs.rhs_int(om, keep, g), (a, b), y, method='DOP853', rtol=rtol, atol=atol, t_eval=te))
            parts.append(s.y if g == segs[-1][0] else s.y[:, :-1])
            y = s.y[:, -1]
        Yk = np.concatenate(parts, axis=1)
        if keep:
            Yk = np.vstack([Yk, np.zeros((2, Yk.shape[1]), complex)])
        Ys.append(Yk)
    rs = np.concatenate([grids[0][:-1]] + [g_[:-1] for g_ in grids[1:-1]] + [grids[-1]])
    regions = np.concatenate([[segs[0][0]] * (len(grids[0]) - 1)] + [[g] * (len(te) - (0 if k == len(segs) - 1 else 1))
                                                                      for k, ((g, _, _), te) in enumerate(zip(segs, grids[1:]))])
    return rs, regions, sum(ci * Yk for ci, Yk in zip(c, Ys))


def background_on(st, rs):
    """BG arrays at the radii rs (inside the star), as N3's background_arrays from the table state."""
    S = np.array([st.y_at(x) for x in rs])
    return background_arrays(st, rs, S[:, 0], S[:, 1], S[:, 2], S[:, 3], S[:, 4])


def fields(tabs, om, rs, regions, Y, B, alg):
    """D3 field values, time and r derivatives at t = 0: dict name -> complex array."""
    dY = np.empty_like(Y)
    for g in set(regions):
        f = tabs.rhs_int(om, None, g)
        for j in np.where(regions == g)[0]:
            dY[:, j] = f(rs[j], Y[:, j])
    args = (rs, om, *B, *Y, *dY)
    H0, V, H0r, Vr = (np.asarray(alg[k](*args), complex) * np.ones_like(rs) for k in ('H0', 'V', 'H0_r', 'V_r'))
    H1, K, W, X, T, Tp = Y
    v = {'H0': H0, 'Htr': -1j * om * H1, 'H2': H0, 'K': K, 'W': W, 'calV': V, 'T': T}
    out = dict(v)
    out.update({k + '_t': -1j * om * val for k, val in v.items()})
    out.update({'H0_r': H0r, 'H2_r': H0r, 'K_r': dY[1], 'W_r': dY[2], 'calV_r': Vr, 'T_r': Tp, 'Htr_r': -1j * om * dY[0]})
    return out


def densities(fn, rs, B, fv):
    """Densities summed over parts, 'E', 'F' (Noether, D3 canonical_energy) and 'S' (surface term of the symplectic energy), and
    each term: {'E': array, 'F': array, 'S': array, 'parts': {(kind, part, monomial): array}}. Quadratic forms of the complex mode
    as sum c Re(conj(x) y) (= the form on Re X plus the form on Im X)."""
    res = {k: np.zeros_like(rs) for k in fn}
    res['parts'] = {}
    for kind in fn:
        for (part, mono), f in fn[kind].items():
            a, b = mono.split('*')
            val = np.asarray(f(rs, *B), float) * np.real(np.conj(fv[a]) * fv[b])
            res[kind] += val
            res['parts'][(kind, part, mono)] = val
    return res


def balance(rs, dens, om):
    """Energy inside r and flux through r, Noether and symplectic, and tau(r) = 2 E(<r) / (F(r) - F(r0)) of each.
    Quadratic quantities grow as e^{2 Im(w) t}, so d_t s = 2 Im(w) s and the symplectic pair (E_s = E + d_r s, F_s = F - d_t s) is
    E_s(<r) = E(<r) + s(r) - s(r0), F_s(r) - F_s(r0) = F(r) - F(r0) - 2 Im(w) (s(r) - s(r0)). Both must give tau = 1/|Im w|."""
    EN = cumulative_simpson(dens['E'], x=rs, initial=0.0)
    FN = dens['F'] - dens['F'][0]
    ds = dens['S'] - dens['S'][0]
    ES, FS = EN + ds, FN - 2 * om.imag * ds
    with np.errstate(divide='ignore', invalid='ignore'):
        tN, tS = 2 * EN / FN, 2 * ES / FS
    return {'E_noether': EN, 'F_noether': FN, 'E_sympl': ES, 'F_sympl': FS, 'tau_noether': tN, 'tau_sympl': tS,
            'tau_exact': 1 / abs(om.imag)}


# ---- direct symplectic density (lab notebook section 28): no surface term
FIELDS = ('H0', 'Htr', 'H2', 'K', 'W', 'calV', 'T')


def dt_name(f):
    """name of the time derivative of a factor: Y -> Y_t, Y_t -> Y_tt, Y_r -> Y_rt."""
    return f + '_t' if '_' not in f else f.split('_')[0] + {'t': '_tt', 'r': '_rt'}[f.split('_')[1]]


def direct_terms(L2):
    """Symplectic density and flux from L2 = {(part, 'A*B'): c} (D3 second_order_lagrangian):
    e_s = 1/2 sum_X (X_t pi_X - X d_t pi_X), pi_X = dL2/dX_t;  f_s = 1/2 sum_X (X_t Pi_X - X d_t Pi_X), Pi_X = dL2/dX_r.
    Returns {'e': {(part, 'P*Q'): coeff}, 'f': {...}}."""
    out = {'e': {}, 'f': {}}
    for (part, mono), c in L2.items():
        a, b = mono.split('*')
        for kind, suf in (('e', '_t'), ('f', '_r')):
            for mine, other in ((a, b), (b, a)):
                if mine.endswith(suf) and mine.split('_')[0] in FIELDS:
                    X = mine.split('_')[0]
                    for key, val in (((part, f'{X}_t*{other}'), c / 2), ((part, f'{X}*{dt_name(other)}'), -c / 2)):
                        out[kind][key] = out[kind].get(key, 0) + val
    return out


def direct_pseudo_artifact(L2art):
    """e_s and f_s as a pseudo canonical_energy artifact (keys 'part/mono' and 'flux:part/mono') for systems.energy_symbolic."""
    dt = direct_terms({tuple(k.split('/', 1)): v for k, v in L2art.items()})
    out = {f'{p}/{m}': c for (p, m), c in dt['e'].items()}
    out.update({f'flux:{p}/{m}': c for (p, m), c in dt['f'].items()})
    return out


def extend_fields(fv, om):
    """add second time and mixed derivatives (e^{-i w t} modes) needed by e_s and f_s."""
    for X in FIELDS:
        if X in fv:
            fv[X + '_tt'] = -om ** 2 * fv[X]
            fv[X + '_rt'] = -1j * om * fv[X + '_r']
    return fv
