"""Joint frequency-damping information of the l = 2 f-mode (lab notebook section 21). Usage: joint.py -> joint.json, joint.md

Uses fmode.jsonl only (no new modes). Ordinary stars: 6 CompOSE EOSs x 4 masses (f_bg); condensed: analytic BSk26 at 1.4 Msun (f_dyn).
Relations (Mb = M/1.4 Msun, Rb = R/10 km):
  R1  nu = a + b sqrt(Mb/Rb^3)                  R2  1/tau = (Mb^3/Rb^4)(c + d Mb/Rb)      (refit as in analysis.py, and original AK98)
  J1  y = 1/(tau omega^4 M R^2) (geometric units) = e + g C, C = M/R      (frequency-scaled radiation efficiency)
  J2  Mahalanobis distance of (dnu, dtau) of R1, R2 with the covariance of held-out ordinary residuals.
Held-out scatter: leave one EOS out (6 folds); sensitivity: leave the BSk family out.
Scenarios: M, R known; M known (R from R1, tau predicted by R2); neither (solve R1 = nu, R2 = tau for M, R).
Preliminary; exploratory, not part of N3's contract.
"""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.spatial import Delaunay

HERE = Path(__file__).resolve().parent
MSUN_KM = 1.4766250614046494        # G Msun / c^2
C_KM_S = 299792.458
rows = [json.loads(l) for l in open(HERE / 'fmode.jsonl')]
tau_ms = lambda im: 1 / (2 * np.pi * abs(im))

cp = sorted([r for r in rows if r['kind'] == 'compose'], key=lambda r: (r['eos'], r['M_msun']))
eos = np.array([r['eos'] for r in cp])
M = np.array([r['M_msun'] for r in cp]); R = np.array([r['R_km'] for r in cp])
NU = np.array([r['f_bg'][0] for r in cp]); TAU = np.array([tau_ms(r['f_bg'][1]) for r in cp])
ax = sorted([r for r in rows if r['kind'] == 's1_bsk26' and r.get('f_dyn')], key=lambda r: r['nu_a'])
ref = [r for r in rows if r['kind'] == 's1_bsk26' and r['nu_a'] is None][0]


def feats(M, R):
    Mb, Rb = M / 1.4, R / 10
    return np.sqrt(Mb / Rb**3), Mb**3 / Rb**4, Mb / Rb


def y_eff(nu, tau, M, R):
    """1/(tau omega^4 M R^2), geometric units (km)."""
    w = 2 * np.pi * nu * 1e3 / C_KM_S                 # 1/km
    t = tau * 1e-3 * C_KM_S                           # km
    return 1 / (t * w**4 * M * MSUN_KM * R**2)


def fit(idx):
    x, q, c = feats(M[idx], R[idx])
    A = np.vstack([np.ones_like(x), x]).T / NU[idx][:, None]
    ab = np.linalg.lstsq(A, np.ones_like(x), rcond=None)[0]
    y = 1e3 / TAU[idx] / q
    cd = np.linalg.lstsq(np.vstack([np.ones_like(c), c]).T / y[:, None], np.ones_like(c), rcond=None)[0]
    ye = y_eff(NU[idx], TAU[idx], M[idx], R[idx]); C = M[idx] * MSUN_KM / R[idx]
    eg = np.linalg.lstsq(np.vstack([np.ones_like(C), C]).T / ye[:, None], np.ones_like(C), rcond=None)[0]
    return dict(ab=ab, cd=cd, eg=eg)


AK98 = dict(ab=np.array([0.78, 1.635]), cd=np.array([22.85, -14.65]), eg=None)


def predict(p, M, R):
    x, q, c = feats(M, R)
    return p['ab'][0] + p['ab'][1] * x, 1e3 / (q * (p['cd'][0] + p['cd'][1] * c))


def resid(p, nu, tau, M, R):
    nf, tf = predict(p, M, R)
    out = dict(dnu=nu / nf - 1, dtau=tau / tf - 1)
    # M known: R from R1, tau from R2 at that R
    x = (nu - p['ab'][0]) / p['ab'][1]
    Rb = np.cbrt((M / 1.4) / x**2)
    out['dtau_given_nu_M'] = tau / predict(p, M, 10 * Rb)[1] - 1
    out['R_from_nu_M'] = 10 * Rb
    if p['eg'] is not None:
        out['dy'] = y_eff(nu, tau, M, R) / (p['eg'][0] + p['eg'][1] * M * MSUN_KM / R) - 1
    return out


def invert(p, nu, tau):
    """Solve R1 = nu, R2 = tau for (M, R): Mb = x^2 Rb^3, 1/tau = x^6 Rb^5 (c + d x^2 Rb^2)."""
    x = (nu - p['ab'][0]) / p['ab'][1]
    g = lambda Rb: x**6 * Rb**5 * (p['cd'][0] + p['cd'][1] * x**2 * Rb**2) - 1e3 / tau
    Rbs = np.linspace(0.5, 2.5, 4001); v = g(Rbs)
    s = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]
    if not len(s):
        return np.nan, np.nan
    Rb = brentq(g, Rbs[s[0]], Rbs[s[0] + 1])
    return 1.4 * x**2 * Rb**3, 10 * Rb


hull = Delaunay(np.c_[M, R])
inside = lambda m, r: bool(np.isfinite(m) and hull.find_simplex([[m, r]])[0] >= 0)

# ---- held-out residuals of ordinary stars
folds = {'leave-one-EOS-out': [[e] for e in sorted(set(eos))],
         'leave-BSk-family-out': [['BSK22', 'BSK24', 'BSK26']]}
keys = ['dnu', 'dtau', 'dtau_given_nu_M', 'dy']
held = {}
for name, groups in folds.items():
    acc = {k: [] for k in keys + ['dM', 'dR']}
    for g in groups:
        test = np.isin(eos, g); p = fit(~test)
        r = resid(p, NU[test], TAU[test], M[test], R[test])
        for k in keys:
            acc[k] += list(r[k])
        for i in np.where(test)[0]:
            m, rr = invert(p, NU[i], TAU[i])
            acc['dM'].append(m / M[i] - 1); acc['dR'].append(rr / R[i] - 1)
    held[name] = {k: dict(rms=float(np.sqrt(np.nanmean(np.square(v)))), max=float(np.nanmax(np.abs(v))), n=len(v))
                  for k, v in acc.items()}
    held[name]['_resid'] = {k: list(map(float, acc[k])) for k in ('dnu', 'dtau')}

# AK98 original: all 24 are out of sample
r = resid(AK98, NU, TAU, M, R)
held['AK98 original (all 24)'] = {k: dict(rms=float(np.sqrt(np.mean(r[k]**2))), max=float(np.abs(r[k]).max()), n=24)
                                  for k in ('dnu', 'dtau', 'dtau_given_nu_M')}
inv = [invert(AK98, NU[i], TAU[i]) for i in range(24)]
dM = np.array([m / M[i] - 1 for i, (m, _) in enumerate(inv)]); dR = np.array([rr / R[i] - 1 for i, (_, rr) in enumerate(inv)])
held['AK98 original (all 24)']['dM'] = dict(rms=float(np.sqrt(np.nanmean(dM**2))), max=float(np.nanmax(np.abs(dM))), n=24)
held['AK98 original (all 24)']['dR'] = dict(rms=float(np.sqrt(np.nanmean(dR**2))), max=float(np.nanmax(np.abs(dR))), n=24)

# covariance for J2 from leave-one-EOS-out residuals
D = np.array([held['leave-one-EOS-out']['_resid']['dnu'], held['leave-one-EOS-out']['_resid']['dtau']])
Cinv = np.linalg.inv(np.cov(D))
corr = float(np.corrcoef(D)[0, 1])

# ---- condensed stars: full refit, spread across leave-one-EOS-out fits, and AK98
pfull = fit(np.ones(24, bool))
pfolds = [fit(~np.isin(eos, g)) for g in folds['leave-one-EOS-out']]
cond = []
for rr_ in ax:
    nu, tau, m, rad = rr_['f_dyn'][0], tau_ms(rr_['f_dyn'][1]), rr_['M_msun'], rr_['R_km']
    e = {'nu_a': rr_['nu_a'], 'M': m, 'R': rad, 'nu': nu, 'tau_ms': tau}
    for lab, p in (('refit', pfull), ('AK98', AK98)):
        res = resid(p, nu, tau, m, rad)
        d = {k: float(v) for k, v in res.items()}
        mi, ri = invert(p, nu, tau)
        d.update(M_inv=float(mi), R_inv=float(ri), inv_inside_grid=inside(mi, ri))
        if lab == 'refit':
            v = np.array([res['dnu'], res['dtau']]); d['mahalanobis'] = float(np.sqrt(v @ Cinv @ v))
            fr = [resid(q, nu, tau, m, rad) for q in pfolds]
            d['fold_range'] = {k: [float(min(f[k] for f in fr)), float(max(f[k] for f in fr))] for k in ('dtau', 'dtau_given_nu_M', 'dy')}
        e[lab] = d
    cond.append(e)
# Mahalanobis of held-out ordinary stars for comparison
md_ord = np.sqrt(np.einsum('ij,jk,ki->i', D.T, Cinv, D))

out = dict(fit_full={k: list(map(float, v)) for k, v in pfull.items()}, held_out=held, corr_dnu_dtau=corr,
           mahalanobis_ordinary=dict(rms=float(np.sqrt(np.mean(md_ord**2))), max=float(md_ord.max())),
           grid=dict(M=[float(M.min()), float(M.max())], R=[float(R.min()), float(R.max())]), condensed=cond)
for h in held.values():
    h.pop('_resid', None)
(HERE / 'joint.json').write_text(json.dumps(out, indent=1))

# ---- table
L = ['# Joint frequency-damping information (section 21), preliminary', '',
     'Held-out ordinary scatter (relative; rms / max):', '',
     '| scheme | dnu | dtau | dtau given nu, M | dy (J1) | M from (nu, tau) | R from (nu, tau) |', '|---|---|---|---|---|---|---|']
for n, h in held.items():
    f = lambda k: f"{100*h[k]['rms']:.2f} / {100*h[k]['max']:.2f}" if k in h else '—'
    L.append(f"| {n} | {f('dnu')} | {f('dtau')} | {f('dtau_given_nu_M')} | {f('dy')} | {f('dM')} | {f('dR')} |")
L += ['', f"Correlation of held-out (dnu, dtau): {corr:+.2f}. Mahalanobis distance of held-out ordinary stars: rms {out['mahalanobis_ordinary']['rms']:.2f}, max {out['mahalanobis_ordinary']['max']:.2f}.", '',
      'Condensed BSk26, 1.4 Msun (refit; percent). Brackets: range over the six leave-one-EOS-out fits.', '',
      '| nu_a | dnu | dtau | dtau given nu, M | dy (J1) | Mahalanobis | M, R inverted (Msun, km) | in grid |', '|---|---|---|---|---|---|---|---|']
for e in cond:
    d = e['refit']; fr = d['fold_range']
    L.append(f"| {e['nu_a']:g} | {100*d['dnu']:+.1f} | {100*d['dtau']:+.1f} [{100*fr['dtau'][0]:+.1f}, {100*fr['dtau'][1]:+.1f}] | "
             f"{100*d['dtau_given_nu_M']:+.1f} [{100*fr['dtau_given_nu_M'][0]:+.1f}, {100*fr['dtau_given_nu_M'][1]:+.1f}] | "
             f"{100*d['dy']:+.1f} [{100*fr['dy'][0]:+.1f}, {100*fr['dy'][1]:+.1f}] | {d['mahalanobis']:.1f} | "
             f"{d['M_inv']:.3f}, {d['R_inv']:.3f} | {'yes' if d['inv_inside_grid'] else 'no'} |")
L += ['', 'Same with the original AK98 coefficients (percent):', '', '| nu_a | dnu | dtau | dtau given nu, M | M, R inverted | in grid |', '|---|---|---|---|---|---|']
for e in cond:
    d = e['AK98']
    L.append(f"| {e['nu_a']:g} | {100*d['dnu']:+.1f} | {100*d['dtau']:+.1f} | {100*d['dtau_given_nu_M']:+.1f} | {d['M_inv']:.3f}, {d['R_inv']:.3f} | {'yes' if d['inv_inside_grid'] else 'no'} |")
(HERE / 'joint.md').write_text('\n'.join(L) + '\n')
print('\n'.join(L))
