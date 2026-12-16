"""Overlap of the condensed stars with the ordinary sample, and the support of each held-out fit (lab notebook section 26).

Uses fmode.jsonl and pilot.jsonl only (no new stars or modes). Relations, fits and inversion from joint.py (section 21).
Fits: leave the star's own EOS out (BSK26: the whole BSk family out) and, as a sensitivity, leave the BSk family out.
Support of a fit: the convex hull in (M, R) of its training stars. Three points are flagged separately:
  real    (M, R) of the star;
  R_nu    (M, R from R1 at known M), where tau given nu and M is evaluated;
  inv     (M, R) from solving R1 = nu, R2 = tau.
The same flags and residuals are computed for each ordinary star with the fit that leaves its own EOS out, for comparison, and the
matched difference: condensed residual minus the held-out residual of the ordinary star of the same EOS and mass (same fit), which
removes the part of the residual that the fit form makes for that EOS and mass, inside or outside the support.
Usage: overlap.py -> overlap.json, overlap.md (a few seconds). Preliminary; exploratory, not part of N3's contract.
"""
import json, runpy
from pathlib import Path
import numpy as np
from scipy.spatial import Delaunay

HERE = Path(__file__).resolve().parent
J = runpy.run_path(str(HERE / 'joint.py'), run_name='joint_lib')       # rewrites joint.json and joint.md (deterministic)
M, R, NU, TAU, eos = J['M'], J['R'], J['NU'], J['TAU'], J['eos']
fit, resid, invert, tau_ms, Cinv = J['fit'], J['resid'], J['invert'], J['tau_ms'], J['Cinv']
BSK = ['BSK22', 'BSK24', 'BSK26']


def group(name):
    return BSK if name.upper().startswith('BSK') else [name]


def support(train):
    h = Delaunay(np.c_[M[train], R[train]])
    return lambda m, r: bool(np.isfinite(m) and np.isfinite(r) and h.find_simplex([[m, r]])[0] >= 0)


def evaluate(out_groups, nu, tau, m, rad):
    train = ~np.isin(eos, out_groups)
    p, ins = fit(train), support(train)
    res = resid(p, nu, tau, m, rad)
    mi, ri = invert(p, nu, tau)
    v = np.array([res['dnu'], res['dtau']])
    return {'dnu': float(res['dnu']), 'dtau': float(res['dtau']), 'dtau_nu_M': float(res['dtau_given_nu_M']),
            'R_nu': float(res['R_from_nu_M']), 'mahal': float(np.sqrt(v @ Cinv @ v)), 'M_inv': float(mi), 'R_inv': float(ri),
            'in_real': ins(m, rad), 'in_Rnu': ins(m, float(res['R_from_nu_M'])), 'in_inv': ins(mi, ri)}


# ---- ordinary stars, each with the fit that leaves its own EOS out (and the BSk family out)
ordinary = []
for i in range(len(M)):
    e = {'eos': str(eos[i]), 'M': float(M[i]), 'R': float(R[i])}
    e['own'] = evaluate([eos[i]], NU[i], TAU[i], M[i], R[i])
    if eos[i] not in BSK:
        e['bsk'] = evaluate(BSK, NU[i], TAU[i], M[i], R[i])
    ordinary.append(e)

# ---- condensed stars
rows = [json.loads(l) for l in open(HERE / 'pilot.jsonl') if l.startswith('{')]
an = [r for r in (json.loads(l) for l in open(HERE / 'fmode.jsonl')) if r['kind'] == 's1_bsk26' and r.get('f_dyn') and r['nu_a'] in (4, 6, 10)]
stars = [{'eos': 'BSk26 analytic', 'nu_a': r['nu_a'], 'M': r['M_msun'], 'R': r['R_km'], 'f': r['f_dyn']} for r in an]
stars += [{'eos': r['eos'], 'nu_a': r['nu_a'], 'M': r['M_total_msun'], 'R': r['R_km'], 'f': r['f_dyn']} for r in rows if r.get('f_dyn')]
cond = []
for s in stars:
    nu, tau = s['f'][0], tau_ms(s['f'][1])
    e = {k: s[k] for k in ('eos', 'nu_a', 'M', 'R')}
    e.update(nu=nu, tau_ms=tau, own=evaluate(group(s['eos']), nu, tau, s['M'], s['R']))
    if not s['eos'].upper().startswith('BSK'):
        e['bsk'] = evaluate(BSK, nu, tau, s['M'], s['R'])
    o = next(o for o in ordinary if o['eos'] == ('BSK26' if s['eos'].upper().startswith('BSK') else s['eos']) and abs(o['M'] - s['M']) < 0.05)
    e['matched'] = e['own']['dtau_nu_M'] - o['own']['dtau_nu_M']
    cond.append(e)

# ---- summaries
ord_in = [o['own']['dtau_nu_M'] for o in ordinary if o['own']['in_Rnu']]
ord_all = [o['own']['dtau_nu_M'] for o in ordinary]
ord_min_in, ord_min_all = min(ord_in), min(ord_all)
pct = lambda x: f'{100*x:+.1f}'
yn = lambda b: 'in' if b else 'out'

L = ['# Overlap with the ordinary sample and support of the held-out fits (section 26), preliminary', '',
     'Fit: own EOS out (BSk stars: BSk family out). Support: convex hull in (M, R) of the fit\'s training stars. '
     'R_nu: radius from the frequency at known mass. Residuals in percent.', '',
     f'Ordinary stars, own EOS out: tau given nu and M from {pct(min(ord_all))} to {pct(max(ord_all))} (all 24); '
     f'{len(ord_in)} of 24 have (M, R_nu) inside the support, range {pct(min(ord_in))} to {pct(max(ord_in))}.', '',
     '## Ordinary stars', '', '| EOS | M | R | real | R_nu | dtau given nu, M | inv | Mahalanobis |', '|---|---|---|---|---|---|---|---|']
for o in ordinary:
    d = o['own']
    L.append(f"| {o['eos']} | {o['M']:.1f} | {o['R']:.3f} | {yn(d['in_real'])} | {d['R_nu']:.3f} {yn(d['in_Rnu'])} | {pct(d['dtau_nu_M'])} | "
             f"{yn(d['in_inv']) if np.isfinite(d['M_inv']) else 'none'} | {d['mahal']:.1f} |")

L += ['', '## Condensed stars', '', '| EOS | M | nu_a | R | real | R_nu | dtau given nu, M | matched | below ordinary min (in support) | inv | Mahalanobis | BSk-out: dtau given nu, M (R_nu) |',
      '|---|---|---|---|---|---|---|---|---|---|---|---|']
for c in sorted(cond, key=lambda c: (round(c['M'], 1), c['eos'], c['nu_a'])):
    d = c['own']
    below = ('yes' if d['dtau_nu_M'] < ord_min_in else 'no') if d['in_Rnu'] else '—'
    b = c.get('bsk')
    bs = f"{pct(b['dtau_nu_M'])} ({yn(b['in_Rnu'])})" if b else '(same fit)'
    inv = ('none' if not np.isfinite(d['M_inv']) else f"{d['M_inv']:.3f}, {d['R_inv']:.3f} {yn(d['in_inv'])}")
    L.append(f"| {c['eos']} | {c['M']:.1f} | {c['nu_a']:g} | {c['R']:.3f} | {yn(d['in_real'])} | {d['R_nu']:.3f} {yn(d['in_Rnu'])} | "
             f"{pct(d['dtau_nu_M'])} | {pct(c['matched'])} | {below} | {inv} | {d['mahal']:.1f} | {bs} |")


def summary(key):
    out = {}
    for c in cond:
        if c['eos'] == 'BSk26 analytic':
            continue
        k = key(c)
        d = c['own']
        a = out.setdefault(k, {'n': 0, 'in_real': 0, 'in_Rnu': 0, 'in_inv': 0, 'dt_in': [], 'dt_all': [], 'matched': []})
        a['n'] += 1; a['in_real'] += d['in_real']; a['in_Rnu'] += d['in_Rnu']; a['in_inv'] += d['in_inv']
        a['dt_all'].append(d['dtau_nu_M']); a['matched'].append(c['matched'])
        if d['in_Rnu']:
            a['dt_in'].append(d['dtau_nu_M'])
    return out


for title, key in (('mass', lambda c: f"{c['M']:.1f}"), ('EOS', lambda c: c['eos']), ('nu_a', lambda c: f"{c['nu_a']:g}")):
    L += ['', f'## By {title} (48 CompOSE stars)', '',
          f'| {title} | n | real in | R_nu in | inv in | dtau given nu, M: all (median, range) | R_nu in: median, range | R_nu in and below ordinary min | matched: all (median, range) |',
          '|---|---|---|---|---|---|---|---|---|']
    for k, a in sorted(summary(key).items()):
        rng = lambda v: f"{pct(np.median(v))} ({pct(min(v))}, {pct(max(v))})" if v else '—'
        L.append(f"| {k} | {a['n']} | {a['in_real']} | {a['in_Rnu']} | {a['in_inv']} | {rng(a['dt_all'])} | {rng(a['dt_in'])} | "
                 f"{sum(x < ord_min_in for x in a['dt_in'])} of {len(a['dt_in'])} | {rng(a['matched'])} |")

# ---- observational uncertainties (section 26b): sigma_nu, sigma_tau, sigma_M relative, Gaussian, independent
SIG = {'nu': 0.01, 'tau': 0.10, 'M': 0.05}
SIG_INT = float(J['held']['leave-one-EOS-out']['dtau_given_nu_M']['rms'])   # held-out ordinary scatter of tau given nu and M
rng_ = np.random.default_rng(20261216)
NMC = 10000


def tau_pred(p, nu, m):
    x = (nu - p['ab'][0]) / p['ab'][1]
    return J['predict'](p, m, 10 * np.cbrt((m / 1.4) / x**2))[1]


for c in cond:
    p = fit(~np.isin(eos, group(c['eos'])))
    nu, tau, m = c['nu'], c['tau_ms'], c['M']
    h = 1e-4
    dnu = (np.log(tau_pred(p, nu * (1 + h), m)) - np.log(tau_pred(p, nu * (1 - h), m))) / (2 * h)
    dm = (np.log(tau_pred(p, nu, m * (1 + h))) - np.log(tau_pred(p, nu, m * (1 - h)))) / (2 * h)
    r = c['own']['dtau_nu_M']
    s_meas = np.sqrt(SIG['tau']**2 + (dnu * SIG['nu'])**2 + (dm * SIG['M'])**2)
    s_raw = np.sqrt(s_meas**2 + SIG_INT**2)
    # Monte Carlo: observed values scattered around the model star; intrinsic scatter added to the prediction
    nus = nu * (1 + SIG['nu'] * rng_.standard_normal(NMC)); ms = m * (1 + SIG['M'] * rng_.standard_normal(NMC))
    taus = tau * (1 + SIG['tau'] * rng_.standard_normal(NMC))
    rm = np.log(taus / (tau_pred(p, nus, ms) * (1 + SIG_INT * rng_.standard_normal(NMC))))
    c['obs'] = {'dlntau_dlnnu': float(dnu), 'dlntau_dlnM': float(dm), 'sigma_meas': float(s_meas), 'sigma_raw': float(s_raw),
                'z_raw': float(r / s_raw), 'z_matched': float(c['matched'] / s_meas),
                'z_mc': float(np.mean(rm) / np.std(rm)), 'p_mc_below_zero': float(np.mean(rm < 0))}

zr = np.array([c['obs']['z_raw'] for c in cond]); zm = np.array([c['obs']['z_matched'] for c in cond])
L += ['', '## Observational uncertainties (section 26b)', '',
      f"sigma_nu = {100*SIG['nu']:g} %, sigma_tau = {100*SIG['tau']:g} %, sigma_M = {100*SIG['M']:g} %; intrinsic scatter of the held-out "
      f"ordinary stars {100*SIG_INT:.2f} % (raw only). z = residual / sigma. z_matched uses the matched difference and no intrinsic term "
      f"(it assumes the EOS is known, an optimistic bound). N_3sigma = (3/z)^2 stars with the same z. Monte Carlo: {NMC} realisations, "
      "z_mc = mean/std of ln(tau_obs/tau_pred).", '',
      f"All stars: z_raw from {zr.min():+.2f} to {zr.max():+.2f} (median {np.median(zr):+.2f}); z_matched from {zm.min():+.2f} to "
      f"{zm.max():+.2f} (median {np.median(zm):+.2f}). Stars with |z_raw| >= 2: {int(np.sum(np.abs(zr) >= 2))} of {len(zr)}.", '',
      '| EOS | M | nu_a | dln tau/dln nu | dln tau/dln M | sigma_raw | r | z_raw | z_mc | P(r<0) | N_3sigma raw | matched | z_matched | N_3sigma matched |',
      '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
for c in sorted(cond, key=lambda c: (round(c['M'], 1), c['eos'], c['nu_a'])):
    o = c['obs']
    n3 = lambda z: f"{(3/z)**2:.0f}" if z < 0 else '—'
    L.append(f"| {c['eos']} | {c['M']:.1f} | {c['nu_a']:g} | {o['dlntau_dlnnu']:+.2f} | {o['dlntau_dlnM']:+.2f} | {100*o['sigma_raw']:.1f} | "
             f"{pct(c['own']['dtau_nu_M'])} | {o['z_raw']:+.2f} | {o['z_mc']:+.2f} | {o['p_mc_below_zero']:.2f} | {n3(o['z_raw'])} | "
             f"{pct(c['matched'])} | {o['z_matched']:+.2f} | {n3(o['z_matched'])} |")

(HERE / 'overlap.json').write_text(json.dumps({'ordinary': ordinary, 'condensed': cond,
                                               'ordinary_min_dtau_nu_M': {'in_support': ord_min_in, 'all': ord_min_all}}, indent=1))
(HERE / 'overlap.md').write_text('\n'.join(L) + '\n')
print('\n'.join(L))
