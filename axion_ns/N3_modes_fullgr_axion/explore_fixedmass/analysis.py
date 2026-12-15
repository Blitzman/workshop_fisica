"""Universal relations of the f-mode from fmode.jsonl (lab notebook section 16). Usage: analysis.py  ->  relations.json, table.md, fmode_relations.png

Fits on the six CompOSE EOSs without axion (4 masses each, 24 stars), Andersson & Kokkotas (1998) form, Mb = M/1.4 Msun, Rb = R/10 km:
    nu_f [kHz] = a + b sqrt(Mb/Rb^3)                       (least squares, relative residuals)
    1/tau_f [1/s] = (Mb^3/Rb^4) (c + d Mb/Rb)              (linear least squares in y = 1/(tau Mb^3/Rb^4) against Mb/Rb, relative residuals)
Scatter sigma = rms of the relative residuals of the 24 stars (also the max). The axion stars (1.4 Msun) are given as relative deviation / sigma.
The tau fit uses tau = 1 / (2 pi |Im nu|).
"""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
rows = [json.loads(l) for l in open(HERE / 'fmode.jsonl')]
assert not any('error' in r for r in rows)


def feats(M, R):
    Mb, Rb = M / 1.4, R / 10
    return np.sqrt(Mb / Rb**3), Mb**3 / Rb**4, Mb / Rb


def tau_ms(im_khz):
    return 1 / (2 * np.pi * abs(im_khz))


cp = sorted([r for r in rows if r['kind'] == 'compose'], key=lambda r: (r['eos'], r['M_msun']))
M = np.array([r['M_msun'] for r in cp]); R = np.array([r['R_km'] for r in cp])
nu = np.array([r['f_bg'][0] for r in cp]); tau = np.array([tau_ms(r['f_bg'][1]) for r in cp])
x, q, c = feats(M, R)
y = 1e3 / tau / q                                                    # 1/(tau[s] Mb^3/Rb^4)
A = np.vstack([np.ones_like(x), x]).T
W = np.diag(1 / nu)
ab = np.linalg.lstsq(W @ A, W @ nu, rcond=None)[0]
Ac = np.vstack([np.ones_like(c), c]).T
Wy = np.diag(1 / y)
cd = np.linalg.lstsq(Wy @ Ac, Wy @ y, rcond=None)[0]
nu_fit = lambda M, R: ab[0] + ab[1] * feats(M, R)[0]
tau_fit = lambda M, R: 1e3 / (feats(M, R)[1] * (cd[0] + cd[1] * feats(M, R)[2]))   # ms
res_nu = nu / nu_fit(M, R) - 1
res_tau = tau / tau_fit(M, R) - 1
s_nu, s_tau = np.sqrt(np.mean(res_nu**2)), np.sqrt(np.mean(res_tau**2))
m14 = np.isclose(M, 1.4)
s14_nu, s14_tau = np.sqrt(np.mean(res_nu[m14]**2)), np.sqrt(np.mean(res_tau[m14]**2))

out = {'fit': {'nu_f_kHz': {'a': ab[0], 'b': ab[1]}, 'inv_tau_f_per_s': {'c': cd[0], 'd': cd[1]}},
       'scatter': {'nu_rms': s_nu, 'nu_max': float(abs(res_nu).max()), 'tau_rms': s_tau, 'tau_max': float(abs(res_tau).max()),
                   'nu_rms_1.4': s14_nu, 'tau_rms_1.4': s14_tau},
       'noaxion': [], 'axion': []}
for r, rn, rt in zip(cp, res_nu, res_tau):
    out['noaxion'].append({'eos': r['eos'], 'M': r['M_msun'], 'R': r['R_km'], 'nu': r['f_bg'][0], 'tau_ms': tau_ms(r['f_bg'][1]),
                           'dnu': rn, 'dtau': rt})
s1 = sorted([r for r in rows if r['kind'] == 's1_bsk26'], key=lambda r: r['nu_a'] or 0)
for r in s1:
    e = {'nu_a': r['nu_a'], 'M': r['M_msun'], 'M_R': r['M_R_msun'], 'R': r['R_km'], 'theta_c': r['theta_c']}
    for k in ('f_dyn', 'f_bg'):
        if r.get(k):
            n, t = r[k][0], tau_ms(r[k][1])
            dn, dt = n / nu_fit(r['M_msun'], r['R_km']) - 1, t / tau_fit(r['M_msun'], r['R_km']) - 1
            e[k] = {'nu': n, 'tau_ms': t, 'dnu': dn, 'dtau': dt, 'dnu_sig': dn / s_nu, 'dtau_sig': dt / s_tau}
    out['axion'].append(e)
(HERE / 'relations.json').write_text(json.dumps(out, indent=1))

# table
L = [f'Fits (24 no-axion CompOSE stars, M = 1.2-1.8): nu_f = {ab[0]:.4f} + {ab[1]:.4f} sqrt(Mb/Rb^3) kHz; '
     f'1/tau_f = (Mb^3/Rb^4)({cd[0]:.3f} {cd[1]:+.3f} Mb/Rb) s^-1',
     f'Scatter (rms / max of relative residuals): nu {100*s_nu:.2f} % / {100*abs(res_nu).max():.2f} %; '
     f'tau {100*s_tau:.2f} % / {100*abs(res_tau).max():.2f} %. At 1.4 Msun only: nu {100*s14_nu:.2f} %, tau {100*s14_tau:.2f} %', '',
     '| star | M (Msun) | R (km) | nu_f (kHz) | tau_f (ms) | d nu / sigma | d tau / sigma | bg: nu_f, tau_f | bg: d nu, d tau / sigma |',
     '|---|---|---|---|---|---|---|---|---|']
for r in out['noaxion']:
    if abs(r['M'] - 1.4) < 1e-6:
        L.append(f"| {r['eos']} (no axion) | {r['M']:.4f} | {r['R']:.3f} | {r['nu']:.4f} | {r['tau_ms']:.4f} | {r['dnu']/s_nu:+.2f} | "
                 f"{r['dtau']/s_tau:+.2f} | | |")
for e in out['axion']:
    lab = 'BSk26 analytic, no axion' if e['nu_a'] is None else f"BSk26, nu_a = {e['nu_a']:g} kHz"
    d = e.get('f_dyn') or e['f_bg']
    b = e['f_bg'] if e.get('f_dyn') else None
    L.append(f"| {lab} | {e['M']:.4f} | {e['R']:.3f} | {d['nu']:.4f} | {d['tau_ms']:.4f} | {d['dnu_sig']:+.2f} | {d['dtau_sig']:+.2f} | "
             + (f"{b['nu']:.4f}, {b['tau_ms']:.4f} | {b['dnu_sig']:+.2f}, {b['dtau_sig']:+.2f} |" if b else '| |'))
(HERE / 'table.md').write_text('\n'.join(L) + '\n')
print('\n'.join(L))

# figure
GREY, INK, BLUE, ORANGE = '#8c8c8c', '#191919', '#257de0', '#f47230'
mk = dict(zip(sorted({r['eos'] for r in cp}), 'osD^vP'))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
for a in ax:
    a.grid(color='#e6e6e6', lw=0.6); a.set_axisbelow(True)
    for s in ('top', 'right'):
        a.spines[s].set_visible(False)
xx = np.linspace(x.min() * 0.97, x.max() * 1.03, 50)
ax[0].fill_between(xx, (ab[0] + ab[1] * xx) * (1 - 2 * s_nu), (ab[0] + ab[1] * xx) * (1 + 2 * s_nu), color='#ededed', lw=0, label='fit ± 2σ (EOS scatter)')
ax[0].plot(xx, ab[0] + ab[1] * xx, color=INK, lw=1.2, label='fit, no axion')
cc = np.linspace(c.min() * 0.97, c.max() * 1.03, 50)
ax[1].fill_between(cc, (cd[0] + cd[1] * cc) * (1 - 2 * s_tau), (cd[0] + cd[1] * cc) * (1 + 2 * s_tau), color='#ededed', lw=0)
ax[1].plot(cc, cd[0] + cd[1] * cc, color=INK, lw=1.2)
for name in mk:
    sel = np.array([r['eos'] == name for r in cp])
    ax[0].plot(x[sel], nu[sel], mk[name], ms=6, mfc='white', mec=GREY, mew=1.2, ls='none', label=name)
    ax[1].plot(c[sel], y[sel], mk[name], ms=6, mfc='white', mec=GREY, mew=1.2, ls='none')
for key, col, lab in (('f_dyn', BLUE, 'BSk26 + axion, coupled (δθ)'), ('f_bg', ORANGE, 'BSk26 + axion, background only')):
    E = [e for e in out['axion'] if e['nu_a'] and e.get(key)]
    xa, qa, ca = feats(np.array([e['M'] for e in E]), np.array([e['R'] for e in E]))
    na = np.array([e[key]['nu'] for e in E]); ta = np.array([e[key]['tau_ms'] for e in E])
    ax[0].plot(xa, na, '-o', color=col, lw=1, ms=5, mec='white', mew=1, label=lab)
    ax[1].plot(ca, 1e3 / ta / qa, '-o', color=col, lw=1, ms=5, mec='white', mew=1)
    nua = [e['nu_a'] for e in E]
    ax[2].plot(nua, [e[key]['dnu_sig'] for e in E], '-o', color=col, lw=1, ms=5, mec='white', mew=1, label=f'{lab.split(", ")[1]}: ν_f')
    ax[2].plot(nua, [e[key]['dtau_sig'] for e in E], '--s', color=col, lw=1, ms=5, mec='white', mew=1, label=f'{lab.split(", ")[1]}: τ_f')
    for e in E:
        if e['nu_a'] in (3, 4, 15):
            ax[0].annotate(f"{e['nu_a']:g}", (feats(e['M'], e['R'])[0], e[key]['nu']), xytext=(5, -3), textcoords='offset points',
                           fontsize=8, color='#666666')
e0 = out['axion'][0]
ax[0].plot(feats(e0['M'], e0['R'])[0], e0['f_bg']['nu'], '*', ms=11, color=INK, mec='white', label='BSk26 analytic, no axion')
ax[2].axhspan(-2, 2, color='#ededed', lw=0); ax[2].axhline(0, color=INK, lw=0.8)
ax[0].set(xlabel=r'$\sqrt{\bar M/\bar R^3}$  ($\bar M = M/1.4\,M_\odot$, $\bar R = R/10$ km)', ylabel=r'$\nu_f$ (kHz)',
          title='(a) f-mode frequency')
ax[1].set(xlabel=r'$\bar M/\bar R$', ylabel=r'$1/(\tau_f\,\bar M^3/\bar R^4)$  (s$^{-1}$)', title='(b) f-mode damping (AK98 form)')
ax[2].set(xlabel=r'$\nu_a$ (kHz)', ylabel='deviation from fit / EOS scatter σ', title='(c) 1.4 M$_\\odot$: deviation in units of σ')
ax[0].legend(fontsize=7.5, frameon=False, loc='upper left')
ax[2].legend(fontsize=7.5, frameon=False)
ax[2].text(14.8, 1.2, '±2σ', ha='right', fontsize=8, color='#666666')
fig.text(0.01, 0.005, f'No axion: 6 CompOSE EOSs (grey, open), M = 1.2–1.8 M$_\\odot$; σ = rms relative residual '
         f'(ν: {100*s_nu:.2f} %, τ: {100*s_tau:.2f} %). Axion stars: M = 1.4 M$_\\odot$, ν_a = 3–15 kHz (labels in (a)). Preliminary.',
         fontsize=8, color='#666666')
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(HERE / 'fmode_relations.png', dpi=150)
