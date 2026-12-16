"""Section 27 analysis of `flux.py --profile` outputs (outputs_structure/): where the balance residual sits (A) and the split of the
f-mode damping time at fixed mass into inertia, quadrupole overlap, frequency and two correction factors (B).
Usage: python -m N5_mode_energy.structure  ->  outputs_structure/structure.md (under a second). Preliminary.

B: tau = 2 E_s(<r_m) / (b L), with b the balance ratio at r_m and L = F_s(r_m). Writing E_s(<r_m) = c_ext E_s(<R),
  tau w^4 = 2 c_ext [E_s(<R) / (w^2 I_N / 2)] [I_N / (2 |Q_N|^2)] / ([L / (w^6 |Q_N|^2)] b),  all at xi^r(R) = 1. Relative to the ordinary star:
  d ln tau = d ln I_N - 2 d ln|Q_N| - 4 d ln w + d ln c_E - d ln c_L + d ln c_ext - d ln b,
with c_E = E_s(<R)/(w^2 I_N/2), c_L = L/(w^6 |Q_N|^2). c_ext (E_s outside R, negative: the near-zone metric) and b close the identity.
"""
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
D = HERE / 'outputs_structure'


def main():
    J = {p.stem: json.load(open(p)) for p in sorted(D.glob('*.json')) if not p.stem.startswith(('direct_', 'eta_'))}
    L = ['# Section 27: balance profiles and structure of the f-mode damping, preliminary', '',
         '## A. Where the balance residual sits (|2 |Im w| E_s(<r)/F_s(r) - 1|, r >= 0.2 R)', '',
         '| case | max dev | at r/R | max dev r < 0.9R | max dev 0.9R-0.99R | max dev > 0.99R | at R | exterior max |',
         '|---|---|---|---|---|---|---|---|']
    for k, d in J.items():
        z = np.load(D / 'profiles' / f'{k}.npz')
        x, dev = z['r_in'] / d['R_km'], np.abs(z['ratio_in'] - 1)
        m = x >= 0.2
        sel = lambda a, b: f"{np.nanmax(dev[m & (x >= a) & (x < b)]):.2e}" if np.any(m & (x >= a) & (x < b)) else '—'
        j = np.nanargmax(np.where(m, dev, -1))
        L.append(f"| {k} | {dev[j]:.2e} | {x[j]:.4f} | {sel(0.2, 0.9)} | {sel(0.9, 0.99)} | {sel(0.99, 1.01)} | "
                 f"{abs(d['balance']['at_R'] - 1):.2e} | {d['balance']['max_dev_exterior']:.2e} |")
    f = {k: v for k, v in J.items() if k.startswith('f_m14')}
    o = f['f_m14_noaxion']
    so = o['structure']
    L += ['', '## B. f-mode at 1.4 Msun: ratios to the ordinary star at xi^r(R) = 1', '',
          '| nu_a | tau | w | E_s(<R) | L | I_N | abs Q_N | c_E | c_L | c_ext | dln tau | dln I_N | -2 dln Q | -4 dln w | dln c_E | -dln c_L | dln c_ext | -dln b |',
          '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    gap = []
    rows = sorted(f.items(), key=lambda kv: kv[1]['nu_a_kHz'] or 0)
    for k, d in rows:
        s = d['structure']
        r = lambda a: s[a] / so[a]
        w = d['nu_kHz'][0] / o['nu_kHz'][0]
        t = d['tau_ms'] / o['tau_ms']
        cx = lambda q: 1 / q['balance']['E_s_R_over_E_s_rm']
        cext = cx(d) / cx(o)
        b = d['balance']['at_r_m'] / o['balance']['at_r_m']
        parts = [np.log(r('I_N')), -2 * np.log(r('abs_Q_N')), -4 * np.log(w), np.log(r('E_s_over_half_w2_I')), -np.log(r('L_over_w6_Q2')),
                 np.log(cext), -np.log(b)]
        L.append(f"| {d['nu_a_kHz'] or 0:g} | {t:.4f} | {w:.4f} | {r('E_s_over_xi2'):.4f} | {r('L_over_xi2'):.4f} | {r('I_N'):.4f} | "
                 f"{r('abs_Q_N'):.4f} | {r('E_s_over_half_w2_I'):.4f} | {r('L_over_w6_Q2'):.4f} | {cext:.4f} | {np.log(t):+.4f} | "
                 + ' | '.join(f'{p:+.4f}' for p in parts) + f" |")
        gap.append(abs(np.log(t) - sum(parts)))
    # C (section 29): the condensed BSk26 star against the ordinary APR star of almost the same M and R
    if 'f_apr_m14_noaxion' in J:
        L += ['', f'Check: the seven logarithmic parts add up to dln tau within {max(gap):.1e}.', '',
              '## C. Pairs at 1.4 Msun (section 29): star against reference, ratios at xi^r(R) = 1', '',
              '| star | reference | R / R_ref | tau | w | I_N | abs Q_N | c_E | c_L | c_ext | dln tau | dln I_N | -2 dln Q | -4 dln w | dln c_E | -dln c_L | dln c_ext | -dln b |',
              '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
        for a_, b_ in (('f_m14_nua4', 'f_apr_m14_noaxion'), ('f_m14_noaxion', 'f_apr_m14_noaxion'), ('f_m14_nua4', 'f_m14_noaxion')):
            d, o2 = J[a_], J[b_]
            s_, so2 = d['structure'], o2['structure']
            r = lambda k: s_[k] / so2[k]
            w = d['nu_kHz'][0] / o2['nu_kHz'][0]
            t = d['tau_ms'] / o2['tau_ms']
            cx = lambda q: 1 / q['balance']['E_s_R_over_E_s_rm']
            cext, bb = cx(d) / cx(o2), d['balance']['at_r_m'] / o2['balance']['at_r_m']
            parts = [np.log(r('I_N')), -2 * np.log(r('abs_Q_N')), -4 * np.log(w), np.log(r('E_s_over_half_w2_I')),
                     -np.log(r('L_over_w6_Q2')), np.log(cext), -np.log(bb)]
            gap.append(abs(np.log(t) - sum(parts)))
            L.append(f"| {a_} | {b_} | {d['R_km'] / o2['R_km']:.4f} | {t:.4f} | {w:.4f} | {r('I_N'):.4f} | {r('abs_Q_N'):.4f} | "
                     f"{r('E_s_over_half_w2_I'):.4f} | {r('L_over_w6_Q2'):.4f} | {cext:.4f} | {np.log(t):+.4f} | " + ' | '.join(f'{p:+.4f}' for p in parts) + ' |')
        L.append('')
    L += ['', f'Check: the seven logarithmic parts add up to dln tau within {max(gap):.1e} (all tables).', '',
          '## Symplectic energy by field family at R (fraction of E_s(<R))', '', '| case | ' + ' | '.join(
              fams := sorted({k for d in J.values() for k in d['structure']['E_s_family_fraction_at_R']})) + ' |',
          '|---|' + '---|' * len(fams)]
    for k, d in J.items():
        fr = d['structure']['E_s_family_fraction_at_R']
        L.append(f'| {k} | ' + ' | '.join(f"{fr.get(q, 0):+.4f}" for q in fams) + ' |')
    (D / 'structure.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
