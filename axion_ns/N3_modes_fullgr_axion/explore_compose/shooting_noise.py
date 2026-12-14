"""Shooting-residual noise on CompOSE BSk26, nu_a = 6 kHz, p_c = 100: rtol and EOS interpolation varied (diagnostic only)."""
import sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import numpy as np
from S1_star_background import compose as CP
from S1_star_background.star_logp import StarLogP
DU = (-1e-10, -1e-11, -1e-12, 0.0, 1e-12, 1e-11, 1e-10)
cases = [('analytic BSk26, rtol 1e-8', None, 1e-8), ('PCHIP, rtol 1e-8', None, 1e-8), ('PCHIP, rtol 1e-10', None, 1e-10),
         ('PCHIP, rtol 1e-11', None, 1e-11), ('cubic, rtol 1e-8', 'cubic', 1e-8), ('linear, rtol 1e-8', 'linear', 1e-8)]
for i, (label, kind, rtol) in enumerate(cases):
    t = time.time()
    kw = {'rtol': rtol}
    if i:
        eos = CP.load('BSK26', kind=kind)
        kw.update(eos=eos, p_frac=CP.surface_p_frac(eos, 100.0))
    sa = StarLogP(6.0, p0=100.0, **kw)
    r = np.array([sa.trial(sa.u_c + du)[1] for du in DU])
    slope = (sa.trial(sa.u_c + 1e-6)[1] - sa.trial(sa.u_c - 1e-6)[1]) / 2e-6
    noise = np.std(r - slope * np.array(DU))
    print(f'{label:28s} mismatch {sa.decay_mismatch:+.1e}  residual noise {noise:.1e}  slope {slope:.2e}  -> u_c resolution {noise / abs(slope):.0e}  '
          f'trials {sa.nint}  ({time.time() - t:.0f} s)', flush=True)
