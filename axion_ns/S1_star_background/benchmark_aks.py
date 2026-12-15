"""Generate the Andersson et al. (1995) model 4 in a separate directory."""
import sys
from pathlib import Path

from scipy import constants as C

from . import star as S
from .eos_table import G_CGS, polytrope_energy
from .export import write_eos, write_star
from .star_logp import StarLogP


def generate(folder):
    folder.mkdir(parents=True, exist_ok=True)
    eos = polytrope_energy(100 * G_CGS * 1e10, S.KGEO)
    # Mass density in g/cm³ to geometric energy density in km^-2.
    ec = 1e16 * G_CGS * 1e10 / (100*C.c)**2
    st = StarLogP(None, p0=100 * ec**2 / S.KGEO, eos=eos)
    write_eos(folder, 'S1_star_background', eos)
    _, dense = write_star(folder, st, 'star_aks', 'S1_star_background')
    print(st.M_stop / S.MSUN, st.R_stop, dense['interp_max_err'])
    if dense['interp_max_err'] > 1e-5:
        raise ValueError('S1 interpolation failed')


if __name__ == '__main__':
    generate(Path(sys.argv[1]))
