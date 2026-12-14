"""End-to-end check of the full-GR mode solver against a published result (brief by decision of 2026-12-14; lab notebook, section 9).

Lindblom, Mendell and Ipser (1997), Table I: the polytrope p = kappa eps^2 (eps = energy density, kappa = 1.3346e5 cgs) of 1.4 M_sun has R = 14.45 km
and l = 2 f-mode w = (1.2016, |Im| 3.95e-4) sqrt(M/R^3). The star goes through S1 (TableEOS, ln p integrator, table writer) and the mode through N3 unchanged
(StarTable, Laurent tables, centre conditions, X(R) = 0, Zerilli extraction, Muller on the ingoing amplitude). Criteria as N2's: 5e-5 in Re w, 2 % in Im w.
"""


def test_lmi_polytrope_f_mode_l2(tmp_path):
    import numpy as np
    from scipy.optimize import brentq

    from common.star_table import StarTable
    from N3_modes_fullgr_axion import modes as MD
    from N3_modes_fullgr_axion.systems import compile_flat, load_ext
    from N3_modes_fullgr_axion.tables import LaurentTables
    from S1_star_background import star as S
    from S1_star_background.eos_table import polytrope_energy
    from S1_star_background.export import write_eos, write_star
    from S1_star_background.star_logp import StarLogP
    from tests.conftest import ROOT

    eos = polytrope_energy(1.3346e5, S.KGEO)
    p0 = brentq(lambda q: StarLogP(None, p0=q, eos=eos).M_stop / S.MSUN - 1.4, 30, 100, xtol=1e-10, rtol=1e-12)
    write_eos(tmp_path, 'test', eos)
    write_star(tmp_path, StarLogP(None, p0=p0, eos=eos), 'star_lmi', 'test')
    st = StarTable(tmp_path / f'eos_{eos.name}.csv', tmp_path / 'star_lmi.csv')
    assert abs(st.R - 14.45) < 0.005

    ext, _ = load_ext(ROOT / 'D2_derive_nonradial' / 'outputs')
    tabs = LaurentTables(st, *compile_flat(ext))
    unit = np.sqrt(st.M / st.R**3)
    w = MD.omega_of(MD.find_mode(st, tabs, MD.kHz(1.2016 * unit), dyn=False)) / unit
    assert abs(w.real - 1.2016) <= 5e-5, w
    assert w.imag < 0 and abs(-w.imag / 3.95e-4 - 1) < 0.02, w
