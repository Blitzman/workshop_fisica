"""Junction conditions at a density discontinuity (slow conversion) against a published result (lab notebook, section 10).

Miniutti, Pons, Berti, Gualtieri & Ferrari (2003, MNRAS 338, 389), Table 1: Gamma = 2 polytrope with an energy-density jump at constant pressure (their eq. 10),
K (1 + d)^2 = 180 km^2, rho_d = 7e14 g cm^-3, d = 0.2, M = 1.4 M_sun: R = 11.83 km, l = 2 nu_f = 2.088, nu_p1 = 4.750 and the discontinuity g-mode nu_g = 0.987 kHz.
The star goes through S1 (piecewise TableEOS, ln p integration stopped and restarted at the break, break radius as a node of the table) and the modes through N3
(one coefficient table per phase, the interior integration restarted at r_t with the same state). Criterion: the published digits (5e-4 relative).
"""


def test_density_jump_modes_l2(tmp_path):
    from scipy.optimize import brentq

    from common.star_table import StarTable
    from N3_modes_fullgr_axion import modes as MD
    from N3_modes_fullgr_axion.systems import compile_flat, load_ext
    from N3_modes_fullgr_axion.tables import LaurentTables
    from S1_star_background import star as S
    from S1_star_background.eos_table import polytrope_jump
    from S1_star_background.export import write_eos, write_star
    from S1_star_background.star_logp import StarLogP
    from tests.conftest import ROOT

    eos = polytrope_jump(180, 7e14, 0.2)
    p0 = brentq(lambda q: StarLogP(None, p0=q, eos=eos).M_stop / S.MSUN - 1.4, 20, 2000, xtol=1e-10, rtol=1e-12)
    write_eos(tmp_path, 'test', eos)
    write_star(tmp_path, StarLogP(None, p0=p0, eos=eos), 'star_jump', 'test')
    st = StarTable(tmp_path / f'eos_{eos.name}.csv', tmp_path / 'star_jump.csv')
    assert abs(st.R - 11.83) < 0.005
    assert len(st.r_breaks) == 1 and 0.4 < st.r_breaks[0] / st.R < 0.8

    ext, _ = load_ext(ROOT / 'D2_derive_nonradial' / 'outputs')
    tabs = LaurentTables(st, *compile_flat(ext))
    assert tabs.regions == ['i0', 'i1']
    for paper in (2.088, 4.750, 0.987):                     # f, p1, discontinuity g-mode (kHz)
        nu = MD.find_mode(st, tabs, paper, dyn=False)
        assert abs(nu.real / paper - 1) <= 5e-4, (paper, nu)
        assert nu.imag < 0, (paper, nu)
