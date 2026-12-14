"""N3: fast tests of the table-based background pieces (no symbolic compile), on S1's 6 kHz star read through the shared reader."""


def test_analytic_phi_second_derivative_matches_a_finite_difference(table_6):
    from N3_modes_fullgr_axion.background import background_arrays
    tab, _ = table_6
    h = 1e-4
    dphi = lambda x: tab.rhs(x, list(tab.y_at(x)))[2]
    for r in (0.3, 2.0, 5.0, 9.0, 11.0, 11.3):
        m, p, Phi, t, tp = tab.y_at(r)
        an = background_arrays(tab, r, m, p, Phi, t, tp)[2][0]
        fd = (dphi(r + h) - dphi(r - h)) / (2 * h)
        assert abs(an / fd - 1) < 2e-5, (r, an, fd)


def test_background_is_consistent_with_the_star_reader(table_6):
    from N3_modes_fullgr_axion.background import background_arrays
    tab, _ = table_6
    for r in (0.5, 4.0, 8.0, 11.0):
        m, p, Phi, t, tp = tab.y_at(r)
        b = background_arrays(tab, r, m, p, Phi, t, tp)
        dm, dp, dPhi, dt, dtp = tab.rhs(r, [m, p, Phi, t, tp])
        assert abs(b[1][0] / dPhi - 1) < 1e-12 and abs(b[8][0] / tp - 1) < 1e-12
        bg = tab.bg(r)                                   # (e, p, n, cs2, q1, q2, dPhi, dlam, Phi + shift, lam, t, tp)
        assert abs(b[4][0] / bg[7] - 1) < 1e-10 and abs(b[3][0] / bg[9] - 1) < 1e-10


def test_potential_derivative_reaches_both_compiled_matrices(table_6):
    import numpy as np

    from N3_modes_fullgr_axion.background import bgvals
    from N3_modes_fullgr_axion.systems import BG, V1, compile_flat, load_ext
    from tests.conftest import ROOT

    st, _ = table_6
    ext, _ = load_ext(ROOT / 'D2_derive_nonradial' / 'outputs')
    flat_i, flat_e = compile_flat(ext)
    slot = BG.index(V1)
    h = 1e-5
    for r, flat in ((0.99 * st.R, flat_i), (1.01 * st.R, flat_e)):
        args = list(bgvals(st, r))
        theta = st.y_at(r)[3]
        expected = st.E0 * (st.g(theta - h) - st.g(theta + h)) / (2 * h)
        np.testing.assert_allclose(args[slot], expected, rtol=1e-7)
        assert args[slot] > 0
        matrix = flat(r, 0.055 - 0.001j, 2, *args)
        args[slot] = 0.0
        omitted = flat(r, 0.055 - 0.001j, 2, *args)
        n = 6 if r < st.R else 4
        assert abs(matrix[-n] - omitted[-n]) > 1e-9  # KG coefficient of H1


def test_coefficient_tables_and_boundary_conditions_use_the_same_multipole(table_6):
    import numpy as np
    import pytest

    from N3_modes_fullgr_axion.background import bgvals
    from N3_modes_fullgr_axion.modes import basis
    from N3_modes_fullgr_axion.systems import compile_flat, load_ext
    from N3_modes_fullgr_axion.tables import LaurentTables
    from tests.conftest import ROOT

    st, _ = table_6
    ext, _ = load_ext(ROOT / 'D2_derive_nonradial' / 'outputs')
    flat_i, flat_e = compile_flat(ext)
    omega = 0.055 - 0.001j
    tabs = LaurentTables(st, flat_i, flat_e, ell=3)
    ri, ro = tabs.ri[len(tabs.ri) // 2], tabs.ro[len(tabs.ro) // 2]
    matrix_i = np.column_stack([tabs.rhs_int(omega)(ri, y) for y in np.eye(6)])
    for r, flat, matrix in [(ri, flat_i, matrix_i), (ro, flat_e, tabs.mat_ext(ro, omega))]:
        expected = np.array(flat(r, omega, 3, *bgvals(st, r))).reshape(matrix.shape)
        np.testing.assert_allclose(matrix, expected, rtol=1e-10, atol=1e-12)
    with pytest.raises(ValueError, match='does not match coefficient tables'):
        basis(st, tabs, omega, ll=2)


def test_numba_dop853_reproduces_solve_ivp(table_6):
    """The optional compiled DOP853 (fastdop) against solve_ivp on the same right-hand sides: tail, Zerilli and exterior scalar condition."""
    import numpy as np
    import pytest
    pytest.importorskip('numba')
    from scipy.integrate import solve_ivp

    from N3_modes_fullgr_axion import fastdop as FD
    from N3_modes_fullgr_axion import modes as MD
    from N3_modes_fullgr_axion.systems import compile_flat, load_ext
    from N3_modes_fullgr_axion.tables import LaurentTables
    from tests.conftest import ROOT

    st, _ = table_6
    ext, _ = load_ext(ROOT / 'D2_derive_nonradial' / 'outputs')
    tabs = LaurentTables(st, *compile_flat(ext))
    omega, rm = MD.omega_of(2.0749 - 0.0011j), MD.matching_radius(st)
    y0 = np.array([1.0, 0.3 - 0.2j, 1e-3, -2e-4j])
    ref = solve_ivp(tabs.rhs_ext(omega), (st.R, rm), y0, method='DOP853', rtol=1e-10, atol=1e-40)
    y, nfev, steps = FD.run(FD.rhs_table, FD.table_params(tabs, 'o', 4, None, omega), st.R, rm, y0, 1e-10, 1e-40)
    assert np.max(np.abs(y - ref.y[:, -1])) < 1e-9 * np.max(np.abs(ref.y[:, -1])) and abs(steps - (len(ref.t) - 1)) <= 2
    MD.use_integrator('numba')
    try:
        ye = ref.y[:, -1]
        fast = MD.zerilli_amplitudes(st, tabs, omega, 2, ye, rm), MD.exterior_L(st, 2, omega, r_stop=rm)
    finally:
        MD.use_integrator('scipy')
    slow = MD.zerilli_amplitudes(st, tabs, omega, 2, ye, rm), MD.exterior_L(st, 2, omega, r_stop=rm)
    np.testing.assert_allclose(fast[0], slow[0], rtol=1e-9)
    assert abs(fast[1] / slow[1] - 1) < 1e-9
