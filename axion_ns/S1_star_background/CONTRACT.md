# S1_star_background: BSk26 star with axion condensate: profile tables

**Stage: development** (shooting changed on 2026-11-20 to the decaying-branch match; reproduces Paper I M and R). Set by José; see the root `AGENTS.md`, Module Stages.

## Run
```bash
python -m S1_star_background.run            # from axion_ns/ ; `--help` lists the options
```
Outputs go to `S1_star_background/outputs/` (override with `--out`). Upstream artifacts are read from the sibling `outputs/` folders
(override with the `--*-dir` options), so this module runs on its own as soon as those files exist.

## Contract
Reads: nothing (BSk26 analytic fits in `bsk26.py`).

| artifact | kind | content |
|---|---|---|
| `eos_bsk26.csv + .meta.json` | table | n [fm^-3], eps and p [MeV fm^-3] (monotone-in-p subset used by the solver) |
| `star_noaxion.csv, star_nua<nu>.csv + .meta.json` | table | dense STATE table: r, ln p, m, Phi, theta, theta' at about 7,200 nodes (6,198 inside: uniform in ln p + uniform in r + geometric near the centre; 1,000 in the fluid-free tail, where ln p = -inf); geometric units, km; metadata: M, R (at p = 1e-10 p_c), theta_c, delta_c, Phi_shift, r_end, r_match, shooting diagnostics, constants, integrator settings, interpolation error |
| `manifest.json `extra`` | data | `stars` (M, R, theta_c, delta_c, r_match, theta_match, decay_mismatch, trials, rows, error, seconds), `condensate_exists`, `nu_a_list` |

**Benchmark star (2026-12-15).** `--benchmark` (`benchmark.py`) writes only the polytrope of Lindblom, Mendell and Ipser (1997, Table I): p = kappa eps^2 with kappa = 1.3346e5 cgs, M = 1.4 Msun, giving R = 14.4488 km. Outputs are `eos_polytrope_kappa133460.csv` and `star_lmi.csv` (+ meta) and `benchmark_manifest.json`; no other S1 output is touched. It runs in a few seconds. N5 reads it.

**Other equations of state (2026-12-14).** `Star` and `StarLogP` take `eos=` (default: BSk26, `star._eos`); `eos_table.TableEOS(n, eps, p, name)` is an EOS given as a table, interchangeable with `bsk26.EOS` (same splines of ln eps and ln n against ln p). `export.write_eos(out, module, eos)` writes it as `eos_<name>.csv`, and a star built on it records `parameters.eos.table` in its metadata (BSk26 stars keep their metadata unchanged). A `TableEOS` may be split into phases (`piece`, `kinds`): one interpolant per phase, never across a transition, built by `common/eos_interp.py` in S1 and in the consumers alike; the table then carries a `piece` column and `parameters.pieces`. `compose.py` reads the CompOSE tables in `inputs/compose/` (BSk22, BSk24, BSk26, SLy4, DD2, APR; downloaded 2026-12-14) split at neutron drip and at the crust–core transition, PCHIP (monotone) in every phase; by default every EOS takes SLy4's outer crust below its own neutron drip (smooth A, Z), and stars on these tables use `compose.surface_p_frac` because SLy4's table starts at p = 2.1e-8 MeV fm^-3 (lab notebook, section 9). The run script still produces only the BSk26 stars.

**Breaks of a piecewise EOS (2026-12-14).** `StarLogP` stops and restarts the ln p integration at every break p_t of the EOS with the same state (slow conversion: r, m, Phi, theta, theta' continuous), the right-hand side of each segment seeing only its own phase; it records `r_breaks` and `s_breaks`. The dense table has a node at every break radius (ln p there is the break itself) and is interpolated by one spline per phase; the metadata carry `r_breaks_km` and `p_breaks_MeV_fm3`, and `dense.interpolation` says so. Stars without breaks (BSk26) are unchanged. N3 uses the breaks (junction conditions, lab notebook section 10); N4 refuses stars with breaks, and N1 does not use them, so stars on CompOSE EOSs are valid only for N3. `eos_table.polytrope_energy` is used only by `tests/test_lmi_polytrope.py`, `eos_table.polytrope_jump` (Miniutti et al. 2003, eq. 10) only by `tests/test_density_jump.py`.

**Fixed-mass stars (2026-12-15).** `--fixed-mass M` (`fixed_mass.py`, opt-in) writes only BSk26 stars of total gravitational mass M (M_total with the condensate, field energy of the tail included) without axion and for each `--nu-a`, p_c by Brent on the mass as `--benchmark`, into `outputs_fixedmass/` (tracked since 2026-12-16, 4 MB, because committed N5 and N6 results read it): `star_m14_noaxion`, `star_m14_nua<nu>` (+ meta), `eos_bsk26.csv`, `manifest.json` (a nu_a with no condensate at that mass is listed under `missing`). `--procs` sets the pool (71 s on 12 cores for M = 1.4). No other S1 output is touched. Used by `N3_modes_fullgr_axion/explore_fixedmass/` (lab notebook section 16), N5 (`f_m14_*`) and N6 `budget.py`.

**Stars at background rtol 1e-11 (2026-12-16).** `outputs_rtol11/` (tracked, 7 MB) holds the stars of N6's error budget (lab notebook §23), with the nominal file names: `star_noaxion`, `star_nua4,5,11,12,15` (p_c = 100) and `star_m14_noaxion`, `star_m14_nua4,15`. Written by `--nu-a 4,5,11,12,15 --rtol 1e-11 --out DIR` and then `--fixed-mass 1.4 --nu-a 4,15 --rtol 1e-11 --out DIR`; the second run overwrote `manifest.json`, which therefore lists only the fixed-mass stars.

**Index of stored stars (2026-12-16).**

| folder | stars | command | time | tracked | read by |
|---|---|---|---|---|---|
| `outputs/` | BSk26, p_c = 100: no axion and the 12 nu_a of Paper II; LMI benchmark | `python -m S1_star_background.run` | 24 s | yes | N1-N6, T |
| `outputs_intermediate/` | BSk26, p_c = 100, nine intermediate nu_a | ordinary run with `--nu-a ... --out` | about 20 s | yes | N6 sweep |
| `outputs_fixedmass/` | BSk26 at M_total = 1.4: no axion, nu_a = 4, 6, 10, 15 | `--fixed-mass 1.4 --nu-a 4,6,10,15` | 39 s | yes | N5 `f_m14_*`, N6 budget, explore_fixedmass |
| `outputs_rtol11/` | the error-budget stars at background rtol 1e-11 | see above | under 1 min | yes | N6 budget (`star11`) |
| `outputs_extra/` | N4's extra stars | `--extra` (`make S1-extra`) | about 2 min | no (18 MB) | N4 checks |
| (none) | CompOSE stars of explore_compose and explore_fixedmass | rebuilt by those scripts; p_c in `explore_fixedmass/compose_stars.json` | about 5 s each from the recorded p_c | catalogue only | N3 explorations |


**Intermediate nu_a stars (2026-12-16).** `outputs_intermediate/` (tracked, 8 MB) holds the same BSk26 sequence at nu_a = 4.25, 4.5, 4.75, 12.25, 12.5, 12.75, 13.5, 14, 14.5 kHz, written by the ordinary run with `--out`: `python -m S1_star_background.run --nu-a 4.25,4.5,4.75,12.25,12.5,12.75,13.5,14,14.5 --out S1_star_background/outputs_intermediate` (26 s). Not part of the contracted `outputs/`; read by `N6_modes_strongly_damped/sweep.py` (lab notebook section 18) to refine branch tracking. Regenerating reproduces the tables to relative 1e-14 (not byte for byte).

Every run also writes `outputs/manifest.json` (checks, runtime, environment, sha256 of each artifact and of each input).

Note on `condensate_exists` (2026-11-23): the name claims more than the code measures. `False` (e.g. at 2.5 kHz) means only that the shooting found no sign change for theta_c in [0.3, pi - 1e-300] (`ValueError` in `StarLogP._shoot`); it does not exclude a condensate with theta_c < 0.3, below the hand-set end of the search interval, which may occur just above the true threshold. The key is kept under its name so that readers of the manifest do not break; read it as "condensate with theta_c >= 0.3 found".

The star is integrated against ln p (start at r = 10 m from the centre series, stop at p = 1e-10 p_c; `star_logp.py`). With the condensate the scalar is carried in the interior as u = ln(pi - theta), so the shooting parameter u_c = ln(delta_c) stays resolvable when theta_c rounds to pi (about 20 kHz and above). The nonlinear vacuum tail (TOV + Klein-Gordon with backreaction) is integrated in r to the matching radius r_m = R + 5/m_a, where theta_c is fixed by requiring theta'/theta to equal the decaying-branch logarithmic derivative of the linear exterior equation on Schwarzschild (inward Riccati integration; Brent in u_c, xtol 1e-12). Beyond r_m the tail is continued on that branch (m and Phi from the full vacuum equations) to r_end = R + 15/m_a, so the whole tabulated tail is on the decaying solution and r_end no longer depends on the shooting tolerance. Metadata add `delta_c`, `r_match_km`, `theta_match`, `decay_mismatch` (residual theta' - S theta at r_m divided by m_a |theta|), `match_lambda` and `tail_lambda`.

Consumers interpolate the columns with cubic splines (not-a-knot), as TWO splines split at the node `R_stop` (`r_k_km` in the metadata; the tail has no ln p), and the interior is split again at every node of `r_breaks_km` when the EOS has breaks (see above). S1 measures exactly that interpolation against the exact state (`StarLogP.state_at_r`) at ~28,000 radii and fails its own check above 1e-5 (the achieved error is in the metadata; m, Phi and theta' are judged against max(|value|, 1% of the column maximum) because they vanish at the centre). Everything else is computed by the consumer from the state and `eos_bsk26.csv`. Options: `--shoot-tol` (Brent xtol in u_c), `--match` and `--tail` (in reduced Compton wavelengths 1/m_a), `--rtol`. The legacy outward-bisection solver in r (`star.Star`) is kept as the physics base class and as a reference.

Note for N3/N4: their matching radius `R + 0.7 (r_end - R)` follows `r_end`, which is now R + 15/m_a for every star (previously 12-14 /m_a, set by where the outward shooting turned). At a fixed matching radius the new and previous tables give the same modes to ~1e-7; see the lab notebook (2026-11-20) for the effect of the moved radius.

For N6 only, `python -m S1_star_background.benchmark_aks DIRECTORY`
writes star_aks.csv and eos_polytrope_kappa66743.csv with metadata to
a separate directory. Andersson et al. (1995), eq. 3 and model 4, use
energy density, K = 100 km² and central mass density 10¹⁶ g/cm³.
