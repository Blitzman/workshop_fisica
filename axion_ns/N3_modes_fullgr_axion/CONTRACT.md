# N3_modes_fullgr_axion: modes with the axion and the dynamic metric (beyond Cowling)

**Stage: development** (new results beyond Cowling; matching-radius rule under review (MIGRATION.md item 15)). Set by José; see the root `AGENTS.md`, Module Stages.

## Run
```bash
python -m N3_modes_fullgr_axion.run                  # steps 10 and 25: 12 values of nu_a + convergence study (about 70 + 26 mode searches)
python -m N3_modes_fullgr_axion.run --quick          # only the 6 kHz star, about 1 minute
```
`--procs N` (default min(6, cores)): fork pool over stars (step 10) and tasks (step 25).
`--integrator numba` (optional, needs `numba`): the same DOP853 compiled with Numba (`fastdop.py`, `modes.use_integrator`) for the interior, tail, Zerilli and scalar-condition integrations; about 24x faster per root plus about 4 s of JIT compilation per run (before the fork). The roots agree with the SciPy default within the noise of the method: Re to 2e-9 relative, Im to 5e-6 Hz, except the unresolved no-axion p2 damping (lab notebook, section 8). The default stays `scipy`; the committed outputs are SciPy's.

**Compiled equations (cache).** The numerical systems compiled from the equation artifacts are cached in `compiled/extended.json` (tracked by git; `common/compiled.py`) and loaded in milliseconds. If an equation artifact or the reduction code changes, the run stops with a StaleCache error; `--recompile` rebuilds the cache (N2: about 1.5 min, N3: 16 s, N4: 22 s).

## Contract
Reads: D2 `fullgr_extended.eq.json`; S1 `eos_bsk26.csv`, `star_noaxion.csv`, `star_nua<nu>.csv`, `manifest.json`; R `paper2_tables.ref.json`; N1 `modes_cowling.csv` (optional).

| artifact | kind | content |
|---|---|---|
| `modes_axion.csv` + `.meta.json` | table | for every nu_a and mode (f, p1, p2): background-only and coupled Re, Im (kHz), and the no-axion references |
| `exterior_convergence.json` | data | step 25: branch tests, the 6 delicate modes under 4 variants, negative controls |
| `manifest.json` | checks | the checks of steps 10 and 25 |

## Method
The mode is a complex zero of the INGOING gravitational amplitude (Muller). The numerical matrices come from D2's extended system (symbolic compile, about 25 s) as
y' = A y with A = A_-1/w^2 + A_0 + w^2 A_1. The background supplies V, dV/dtheta and d²V/dtheta² to these matrices inside the star and in the exterior scalar tail.
The three real coefficient matrices (times r^2, smooth at the centre) are evaluated EXACTLY at the nodes of S1's table and spline-interpolated
(`tables.py`), so a right-hand-side call costs about 10 us instead of about 520 us. Phi'' is analytic (not a finite difference). The matching radius is `R + 0.7 (r_end - R)`.

**Density discontinuities (2026-12-14).** For a star on a piecewise EOS (`r_breaks_km` in its metadata) the interior has one coefficient table per phase
(regions `i0`, `i1`, ...; a break node is evaluated with the EOS of each side) and `basis` stops and restarts the integration at every break radius with
the same state. This is the junction condition for slow conversion: H1, K, W, X, delta theta and delta theta' are continuous, and the matrices hold eps, n,
c_s^2, Phi'' and dn/dr but no derivative of them. Each density jump adds a discontinuity g-mode below the f-mode; check the node count of f/p roots.
Benchmark: `tests/test_density_jump.py` (Miniutti et al. 2003, Table 1). Stars without breaks (BSk26) take the old path unchanged (N3 `--quick` byte-identical).
First use on the CompOSE stars (no axion and ν_a = 6 kHz; exploratory, not part of the run or of the contracted outputs): `explore_compose/` and lab notebook sections 11-12.

### Background-only control

With `dyn=False`, the axion condensate remains in the equilibrium profile and
in the fluid and metric coefficients. The calculation fixes both the scalar
perturbation and its radial derivative to zero and omits the perturbed
Klein–Gordon equation. The `bg_*` columns describe the resulting fluid–metric
control. On the axion background, the retained perturbations can still source
the omitted equation, so these roots cannot be used to assess stability of the
coupled system.

At 6 kHz the background-only p1 root gives Im ν ≈ +0.009308 Hz across changes
to integration tolerance, matching radius, wave-extraction distance, radial
table density, and integration start radius. Its Klein–Gordon residual is
nonzero, including outside the star. The coupled p1 root is damped, with
Im ν ≈ −1.054735 Hz. See the p1 diagnostics in the root lab notebook.

## Measured against the legacy (nu_a = 6 kHz, f-mode, same theta_c)
tables vs legacy exact path on the same star: 4.0e-9 (Re), 3.5e-8 (Im); against the legacy on the r-integrated star: 1.2e-8, 3.1e-6 (star definition: 9 m truncation, 10 m start);
f-mode root 4.3 s against 195 s (45x); convergence of the root: rtol 1e-10 -> 1e-12 moves Re 5.7e-10 and Im 4.9e-8; matching radius 50 -> 60 km moves 1.4e-8 and 3.4e-6.
The 12-star comparison is `tests/n3_gate.py` (see MIGRATION.md for the result).

Not in this module: the LMI polytrope end-to-end check (needs a polytrope EOS table in S1; N2 validates the same equations) and the comparison with N2's matrix
(`tests/compare_n3_n2_matrix.py`).
