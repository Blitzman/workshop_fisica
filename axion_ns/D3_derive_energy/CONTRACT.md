# D3_derive_energy: second-order action and canonical energy (polar l = 2)

**Stage: initial** (new line of work, premise in `LAB_NOTEBOOK.md` §13; no published benchmark reproduced yet). Set by José; see the root `AGENTS.md`, Module Stages.

## Run
```bash
python -m D3_derive_energy.run            # from axion_ns/ ; `--help` lists the options (about 1 min)
```
Outputs go to `D3_derive_energy/outputs/` (override with `--out`). Upstream artifacts are read from the sibling `outputs/` folders
(override with the `--*-dir` options).

## Contract
Reads: D0 `background` and D2 `fullgr_linear`, only for the checks. The derivation reads nothing: it restates the action of D0
(`D0_derive_action/derive.py`, docstring), with the fluid in comoving coordinates (Brown, CQG 10, 1579, 1993).

| artifact | kind | content |
|---|---|---|
| `second_order_lagrangian.eq.json/.pdf` | derived | L2 of the action for polar l = 2 perturbations (Regge-Wheeler metric, fluid displacement, axion), integrated over angles, as background coefficients of the quadratic monomials in (X, X_t, X_r), by part: `grav` (Landau-Lifshitz Gamma-Gamma), `pole` (the boundary term of that form at theta = 0, pi), `field`, `fluid` (includes eps(n, a), hence the fluid-axion coupling) |
| `canonical_energy.eq.json/.pdf` | derived | energy density E = sum dL2/dX_t X_t - L2 and flux F = sum dL2/dX_r X_t (d_t E + d_r F = 0), same parts; each entry's note classifies its monomial by field families (metric, fluid, axion) |
| `symplectic_energy.eq.json/.pdf` | derived | surface term s = 1/2 sum X dL2/dX_r (keys `surface:part/m`): the symplectic energy E_s = E + d_r s and flux F_s = F - d_t s obey d_t E_s + d_r F_s = 0. Identically E_s = 1/2 sum (X_t dL2/dX_t - X d_t dL2/dX_t) - 1/2 sum X EL_X, so on solutions E_s is the symplectic form, without the total derivative -d_r s that the Noether density E contains (notebook §14). This is the energy N5 uses. |

Fields and normalization are written in each artifact's description: H0, Htr, H2, K, W, calV, T, functions of (t, r);
for e^{-i w t} modes Htr = -i w H1 and T = delta theta (D2 convention); harmonic (r/R)^2 P_2(cos theta).
For a complex mode the conserved real energy is E[Re X] + E[Im X].

The PDFs show a readable form of each coefficient (shorthand epsilon, p, epsilon + p, c_s^2, p', m*, m*', m*'';
`display.py`), each checked to equal the raw coefficient of the JSON (manifest check, with a control).

Checks (in the manifest): n = n0 on the background; Euler-Lagrange equations of L2 = one background factor times each D2
equation (KG, FLUID_r, FLUID_th, Ett, Err, Etr, Eang); the gravity part plus the polar term varies into the linearized
sqrt(-g) G^{mu nu} (and not without it); d_t E + d_r F + sum X_t EL_X = 0 identically; the identity for E + d_r s above, with two mutations of s rejected; the fluid kinetic energy equals
Thorne (1969, ApJ 158, 1) eq. (5).

Caveats: only the total energy is gauge invariant (the split by part is a reading in Regge-Wheeler gauge); a quasinormal
mode grows outside the star, so its energy is taken inside a sphere and its loss is the flux through it (notebook §13).
