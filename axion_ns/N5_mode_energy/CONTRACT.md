# N5_mode_energy: energy of a mode and its energy balance (polar l = 2)

**Stage: initial** (new line of work, premise in `LAB_NOTEBOOK.md` §13–14). Set by José; see the root `AGENTS.md`, Module Stages.

## Run
```bash
python -m S1_star_background.run --benchmark   # once: the LMI (1997) polytrope star (S1 outputs star_lmi, eos_polytrope_kappa133460)
python -m N5_mode_energy.run                   # from axion_ns/ (about 80 s, of which 75 s is symbolic preparation)
```
Outputs go to `N5_mode_energy/outputs/` (override with `--out`). Upstream artifacts are read from the sibling `outputs/` folders
(override with the `--*-dir` options).

## Contract
Reads:
- D0 `background`: the background equations. They give the higher background derivatives (third derivative of Phi0, second of lambda0, n0 and theta0) numerically.
- D2 `fullgr_extended`: the mode system, H0 and V algebraic.
- D3 `canonical_energy` and `symplectic_energy`.
- S1 `eos_polytrope_kappa133460.csv` and `star_lmi.csv`.
- R `literature_modes.ref.json` (LMI97).

| artifact | content |
|---|---|
| `lmi_balance.json` | the l = 2 f-mode of the LMI star; tau_bal = 2 E(<R)/(F(R) - F(r0)) for the symplectic and the Noether energy against 1/\|Im w\| and LMI's published value; the symplectic energy split by part and by field family; fluid kinetic fraction; where the local symplectic density is negative; checks |
| `lmi_profile.csv` | r, E_s(<r), F_s(r) - F_s(r0), 2 E_s(<r) \|Im w\|/(F_s(r) - F_s(r0)), the Noether E(<r) and its ratio |

**Method.**
- Eigenfunctions come from N3's solver, copied into `modes.py`, `tables.py`, `systems.py` and `background.py` (modules never import each other). N3 is untouched; the copy has no Numba path.
- Field map to D3: Htr = -i w H1, H2 = H0, calV = V, T = delta theta.
- H0 and V come from D2's algebraic relations. Their r-derivatives are symbolic, with y' from the mode system; nothing is differentiated numerically.
- The energy also needs d c_s^2/dp (D3 contains n0''). For the polytrope it is exactly 1/eps. For tabulated EOS it is not provided yet.
- Quadratic forms of the complex mode are evaluated as sum c Re(conj(x) y): the form on Re X plus the form on Im X.
- Quadratic quantities grow as e^{2 Im(w) t}, so 2 Im(w) E(<r) + F(r) - F(r0) = 0. The symplectic pair is E_s(<r) = E(<r) + s(r) - s(r0) and F_s = F - 2 Im(w) s.

**Checks (in the manifest).**
- The mode matches LMI Table I.
- The table follows the polytrope relation.
- Symplectic balance at R: tau equals 1/|Im w| to within 1e-3.
- tau against LMI's published value, within 2 %.
- Symplectic balance for r >= 0.2 R, within 1e-3.
- E_s(<R) > 0.
- Noether balance, within 1e-3.

Caveats:
- The Noether energy E(<R) is negative (about -20 E_s) because of the surface term -d_r s. It obeys the balance but is not the mode's energy (notebook §14).
- The local symplectic density is not required to be positive. On the LMI f-mode it is negative in the outer 0.6 % of the radius.
- The split by part and family is a reading in Regge-Wheeler gauge; only the total is gauge invariant.

## Flux split of S1 stars (step 4, 2026-12-16; stage initial)
```bash
python -m N5_mode_energy.flux --star S1_star_background/outputs/star_nua5.csv --guess 11.0954-0.0127j --label p2_nua5   # ~77 s
```
- Any S1 star (BSk26 table, with or without the condensate).
- d c_s0^2/dp comes from the table's own ln eps(ln p) spline, the one that gives c_s0^2 to the mode equations.
- The mode is continued outside R through the condensate tail to r_m. For an ordinary star it stops at r_end = R + 5 km, where the exterior table ends.
- Outside R the fluid terms are dropped: their fields vanish and their coefficients divide by the density. E_s is kept continuous at R, since F_s is.
- Writes `outputs_flux/<label>.json`. Contents:
  - the balance ratio at R and at r_m, with the largest deviations inside and outside;
  - the steps of E_s and F_s at R;
  - the family split of F_s (metric, axion, cross) at radii in the tail;
  - `normalisation`: W(R), the surface radial displacement ξ^r(R) = e^{−λ(R)} W(R)/R, E_s(<R⁻), F_s(r_m), and E_s and F_s divided by |ξ^r(R)|², to compare stars at a common normalisation.
- Fixed-mass f-mode files (`f_m14_*`) read the stars of `S1_star_background/outputs_fixedmass/` (tracked since 2026-12-16). They were made with `python -m S1_star_background.run --fixed-mass 1.4 --nu-a 4,6,10,15 --out S1_star_background/outputs_fixedmass` (about 40 s).
- **Energy and flux (José, 2026-12-16, lab notebook §28):** `flux.py` uses the direct symplectic density e_s = ½Σ(X_t π − X ∂_tπ) and flux f_s = ½Σ(X_t Π^r − X ∂_tΠ^r), built from D3's `second_order_lagrangian` (`energy.direct_terms`), with no surface term.
  - E_s(<r) = ∫ e_s dr is continuous at R; f_s is continuous at R to ≤ 4e-5.
  - The earlier Noether + surface-term route is kept in the JSON as `balance_noether_route`. Its integrated Noether density cancels against s(r) and loses up to 1.8e-3 to quadrature at the crust–core transition.
  - Family splits of E_s and F_s are those of the direct densities. Only the totals and the split beyond the condensate are meaningful.
- **Acceptance for `flux.py`** (José, 2026-12-16, back from 2e-3 after §28): balance within 1e-3 inside the star (r ≥ 0.2R) and through the exterior.
  - With the direct density the ordinary modes close to ≤ 3e-5 and the condensed f-modes to ≤ 6e-6.
  - The condensed p-modes are at 4e-4–9e-4, with the peak near 0.94 R; the cause is still open.
  - The LMI checks of `run.py` keep 1e-3 with the Noether route (unchanged).
- Results in lab notebook §19 and §22. Preliminary; the split with the axion is not externally validated.

## Profiles and structure diagnostics (lab notebook §27, 2026-12-16; stage initial)
```bash
python -m N5_mode_energy.flux --star ... --guess ... --label ... --out N5_mode_energy/outputs_structure --profile   # ~80 s per mode
python -m N5_mode_energy.structure                                                                               # < 1 s
```
- `--profile` adds `profiles/<label>.npz` and a `structure` block to the JSON; the numerics are unchanged.
  - The npz holds the balance ratio, E_s(<r) and F_s(r) at ξ^r(R) = 1, the displacements ξ_r, ξ_h, ε, p, and the symplectic energy by field family.
  - The `structure` block holds the Newtonian-form inertia I_N and quadrupole overlap Q_N, the factors c_E = E_s/(ω² I_N/2) and c_L = L/(ω⁶|Q_N|²), and the family fractions of E_s(<R).
  - These are diagnostics in Regge–Wheeler gauge; use them only as ratios between stars.
- `outputs_structure/` holds the ten cases of `outputs_flux/` rerun with `--profile`, seeded from their stored frequencies (the roots agree to about 1e-8), and `structure.md`.
  - Since §28 the JSONs of `outputs_flux/` are these same runs without the `structure` block.
  - `symplectic_direct.py` (§28) is the standalone comparison of the two routes, with `--symbolic` for the invariance under total derivatives; its outputs are `direct_*.json`.
- `structure.py` writes `structure.md`:
  - where the balance residual sits;
  - the exact split of d ln τ of the fixed-mass f-mode into inertia, overlap, frequency, c_E, c_L, exterior energy and balance factors.

## eta = 0 control from the action (lab notebook §28, D2; stage initial)
```bash
python -m N5_mode_energy.eta_control      # about 1 min
```
- `eta_control.py` defines the variational control L2(η): η multiplies the 14 monomials of L2 that mix the axion with the metric or the fluid.
- It compares the pure Klein–Gordon operator of the axion-only monomials with the scalar block of the reduced matrix that N6's `classify.scaled` keeps at η = 0.
- Writes `outputs_structure/eta_control.json`. The two agree to about 6e-3 of the operator inside the star.

## C: ordinary APR at the radius of the condensed star (lab notebook §29; stage initial)
- The star `outputs_structure/stars/` is not tracked. It is rebuilt in seconds from `N3.../explore_fixedmass/compose_stars.json` (key `APR|0|1.4`); the commands are in notebook §29.
- `flux.py --profile` runs on it unchanged; the direct density needs no junction terms at the EOS breaks.
- `structure.md` table C gives the pairs at 1.4 Msun.
