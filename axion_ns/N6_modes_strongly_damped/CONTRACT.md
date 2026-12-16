# N6_modes_strongly_damped

**Stage: initial** (2026-12-15). Exploratory polar quadrupole resonances.
Use [Stage 3](#stage-3--coupled-exterior) for the coupled search on the
complex contour. The earlier finite-radius searches below are retained
for diagnosing truncation errors. See the [illustrated summary](strategy.html).

## Finite-radius controls

Run from axion_ns, choosing a separate scratch directory for the S1 star.

```bash
python -m S1_star_background.benchmark_aks /tmp/aks
python -m N6_modes_strongly_damped.run --aks /tmp/aks 0.471-0.056j
python -m N6_modes_strongly_damped.run 10.4-6.3j 17-8j
python -m N6_modes_strongly_damped.run --axion 10.2-3.8j
```

Reads S1 star and EOS tables with metadata (default analytic BSk26 without
axions, --axion selects star_nua4), D2 fullgr_extended and N3's read-only
compiled/extended.json verified against its reduction and equation hashes.
No cache generation. Output is diagnostic stdout only. Seeds use complex
kHz, except --aks uses M omega (Andersson et al., gr-qc/9503014, Table 1,
model 4, sign converted to exp(-i omega t)). The axion seed comes from
Paper II Table III in R. No mode labels are inferred from seeds.

Local copies of N3 background, Laurent tables and SciPy regular basis.
Match X(R)=0 and the Wronskians against vacuum outgoing solutions of
Zerilli and, for the condensate, massive KG above threshold. Continue
both from infinity along r = rm + s exp(i angle) with positive real k
and Im(k exp(i angle)) > 0. --angle in degrees, --length in exponential
decay lengths. The finite endpoint and omitted condensate beyond
rm = R + --fraction times (rend - R) are approximations.

Müller returns candidates only. Use --evaluate to check a fixed frequency
under contour and radius changes. Singular values refer to unit-norm
rows. For each channel impose the other rows, then report the absolute
Wronskian divided by the summed magnitudes of its terms and separately
the residual with unit row and unit seed vector. A small wave residual
alone can be caused by outgoing growth. The vacuum cut in run.py gives radius-dependent
frequencies for the condensate (LAB_NOTEBOOK §15.3). The ordinary-star benchmark does not
validate the coupled matching prescription.

## Phase-amplitude option

```bash
python -m N6_modes_strongly_damped.run --phase --length 240 --axion 10.2-3.8j 22.42-5.74j
python -m N6_modes_strongly_damped.run --phase --length 240 --axion --offset 0.5 10.87934-3.92066j 22.21280-4.50094j
```

With --phase each channel uses Paper II A5–A11 on its own ray
exp(-i arg k), k = omega for Zerilli. Length now counts radians
(default 40, use 240 for the 4 kHz experiment). For f = 1 - 2M/r
and u = Z or r delta_theta, Psi = sqrt(f) u satisfies Psi'' + U Psi = 0
with U = (omega² - V + M²/r⁴)/f² + 2M/(r³ f), V the tortoise potential.
Convert L+ to the tortoise logarithmic derivative of u at the cut.
WKB start only, for damped open channels well away from threshold.
No near-threshold Whittaker initialization. The interior still uses
N6 Müller and outward seeds through the coupled real tail. Vacuum at
the cut uses enclosed mass. --offset sets ma(rm-R) for either method,
default 1 for --phase with condensate. --fraction overrides this default.
Both cuts leave a finite condensate. See LAB_NOTEBOOK §15.1.

## Interior profile diagnostics

Use `python -m N6_modes_strongly_damped.profiles /tmp/profiles.npz --pair OFFSET A B`
with one or more --pair groups (offset in Compton lengths, A and B complex
frequencies in kHz from --phase --length 240 --axion). Fixed 4 kHz star.
The optional scratch file contains r (km), offsets, nu and complex fields
indexed by offset, candidate, field and radius. Fields are ξ^r/R, δθ and
(r/R)^2 K with the angular harmonic suppressed and δθ(R)=1. Only use
for candidates with nonvanishing surface scalar. DOP853 dense output on
1501 uniform interior radii from 1 m to R. Impose X(R) and the outgoing
scalar row, then exchange scalar and GW rows for a conditioning check.
Overlaps are absolute normalized complex inner products with measure dr,
separately for each field. No energy interpretation or automatic labeling.

## Stage 1 diagnostics

`python -m N6_modes_strongly_damped.coupling` evaluates the arithmetic of
the existing hash-checked exterior cache using SymPy, expanding to first
order in (theta,theta') on Schwarzschild. Prints rows for sources in
the equations for Z and u=r^3 T, with the same suppressed constant R^-2
in both, acting on the other field and its tortoise derivative. The
vacuum and source identities are checked with a full four-column
differentiation and omission/sign controls. No symbolic files are written.

`python -m N6_modes_strongly_damped.scan anchors.npz A scratch.jsonl`
(and B with a distinct output) reads the three profile pairs at offsets
0.5, 1, 2 in this order, and fills in seven other cuts. Each new search
starts from the nearest available cut, choosing the inner on ties. The
phase calculation supplies the root for the direct check, except at 1
where that check already exists. The script prints failures and skips
unavailable results. No branch assignment is implicit. To check for
multiple roots at a given cut, rerun the individual search using the
seed from the other side. Scratch output only.

The condition number uses the three unit-normalized exterior columns
(H1,K,T,T'/ma) at the cut. This depends on the state scaling. The
singular values instead refer to the three unit-normalized constraint
rows. One small singular value is expected at a simple zero. Overlaps
use offset 1 as reference. Cancellation is ||a-b||/(||a||+||b||)
for the two terms in each Wronskian row before combining seeds.

## Stage 2 equilibrium

`python -m N6_modes_strongly_damped.check_tail` checks the exterior of
S1's 4 kHz BSk26 star without invoking the perturbation solver. Use
`Ray(st, angle, offset)` with angle in degrees and offset = ma(rc-R).
The ray parameter x = ma Re(r-R) runs from offset to 15. The initial
point uses real S1 data only. States are m [km], physical Phi (shift
included), theta, dtheta/dr [km^-1]. Analytic products in the stress
tensor use squares without conjugation. The square root for the axion
potential is taken on the branch reached from the real vacuum.

`jump, state = ray.split()` implements S1's nonlinear near field and
Schwarzschild Riccati prescription for the decaying scalar beyond x=5.
The metric still responds to the scalar. The jump is the magnitude
of the change in logarithmic slope divided by ma. At x=5 state(x)
uses the far derivative. Values at common complex radii reached by
two rays test the path dependence of this piecewise approximation.

### Fully nonlinear inward continuation

`python -m N6_modes_strongly_damped.check_inward` (about 17 s) checks
the real and rotated solutions and the dependence on the outer endpoint.
`scale, state = Ray(st, angle, offset).inward(end=15)` returns a complex
correction factor and an evaluator on offset <= x <= end. A vector x
gives four rows. The far endpoint must lie beyond the S1 background
match and within its tabulated range in projected real distance.

At the endpoint impose M_total, Phi = log(1-2 M_total/r)/2 and the
Schwarzschild decaying slope from the inward Riccati solve. A complex
secant solve adjusts the scalar amplitude relative to split() until
theta at the rotation point equals its value from S1. The full vacuum
Einstein–Klein–Gordon equations are used on the entire return path.
The derivative, enclosed mass and lapse at the rotation point provide
independent closure diagnostics. No S1 table or cache is modified.
The attachment is approximate because the finite outer endpoint omits
residual stress and S1 uses a linear scalar tail. Checks apply only to
the 4 kHz BSk26 star and the sampled rays. No outgoing perturbation
boundary condition is computed by these routines.

## Stage 3 — coupled exterior

Run from axion_ns. Generate the benchmark star as above before using --aks.

```bash
python -m N6_modes_strongly_damped.coupled --aks /tmp/aks 0.471-0.056j
python -m N6_modes_strongly_damped.coupled --ordinary 10.579-6.316j 19.362-7.973j
python -m N6_modes_strongly_damped.coupled 10.2-3.8j 22.42-5.74j
```

Default star is S1 star_nua4. The same D2 reduction, cache and units as
run.py apply. Only the open scalar channel is supported for this star.
The real basis propagates to the rotation point (default R). The
nonlinear equilibrium is fitted once per contour, independent of trial
frequency. --angle in degrees (default 40) must damp both outgoing
waves. --offset = ma(rc-R) defaults to zero. --end is ma Re(r_far-R)
(default 15). For ordinary stars the corresponding length unit is R.
At the endpoint the two decoupled Schwarzschild solutions use the
existing direct outgoing-wave integration, continued from farther out
on the same ray. Invert the vacuum Zerilli transformation there, with
u_a = r³T for the other wave. The full coupled equations hold from
that endpoint to rc. Each column has its free phase exp(i q (r-r_far))
removed from all entries, including the derivative state. This changes
only its normalization. --rescale multiplies the columns by 2i and
-1/2. Neither column is projected back onto vacuum inside the endpoint.

Müller uses the unscaled matching determinant. Diagnostic singular
values use unit rows then unit columns. Residuals divide each absolute
row mismatch by the sum of absolute contributions. cond uses the two
unit outgoing columns in LD variables at rc. H1 and Tprime compare
the two sides of each omitted matching row using the null vector of
the remaining four rows. They share the same exterior construction.
No mode labels, external validation of the coupled modes or absolute
uncertainties follow from these diagnostics. Output is stdout only.

### Exploratory family diagnostics (Stage 3)

Run from axion_ns with physical roots in complex kHz, e.g.
`python3 -m N6_modes_strongly_damped.classify 10.122457-3.847849j`.
The control follows a seed at cross couplings 0.5 and 0 on the fixed
4 kHz background. It scales both reduced scalar cross blocks and the
scalar contribution to central X. Inspect the two separate singular
spectra at zero. This artificial control depends on the variables.

`python3 -m N6_modes_strongly_damped.eigenfunctions /tmp/profiles.npz ROOT ...`
reconstructs physical interior solutions (or ordinary roots with
`--ordinary`). The scratch arrays contain r in km, nu in kHz, complex
fields, peak-relative disagreement and held-out matching residuals.
Fields follow the interior order with factor (r/R)², W converted to
ξʳ/R and the last entry (r/R)² times the reduced T derivative.
K is fixed to unity at its amplitude peak. Amplitude ratios measure
shapes and relative field sizes only. Family indices are provisional.

### Numerical error budget (LAB_NOTEBOOK §23)

```bash
python -m S1_star_background.run --nu-a 4,5,11,12,15 --rtol 1e-11 --out /tmp/fine11
python -m S1_star_background.run --fixed-mass 1.4 --nu-a 4,15 --rtol 1e-11 --out /tmp/fine11
python -m N6_modes_strongly_damped.budget --fine /tmp/fine11 --jobs 10     # 12 roots x 5 variants, about 6 min on 10 cores
```

- `budget.py` recomputes twelve representative roots with `closed.Channel`, one change at a time:
  - integration tolerances divided by 10 and by 100;
  - an S1 star with background rtol 1e-11;
  - far endpoint 15 → 12.
- The fixed-mass stars come from `S1_star_background/outputs_fixedmass/` (untracked; see the N5 contract).
- The S1 node grid in ln p is fixed, so the density of the Laurent tables is not varied.
- Writes `outputs_budget/budget.jsonl` and `budget.md`. Preliminary.
- `closed.vacuum_wave` takes an optional `rtol` (default 1e-11, unchanged).
