# Fixed mass and f-mode universal relations (work plan step 5, 2026-12-15)

Exploratory, not part of N3's run or contract; N3's `outputs/` and `compiled/` are only read. Lab notebook section 16. Preliminary, not externally validated with the axion.

| script | what | output |
|---|---|---|
| (S1) `python -m S1_star_background.run --fixed-mass 1.4` | BSk26 stars of 1.4 M_sun without axion and for each nu_a (3-15 kHz; none at 2.8) | `S1_star_background/outputs_fixedmass/` (tracked, 71 s) |
| `fmode.py` | l = 2 f-mode (Numba): six CompOSE EOSs at 1.2-1.8 M_sun, and the S1 fixed-mass stars (dyn and bg) | `fmode.jsonl` (21 s, 12 cores) |
| `analysis.py` | AK98-form fits on the 24 no-axion stars, scatter, deviations of the axion stars | `relations.json`, `table.md`, `fmode_relations.png` |
| `joint.py` | joint frequency-damping test: held-out scatter, tau given nu, Mahalanobis, (M, R) inversion (notebook §21) | `joint.json`, `joint.md` (2 s) |
| `pilot.py` | condensed CompOSE stars (BSK26 tabulated, DD2, SLY4, APR) at M_total = 1.4 Msun, nu_a = 4, 6, 10 kHz; coupled f; `--analyse` against fits leaving the EOS out (notebook §24) | `pilot.jsonl`, `pilot.md` (about 3 min on 12 cores) |
| `catalogue.py` | central pressures of every CompOSE star of this folder, so `fmode.py` and `pilot.py` rebuild each star in one shot instead of searching on the mass (`--search` forces the search) | `compose_stars.json` (under 1 s) |
| `overlap.py` | support of each held-out fit in (M, R); real, frequency-inferred and inverted radii flagged separately; matched difference against the ordinary star of the same EOS and mass; z with assumed sigma_nu = 1 %, sigma_tau = 10 %, sigma_M = 5 % and a Monte Carlo check (notebook §26, §26b) | `overlap.json`, `overlap.md` (1 s) |
