# N3 on the CompOSE stars (exploration, 2026-12-14)

Exploratory scripts and their outputs for the lab notebook, sections 11 and 12. They are not part of N3's run or contract. Results are preliminary and not externally validated.

All runs are l = 2. The no-axion stars are 1.4 M_sun; the axion stars use ν_a = 6 kHz at the same central pressure. The EOSs come from `S1_star_background/compose.py` (SLy4 outer crust, PCHIP, breaks with junction conditions).

| script | what | output |
|---|---|---|
| `scan.py` | no axion: \|A_in\| scan on real ν in [1, 12] kHz, Muller from each minimum (Numba) | `scan_noaxion.jsonl` |
| `eigen.py` | no axion: nodes of W and radial weight in the crust for every root | `eigen_noaxion.txt`, `eigen_noaxion.json` |
| `axion.py` | ν_a = 6 kHz: f and p1, with δθ (dyn) and background only (bg) | `axion_raw.jsonl` |
| `p1bg.py` | background-only p1 reseeded at the coupled p1 (BSK22, BSK24, DD2) | `axion.jsonl` (final) |
| `eigen_axion.py` | ν_a = 6 kHz: nodes of W and δθ, crust weight and field kinetic-energy share of f and p1 (dyn and bg) | `eigen_axion.txt`, `eigen_axion.json` |
| `shooting_noise.py` | S1 shooting-residual noise against rtol and the EOS interpolation | lab notebook §12 |
| `rtol_modes.py` | effect of that noise on the SLy4 axion modes (rtol 1e-8 vs 1e-11) | lab notebook §12 |

Each script takes 15 s to 90 s on this machine.
