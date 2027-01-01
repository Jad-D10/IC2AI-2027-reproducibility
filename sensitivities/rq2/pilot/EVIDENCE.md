# Paired evidence across pilot splits 1–3

Exploratory reuse of C5-X panels A and B, each 96 cases. The same fits appear in both panels. Units are percent for paired changes and percentage points for interactions. Brackets show marginal crossed 95% intervals from 5,000 whole-split and whole-case draws.

## Stability and cost

Each role uses three starts and 483 charged proposals. Rejected proposals count in the budget and skip simulation. Outside counts below refer to selected roles with radius ≥ 1. CPU includes proposal scoring and main validation inside each start.

| Search | Training | Fits | Infeasible | Outside 0 ms | Outside 8 ms | Proposals | Rejected | Invalid | Train calls | Train stops | Validation calls | Validation stops | CPU s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Original | PIS | 18 | 0 | 0 | 8 | 8694 | 0 | 0 | 34776 | 238 | 864 | 9 | 321.0 |
| Original | RLS | 18 | 0 | 0 | 4 | 8694 | 0 | 0 | 34776 | 81 | 864 | 0 | 325.6 |
| Screened | PIS | 18 | 0 | 0 | 0 | 8694 | 3262 | 0 | 21728 | 16 | 864 | 11 | 199.8 |
| Screened | RLS | 18 | 0 | 0 | 0 | 8694 | 3067 | 0 | 22508 | 0 | 864 | 0 | 208.3 |

| Block | Phase | Wall s | Worker CPU s | Test calls | Test stops |
|---|---:|---:|---:|---:|---:|
| pilot | fit | 293.6 | 1055.1 | — | — |
| pilot | test | 255.4 | 960.7 | 82944 | 199 |

Wall includes setup and verification for each run. Worker CPU includes solver cross-checks, excluding the coordinator, compilation, separate exact audit and downstream bootstrap. See run logs for timing.

## Training interaction

B = 100 × (1 − Je_new / Je_base). Positive means lower tracking error. The two R/P medians in each split use common four-cell completions. I_R subtracts the P-trained median from the R-trained median. Each split has equal weight. Worst-rank limits vary missing pairs within each policy independently and quantify sensitivity to stops.

| Search | ms | Panel | Joint | P fit R/P | R fit R/P | I_R | I_R rank bounds | I_L |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Original | 0 | A | 1712/1728 | 9.48 [7.78, 11.31] | 11.68 [9.62, 14.84] | 2.20 [0.77, 4.44] | 2.01 to 2.36 | 2.20 [0.78, 4.45] |
| Original | 0 | B | 1714/1728 | 9.54 [7.84, 11.20] | 11.89 [10.12, 13.84] | 2.35 [1.19, 3.94] | 2.21 to 2.45 | 2.35 [1.19, 3.94] |
| Original | 8 | A | 1707/1728 | 10.03 [8.08, 12.22] | 13.32 [11.02, 16.78] | 3.30 [1.26, 6.03] | 2.94 to 3.61 | 3.30 [1.26, 6.05] |
| Original | 8 | B | 1707/1728 | 9.01 [7.32, 11.12] | 12.74 [10.28, 15.08] | 3.73 [1.94, 5.99] | 3.54 to 3.92 | 3.74 [1.94, 5.99] |
| Screened | 0 | A | 1715/1728 | 9.73 [8.15, 11.73] | 11.77 [9.59, 14.62] | 2.04 [0.89, 3.23] | 1.90 to 2.10 | 2.04 [0.89, 3.24] |
| Screened | 0 | B | 1714/1728 | 9.96 [8.13, 11.46] | 11.90 [9.82, 14.09] | 1.94 [1.09, 3.02] | 1.81 to 2.02 | 1.95 [1.09, 3.02] |
| Screened | 8 | A | 1710/1728 | 11.04 [9.31, 13.13] | 14.00 [11.32, 17.13] | 2.95 [1.62, 4.40] | 2.83 to 3.22 | 2.95 [1.62, 4.39] |
| Screened | 8 | B | 1705/1728 | 10.51 [8.57, 12.62] | 13.52 [11.12, 16.40] | 3.01 [1.77, 4.43] | 2.80 to 3.28 | 3.00 [1.77, 4.43] |

| ms | Panel | Common eight | Screened − original I_R | Common six | Screened I_R − I_L |
|---|---:|---:|---:|---:|---:|
| 0 | A | 1711 | −0.14 [−1.83, 0.79] | 1715 | −0.00 [−0.01, 0.01] |
| 0 | B | 1710 | −0.38 [−1.74, 0.71] | 1714 | −0.00 [−0.01, 0.01] |
| 8 | A | 1704 | −0.32 [−2.77, 1.31] | 1710 | 0.00 [−0.02, 0.12] |
| 8 | B | 1696 | −0.65 [−2.84, 1.32] | 1705 | 0.00 [−0.02, 0.01] |

## Direct contrasts

Each line uses its own completed pairs. P or R before the slash comparison identifies the tuning policy. “Fit” compares R tuning to P tuning with the indicated test allocator fixed. Positive V or X means more activity. Stops give new-only, base-only and both. The V/X count requires both paired changes inside ±5% and never filters the tracking estimate.

| ms | Panel | Screened contrast | Joint | B | V | X | V/X within ±5% | Stops |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | A | P R/P | 1720/1728 | 9.75 [8.16, 11.78] | 0.01 [−0.12, 0.12] | −0.22 [−0.33, −0.10] | 1665 | 0 / 8 / 0 |
| 0 | A | R R/P | 1715/1728 | 11.77 [9.59, 14.62] | −0.13 [−0.32, 0.03] | −0.35 [−0.53, −0.20] | 1621 | 0 / 13 / 0 |
| 0 | A | P L/P | 1720/1728 | 9.76 [8.16, 11.79] | 0.02 [−0.11, 0.13] | −0.22 [−0.33, −0.10] | 1665 | 0 / 8 / 0 |
| 0 | A | R L/P | 1715/1728 | 11.78 [9.59, 14.63] | −0.12 [−0.31, 0.04] | −0.35 [−0.53, −0.19] | 1621 | 0 / 13 / 0 |
| 0 | A | P R/L | 1728/1728 | −0.01 [−0.01, −0.01] | −0.01 [−0.01, −0.01] | −0.00 [−0.00, −0.00] | 1728 | 0 / 0 / 0 |
| 0 | A | R R/L | 1728/1728 | −0.01 [−0.02, −0.01] | −0.01 [−0.01, −0.01] | −0.00 [−0.00, 0.00] | 1728 | 0 / 0 / 0 |
| 0 | A | Fit P | 1715/1728 | 0.98 [−2.53, 4.22] | 4.13 [−1.70, 7.38] | 2.91 [2.29, 3.47] | 402 | 5 / 0 / 8 |
| 0 | A | Fit L | 1728/1728 | 4.13 [1.85, 6.21] | 3.83 [−2.03, 7.05] | 2.68 [2.18, 3.18] | 422 | 0 / 0 / 0 |
| 0 | A | Fit R | 1728/1728 | 4.13 [1.84, 6.22] | 3.83 [−2.04, 7.05] | 2.68 [2.18, 3.18] | 421 | 0 / 0 / 0 |
| 0 | B | P R/P | 1721/1728 | 9.97 [8.15, 11.51] | −0.01 [−0.13, 0.11] | −0.17 [−0.26, −0.09] | 1682 | 0 / 7 / 0 |
| 0 | B | R R/P | 1715/1728 | 11.90 [9.82, 14.11] | −0.17 [−0.36, 0.01] | −0.26 [−0.42, −0.12] | 1640 | 0 / 13 / 0 |
| 0 | B | P L/P | 1721/1728 | 9.98 [8.17, 11.52] | −0.00 [−0.13, 0.12] | −0.17 [−0.26, −0.09] | 1682 | 0 / 7 / 0 |
| 0 | B | R L/P | 1715/1728 | 11.91 [9.83, 14.12] | −0.15 [−0.35, 0.03] | −0.26 [−0.43, −0.12] | 1640 | 0 / 13 / 0 |
| 0 | B | P R/L | 1728/1728 | −0.01 [−0.01, −0.01] | −0.01 [−0.01, −0.01] | −0.00 [−0.00, 0.00] | 1728 | 0 / 0 / 0 |
| 0 | B | R R/L | 1728/1728 | −0.01 [−0.02, −0.01] | −0.01 [−0.01, −0.01] | −0.00 [−0.00, 0.00] | 1728 | 0 / 0 / 0 |
| 0 | B | Fit P | 1714/1728 | 1.48 [−1.76, 4.65] | 4.04 [−2.28, 7.58] | 2.92 [2.41, 3.44] | 387 | 7 / 1 / 6 |
| 0 | B | Fit L | 1728/1728 | 4.74 [2.92, 6.35] | 3.83 [−2.43, 7.45] | 2.75 [2.34, 3.17] | 422 | 0 / 0 / 0 |
| 0 | B | Fit R | 1728/1728 | 4.73 [2.92, 6.34] | 3.82 [−2.40, 7.44] | 2.75 [2.34, 3.17] | 422 | 0 / 0 / 0 |
| 8 | A | P R/P | 1718/1728 | 11.07 [9.34, 13.22] | −1.07 [−1.61, −0.54] | −0.48 [−0.62, −0.30] | 1292 | 0 / 10 / 0 |
| 8 | A | R R/P | 1711/1728 | 14.00 [11.34, 17.13] | −1.74 [−2.23, −1.18] | −0.79 [−1.12, −0.50] | 1197 | 0 / 17 / 0 |
| 8 | A | P L/P | 1718/1728 | 11.08 [9.37, 13.24] | −1.06 [−1.61, −0.52] | −0.48 [−0.62, −0.30] | 1289 | 0 / 10 / 0 |
| 8 | A | R L/P | 1711/1728 | 14.01 [11.34, 17.14] | −1.71 [−2.23, −1.16] | −0.79 [−1.12, −0.49] | 1198 | 0 / 17 / 0 |
| 8 | A | P R/L | 1728/1728 | −0.01 [−0.01, −0.01] | −0.01 [−0.02, −0.01] | −0.00 [−0.00, −0.00] | 1727 | 0 / 0 / 0 |
| 8 | A | R R/L | 1728/1728 | −0.01 [−0.02, −0.01] | −0.01 [−0.01, −0.01] | −0.00 [−0.00, 0.00] | 1725 | 0 / 0 / 0 |
| 8 | A | Fit P | 1710/1728 | 0.61 [−1.42, 2.83] | 2.88 [−8.41, 9.41] | 3.63 [2.75, 4.39] | 228 | 8 / 1 / 9 |
| 8 | A | Fit L | 1728/1728 | 4.34 [2.93, 6.01] | 1.99 [−9.48, 8.68] | 3.29 [2.66, 3.78] | 286 | 0 / 0 / 0 |
| 8 | A | Fit R | 1728/1728 | 4.33 [2.94, 6.01] | 1.97 [−9.52, 8.68] | 3.29 [2.66, 3.78] | 285 | 0 / 0 / 0 |
| 8 | B | P R/P | 1717/1728 | 10.54 [8.59, 12.71] | −0.75 [−1.30, −0.19] | −0.39 [−0.53, −0.26] | 1316 | 0 / 11 / 0 |
| 8 | B | R R/P | 1708/1728 | 13.52 [11.15, 16.41] | −1.48 [−2.03, −0.95] | −0.64 [−0.90, −0.43] | 1268 | 0 / 20 / 0 |
| 8 | B | P L/P | 1717/1728 | 10.56 [8.59, 12.72] | −0.74 [−1.29, −0.16] | −0.39 [−0.53, −0.26] | 1314 | 0 / 11 / 0 |
| 8 | B | R L/P | 1708/1728 | 13.54 [11.16, 16.44] | −1.45 [−2.02, −0.94] | −0.64 [−0.90, −0.43] | 1272 | 0 / 20 / 0 |
| 8 | B | P R/L | 1728/1728 | −0.01 [−0.01, −0.01] | −0.01 [−0.02, −0.01] | −0.00 [−0.00, −0.00] | 1728 | 0 / 0 / 0 |
| 8 | B | R R/L | 1728/1728 | −0.01 [−0.02, −0.01] | −0.01 [−0.02, −0.01] | −0.00 [−0.00, 0.00] | 1727 | 0 / 0 / 0 |
| 8 | B | Fit P | 1705/1728 | 1.06 [−0.94, 3.40] | 2.91 [−8.56, 9.86] | 3.65 [2.96, 4.27] | 230 | 12 / 3 / 8 |
| 8 | B | Fit L | 1728/1728 | 4.93 [3.62, 6.67] | 2.22 [−10.03, 9.72] | 3.29 [2.74, 3.78] | 264 | 0 / 0 / 0 |
| 8 | B | Fit R | 1728/1728 | 4.94 [3.61, 6.66] | 2.21 [−10.03, 9.70] | 3.28 [2.74, 3.78] | 263 | 0 / 0 / 0 |

## Stops by arm

Each entry is the number of first stops among the indicated attempts. Columns name the test allocator. The complete tables also give axis changes, per-law exceptions and split estimates.

| Search | ms | Panel | Training | P | L | R |
|---|---:|---:|---:|---:|---:|---:|
| Original | 0 | A | P | 7 / 1728 | 0 / 1728 | 0 / 1728 |
| Original | 0 | A | R | 15 / 1728 | 0 / 1728 | 0 / 1728 |
| Original | 0 | B | P | 5 / 1728 | 0 / 1728 | 0 / 1728 |
| Original | 0 | B | R | 13 / 1728 | 0 / 1728 | 0 / 1728 |
| Original | 8 | A | P | 9 / 1728 | 1 / 1728 | 1 / 1728 |
| Original | 8 | A | R | 21 / 1728 | 0 / 1728 | 0 / 1728 |
| Original | 8 | B | P | 7 / 1728 | 0 / 1728 | 0 / 1728 |
| Original | 8 | B | R | 21 / 1728 | 0 / 1728 | 0 / 1728 |
| Screened | 0 | A | P | 8 / 1728 | 0 / 1728 | 0 / 1728 |
| Screened | 0 | A | R | 13 / 1728 | 0 / 1728 | 0 / 1728 |
| Screened | 0 | B | P | 7 / 1728 | 0 / 1728 | 0 / 1728 |
| Screened | 0 | B | R | 13 / 1728 | 0 / 1728 | 0 / 1728 |
| Screened | 8 | A | P | 10 / 1728 | 0 / 1728 | 0 / 1728 |
| Screened | 8 | A | R | 17 / 1728 | 0 / 1728 | 0 / 1728 |
| Screened | 8 | B | P | 11 / 1728 | 0 / 1728 | 0 / 1728 |
| Screened | 8 | B | R | 20 / 1728 | 0 / 1728 | 0 / 1728 |

The nominal screen covers only the interior fixed-reference derivative at the two sampled delays, with transverse ABS dynamics. It does not certify uncertain vehicles, maneuvers, a continuum of delays or hardware. Stop-free validation and nominal stability are distinct. Inconclusive differences do not establish equivalence.
