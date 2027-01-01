# Paired evidence across 20 splits

Exploratory reuse of C5-X panels A and B, each 96 cases. The same fits appear in both panels. Units are percent for paired changes and percentage points for interactions. Brackets show marginal crossed 95% intervals from 5,000 whole-split and whole-case draws.

## Stability and cost

Each role uses three starts and 483 charged proposals. Rejected proposals count in the budget and skip simulation. Outside counts below refer to selected roles with radius ≥ 1. CPU includes proposal scoring and main validation inside each start.

| Search | Training | Fits | Infeasible | Outside 0 ms | Outside 8 ms | Proposals | Rejected | Invalid | Train calls | Train stops | Validation calls | Validation stops | CPU s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Original | PIS | 120 | 0 | 0 | 52 | 57960 | 0 | 0 | 231840 | 2824 | 5760 | 66 | 2055.2 |
| Original | RLS | 120 | 0 | 0 | 27 | 57960 | 0 | 0 | 231840 | 487 | 5760 | 0 | 2119.6 |
| Screened | PIS | 120 | 0 | 0 | 0 | 57960 | 22554 | 0 | 141624 | 1097 | 5760 | 66 | 1290.4 |
| Screened | RLS | 120 | 0 | 0 | 0 | 57960 | 21759 | 0 | 144804 | 45 | 5760 | 0 | 1328.8 |

| Block | Phase | Wall s | Worker CPU s | Test calls | Test stops |
|---|---:|---:|---:|---:|---:|
| pilot | fit | 293.6 | 1055.1 | — | — |
| pilot | test | 255.4 | 960.7 | 82944 | 199 |
| extension | fit | 1512.4 | 5741.6 | — | — |
| extension | test | 1246.5 | 4674.0 | 470016 | 1488 |

Wall includes setup and verification for each run. Worker CPU includes solver cross-checks, excluding the coordinator, compilation, separate exact audit and downstream bootstrap. See run logs for timing.

## Training interaction

B = 100 × (1 − Je_new / Je_base). Positive means lower tracking error. The two R/P medians in each split use common four-cell completions. I_R subtracts the P-trained median from the R-trained median. Each split has equal weight. Worst-rank limits vary missing pairs within each policy independently and quantify sensitivity to stops.

| Search | ms | Panel | Joint | P fit R/P | R fit R/P | I_R | I_R rank bounds | I_L |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Original | 0 | A | 11403/11520 | 8.97 [7.63, 10.62] | 11.58 [9.61, 14.28] | 2.61 [1.76, 3.95] | 2.38 to 2.80 | 2.61 [1.76, 3.96] |
| Original | 0 | B | 11430/11520 | 9.03 [7.74, 10.32] | 11.75 [9.99, 13.44] | 2.71 [2.03, 3.49] | 2.60 to 2.80 | 2.72 [2.04, 3.50] |
| Original | 8 | A | 11327/11520 | 9.31 [7.90, 10.94] | 13.34 [11.19, 16.15] | 4.03 [2.75, 5.76] | 3.66 to 4.42 | 4.03 [2.75, 5.76] |
| Original | 8 | B | 11302/11520 | 8.33 [6.84, 9.95] | 12.67 [10.61, 14.66] | 4.34 [3.15, 5.62] | 4.01 to 4.64 | 4.35 [3.15, 5.64] |
| Screened | 0 | A | 11418/11520 | 9.52 [8.14, 11.31] | 11.57 [9.56, 14.04] | 2.05 [1.26, 3.02] | 1.86 to 2.19 | 2.05 [1.26, 3.02] |
| Screened | 0 | B | 11433/11520 | 9.55 [8.14, 10.75] | 11.59 [9.87, 13.32] | 2.04 [1.47, 2.81] | 1.94 to 2.13 | 2.04 [1.48, 2.81] |
| Screened | 8 | A | 11354/11520 | 10.73 [9.24, 12.66] | 13.77 [11.57, 16.40] | 3.04 [2.06, 4.14] | 2.73 to 3.33 | 3.04 [2.06, 4.15] |
| Screened | 8 | B | 11346/11520 | 10.17 [8.77, 11.59] | 13.17 [11.20, 15.22] | 3.01 [2.20, 3.92] | 2.74 to 3.24 | 3.00 [2.20, 3.93] |

| ms | Panel | Common eight | Screened − original I_R | Common six | Screened I_R − I_L |
|---|---:|---:|---:|---:|---:|
| 0 | A | 11390 | −0.55 [−1.21, −0.16] | 11418 | −0.00 [−0.01, 0.00] |
| 0 | B | 11401 | −0.67 [−1.11, −0.19] | 11433 | −0.00 [−0.01, 0.00] |
| 8 | A | 11292 | −0.99 [−2.30, −0.10] | 11354 | −0.01 [−0.03, 0.02] |
| 8 | B | 11258 | −1.32 [−2.50, −0.32] | 11346 | 0.00 [−0.02, 0.02] |

## Direct contrasts

Each line uses its own completed pairs. P or R before the slash comparison identifies the tuning policy. “Fit” compares R tuning to P tuning with the indicated test allocator fixed. Positive V or X means more activity. Stops give new-only, base-only and both. The V/X count requires both paired changes inside ±5% and never filters the tracking estimate.

| ms | Panel | Screened contrast | Joint | B | V | X | V/X within ±5% | Stops |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | A | P R/P | 11443/11520 | 9.54 [8.16, 11.34] | 0.01 [−0.11, 0.12] | −0.22 [−0.34, −0.11] | 11057 | 0 / 76 / 1 |
| 0 | A | R R/P | 11428/11520 | 11.58 [9.56, 14.08] | −0.17 [−0.33, −0.03] | −0.37 [−0.53, −0.22] | 10780 | 0 / 92 / 0 |
| 0 | A | P L/P | 11443/11520 | 9.54 [8.17, 11.35] | 0.02 [−0.10, 0.13] | −0.22 [−0.34, −0.11] | 11057 | 0 / 76 / 1 |
| 0 | A | R L/P | 11428/11520 | 11.59 [9.57, 14.09] | −0.16 [−0.32, −0.02] | −0.37 [−0.53, −0.22] | 10781 | 0 / 92 / 0 |
| 0 | A | P R/L | 11519/11520 | −0.01 [−0.01, −0.01] | −0.01 [−0.01, −0.01] | −0.00 [−0.00, −0.00] | 11519 | 0 / 0 / 1 |
| 0 | A | R R/L | 11520/11520 | −0.01 [−0.01, −0.01] | −0.01 [−0.01, −0.01] | −0.00 [−0.00, 0.00] | 11520 | 0 / 0 / 0 |
| 0 | A | Fit P | 11418/11520 | 0.78 [−0.99, 2.56] | 3.78 [1.81, 5.76] | 2.67 [1.86, 3.49] | 3480 | 25 / 10 / 67 |
| 0 | A | Fit L | 11519/11520 | 3.27 [1.43, 5.18] | 3.42 [1.48, 5.37] | 2.46 [1.71, 3.23] | 3653 | 0 / 1 / 0 |
| 0 | A | Fit R | 11519/11520 | 3.27 [1.43, 5.18] | 3.42 [1.48, 5.37] | 2.46 [1.71, 3.23] | 3655 | 0 / 1 / 0 |
| 0 | B | P R/P | 11471/11520 | 9.56 [8.16, 10.77] | 0.02 [−0.11, 0.13] | −0.17 [−0.28, −0.09] | 11142 | 0 / 49 / 0 |
| 0 | B | R R/P | 11450/11520 | 11.60 [9.88, 13.34] | −0.18 [−0.34, −0.03] | −0.29 [−0.43, −0.16] | 10897 | 0 / 70 / 0 |
| 0 | B | P L/P | 11471/11520 | 9.57 [8.17, 10.78] | 0.02 [−0.10, 0.14] | −0.17 [−0.28, −0.09] | 11139 | 0 / 49 / 0 |
| 0 | B | R L/P | 11450/11520 | 11.61 [9.89, 13.35] | −0.17 [−0.33, −0.02] | −0.28 [−0.43, −0.16] | 10896 | 0 / 70 / 0 |
| 0 | B | P R/L | 11520/11520 | −0.01 [−0.01, −0.01] | −0.01 [−0.01, −0.01] | −0.00 [−0.00, 0.00] | 11520 | 0 / 0 / 0 |
| 0 | B | R R/L | 11520/11520 | −0.01 [−0.01, −0.01] | −0.01 [−0.01, −0.01] | −0.00 [−0.00, 0.00] | 11520 | 0 / 0 / 0 |
| 0 | B | Fit P | 11433/11520 | 1.13 [−0.60, 2.93] | 3.80 [1.76, 5.86] | 2.66 [1.91, 3.46] | 3421 | 38 / 17 / 32 |
| 0 | B | Fit L | 11520/11520 | 3.64 [1.82, 5.49] | 3.53 [1.53, 5.53] | 2.50 [1.77, 3.23] | 3613 | 0 / 0 / 0 |
| 0 | B | Fit R | 11520/11520 | 3.63 [1.82, 5.48] | 3.53 [1.53, 5.54] | 2.50 [1.77, 3.23] | 3612 | 0 / 0 / 0 |
| 8 | A | P R/P | 11410/11520 | 10.79 [9.27, 12.72] | −1.06 [−1.52, −0.56] | −0.49 [−0.66, −0.32] | 7901 | 0 / 110 / 0 |
| 8 | A | R R/P | 11376/11520 | 13.79 [11.59, 16.44] | −1.75 [−2.24, −1.26] | −0.83 [−1.09, −0.61] | 7544 | 0 / 144 / 0 |
| 8 | A | P L/P | 11410/11520 | 10.80 [9.27, 12.73] | −1.04 [−1.50, −0.54] | −0.49 [−0.66, −0.32] | 7896 | 0 / 110 / 0 |
| 8 | A | R L/P | 11376/11520 | 13.81 [11.59, 16.47] | −1.74 [−2.22, −1.24] | −0.83 [−1.09, −0.61] | 7549 | 0 / 144 / 0 |
| 8 | A | P R/L | 11520/11520 | −0.01 [−0.01, −0.01] | −0.01 [−0.02, −0.01] | −0.00 [−0.00, −0.00] | 11508 | 0 / 0 / 0 |
| 8 | A | R R/L | 11520/11520 | −0.01 [−0.02, −0.01] | −0.01 [−0.02, −0.01] | −0.00 [−0.00, 0.00] | 11512 | 0 / 0 / 0 |
| 8 | A | Fit P | 11354/11520 | 0.05 [−1.42, 1.49] | 3.01 [−0.16, 6.08] | 3.37 [2.23, 4.54] | 2196 | 56 / 22 / 88 |
| 8 | A | Fit L | 11520/11520 | 3.30 [1.73, 4.86] | 2.33 [−0.83, 5.38] | 2.95 [1.90, 3.97] | 2351 | 0 / 0 / 0 |
| 8 | A | Fit R | 11520/11520 | 3.29 [1.72, 4.85] | 2.32 [−0.83, 5.39] | 2.95 [1.90, 3.98] | 2348 | 0 / 0 / 0 |
| 8 | B | P R/P | 11414/11520 | 10.21 [8.82, 11.64] | −0.73 [−1.26, −0.21] | −0.41 [−0.56, −0.28] | 8059 | 0 / 106 / 0 |
| 8 | B | R R/P | 11380/11520 | 13.20 [11.23, 15.27] | −1.49 [−2.03, −1.01] | −0.74 [−0.98, −0.53] | 7852 | 0 / 140 / 0 |
| 8 | B | P L/P | 11414/11520 | 10.22 [8.82, 11.66] | −0.71 [−1.24, −0.19] | −0.41 [−0.56, −0.28] | 8058 | 0 / 106 / 0 |
| 8 | B | R L/P | 11380/11520 | 13.21 [11.23, 15.29] | −1.46 [−2.02, −0.99] | −0.74 [−0.98, −0.53] | 7847 | 0 / 140 / 0 |
| 8 | B | P R/L | 11520/11520 | −0.01 [−0.01, −0.01] | −0.01 [−0.02, −0.01] | −0.00 [−0.00, −0.00] | 11509 | 0 / 0 / 0 |
| 8 | B | R R/L | 11520/11520 | −0.01 [−0.02, −0.01] | −0.01 [−0.02, −0.01] | −0.00 [−0.00, 0.00] | 11507 | 0 / 0 / 0 |
| 8 | B | Fit P | 11346/11520 | 0.46 [−0.94, 1.90] | 3.09 [−0.21, 6.36] | 3.43 [2.35, 4.58] | 2130 | 68 / 34 / 72 |
| 8 | B | Fit L | 11520/11520 | 3.79 [2.23, 5.36] | 2.19 [−1.12, 5.42] | 3.02 [2.02, 4.03] | 2240 | 0 / 0 / 0 |
| 8 | B | Fit R | 11520/11520 | 3.79 [2.22, 5.35] | 2.18 [−1.12, 5.42] | 3.02 [2.02, 4.03] | 2242 | 0 / 0 / 0 |

## Stops by arm

Each entry is the number of first stops among the indicated attempts. Columns name the test allocator. The complete tables also give axis changes, per-law exceptions and split estimates.

| Search | ms | Panel | Training | P | L | R |
|---|---:|---:|---:|---:|---:|---:|
| Original | 0 | A | P | 78 / 11520 | 0 / 11520 | 0 / 11520 |
| Original | 0 | A | R | 111 / 11520 | 0 / 11520 | 0 / 11520 |
| Original | 0 | B | P | 45 / 11520 | 0 / 11520 | 0 / 11520 |
| Original | 0 | B | R | 80 / 11520 | 0 / 11520 | 0 / 11520 |
| Original | 8 | A | P | 119 / 11520 | 3 / 11520 | 3 / 11520 |
| Original | 8 | A | R | 168 / 11520 | 0 / 11520 | 0 / 11520 |
| Original | 8 | B | P | 109 / 11520 | 0 / 11520 | 0 / 11520 |
| Original | 8 | B | R | 181 / 11520 | 0 / 11520 | 0 / 11520 |
| Screened | 0 | A | P | 77 / 11520 | 1 / 11520 | 1 / 11520 |
| Screened | 0 | A | R | 92 / 11520 | 0 / 11520 | 0 / 11520 |
| Screened | 0 | B | P | 49 / 11520 | 0 / 11520 | 0 / 11520 |
| Screened | 0 | B | R | 70 / 11520 | 0 / 11520 | 0 / 11520 |
| Screened | 8 | A | P | 110 / 11520 | 0 / 11520 | 0 / 11520 |
| Screened | 8 | A | R | 144 / 11520 | 0 / 11520 | 0 / 11520 |
| Screened | 8 | B | P | 106 / 11520 | 0 / 11520 | 0 / 11520 |
| Screened | 8 | B | R | 140 / 11520 | 0 / 11520 | 0 / 11520 |

The nominal screen covers only the interior fixed-reference derivative at the two sampled delays, with transverse ABS dynamics. It does not certify uncertain vehicles, maneuvers, a continuum of delays or hardware. Stop-free validation and nominal stability are distinct. Inconclusive differences do not establish equivalence.
