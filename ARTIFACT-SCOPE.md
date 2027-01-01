# Scope and verification levels

The artifact distinguishes verification from archived numerical records and reproduction by running the original simulation and tuning pipeline. The checks described below use recorded evidence; they do not perform new optimization or reconstruct unavailable internal state trajectories.

## What can be verified locally

- `check_reported_values.py`: verifies several reported headline values, attempt counts, and margins directly against archived summary ledgers.
- `check_archived_comparisons.py`: independently reduces the matched ABS-M/S tracking point estimates from original split-specific records, and the allocator crossover points from split-level paired results (short/long and zero/8 ms). Checks complete 12-split restricted PID/LQI, separate frozen retrospective H vs CD/CF, new direct-PID assessment P0/P1, dimension-matched LQI and constrained H direct-refinement point estimates directly from archived test-case rows and fixed choices. It checks the original recorded hashes for B1/B2 and one full allocator raw block. The latter is only one block, not the entire allocator experiment. It independently verifies the scalar Je formula on completed records from the archived restricted PID/LQI tests and the representative allocation block when NumPy is available.
- All reported confidence intervals are preserved as archived, not regenerated. The script does not assert global optimality, equivalence, new independent generalization, or stability of the nonlinear system.

## Lightweight evidence boundaries

The table below describes the focused root-level verification. The expanded raw evidence and source bundles in [replay/README.md](replay/README.md) now address many of the omissions, including the full raw case archives. Original internal phase logs and transient trajectory histories remain unavailable; fresh optimization paths can differ by platform. See the expanded [verification report](replay/VERIFICATION.md) for the observed results.


| Study | Included | Not included / not asserted |
| --- | --- | --- |
| Original restricted linear D/F/CD/CF | Both original compressed case tables, frozen selection index and case roster, receipts, source and aggregate results | Exact historical optimizer trace or archived per-iteration solver state |
| Structured H design / retrospective evaluation | Eight weight centers and design code, all 36 frozen H/CD/CF gains, 6,912 evaluation attempts and aggregation | Full nested MIMO H-infinity synthesis |
| Dimension-matched PID and LQI | Test-case archives, selection records, costs and aggregate comparisons | Complete proposal-by-proposal tuning replay; prior-evidence exposure remains as reported |
| H constrained direct refinement | Case table, paired results, selected H acceptance evidence, synthesis-related code | A new fit or full nonlinear robustness certification |
| Nonlinear S/M/K | Original split-level paired comparisons/support, dimension-matched and three-way aggregate results and frozen records | All original case-level tar archives; complete historical internal adaptive-state logs. “R” and “Rc” in archived historical-fit labels denote the reconstructed K variants, not the allocator R. Do not combine populations. |
| Allocator RQ2 | Original per-split main and delay comparisons, stop counts, selection/cost records, one representative exact final block and its receipt | Remaining large original per-flight blocks and full case-level resampling. Split-level aggregation verifies point values, not a fresh simulator or bootstrap. |

The artifact contains source excerpts with legacy paths to historical study layouts. In particular original LQI/PID dimension-matched common modules and retrospective H-infinity analysis import other internal study modules and archived input files that are not all included in this focused tree. Treat those original scripts as archival implementation reference; use the expanded replay material for dependency closure and archived-data analysis; source identity checks and historical CPU-limited execution are distinct from numerical reanalysis. The supported standalone checks above do not import those legacy scripts.

The fundamental comparison and uncertainty assumptions are stated in the paper. The archived results and code supplement the methods and limitations reported there.
