# Feedback and Control Allocation for Hexacopter Tracking Under Rotor Limits

This research artifact accompanies the paper *Feedback and Control Allocation for Hexacopter Tracking Under Rotor Limits*. It contains simulation implementations, controller optimization protocols, archived numerical results, and verification scripts, organized by the model, controller comparisons, and control allocation.

## Start here

From the repository root, use Python 3 to verify the files and recompute selected numerical comparisons:

```sh
python check_integrity.py
python check_reported_values.py
python check_archived_comparisons.py
```

For the portable simulation and tuning entry points, see [model/README.md](model/README.md). The expanded [replay material](replay/README.md) supplies the raw archived comparison records, source and an archive-only analysis runner.

The lightweight checks use archived data without rerunning the optimization or simulation. The comparison script checks point estimates from split-level observations and case-level records; NumPy is optional for examining a representative binary archive block. Use the expanded replay runner for the full archived-data analysis. See [ARTIFACT-SCOPE.md](ARTIFACT-SCOPE.md) for precise scope and remaining limitations, [CHECKS.txt](CHECKS.txt) for the actual verification output, and [SHA256SUMS](SHA256SUMS) for file integrity.

| Manuscript item | Material |
| --- | --- |
| Model, feedback laws, allocator and optimization settings (Tables I–III) | `model/`: simulator sources, numerical centers, starting matrices, protocols and requirements |
| Nonlinear comparisons (Table IV) | `paper-results/nonlinear-contrasts.csv`, `nonlinear/historical-comparison/`, `nonlinear/dimension-matched/`, `nonlinear/three-way/` |
| Linear comparisons (Table V) | `linear/`: original restricted case records, separate structured H-infinity design and retrospective tests, direct refinement under fixed constraints, PID/LQI dimension-matched cases and frozen selection |
| Allocator comparison (Fig. 3 and Table VI) | `allocation/split-results/` has both panel and delay split records; `allocation/archived-tests/` includes selection/cost archive and one representative raw block; aggregated ledgers in `paper-results/` |
| Reported values | `paper-tables/` manuscript table entries and plot coordinates |
| Stability and applicability | `paper-results/stability-summary.csv`; limitations in manuscript |

## Expanded replay

The full paper-related source and case-level packages are available in [replay](replay/README.md). Restore and verify the bundled files, or run the archived-data analysis in a fresh workspace:

```sh
python replay/restore.py replay-workspace
python replay/run_archive_checks.py analysis-output --study allocation --study nonlinear
python replay/plot_allocation.py --output allocation.pdf
```

The expanded package is intended to support reproducibility of the reported numerical comparisons. It does not assert bitwise-identical fresh tuning across machines, and the historical unavailable optimizer logs and transient trajectory data remain unavailable. See [verification status](replay/VERIFICATION.md). The paper remains self-contained.
