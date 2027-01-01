# Feedback and Control Allocation for Hexacopter Tracking Under Rotor Limits

This artifact contains the common simulation model, controller tuning protocols, archived numerical evidence and statistical replay for the paper. Replaying archived gains and case records does not require any new controller fitting or flight simulation.

## Start here

Use Linux x86-64 with Python 3.12 and GCC. Install the [pinned Python packages](sensitivities/requirements.txt) in a separate environment. Once those packages are present, the checks run offline.

```sh
python -m pip install -r sensitivities/requirements.txt
python -B verify.py --quick
python -B verify.py
```

The quick check verifies released file hashes, source inventories and key numerical results. The default command also restores and checks all 2,225 bundled files, then recomputes the [two sensitivity analyses](sensitivities/README.md), including 5,000 paired crossed draws per panel. Allow several minutes, depending on hardware. Use `--study rq1` or `--study rq2` to check one study. To regenerate and compare the six sensitivity graphics in temporary storage, run `python -B verification/figures.py`. The RQ2 analysis uses GCC to compile the archived median calculation. Keep Python assertions enabled.

## Sensitivity results

* **[RQ1 · Tuning and validation objectives](sensitivities/rq1/README.md).** The original matched ABS-M/S reduction in tolerance-scaled error was about 5.6% on both panels. Aligning fitting and validation with that score yielded 2.18% and 2.48% reductions. Both aligned 95% intervals and the paired change intervals on 12 common splits include zero. [Full comparison](sensitivities/rq1/comparisons/ABS-M_ABS-S.md) · [Figure](sensitivities/rq1/objective.pdf)
* **[RQ2 · Nominal hover constraint](sensitivities/rq2/README.md).** All 240 screened fits passed both nominal delay checks. The tuning-by-allocator interaction remained positive, about 2 percentage points at 0 ms and 3 points at 8 ms. The local screen cannot certify nonlinear trajectories or hardware. [Full evidence](sensitivities/rq2/full/EVIDENCE.md) · [Figure](sensitivities/rq2/full/interaction.png)

Both studies used 20 splits and 483 proposals per fit. Each reused previously examined test panels, so these results are exploratory.

## Map of the evidence

| Manuscript item | Material |
| --- | --- |
| Model, feedback laws, allocator and optimization settings (Tables I–III) | `model/`: simulator sources, numerical centers, starting matrices, protocols and requirements |
| Nonlinear comparisons (Table IV) | `paper-results/nonlinear-contrasts.csv`, `nonlinear/historical-comparison/`, `nonlinear/dimension-matched/`, `nonlinear/three-way/` |
| Linear comparisons (Table V) | `linear/`: original restricted case records, separate structured H-infinity design and retrospective tests, direct refinement under fixed constraints, PID/LQI dimension-matched cases and frozen selection |
| Allocator comparison (Fig. 3 and Table VI) | `allocation/split-results/` has both panel and delay split records. `allocation/archived-tests/` includes selection/cost archive and one representative raw block. Aggregated ledgers in `paper-results/` |
| Reported values | `paper-tables/` manuscript table entries and plot coordinates |
| Stability and applicability | `paper-results/stability-summary.csv` and limitations in manuscript |
| RQ1 objective alignment | [Candidate pools, matched support, both tracking scores and contrasts](sensitivities/rq1/README.md) |
| RQ2 nominal hover constraint | [Pilot, full allocation replay, Schur checks and interactions](sensitivities/rq2/README.md) |

## Earlier analyses and scope

The original lightweight checks remain available individually.

```sh
python -B check_integrity.py
python -B check_reported_values.py
python -B check_archived_comparisons.py
```

Use a fresh output directory for the [earlier archive replay](replay/README.md). The full historical analysis can take considerably longer than the two additional studies.

```sh
python -B replay/run_archive_checks.py analysis-output
python -B replay/plot_allocation.py --output allocation.pdf
```

For the model, see [simulation and tuning](model/README.md). For the boundaries of the original checks, see [scope](ARTIFACT-SCOPE.md), [original lightweight results](CHECKS.txt) and [earlier verification](replay/VERIFICATION.md). The [updated verification record](verification/README.md) explains provenance, edited release copies and the prior manifest. [SHA256SUMS](SHA256SUMS) covers the current release.

The archived analyses cannot reconstruct missing historical optimizer histories, complete internal state traces or machine-specific timing. Scripts under the study research subdirectories preserve the original workflow for inspection and require the original build layout. Use the commands above for reproducible archived-data checks.
