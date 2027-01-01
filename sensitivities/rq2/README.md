# RQ2 sensitivity to a nominal hover stability constraint

**The allocator benefit persisted after screening.** With the same 483 proposal slots per fit, switching from clipping (P) to regularized least squares (R) reduced tracking error after either training policy. Training with R increased this switching benefit by about 2 percentage points at zero added delay and 3 points at 8 ms. The increase was smaller than in the original search. Both panels had been examined before this study, so these comparisons are exploratory.

[Full results](full/EVIDENCE.md) · [Pilot results](pilot/EVIDENCE.md) · [Registered design](DESIGN.md) · [Historical source](research/README.md)

## Run the offline replay

Keep this directory in the release tree. From here, run

```sh
python -B replay.py
```

The reference environment used Linux x86-64, CPython 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and GCC 14.2.0. Keep assertions enabled. Allow several minutes. GCC builds [the median kernel](rank.c) in a temporary directory. By default the summary uses four workers. Use `--workers 1` for serial summary calculation. Exact proposal and gain digests can depend on the installed numerical libraries. A mismatch stops the command.

The runner reads the [bundled allocation records](../../replay/README.md) through [the local archive reader](../legacy.py) and the five numerical centers from [the model inputs](../../model/simulator/inputs/). It writes regenerated tables and temporary files outside the evidence directories and removes them on exit. It performs no network operation, flight simulation, controller refit or objective evaluation. Success ends with `PASS`. The independent synthetic tests are available via `python -B summary_test.py`. Matplotlib is only needed to use the optional [figure source](checks/figure.py) on separate working copies of the summary tables.

## How to read the results

For a completed pair the tracking benefit is 100 × (1 − Je_new / Je_base). Larger positive values mean lower error. The interaction subtracts the P-trained median R/P benefit from the R-trained median R/P benefit within each split, using the same four completed trajectories. The change due to screening uses the same eight completed trajectories. Each supported split has equal weight. Brackets are marginal crossed 95% intervals from 5,000 paired resamples of whole splits and cases.

| Added delay | Panel | Screened common rows | Screened interaction (pp) | Screened − original (pp) |
|---|---|---:|---:|---:|
| 0 ms | A | 11,418 / 11,520 | 2.05 [1.26, 3.02] | −0.55 [−1.21, −0.16] |
| 0 ms | B | 11,433 / 11,520 | 2.04 [1.47, 2.81] | −0.67 [−1.11, −0.19] |
| 8 ms | A | 11,354 / 11,520 | 3.04 [2.06, 4.14] | −0.99 [−2.30, −0.10] |
| 8 ms | B | 11,346 / 11,520 | 3.01 [2.20, 3.92] | −1.32 [−2.50, −0.32] |

![Allocator benefit and training interaction on the two reused panels](full/interaction.png)

All 240 screened fits selected gains with both nominal radii strictly below one. Among 240 original fits, 79 failed at 8 ms. The gate rejected 44,313 of 115,920 screened proposals. Rejected slots could never win. Both arms used the same slots but different simulation counts. There were 790 screened and 897 original test stops among 276,480 attempts per arm. No stopped attempt receives a tracking score.

The derivative retains motor lag and delay memory and uses transverse ABS dynamics. A strict nominal test at two delays does not certify maneuvers, intermediate delays, uncertain vehicles or hardware. With R fixed at assessment, changing from P to R training also increased command activity. See [tracking and activity](full/paired.png) and [paired comparisons](full/contrasts.csv). A positive pooled interaction does not imply uniform improvement across all laws.

## Evidence and verification

- **Design and preflight.** [manifest.json](manifest.json) fixes split IDs, seeds, dimensions, budgets and panel order. The replay checks the [720 historical selections](screen_reference.csv), compares both radii to the [screen audit](screen_check.csv) and repeats exact integer Schur tests using the archived binary64 gains. [Reference inputs](reference/) contain the gain export, labels and printed spectral bounds.
- **Search ledgers.** [Pilot](pilot/) covers splits 1–3. [Extension](extension/) adds 4–20. Each contains `starts.csv`, `selection.csv`, `exact.csv`, `fit.json`, `test.json` and per-split CSV, NPZ and compressed guard records under `training/`. The replay reconstructs proposal coordinates from fixed scores and seeds, checks the original design hashes, verifies eligibility from recorded radii and recomputes training and validation costs, winners and [budgets](full/budget.csv). It repeats exact sign checks for all feasible selections and [1,292 near-boundary or exceptional proposal roles](full/boundary.csv). The remaining proposals use the stored radii.
- **Assessment.** The two `attempts.csv.gz` files preserve the original 552,960 rows. [Ledger checks](checks/ledger.py) cover case order, chosen seed, delays, score arithmetic, stops, counters and numerical diagnostics. The original baseline at zero delay is independently checked against all 138,240 corresponding archived attempts. No historical short-budget 8 ms flight record is used as an independent baseline.
- **Analysis.** The replay reconstructs the [pilot tables](pilot/tables/) and [20-split tables](full/), including split estimates, levels, interactions, changes, intervals, activity and stop support. It compares numeric cells with an absolute tolerance of 10⁻¹⁰. The [independent implementation](checks/verify_effects.py) reads the raw attempts again using [the original NumPy bootstrap](confidence.py) and checks pooled comparisons and 36 crossed intervals for each analysis. The pilot contributes once to the 20-split analysis. A and B share the same fitted gains.

In each NPZ, keys are `arm.split.law.policy.seed.field`. Fields include 161 charged scores, admission flags, two radii for screened proposals, training records ordered by ID and delay, and 16 validation records. Training columns are loss, stop, time, Je and V. Validation columns are loss, Je, V, X, stop and command-check residual. Panel indices start at zero. Delays in raw attempts are 2 ms ticks. PIS, LEX and RLS denote P, L and R. In the tables, `P:R/P` means an R versus P test after P training. `fit:R` compares R versus P training at an R test. Positive V or X changes mean higher command activity.

## Provenance and limits

Numerical records and original figures retain their source bytes. Identifying prose, local work paths and project-specific links were removed. Design and source hashes refer to the original study. The runner checks the archived source copies, preflight files, fit receipts and attempt digests. The design hash remains a historical identifier because the text was edited for release. Source paths in [research](research/) describe the historical environment. The release uses localized imports and temporary output paths.

Only the archived diagnostics remain for individual command decisions and solver cross-checks. The complete time series and simulator work directories are unavailable. This replay checks consistency of the saved evidence. It does not regenerate trajectories, repeat the original timing experiment or provide independent panels.
