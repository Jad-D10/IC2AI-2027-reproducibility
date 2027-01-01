# Verification status

The original paper-related archive was staged in a private working copy. The recorded case rows and archived numerical summaries were checked before release redaction. The following checks were performed using archived data, not fresh trajectories:

| Study | Observed verification |
| --- | --- |
| Original restricted PID/LQI | Reconstructed selection lock from raw validation rows: 815 eligible choices, one infeasible, 236 distinct matrices. Each assessment panel: 815 paired intervals, 1,590 per-fit contrasts and 50 empirical front entries checked. Both archived trace-reduction receipts passed. |
| Allocation | Independent archived readback covered 120 interactions, 720 selections, 406 contrasts, 18 primary and 18 budget intervals and 270 arm intervals. Support checker covered 108 matching, 174 activity and 696 omission rows. |
| Nonlinear feedback | Restored all 3,792 files in 22 raw archives; regenerated numeric comparison tables with maximum absolute difference 2.28e-13 and no mismatching cells at relative/absolute tolerance 1e-10. Exact gain-decoding identity in the historical validation lock was not reproduced on Windows with a different NumPy version. |
| Direct PID and LQI budget sensitivity | Reconstructed selections, costs and paired intervals. All numeric CSV contents regenerated exactly (allowing platform-specific line endings). Windows path separators were normalized solely for manifest comparison; all expected source/input hashes matched. |
| Structured PID retrospective evaluation | Verified original outer and nested evaluator archives and their original manifests. Independently checked 6,912 completed evaluations, 36 frozen matrix slots and 5,000 crossed draws per panel. All six summary CSVs reproduced byte-for-byte; maximum arithmetic discrepancy 4.55e-13. Original historical 504 phase traces are unavailable. |
| Nonlinear dimension sensitivity and three-way comparison | Five offline unit checks passed. Reanalysis reproduced all four budget-sensitivity and six three-way numeric tables with maximum absolute difference 1.43e-14 and no mismatching cells at tolerance 1e-10. Exact replay of a historical optimizer proposal-array fingerprint was not reproduced on the Windows numerical environment. |
| Constrained direct PID refinement | All nine numerical tables reproduced with maximum absolute difference 1.05e-16 and no mismatching cells at tolerance 1e-10. |
| Added-delay | The final restored-release runner passed every archived-data check: 691,200 attempts, 240 validation winners, 2,979 guard records, 966 pair rows, 19,320 split-pair rows, 912 interval sets, and 1,460,613 checked values. Its complete readback JSON was exactly equal to the original archived report, including counters, raw-data identities and table hashes. The first Windows serial adapter had an aggregation-only error; the corrected runner is verified. |
| Allocation figure | All 24 original manuscript point/interval coordinates matched the archived estimates and a new figure was generated from the recorded data. |

The offline checks used Windows CPython 3.13.5, NumPy 2.1.3, SciPy 1.15.3, pandas 2.2.3 and Matplotlib 3.10.0. The original Linux stack is stated in the archived protocols. Numeric comparison reproducibility is distinct from replaying a complete CPU-limited fitting history or reproducing transient adaptive-state trajectories.

The verification report describes the observed original archived-data checks, not a new independently chosen test set or an independent model-validation experiment.


All 2,225 files in the expanded release were restored and verified against their actual release hashes. The raw numerical case data were retained without numerical edits. Historical identifying metadata was redacted separately.

The restricted-linear and direct PID budget checks passed the portable release runner in a fresh restored workspace. The restored structured PID, LQI-budget, nonlinear, allocation, nonlinear-budget and three-way numerical reanalyses also ran successfully.
