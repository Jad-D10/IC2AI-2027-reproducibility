# RQ1 sensitivity to the tuning and validation objectives

Does the ABS-M tracking advantage over ABS-S persist when fitting and validation both use the tolerance-scaled score reported at assessment? The point estimates still favor M on both panels. The matched advantage fell from about 5.6% to 2.2–2.5%, and the aligned intervals include zero. The paired change is also uncertain.

**This comparison is exploratory.** Both T1 and T2 had been examined before this study. The same fitted controllers appear on both panels. The intervals describe a finite search with fixed seeds, domains, allocator and plant assumptions. They do not establish equivalence, stability or a general effect of controller architecture.

## Run the archived analysis

From this directory, use Python 3.11 or later with NumPy. The tested environment used Python 3.12 and NumPy 2.3.5. Keep assertions enabled. All inputs are local.

```sh
python -B replay.py
```

The command checks the archived evidence, reconstructs selections and recomputes the statistical tables in memory. A successful run ends with `PASS`. The default check took about 74 seconds in the test environment. Shared CPU load can extend this to several minutes. To also save the eight regenerated assessment and ancillary CSVs, use a new output directory.

```sh
python -B replay.py --output regenerated
```

The runner performs no simulation, controller fitting or optimization. Optional standalone checks include `python -B checks/receipt.py` for case and gain accounting, `python -B checks/readback.py evidence` for a second statistical implementation, and `python -B selection_test.py` and `python -B analysis_test.py` for synthetic tests.

## What changed

Each procedure has two letters. The first sets the training criterion and the second sets the validation ranking. **E** uses the original weighted error Je and **T** uses the tolerance-scaled error Jt. EE and ET use the same saved E gains. TE and TT use the same saved T gains. Each law received 483 proposals per training objective and split, in three starts of 161. All seven variants used regularized allocation with γ = 0.01. No stability screen was applied.

The matched comparison requires complete validation and simultaneous V and X agreement within a factor of 1.05 on at least 8 of the same 16 validation conditions. Every test attempt on an eligible split remains in the analysis. The following values are geometric percentage changes in Jt for ABS-M relative to ABS-S with paired 95% intervals. Negative values favor ABS-M.

| Matched procedure | Eligible splits | T1 | T2 |
|---|---:|---:|---:|
| EE | 14 | −5.60 [−9.09, −1.92] | −5.61 [−8.95, −2.06] |
| TT | 16 | −2.18 [−4.69, +0.45] | −2.48 [−4.78, +0.06] |

On the 12 splits shared by all four procedures, TT minus EE was **+3.79 percentage points** [−1.06, +8.33] on T1 and **+3.51** [−1.29, +8.11] on T2. These changes use identical cases and shared bootstrap draws. Validation matching did not guarantee equal test activity. Under TT, 923 of 1,536 T1 pairs and 955 of 1,536 T2 pairs met both activity bounds. There were no assessment stops.

[All nine comparisons](OVERVIEW.md) · [ABS-M and ABS-S details](comparisons/ABS-M_ABS-S.md) · [Figure PDF](objective.pdf) · [Design](DESIGN.md) · [Ancillary analyses](SUPPLEMENT.md) · [Data dictionary](DATA.md)

![Paired effects for both tracking metrics and all four procedures](objective.png)

## What the replay verifies

1. **Candidates.** [Training checkpoints](evidence/training/) contain all 840 starts. The replay verifies saved proposal matrices, the first minimum of every score vector, physical gains and the original E proposal and score digests. It checks loss arithmetic from all four condition records for every T proposal and for each E incumbent. The remaining E proposals have aggregate scores here. Their individual trajectories are unavailable in this package.
2. **Selections.** The [validation E](evidence/validation_E.csv.gz) and [validation T](evidence/validation_T.csv.gz) ledgers cover all 13,440 conditions. The replay checks the scenario order, tracking formulas, activity and stop costs, then rebuilds [endpoint summaries](evidence/endpoints.csv), [options](evidence/options.csv), [choices](evidence/choices.csv) and [eligible sets](evidence/support.csv). The original Campaign 8 selector independently checks all 1,440 choices, including missing matches.
3. **Cases.** The [assessment ledger](evidence/attempts.csv.gz) has 98,688 role attempts, keyed by training arm, split, law, seed, panel and zero-based case. Identical law–gain combinations share a physical index. The receipt verifies that repeated records agree and that 514 roles map to 507 distinct law–gain combinations and 97,344 simulations. [Case hashes and strata](evidence/cases.csv) preserve the mapping for 96 cases per panel.
4. **Inference.** The runner recomputes [paired estimates](evidence/tables/paired.csv), [changes](evidence/tables/changes.csv), split details, support, coverage, subgroup summaries and unrestricted accounting. It uses 5,000 paired crossed draws of whole splits and whole cases and checks each output cell. Labels, counts and missing entries must agree exactly. For continuous table values, relative and absolute tolerances are 10⁻¹² and 10⁻¹⁰. The [independent check](checks/readback.py) compares 828 EE summaries against Campaign 8 and separately recalculates 256 primary estimates and 64 TT−EE changes. It checks both four-completion overlap and eight-completion common support.

## Provenance and limits

[The original selection lock](evidence/lock.json) and the numerical evidence retain their original bytes. The [evidence checksum list](evidence.sha256) covers the evidence files, the archived audit and both figure files. The replay verifies every frozen data hash and the original code and input-list hashes under [research](research/README.md). The two original document hashes remain historical identifiers because this release edits the design and supplementary links. The release manifest covers the local documents and adapted scripts.

The [reference directory](reference/README.md) includes the numerical dependencies and original comparison tables. No prior archive restoration is required. The archived reports and timings describe the original experiment. This replay does not authenticate the original runtime, reproduce optimizer paths, regenerate scenario arrays or test a new panel.
