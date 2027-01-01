# Two paired sensitivity studies

The two studies reuse previously examined assessment panels. Their results are exploratory. Each study used 20 original development splits and a budget of three 161-proposal CMA-ES starts per law, tuning policy and split. Both used a 2 ms sample period, a 20 ms motor lag and a 12 s horizon. The two analyses use different signs and different units of comparison. See [inherited calibration and stability methods](METHODS.md) for the loss scaling and sampled hover derivation.

| Question | Finding | Study material |
|---|---|---|
| RQ1 · Does aligning the fitting and validation scores change the nonlinear comparison? | The matched ABS-M/S estimate moved from about −5.6% to −2.18% and −2.48% on T1 and T2. The aligned 95% intervals and the paired change intervals on the 12 common splits include zero. | [Design](rq1/DESIGN.md) · [Results](rq1/README.md) · [All comparisons](rq1/OVERVIEW.md) · [Figure](rq1/objective.pdf) |
| RQ2 · Does the allocator interaction persist after imposing nominal hover stability at both tested delays? | The screened interaction was 2.05 and 2.04 percentage points at 0 ms on A and B, and 3.04 and 3.01 points at 8 ms. All four marginal lower limits exceeded zero. | [Design](rq2/DESIGN.md) · [Pilot](rq2/pilot/EVIDENCE.md) · [Results](rq2/README.md) · [Full tables](rq2/full/EVIDENCE.md) · [Figure](rq2/full/interaction.png) |

## Run from the repository root

Use Linux x86-64, CPython 3.12 and GCC 14.2 with assertions enabled. [Python package versions](requirements.txt) cover the sensitivity analyses, plotting and earlier archive checks. Install into an isolated environment before working offline. The numerical checks use local data and temporary directories. GCC builds a small median kernel for RQ2. They require no simulator, network, Git checkout history or trained model service.

```sh
python -m pip install -r sensitivities/requirements.txt
python -B verify.py --quick
python -B verify.py
```

The default command checks the root hashes and prior inventories, recomputes the scale calibration, checks headline values, restores all legacy bundles in a temporary directory and replays both studies. Allow several minutes for the crossed uncertainty calculations, about 2 GB of temporary storage and up to four workers. Use `--study rq1` or `--study rq2` for a single analysis and `--workers 1` to limit summary parallelism in RQ2. Temporary files are removed on exit. The optional [figure check](../verification/figures.py) regenerates all six sensitivity graphics in scratch storage. The separate [original replay runner](../replay/README.md) performs earlier study-specific calculations.

## RQ1 · Objective alignment

The inherited search and test protocol follows the original nonlinear comparison. All seven nonlinear designs use regularized least squares. At validation both candidate pools are ranked separately by Je and Jt, with stops first. Support is determined before ranking by requiring complete paired validation and a V and X agreement factor of 1.05 on at least 8 of the same 16 conditions. The two 96-case test panels use zero added delay. Test activity never filters a case. The signed effect is 100 times the geometric M/S ratio minus 100. Negative values mean lower tracking error for M.

[Calibration code](calibration.py) reads the two archived development inputs from the existing local bundles. The four S and M laws supply 20 splits × 3 starts × 16 validation conditions each. Within each of the 80 law–split cells, average over conditions per candidate, collapse identical gain vectors within that cell, take the median across distinct candidates and then average equally over cells. The 240 slots yield 239 distinct within-cell gain vectors. No historical K fit or assessment result enters calibration.

| Development reference | Value |
|---|---:|
| Je | 1.267424062366226 |
| Jt | 0.588104395027724 |
| V | 2800.126404328067 |
| X | 0.37521303143605833 |

The ratio of the first two constants is 2.1551004771975526. Replace only Je in Je + V/5000 by this ratio times Jt. Penalties for clipping and failures remain in their original units. The factor equalizes reference magnitudes while axis preferences and local trade-offs can still differ. [Candidate and validation records](rq1/DATA.md) distinguish training, ranking, eligibility and common-case support. [The primary contrast](rq1/comparisons/ABS-M_ABS-S.md) includes reranking within each candidate pool and paired changes at fixed support.

## RQ2 · Nominal hover constraint

The allocation study compares tuning under clipping (P) versus regularized least squares (R). Assessment uses P, lexicographic allocation (L) and R. Both training and validation retain the original objective and stop penalties. A screened proposal must have reduced nominal sampled spectral radii strictly below one at 0 and 8 ms, before any trajectory call. Each rejection consumes its slot and can never win. The screen keeps the speed lag, delay queue and transverse ABS dynamics. The [archived numerical screen](rq2/screen.py) and [independent Schur test](rq2/schur.py) document both calculations. The local check at two delays cannot certify nonlinear maneuvers, intermediate delays or robustness to uncertain vehicles.

Positive tracking benefit means smaller Je under R than P. Within each split subtract the median R/P benefit after P tuning from the corresponding median after R tuning, using common completed rows. Average those differences equally over splits. Compare the two screening rules only on common eight-trajectory completions. [Stop and support records](rq2/full/guard_counts.csv) and [activity contrasts](rq2/full/contrasts.csv) preserve the trade-offs. The original long-budget delay study and this short-budget experiment answer different questions.

## Provenance and limits

Both analyses use 5,000 paired crossed resamples. Whole split and case indices are shared across the relevant procedures within each panel. Marginal intervals are conditional on the scenarios, seeds and available support. Missing support and intervals crossing zero cannot establish equivalence. Keep panels separate because their fitted gains are shared.

The research subdirectories contain preserved study source for inspection. Those original launchers require the original build layout and can initiate fitting or simulation. Use only the archive commands above for this verification. The release cannot recover unavailable historical optimizer states, complete internal trajectory traces or identical timing on other machines. [Provenance and digest audit](../verification/README.md) separates release edits and upstream identities. Earlier allocation and nonlinear protocols are also in the restored archive at `ic2ai/campaign5/matched/PROTOCOL.md`, `ic2ai/campaign7/delay/PROTOCOL.md` and `ic2ai/campaign8/protocol/PROTOCOL.md`.
