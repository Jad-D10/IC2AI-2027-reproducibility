# Reference inputs for the historical procedure

* `short.json` contains the original Campaign 8 candidate and validation lock. Only the seven fitted short-budget variants enter this analysis. Historical role names ABS-R, SMC-R and SMC-Rc map to ABS-K, SMC-K− and SMC-K+.
* `sequence_C5.csv` and `sequence_C8.csv` provide the archived hashes of the original proposal and loss arrays. The E checks use only short rows.
* `paired.csv` and `support.csv` are the original Campaign 8 summaries. The independent readback checks both panels, both selection rules and all nine fitted comparisons at the short budget. These files also contain other historical comparisons outside that check.
* `roster.json` contains the development IDs in their original order. `manifest.json` and `locked.py` retain the original protocol constants and validation selector. The legacy source identifiers in the manifest are provenance fields.
* `analyze.py`, `decision.py` and `metrics.py` contain the analysis functions, screen and metric names needed here. Their imports are local. Unused simulation and raw archive entry points have been omitted.

The original E proposal arrays in the main training checkpoints are checked against the historical digests. The archived E inputs support this comparison without generating new proposals.
