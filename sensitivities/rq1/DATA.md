# RQ1 record layout

The order of the channels is altitude, roll, pitch and yaw. The two letters of a procedure identify the training pool first, then the validation ranking. E and T refer to the tracking scores Je and Jt. Every support count refers to the original 20 splits.

## Quantities

| Field | Definition |
|---|---|
| `z`, `roll`, `pitch`, `yaw` | Integrated L2 errors against the filtered reference. For each channel take the square root of the sum of squared errors times 0.002 s. The units are m√s for altitude and rad√s for angles. |
| `Je` | Mean of the four integrated errors divided channel by channel by (0.41, 0.023, 0.026, 0.021). |
| `Jt` | Mean of the four RMS errors divided channel by channel by (0.10, 0.02, 0.02, 0.03). RMS equals the integrated L2 error divided by √12. |
| `V` | Sum of absolute successive changes in commanded rotor speeds over the six motors, divided by 6 × 12 s. Units are rad/s². |
| `X` | RMS Euclidean distance between normalized squared commanded speeds and the nominal hover vector. Each speed squared is normalized by 1,300,000. |
| `stop`, `end_s`, `checked`, `kkt` | Guard name, time of last logged sample, number of checked allocator decisions and maximum optimality or bound residual. A normal completion has 6,000 decisions. |
| `loss` | Je + V/5000 for E or (1.267424062366226 / 0.588104395027724) Jt + V/5000 for T on completion. A stopped training condition costs 100 − 50 × end_s/12. The validation ranking uses stop count, the specified tracking score and the seed. |

Both activity quantities are command proxies. Neither measures energy. The held-out comparisons use complete trajectories for scores and retain all eligible attempts in guard counts. A missing score on a stopped trajectory never becomes a zero.

## Files under evidence

* [The start ledger](evidence/starts.json) indexes the training arm, one-based split, law and seed. Each JSON record contains the first best proposal number (`best_at`, one-based), unpenalized objective, search coordinates, decoded gains, digests, boundary count and stops. The E timing fields are blank because E was recovered from prior fits.
* [Split files](evidence/training/) contain the same records in JSON and arrays in NPZ. Each array key starts with `arm.law.seed.` followed by `x` for the 161 coordinate vectors or `scores` for the corresponding mean losses. T additionally stores `conditions` with shape 161 × 4 × 10. The last axis holds loss, binary stop, end time, Je, Jt, V and the four integrated errors. Each training scenario uses 0 then 4 ticks of extra delay. The [E incumbent arrays](evidence/incumbents_E.npz) use the same ten fields for each winning start, keyed by original law, two-digit split and seed separated by slashes. See [historical names](reference/README.md).
* [Validation E](evidence/validation_E.csv.gz) and [validation T](evidence/validation_T.csv.gz) use the four start keys plus scenario ID and extra delay in ticks. The eight scenarios per split also run at 0 then 4 ticks. The [pair options](evidence/options.csv) enumerate all nine seed combinations on each split. [Choices](evidence/choices.csv) retains unsupported comparisons with empty seeds. [Selected roles](evidence/selected.json) gives the union sent to assessment and the historical EE subset.
* [Attempts](evidence/attempts.csv.gz) refer to each selected role and panel case. Identical law and gain records on the same case share a physical evaluation. The original test always used zero additional delay. [Cases](evidence/cases.csv) records the input digest and five overlapping subgroup flags.
* [Paired estimates](evidence/tables/paired.csv) and [changes](evidence/tables/changes.csv) report each panel separately. `own` uses each procedure’s eligible splits and paired completions. `overlap` uses the intersection for the two named procedures. `common` uses all four procedures. `first_stop` and `base_stop` count exclusive stops. `both_stop` counts simultaneous stops. `scored` counts the completed cases in the specified comparison. `undefined` counts resamples with unavailable estimates.
* [Split-level estimates](evidence/tables/by_split.csv) and [split-level changes](evidence/tables/change_splits.csv) retain missing rows. [Coverage](evidence/tables/coverage.csv) tracks agreement on at least 48 of 96 panel cases, the intersection across panels and a historical screening rule. [Subgroups](evidence/ancillary/robustness.csv) and [three-way accounting](evidence/ancillary/gap.csv) follow the [supplement](SUPPLEMENT.md).
