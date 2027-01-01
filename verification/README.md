# Verification record

Start with [the release commands](../README.md) in a clean checkout. The default command reads the frozen analyses and verifies them against their source records. It runs without network access, trajectory simulation or controller fitting. Keep assertions enabled.

## Checks on this release

Clean Linux x86-64 worktrees used CPython 3.12.14, GCC 14.2.0 and the [listed package versions](../sensitivities/requirements.txt). The study runner and all scientific inputs were held fixed throughout the checks. The end-to-end study run, earlier study checks, figure regeneration and final digest checks used separate scratch directories.

| Verification | Result |
|---|---|
| [Study replay](sensitivity-replay.txt) | RQ1 reproduced 31,476 rows in eight tables and RQ2 reproduced 11,578 pilot rows and 28,570 full-study rows in 22 tables. The maximum absolute difference in the regenerated numeric table cells was zero. Pilot and full-study counts overlap. |
| RQ1 independent readback | 828 historical summaries, 256 paired estimates and 64 paired changes checked. Maximum absolute difference below 4.55 × 10⁻¹³. All 98,688 role attempts accounted for. |
| RQ2 checks | 1,440 exact historical signs agreed. All 138,240 corresponding baseline attempts agreed at zero delay. The full ledger contains 552,960 attempts. Each independent pooled check covered 3,276 counts, 1,392 numeric fields and 36 crossed intervals. Maximum absolute error below 2.85 × 10⁻¹⁴. |
| [Graphics](figures.txt) | All six sensitivity graphics, including the PDF, regenerated with identical bytes. All 24 earlier allocation plot coordinates agreed. |
| [Nine earlier analyses](earlier-replay.txt) | The release runner passed the allocation interval and support checks, both linear comparisons, the two linear budget studies, the three nonlinear analyses and constrained PID refinement. |
| [Earlier delay analysis](delay-replay.txt) | The archived checker totals and all raw and table identities matched. This covers 691,200 attempts and 912 interval sets. All 64,600 direct median comparisons agreed with the kernel. |

The logs retain scientific check output and omit transient filesystem details. The nine earlier studies ran in four groups in separate restored directories. An initial shell invocation returned a nonzero status after printing completion for seven studies. When the seven were repeated in three groups, putting the three-way analysis before the budget analysis exposed a missing parent directory. The runner now creates that directory independently. All three groups then completed with direct process status zero, including the three-way analysis run first. The full kernel-assisted delay check superseded two partial runs of the slower direct-sort checker. The optional graphics check is sensitive to font and rendering libraries. It writes only to temporary storage.

```sh
python -B verification/figures.py
(cd sensitivities/rq1 && python -B analysis_test.py && python -B selection_test.py)
(cd sensitivities/rq2 && python -B summary_test.py)
```

The selection, paired-statistics, common-support, stop and synthetic median tests passed. No controller fitting, trajectory simulation or new assessment was used.

## Earlier release

The earlier artifact commit is `0f5d0a969dad90293a0e471e46f6c0d709968eac`. Its [root checksums](previous/SHA256SUMS), [bundle manifest](previous/replay-manifest.json) and [overview](previous/README.md) are preserved verbatim. Relative paths in these snapshots refer to the root of that earlier checkout. [Checkout identities](previous/checkout.csv) list the actual Git bytes for all 282 entries. The earlier checksum file refers to CRLF serialization for 126 UTF-8 text files stored with LF. All 282 entries were verified against that checkout, applying the listed conversion only to temporary bytes in memory. The [current manifest](../SHA256SUMS) hashes the exact files as checked out, excluding itself. No conversion applies to the current checks.

For an optional independent comparison, use a separate clean copy of the earlier commit. If the commit is present in a local clone, run the following at the current root with a new sibling directory.

```sh
git worktree add --detach ../earlier-artifact 0f5d0a969dad90293a0e471e46f6c0d709968eac
python -B verify.py --quick --prior ../earlier-artifact
```

Without `--prior`, [the verifier](check.py) checks the earlier inventory against the release, the preserved documents and the two sets of member and part digests. It cannot reconstruct the superseded archive bytes. The earlier revision remains necessary for a direct comparison with those old bytes.

The 2,225 restored files have the same member names. The [edit ledger](legacy-redactions.csv) covers all 42 members changed since the earlier release. These edits remove identifying text, adjust source comments, messages and local paths, and update document references. The two edited CSV inventories changed only path fields. No numeric observation, case record, gain, metric or study result changed. Repacking a ZIP can change multiple part hashes. The [restoration manifest](../replay/manifest.json) distinguishes historical identities from the actual release hashes. The older replay uses a narrow list of approved metadata identities, checking the release bytes first. This update extends that list to the PID and LQI budget plans. Historical directory aliases are retained where earlier scripts and receipts require them.

## New study records

[Study identities](studies/pins.json) give the two source revisions, the earlier registered design and selection commits, and method-document digests. For each study the plan commit precedes the freeze and the freeze precedes the outcome archive in the source history. The design hash at registration matches the one at the evidence revision. The listed selection files match the frozen commits byte for byte. Each corresponding attempt ledger was absent at that freeze. The checks on source history were performed during assembly. The offline runner checks the captured identities and local bytes without access to upstream repositories.

| Study | Original inventory | Identical | Edited | Omitted |
|---|---|---:|---:|---:|
| Objective alignment | [116 files](studies/rq1.sha256) | 100 | 8 | 8 |
| Nominal stability | [138 files](studies/rq2.sha256) | 126 | 9 | 3 |

[File custody](studies/files.csv) lists the source digest and the corresponding release copy or omission. All CSV, JSON, compressed ledger, NPZ, PDF and PNG entries are byte-identical to their originals. Edits affect design presentation, references, portable code and progress logs. Omitted entries are redundant prose, publication notes and text output from development-only tools. Release-specific code and documentation have their own entries in the root manifest. Source digests authenticate the original copies where retained. They identify historical versions separately where material was edited.

The [study guide](../sensitivities/README.md) links the two designs, analyses, full comparison tables and figures. [Method notes](../sensitivities/METHODS.md) document the inherited calibration and nominal stability checks. The earlier calibration pilot and broader stability discussion are outside this package. The three earlier comparison protocols are in the restored archive. The source inventory also authenticates the local copies of the two Campaign 8 comparison tables, Campaign 5 confidence code and Campaign 7 median kernel required by the independent checks.

## Rechecking the earlier analyses

The earlier [runner](../replay/README.md) still supports the original ten studies. A faster check for the delay study is available with GCC. The following commands use fresh destinations for the nine other studies and an automatically removed temporary workspace for delay. The groups may be run independently.

```sh
python -B replay/run_archive_checks.py earlier-analysis --study allocation --study constrained-pid
python -B replay/run_archive_checks.py earlier-comparisons --study nonlinear --study structured-pid
python -B replay/run_archive_checks.py earlier-budget --study nonlinear-three-way --study nonlinear-budget
python -B replay/run_archive_checks.py earlier-linear --study restricted-linear --study lqi-budget --study pid-budget
python -B verification/delay.py
python -B replay/plot_allocation.py --output allocation.pdf
```

[The delay check](delay.py) uses the restored checker and its original case indices, split indices, support and all 5,000 draws. It replaces the resampled median implementation only, using the same integer multiplicity [kernel](../sensitivities/rq2/rank.c) as the sensitivity analysis. It directly sorts draws 1, 2, 128, 2,500 and 5,000 of each matrix for comparison. It requires exact agreement with the historical check counts, checker identity, raw digests and eight table identities. The original all-NumPy sorting path remains available through `--study delay` in the earlier runner.

## Boundaries

These checks verify archived evidence, release custody and arithmetic. The two new studies are exploratory and reuse earlier assessment panels. Unavailable earlier optimizer states, per-proposal trajectories and complete internal model traces cannot be recovered from aggregate records. The checks do not regenerate the flight trajectories, reproduce historical machine timings or test a new panel. Historical launchers are supplied for inspection. They assume the original build layout and may start simulation or training if executed separately.
