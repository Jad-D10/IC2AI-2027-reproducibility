# Complete paper-related replay material

This directory supplements the self-contained manuscript and the lightweight verification at the repository root. It includes the implementation, archived training/validation records, frozen assessment rows, statistical analysis, and exact evaluator inputs for the paper's feedback and allocation comparisons. Study-specific bundles are split into parts below 7 MB so that individual files remain portable.

## Restore and verify

From the repository root:

```sh
python replay/restore.py replay-workspace
```

For a full archive-only reanalysis (which may take several minutes or longer depending on the selected studies), use:

```sh
python replay/run_archive_checks.py analysis-output
python replay/run_archive_checks.py focused-output --study nonlinear --study pid-budget
python replay/plot_allocation.py --output allocation.pdf
```

The runner restores into a fresh workspace and records the output of each archive-only step. It checks released source bytes and uses original manifest identities for only the explicitly identified redacted source/document entries; these are not presented as original byte identity. All numerical data hashes and comparisons are checked directly.

Use a fresh destination. The restore command verifies each archive part, the reassembled archive and every restored file against the release manifest. No simulation, network access or optimizer is invoked. The restored tree uses compatibility aliases required by the original scripts. They are not separate studies or additional claims.

The release contains source and evidence for:
- the short and final allocation crossover, including the added-delay experiment;
- the original restricted linear comparison, direct PID and LQI budget sensitivity;
- scalar, coupled and reconstructed nonlinear feedback and budget sensitivity;
- the structured diagonal robust PID design, frozen evaluation and constrained direct-gain refinement;
- the common simulator, optimization and held-out evaluator protocols.

Names and private upstream identifiers were removed from non-numerical source comments, paths and metadata. Original-value numeric records are preserved byte-for-byte. The manifest records both original and release SHA-256 hashes; historical source and receipt hashes may differ when those identifying fields were removed. These are **redacted release copies**, not replacements for the original custody records. Unrelated internal reports and redundant historical presentation graphics are excluded.

## Offline analysis and fresh replay

The archived study instructions (README, REPRODUCE or RUN files within the restored folders) describe the original numerical workflow. Reviewers can first use the three lightweight root checks; the expanded raw case records support more detailed recalculation. Some legacy scripts additionally enforce the original private source manifest, commit history, Linux executable hashes, or byte-level optimizer reproducibility. Such provenance checks should be distinguished from recalculating numerical results from the supplied unmodified case records. A redacted source path or different numerical library can cause those original identity tests to fail; do not treat these failures as evidence of changed scientific data or suppress them.

The original computational environment was Linux x86-64 with CPython 3.12.14, NumPy 2.3.5, SciPy 1.17.0, GCC 14.2.0 and single-threaded numerical libraries per worker. A subset of the structured PID design was performed on Windows. See the study-specific requirements and preserved protocols. Run any expensive replay in a separate disposable workspace, preserve the frozen assessment boundary and scenario order, and do not overwrite the archived results. The historical CPU-limited fitting runs may stop at a different point on another machine; bitwise-identical optimizer trajectories and unavailable original internal phase logs are not guaranteed. No new fitting or flight simulations were run when assembling this artifact.

See [verification status](VERIFICATION.md) for which numerical checks were actually repeated and the remaining limitations.

