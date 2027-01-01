# Archived procedure source

These are the original study sources, retained for inspection and file verification. They assume the historical study layout and simulator build. The original launch routines can run searches and flight simulations in that environment. Use [the offline analysis](../README.md) to check the supplied evidence.

| File | What to inspect |
| --- | --- |
| [run.py](run.py) | The proposal gate, original loss and invalid proposal cost, three-start selection, ledger format, delay recurrence and held-out assessment |
| [baseline.py](baseline.py) | Reconstruction of the original candidate streams using saved scores, plus comparison against the zero-delay historical records |
| [screen.py](screen.py) | Nominal sampled maps with actuator lag, delay memory and transverse ABS dynamics |
| [screen_reference.py](screen_reference.py), [screen_verify.py](screen_verify.py), [screen_selected.py](screen_selected.py) | Independent preflight and selected-gain verification |
| [summary.py](summary.py) | Original resampling, support rules and paired estimates |
| [cma.py](../cma.py), [summary_test.py](../summary_test.py) | Original stream generator and synthetic test, shared unchanged with the release directory |

The source identifiers in [manifest.json](../manifest.json) refer to the historical versions. The release runner checks these source bytes directly. It checks the original numerical preflight records at their present paths. The archived design digest identifies the historical document and does not cover the edited [release plan](../DESIGN.md). The [simulation model](../../../model/README.md) documents the common model and operating assumptions.
