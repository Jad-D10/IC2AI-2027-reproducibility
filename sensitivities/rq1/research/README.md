# Original research workflow

These sources document how the saved data were produced. They assume the original study directory layout, campaign archives, simulator build chain and additional scientific Python packages. Use [the release replay](../replay.py) from the parent directory for the self-contained numerical verification.

| Source | Original function |
|---|---|
| `archive.py`, `verify_e.py`, `replay.py` | Recover the E training archive, evaluate saved incumbents on development cases and verify the inherited choices |
| `experiment.py`, `cma.py`, `train.py` | Configure simulation, score the aligned search and retain proposal histories |
| `selection.py`, `freeze.py` | Apply both ranking metrics to both training pools and seal the choices |
| `test_panels.py`, `checks/receipt.py` | Evaluate the fixed selections and check duplicated law–gain records |
| `analysis.py`, `secondary.py` | Produce the crossed estimates and ancillary tables |

The source files and original `inputs.sha256` retain the original study paths relative to that workspace. The list identifies upstream inputs and cannot be used as a local release manifest. The archived timing and verification logs omit machine-specific working directory lines. In particular, `research/replay.py` documents a historical simulation step. It is separate from the archive-only command in the parent directory.

The release keeps selection and CMA source bytes unchanged, localizes the analysis imports, and exposes the ancillary calculations as an in-memory function. The release receipt checks the frozen evidence directly. The independent readback verifies the two reference tables by their original SHA-256 digests. These adaptations allow examination of the outputs with NumPy alone.
