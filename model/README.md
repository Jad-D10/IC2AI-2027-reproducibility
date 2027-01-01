# Simulation and tuning entry points

The simulation harness uses the included C source and Python protocols. The
reference numerical environment is Linux x86-64, CPython 3.12.14, GCC 14.2.0,
NumPy 2.3.5 and SciPy 1.17.0. For example, from the artifact root on Linux:

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r model/requirements.txt
python -B model/benchmark.py --help
```

A C99 compiler named `gcc` must be available; the build creates a shared object
in an isolated run directory. Keep Python assertions enabled and use a fresh
process for each command. Run outputs are separate from the archived evidence.

The following commands are the included entry points. They are optional and
can execute simulations or fitting; the archive-only checks in the top-level
README do not invoke them.

| Command | Scope |
| --- | --- |
| `python -B model/benchmark.py smoke-linear` | Build and check the linear model, a development trace and nominal checks. |
| `python -B model/benchmark.py smoke-main` | Build and check the nonlinear/historical model and allocation implementation on development inputs. |
| `python -B model/benchmark.py fit-linear --split 0 --arm D --stage 0` | Fit an individual restricted direct-PID arm at the first budget. |
| `python -B model/benchmark.py fit-main --split 1 --law ABS-S --policy RLS --budget 483` | Fit an individual nonlinear law using the original development protocol. |
| `python -B model/benchmark.py pair-rq1 --help` | Inspect the procedure for selecting a paired comparison from frozen development pools. |

These are individual model and fitting entry points, not a complete reproduction
of all paper tables. The original optimizer and simulator can exhibit
environment-dependent floating-point trajectories. See the top-level scope
document for archive coverage and remaining limitations.
