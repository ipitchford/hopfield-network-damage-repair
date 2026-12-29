# Environment

- `package/replay.py` needs Python 3.10 or later and python-flint 0.9.0 (`package/requirements.txt`). It uses one thread.
- The recorded output was made with CPython 3.13.5 and python-flint 0.9.0 on macOS (arm64). The replay compares the output of every program with this record, character by character.
- Time on one core: about four minutes for everything. No network access is needed after the package is installed. This is not a locked container.
- The simulations are not part of the proof and are not run by the replay. `package/simulations/stress_summary.py` needs only Python. `direct.py` and `compare.py` need NumPy 2.4.4 (`package/simulations/requirements.txt`). The two C++ programs need a C++17 compiler.

## Optimisation

No program contains an `assert` statement: every test raises an error of its own. `replay.py` starts the programs as separate processes. To run these with optimisation, set `PYTHONOPTIMIZE=1`; the option `-O` on the command line reaches only `replay.py` itself.
