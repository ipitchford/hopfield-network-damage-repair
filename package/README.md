# Interval computations for "How much damage can a Hopfield network repair?"

Install and run (CPython 3.13.5 and python-flint 0.9.0 were used):

    python -m venv env
    env/bin/pip install -r requirements.txt
    env/bin/python replay.py          # all interval checks and controls, about four minutes on one core
    env/bin/python replay.py first    # only what Theorems A to C use; evaluates no two-level bound

The script checks `SHA256SUMS`, runs the programs one after another on one thread, compares their decoded output text
with `expected/`, and then runs damage controls: temporary copies in which one formula, parameter or claimed bound has
been altered must be rejected with a stated message. It prints `ALL PASS` and returns 0 only if every step succeeds;
otherwise it stops with a nonzero status. Both modes check the whole list of files. No program contains an `assert` statement, so `python -O` removes no test.

The programs verify finitely many strict inequalities between limiting numbers in ball arithmetic. They do not verify the
probabilistic arguments, which are written out in the paper. Theorem A has no computational input.

## Statements and programs

| Statement in the paper | Main program | Second calculation |
|---|---|---|
| Constants for the bound on the sphere (Section 8) | `programs/constants.py` | `independent/shell_check.py` |
| Proposition 9.2(i), Table 2.2: rectangles for Theorem B | `programs/cover.py` | `independent/witness.py first` (corners); `independent/boxes.py first` (another partition, same evaluation code) |
| Proposition 9.2(ii), Table 2.3: four and five updates | `programs/points.py first` | `independent/witness.py first` |
| Proposition 9.2(iii), Table 2.4: Theorem C | `programs/edge.py` | `independent/transition.py` |
| Proposition 10.4(i): rectangles of Theorem D | `programs/lift.py` | `independent/witness.py second` (corners); `independent/boxes.py second` (another partition, same evaluation code) |
| Proposition 10.4(ii): load .1365 | `programs/points.py second` | `independent/witness.py second`, `independent/shell_check.py` |
| Remark 10.5: other radii at load .1365 | `independent/radius.py` | |
| Remark 10.6: load .138, bound on the sphere only | `programs/lift.py` | `independent/shell_check.py` |
| Formula identities and rejected claims | `programs/checks.py` | |

`programs/three.py` and `programs/paths.py` hold the formulas for three updates and the calculation for longer histories.
`independent/origin.py`, `transition.py`, `witness.py`, `shell_check.py` and `radius.py` share no code with `programs/`, apart from the
Arb library.

## Simulations (not part of the proof)

`simulations/` holds the programs and data behind the finite-size tables. `stress_summary.py` recomputes the table of 3764
trajectories from `data/`. `stress.cpp` generates the data (`c++ -O3 -std=c++17`; an argument selects the two largest sizes);
`explicit.cpp` recomputes the two reported failures from the full integer matrix, with output in `data/explicit.txt`.
`direct.py` and `compare.py` need NumPy (`simulations/requirements.txt`). These programs are not run by `replay.py`.

## Licence

The author has dedicated this package to the public domain under CC0 1.0 Universal; see `LICENSE.txt`.
