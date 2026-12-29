# Guide to the package

This package contains the paper *How much damage can a Hopfield network repair? Recall of every stored pattern at explicit loads* ([`paper/hopfield.pdf`](paper/hopfield.pdf), 31 pages; source [`paper/hopfield.tex`](paper/hopfield.tex))
and its programs ([`package/`](package)).

Subject: recall in the Hopfield network with Hebb weights `J_ij = (1/N) sum_mu xi_i^mu xi_j^mu`, `J_ii = 0`, for `M` independent uniform patterns in `{-1,1}^N`, load `a = lim M/N`. Parallel update: every unit takes the sign of its input; ties keep the sign. Cue at damage rate `d`: independent sign flips with probability `d`. `e_t(a,d)` and `S_t(a,d)` are the limiting error fraction and score (a scaled energy) after `t` parallel updates.

Quantifiers in all theorems: large `N`; with probability at least `1 - exp(-cN)` over the patterns; for every stored pattern; for all cues outside a set of conditional probability at most `exp(-cN)`.

- Theorem A: for fixed `T` and `eps > 0`, error fraction and score stay within `eps` of `e_t(a,d)` and `S_t(a,d)` for `t <= T`. The recursion is explicit. No computational input.
- Theorem B (Tables 2.1 to 2.3): error below `e_*` after `T` parallel updates (endpoint error), and below `rho` at all later times under every serial schedule (later bound); finitely many later changes. Examples `(a, d, T, e_*, rho)`: `(.10, 26%, 4, 0.8%, 3%)`, `(.12, 17.5%, 4, 0.8%, 3%)`, `(.136, 5%, 4, 0.8%, 2.3%)`, and the rectangle `0 <= a <= .1356, 0 <= d <= 5.5%` with `T = 3`, `e_* = 0.8%`, `rho = 3%`.
- Theorem C (Table 2.4): at loads .05, .08, .10, .12, .13, .134, .135 the equation `e_3(a,d) = .008` has one solution `d_*` in `[0,1/2]`; enclosures of width at most `5e-5`, for example `16.490% < d_* < 16.492%` at `.12`. Success below, failure of the 0.8% criterion after three updates above.
- Theorem D: five rectangles with loads between .13560 and .13600 (`T = 3`, `e_* = 0.8%`, `rho = 2.4%`), and the pair `(.1365, 3.5%)` with `T = 5`, `e_* = 0.8%`, `rho = 2.3%`. Uses Theorem 5.3 of Mourrat (2021), quoted; its proof was not checked.

Not claimed: exact recall; every cue; adversarial damage; explicit network sizes; sharpness beyond three updates and the 0.8% criterion; a critical load for recall; statements about real brains or modern AI systems; formal verification.

Not new: the recursion (Bollé, Busquets Blanco, Verbeiren 2004); recall at linear load and correction followed by trapping (Komlós, Paturi 1988); recall from large random damage at small load, with one worked load .02 (Burshtein 1998); energy barriers (Newman; Loukianova; Talagrand; Feng, Shcherbina, Tirozzi; Stojnic). New, to our knowledge: explicit loads up to .1365 with several updates and later confinement for every pattern at once, and the matching failure statement. Section 3 of the paper.

Assurance: AI-assisted. One reader with no part in the work read the complete 30-page draft, found all four theorems sound and asked for minor changes; the author made them, and later rewrote the account of Burshtein's paper after reading it in full. No further reader has read the changed version. Not peer reviewed; not formally verified. Details: [ASSURANCE.md](ASSURANCE.md).

Version 0.1.0-candidate, doi:[10.5281/zenodo.25764802](https://doi.org/10.5281/zenodo.25764802) (all versions: doi:[10.5281/zenodo.25764801](https://doi.org/10.5281/zenodo.25764801)); repository
https://github.com/ipitchford/hopfield-network-damage-repair; author: Anonymous (Evidence Press).
Start with [README.md](README.md), then [ASSURANCE.md](ASSURANCE.md) and [CLAIMS.json](CLAIMS.json).

## Where each step is

All sections are in [`paper/hopfield.tex`](paper/hopfield.tex).

| Paper | Content |
|---|---|
| Sections 1 to 3 | question; model and results with the tables; relation to earlier work |
| Section 4 | notation and tail bounds |
| Sections 5 and 6 | the law for a fixed number of updates: in probability, then with exponential accuracy |
| Section 7 | load zero, uniformity in the damage rate, every pattern at once |
| Section 8 | bound for the score on a sphere around a stored pattern |
| Section 9 | proofs of Theorems B and C |
| Section 10 | second comparison and Theorem D |
| Sections 11 and 12 | finite networks, with failures; limits of the results |
| Appendices A to D | formulas for three updates; enclosures on rectangles; four and five updates; the second calculation |
| Appendix E | the replay package |

## Files

| File | Role |
|---|---|
| [`package/README.md`](package/README.md) | which program supports which statement |
| [`package/replay.py`](package/replay.py) | runs all interval programs, compares their output with the record, and runs six altered copies that must be rejected |
| [`package/programs/cover.py`](package/programs/cover.py), [`package/programs/points.py`](package/programs/points.py) | Theorem B |
| [`package/programs/edge.py`](package/programs/edge.py) | Theorem C |
| [`package/programs/lift.py`](package/programs/lift.py) | Theorem D |
| [`package/programs/constants.py`](package/programs/constants.py), [`package/programs/checks.py`](package/programs/checks.py) | constants for the bound on the sphere; formula identities |
| [`package/independent/witness.py`](package/independent/witness.py), [`package/independent/transition.py`](package/independent/transition.py) | second calculation |
| [`package/simulations/stress_summary.py`](package/simulations/stress_summary.py) | table of 3764 simulated trajectories; not part of a proof |
| [`PROVENANCE.md`](PROVENANCE.md), [`RESEARCH_GATES.json`](RESEARCH_GATES.json) | provenance; comparison with earlier work |
| [`ENVIRONMENT.md`](ENVIRONMENT.md), [`REPLAY_RECEIPT.md`](REPLAY_RECEIPT.md) | environment and runs |
| [`LICENSE`](LICENSE), [`licences/FONTS.txt`](licences/FONTS.txt) | CC0-1.0 for everything; font licences |
| [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json) | citation and archive metadata |
| [`.github/workflows/verify.yml`](.github/workflows/verify.yml) | research CI on Linux |
| [`SHA256SUMS`](SHA256SUMS) | checksums |

## Run

`python3 -B package/replay.py` (Python 3.10 or later, python-flint 0.9.0) takes about four minutes on one core and ends with `ALL PASS`. The programs verify inequalities between numbers; they do not check the written arguments.
