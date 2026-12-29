# How much damage can a Hopfield network repair? Recall of every stored pattern at explicit loads

Release name: `hopfield-network-damage-repair` · version 0.1.0-candidate · author: Anonymous (Evidence Press) ·
doi:[10.5281/zenodo.25764802](https://doi.org/10.5281/zenodo.25764802) (all versions: doi:[10.5281/zenodo.25764801](https://doi.org/10.5281/zenodo.25764801)) · unrefereed: **not peer reviewed**.

A Hopfield network is a mathematical model of a memory. It stores many patterns of plus and minus signs in one table of connections. Given a damaged copy of a pattern, every unit repeatedly takes the sign that the others vote for. This paper proves how much random damage can be repaired at stated numbers of stored patterns.

## What this release proves

There are `N` units and `M` independent, uniformly random patterns of signs. The connections follow the Hebb rule `J_ij = (1/N) Σ_μ ξ_i^μ ξ_j^μ` with zero diagonal. The load is `a = M/N`. A cue at damage rate `d` is a stored pattern in which every sign has been flipped independently with probability `d`. All statements hold for large `N`, with probability at least `1 − e^(−cN)` over the patterns, **for every stored pattern at once**, and for all cues outside a set of probability at most `e^(−cN)`.

- **Theorem A.** After any fixed number of parallel updates, the proportion of errors and the energy are close to the values given by an explicit recursion. No computation is used.
- **Theorem B.** Two different guarantees at stated loads and damage rates. The *endpoint error* is the error after the last parallel update. The *later bound* is weaker, and it holds at all later times, under every order in which units are then updated one at a time.

| Load | Random damage | Parallel updates | Endpoint error below | Later bound |
|---|---|---|---|---|
| .10 | 26% | 4 | 0.8% | 3% |
| .12 | 17.5% | 4 | 0.8% | 3% |
| .136 | 5% | 4 | 0.8% | 2.3% |

  Tables 2.1 to 2.3 of the paper give more rows, among them whole ranges of loads and damage rates.
- **Theorem C.** At seven loads from .05 to .135, the damage at which three updates stop reaching the 0.8% target is located. At load .12 it lies between 16.490% and 16.492%. Above it, up to 50% damage, almost all cues have more than 0.8% errors after three updates.
- **Theorem D.** A second method extends the guarantees to loads between .1356 and .1360, and to load .1365 with 3.5% damage and five updates. It rests on a synchronization theorem quoted from Mourrat; its statement was read, and its proof was not checked.

## What is new and what is not

Not new: the recursion (Bollé, Busquets Blanco and Verbeiren 2004), recall at linear load (Komlós and Paturi 1988), a numerical load, recall from large random damage at small load (Burshtein 1998), and basins of attraction. New, to our knowledge: explicit loads up to .1365, with several updates and later confinement for every stored pattern at once, and the matching failure statement.

## What it does not claim

- Exact recall. Residual errors are allowed.
- Recall from every cue. The damage is random. Damage chosen by an adversary is not covered.
- A usable network size. The results concern large networks. In the simulations of Section 11 some networks miss the endpoint bound and some leave the later bound, and the paper shows them.
- A boundary beyond three updates and the 0.8% target. A cue that misses this deadline may still be repaired later: at load .12 and damage 17.5% a fourth update is enough.
- Anything about real brains or about modern AI systems.

## Assurance

AI-assisted checks. One reader with no part in the work read the complete 30-page draft, found all four theorems sound and asked for minor changes. The author made them, and later rewrote the account of Burshtein's paper after reading it in full. No further reader has read the changed version. **Not peer reviewed; not formally verified.** Details: [ASSURANCE.md](ASSURANCE.md).

## Repeating the computations

With Python 3.10 or later:

```
python3 -m venv ../env
../env/bin/pip install -r package/requirements.txt
../env/bin/python -B package/replay.py
```

The run takes about four minutes on one processor core and ends with `ALL PASS`. It compares the output of the programs with the recorded output, and it runs six altered copies, which must be rejected. `../env/bin/python -B package/replay.py first` runs only what Theorems A to C use. The programs verify inequalities between numbers. They do not check the written arguments.

To check the files, run `shasum -a 256 -c SHA256SUMS` in the top folder.

## Contents

| Path | What it is |
|---|---|
| `paper/hopfield.pdf` | The paper (31 pages) |
| `paper/hopfield.tex` | LaTeX source with the bibliography |
| `package/` | The programs, their recorded output, a second calculation, and the simulation programs with their data |
| `ASSURANCE.md` | What rests on what, the review record, and what is not checked |
| `CLAIMS.json` | The claims, their scope and what is not claimed, in machine-readable form |
| `PROVENANCE.md` | How the files were made, and the change at publication |
| `RESEARCH_GATES.json` | Comparison with earlier work, how far each source was read, and limitations (machine-readable) |
| `ENVIRONMENT.md`, `REPLAY_RECEIPT.md` | Environment, and runs before release |
| `AI_INDEX.md` | Guide for machine readers |
| `LICENSE`, `licences/FONTS.txt` | Licences |
| `CITATION.cff`, `.zenodo.json` | Citation and archive metadata |
| `.github/workflows/verify.yml` | Research CI: checksums and the replay on Linux |
| `SHA256SUMS`, `package/SHA256SUMS` | SHA-256 checksums of every other file; the list of the package |

## Licence

Everything here, the programs included, is dedicated to the public domain under CC0-1.0 (`LICENSE`). The fonts embedded in the PDF keep their own licences (`licences/FONTS.txt`). Cited works keep their own rights.

## Citation

Anonymous (2026). *How much damage can a Hopfield network repair? Recall of every stored pattern at explicit loads*. Evidence Press, version 0.1.0-candidate (unrefereed). Zenodo. doi:[10.5281/zenodo.25764802](https://doi.org/10.5281/zenodo.25764802).

Repository: https://github.com/ipitchford/hopfield-network-damage-repair. Page: https://evidencepress.org/releases/hopfield-network-damage-repair/.
