# Assurance

Status: unrefereed research candidate. AI-assisted. Written mathematics, with finitely many numerical inequalities verified in interval arithmetic. Not peer reviewed. Not formally verified.

## What rests on what

| Step (paper location) | Kind of argument |
|---|---|
| Theorem A: the law for a fixed number of parallel updates (Sections 5 to 7) | written proof; no computational input |
| Bound for the score on a sphere around a stored pattern (Section 8) | written proof, with constants verified in interval arithmetic |
| Theorems B and C (Section 9; Appendices A to C) | written reduction to finitely many strict inequalities between limiting numbers; **these are verified by programs** in ball arithmetic |
| Theorem D (Section 10) | the same, and a **synchronization theorem quoted from Mourrat (2021), Theorem 5.3**. Its statement was read and compared with the use made of it. Its proof was not checked. Theorems A, B and C do not use it |
| Second calculation (`package/independent`, Appendix D) | supports the inequalities. Most of it shares no code with the main programs apart from the Arb library; `boxes.py` uses the same evaluation code with another partition |
| Tables of finite networks (Section 11) | simulations; **not part of any proof** |

The programs rely on the Arb library through python-flint. No program checks the probabilistic arguments.

## Review record

AI-assisted checks. One reader with no part in the work read the complete 30-page draft, found all four theorems sound and asked for minor changes. The author made them, and later rewrote the account of Burshtein's paper after reading it in full. No further reader has read the changed version. Not peer reviewed.

## Prior art

Searches on 29 December 2026 covered recent arXiv listings, OpenAlex, DataCite, Crossref, GitHub and the web. They found no earlier guarantee of this kind at loads near .1.

- **Recall at linear load.** Komlós and Paturi (1988) proved it for all cues within a small constant fraction, at a sufficiently small load without a stated value. Their cues may be chosen by an adversary, which is stronger than here. The scheme of correction followed by trapping is theirs.
- **Large random damage.** Burshtein (1998) proved recall of all patterns from random damage at any rate below one half, at sufficiently small load, and worked out one case: load .02 and damage 9%, for the first update. A numerical load is therefore not new.
- **The recursion.** Bollé, Busquets Blanco and Verbeiren (2004).
- **Energy barriers.** Newman (1988), Loukianova (1997), Talagrand (1998), Feng, Shcherbina and Tirozzi (2001), Stojnic (2024).

Section 3 of the paper gives the credit in detail.

Limits of the comparison: zbMATH, MathSciNet and the Hexagon archive were not searched, and most hits were judged by title or abstract. Burshtein (1998) was read in full; the other main sources were read in part, and several were seen only as abstracts or through citations. The paper of Vitale (2000), cited for a standard inequality, was not consulted. `RESEARCH_GATES.json` lists queries that were run, with date, service and result, and says how far the main sources were read. A search of limited scope is not proof of absence.

## Finite networks

The theorems give no network size from which they hold. Of the simulated networks some miss the 0.8% endpoint, and a few leave the later bound. Section 11 reports the counts and shows two of the failures step by step.

## Runs

See `REPLAY_RECEIPT.md`. The research CI checks the digests and runs the replay on Linux at every push.
