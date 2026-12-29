# Provenance

- Author of record: Anonymous. Published by Evidence Press (https://evidencepress.org). The work is AI-assisted: the proof, the paper
  and the programs were developed with AI systems (see `ASSURANCE.md` for the review record). Not peer reviewed.
- Version 0.1.0-candidate, released 29 December 2026; doi:10.5281/zenodo.25764802 (all versions: doi:10.5281/zenodo.25764801).

## Change at publication

The paper and the programs were final on 29 December 2026. One line in `paper/hopfield.tex` was then changed: the `\date` line now prints the date, the version, the word "unrefereed" and the DOI. The PDF was rebuilt. Nothing else in the text changed, and no file in `package/` changed.

| File | SHA-256 of the final text | Shipped |
|---|---|---|
| `paper/hopfield.tex` | `91801981247e3931a3b8538afeb2cde88e379159b4074a23e4c937ef49323ff3` | `f52159ff078bb648543ad2d93474448c9023d5c132b5e6ec87e10d7c57914d0f` |
| `paper/hopfield.pdf` | `d27c5f7ceeee74d42785c25a3ae6331e2c3b994cbaa93dd250a922383327373e` | rebuilt (see `SHA256SUMS`) |

The PDF was built with Tectonic with `SOURCE_DATE_EPOCH` set to 29 December 2026: 31 pages, no undefined references. A rebuild need not be byte-identical.

## Files written for publication

`README.md`, `ASSURANCE.md`, `CLAIMS.json`, `RESEARCH_GATES.json`, `AI_INDEX.md`, `ENVIRONMENT.md`, `REPLAY_RECEIPT.md`, this file, `LICENSE`,
`licences/FONTS.txt`, `CITATION.cff`, `.zenodo.json`, `.github/workflows/verify.yml` and `SHA256SUMS`.
