# AI index

Machine-readable orientation for this package. Text is CC0 1.0; code is MIT.

- Paper: [manuscript.pdf](manuscript.pdf) (source [manuscript.tex](manuscript.tex)). Title: "Status updates without acknowledgements: when mixing packet lengths pays, and by how much". Author: Anonymous. Date: 12 December 2026.
- Overview, replay commands and the claim-to-script table: [README.md](README.md).
- Internal review summary and responses: [REVIEW.md](REVIEW.md).
- Integrity: [SHA256SUMS](SHA256SUMS).


## Release

- Version 0.1.0-candidate, 2026-12-12. DOI [10.5281/zenodo.25136092](https://doi.org/10.5281/zenodo.25136092) (all versions: [10.5281/zenodo.25136091](https://doi.org/10.5281/zenodo.25136091)). Repository https://github.com/ipitchford/status-updates-without-acknowledgements. Page https://evidencepress.org/releases/status-updates-without-acknowledgements/
- Citation metadata: [CITATION.cff](CITATION.cff). Prior-art, limitation and extension records: [RESEARCH_GATES.json](RESEARCH_GATES.json). Release replay: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md); environment: [ENVIRONMENT.txt](ENVIRONMENT.txt); continuous integration: [.github/workflows/verify.yml](.github/workflows/verify.yml); deposit metadata: [.zenodo.json](.zenodo.json). Licences: [LICENSE-CC0.txt](LICENSE-CC0.txt) (text, figures, data), [LICENSE-MIT.txt](LICENSE-MIT.txt) (code).

## Topic

Age of information (AoI) for a transmitter that sends fresh status updates with no delivery acknowledgements and chooses among a finite menu of code lengths with known block error probabilities. Question from Wegener and Jorswieck, arXiv 2608.02231 (doi:10.48550/arXiv.2608.02231).

## Main claims (numbers refer to manuscript.pdf)

1. Theorem 1: repeating a stable length is optimal against an alternative exactly when the residual R (equation 3) is nonnegative; otherwise an evenly spaced (Sturmian) word at the share minimising J(r) (equation 5) is optimal over all open-loop schedules, including randomised ones.
2. Theorem 6 and Corollary 7: for mean age, no schedule beats the best constant by more than G(e) (equation 14) when a shortest length fails with probability at most e; the supremum over all menus is exp(-T)/9 = 0.0421532..., where exp(T) = 5/3 + T. Sharp.
3. Theorem 8: for exponential age the sharp bound is Gamma(B), with B the multiplier of a shortest length.
4. Theorem 9: for the five published LDPC lengths (325 to 425, errors 0.22 to 0.001), mixing is optimal only in three intervals of alpha, with peak savings 0.131%, 0.987% and 2.108%.
5. Proposition 10 and Section 13: local dithering test; on smooth error curves fitted to the five points no two-length mix beats the best single length (numerical, fit dependent).

## Evidence

- Exact certificates (standard-library Python): [code/](code/), outputs in [data/](data/); run [run.py](run.py).
- Independent recomputation (mpmath, sympy, numpy): [code/independent/](code/independent/), outputs in [data/independent/](data/independent/).
- Five-code proof notes: [code/phase-proof.md](code/phase-proof.md).

## Status

AI-assisted; checked internally (independent code, randomised and adversarial searches, adversarial proof reading); not peer reviewed; not formalised in a proof assistant (Lean or other). No priority claim.

## Not established

- The five-code results for the physical codes themselves: they are exact consequences of five published simulated error rates, with no raw counts; the rounding and sampling boxes rest on stated assumptions.
- That no multi-length schedule on a dense menu beats the best single length: Section 13 bounds this only numerically (0.0016% to 0.024%, floating-point grid bounds) and only for curves fitted to the five points.
- Burst losses, queueing, waiting, random arrivals and any form of delivery feedback.
- Corollary 11 (two sources sharing a link) received less independent checking than the main results.
- Formal verification: no part is formalised in a proof assistant. No external peer review.
