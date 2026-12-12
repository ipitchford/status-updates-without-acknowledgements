# Status updates without acknowledgements: when mixing packet lengths pays, and by how much

Research report and reproducibility package, 12 December 2026. Author: Anonymous.

Version 0.1.0-candidate. DOI [10.5281/zenodo.25136092](https://doi.org/10.5281/zenodo.25136092) (all versions: [10.5281/zenodo.25136091](https://doi.org/10.5281/zenodo.25136091)). Repository: https://github.com/ipitchford/status-updates-without-acknowledgements

Read **manuscript.pdf**. It answers a question posed by Wegener and Jorswieck (arXiv 2608.02231): when a transmitter sends fresh status updates without delivery acknowledgements and can choose among a fixed menu of code lengths, is it optimal to repeat one length, and if not, how should lengths be mixed and how much can mixing save?

Main results:

- an exact test (residual R >= 0) for repeating a length against any alternative, with even spacing optimal when mixing pays (Theorem 1);
- sharp ceilings on the saving from mixing: at most 4.2153% for mean age over any finite menu, and 0.0369% if the shortest length fails at most 10% of the time (Theorem 6, Corollary 7); a sharp bound for exponential age in terms of the shortest length's multiplier (Theorem 8);
- a complete analysis of the five published LDPC code lengths for every value of the exponential parameter (Theorem 9), with rounding and sampling sensitivity;
- a continuous-menu analysis: a local dithering test (Proposition 10) and evidence that the five-code gains reflect the coarse 25-unit menu.

Status: prepared with AI assistance; checked internally; not peer reviewed; not formalised in a proof assistant. See the "Claims and evidence" section of the manuscript and REVIEW.md.

## Reproduce

Main exact suite (Python 3.11 or later, standard library only; 10 to 20 seconds on a laptop):

```sh
python3 run.py
```

It runs the certificate scripts, seven calculator tests, regenerates `data/`, and reports whether the regenerated files are byte-identical to the shipped copies. Check the archive first with `shasum -a 256 -c SHA256SUMS` (macOS) or `sha256sum -c SHA256SUMS` (Linux).

Independent checks (separately written; need mpmath, sympy, numpy). With uv:

```sh
uv run --no-project --python 3.12 --with mpmath --with sympy --with numpy python3 -I code/independent/indep.py      # about 10 s
uv run --no-project --python 3.12 --with mpmath --with numpy python3 -I code/independent/gridlb.py                  # about 2 s
uv run --no-project --python 3.12 --with mpmath python3 -I code/independent/ext.py                                  # about 9 s
uv run --no-project --python 3.12 --with mpmath --with numpy --with sympy python3 -I code/independent/ext2.py       # about 3 s
uv run --no-project --python 3.12 --with mpmath --with sympy python3 -I code/independent/localtest.py               # under 1 s
uv run --no-project --python 3.12 --with mpmath --with sympy python3 -I code/independent/adversary2.py              # about 12 s
```

Their recorded outputs are in `data/independent/`. Figures: `code/figures.py` (needs numpy, matplotlib, mpmath; about 7 s) writes `figures/`. `code/plot.py` regenerates `data/frequencies.pdf`. Figures are illustrations; no proof uses their pixels.

Compile the manuscript with `latexmk -pdf manuscript.tex` (TeX Live: Latin Modern, AMS, booktabs, tabularx, microtype, fancyhdr, geometry, graphicx, xcolor, hyperref).

## Calculator

```sh
python3 code/decide.py 325,.22 350,.07 375,.016 400,.004 425,.001
python3 code/decide.py 400,.004 425,.001 --z 1.358 --unit 25
python3 code/decide.py 325,.22 350,.07 375,.016 400,.004 425,.001 --z 1.358 --unit 25 --step 1/4
```

Enter `duration,failure_probability` pairs as decimals or fractions. The default objective is ordinary age. For exponential age give `--z` = exp(alpha * unit) and a `--unit` dividing every duration; the certificate is for the exact Z entered. Two-mode menus are solved exactly. For larger menus the calculator either proves a constant optimal (common-sign test), or reports certified lower and upper bounds from the finite graph of Theorem 4 together with the best schedule found (the grid word or the best two-length schedule with the best constant); such a schedule is not claimed optimal beyond the stated gap. Duplicate entries are ignored. The calculator does not estimate loss rates from data.

## Which script checks which claim

| Claim (manuscript) | Script | Output |
|---|---|---|
| Two-length test, Stern-Brocot slope search, exact regression cases | `code/binary.py`, `code/check.py` | `data/check.txt` |
| Ordinary 350 optimal (common-sign test); calculator transcripts | `code/decide.py` (via `run.py`) | `data/decide.txt` |
| Five-code transitions (Theorem 9), Descartes certificates | `code/phase.py`, `code/phase-proof.md` | `data/phase.txt`, `data/phase.csv` |
| Peak savings and tangent bounds at the ties | `code/gain.py` | `data/gain.txt`, `data/gain.csv` |
| Rounding box (Section 11), corner periods and penalties 8609.21 / 8660.22 | `code/rounding.py`, `code/check.py` | `data/rounding.txt`, `data/rounding.csv`, `data/check.txt`, `data/policies.csv` |
| Sampling box (Section 12), worst-case penalties 9421.97 / 9360.38 / 9234.59, 375 at alpha = 0.005 | `code/sampling.py` | `data/sampling.txt`, `data/sampling.csv` |
| Benchmark 50/121 and 375 at alpha = 0.005 (unscaled 21.0937) | `code/benchmarks.py` | `data/benchmarks.txt` |
| Ceilings G(e), Gamma(B), table values, 3/8120, 4.2153% | `code/limits.py` | `data/limits.txt` |
| Grid bounds at Z = 1.36 and four-piece potential | `code/grid.py` | `data/grid.txt` |
| Independent recomputation of all of the above, random and adversarial searches | `code/independent/indep.py`, `adversary2.py`, `gridlb.py` | `data/independent/` |
| Continuous-menu analysis (Section 13), local test | `code/independent/ext.py`, `ext2.py`, `localtest.py` | `data/independent/` |

`sampling.py` reuses the polynomial machinery of `rounding.py` by resetting that module's box parameters within its own process; run it as a separate process (as `run.py` does).

## Inputs and limits

The five error rates are the published simulation estimates of Wegener and Jorswieck (Table I of arXiv 2608.02231). No raw counts were available and the simulation was not repeated. The rounding box represents decimal precision only; the sampling box assumes 200,000 independent trials per length and nearest rounding. The continuous-menu results depend on fitted error curves. The model assumes independent losses, back-to-back transmissions, a fresh update per transmission and no feedback.

## Licences

Text and figures: CC0 1.0 (LICENSE-CC0.txt). Code: MIT (LICENSE-MIT.txt).
