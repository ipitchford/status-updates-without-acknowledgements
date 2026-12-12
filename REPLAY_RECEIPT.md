# Replay receipt (release 0.1.0-candidate)

The approved package was zipped, extracted into a fresh directory and replayed there once, from
2026-12-12T20:47:20Z to 2026-12-12T20:48:12Z, with one thread for numerical libraries
(`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` set to 1) on an Apple-silicon computer
running macOS. `shasum -a 256 -c SHA256SUMS` passed before the run.

The README commands were run from the package folder with uv 0.10.4, which resolved CPython 3.12.11 (optimisation off,
`PYTHONOPTIMIZE` unset) and mpmath 1.3.0, sympy 1.14.0, numpy 2.5.5 and matplotlib 3.11.2:

| Command | Result | Wall time |
|---|---|---|
| `run.py` (standard library) | exit 0; "Seven calculator tests passed"; "All regenerated data files are byte-identical to the shipped copies." | 8 s |
| `code/independent/indep.py` | exit 0; output identical to `data/independent/indep.txt` | 6 s |
| `code/independent/gridlb.py` | exit 0; identical to the recorded output | 1 s |
| `code/independent/ext.py` | exit 0; identical to the recorded output | 6 s |
| `code/independent/ext2.py` | exit 0; identical to the recorded output | 1 s |
| `code/independent/localtest.py` | exit 0; identical to the recorded output | 0 s |
| `code/independent/adversary2.py` | exit 0; identical to the recorded output | 8 s |
| `code/figures.py` | exit 0; the four figures render pixel-identical to the shipped ones at 100 dpi (the PDF bytes differ only in embedded creation metadata) | 18 s (includes the first download of matplotlib) |

`latexmk -norc -pdf -no-shell-escape -halt-on-error manuscript.tex` on a separate copy built the 25-page PDF, and its text was
identical to the text of the shipped PDF.

Negative controls, each on a separate extraction of the same package:

- With one recorded digit changed in `data/limits.txt` (the saving 0.036946% at e = 1/10 became 0.036947%), `run.py` reported
  `limits.txt` among the regenerated files differing from the shipped copies instead of the byte-identity line.
- With the exact saving 3/8120 changed to 3/8121 in `code/limits.py`, the script raised "ceiling check failed" and exited 1.

The scripts report failures by raising exceptions or exiting nonzero; they do not rely on `assert`.

After the replay only the version and DOI on the title page of the paper, the rebuilt PDF, the DOI paragraph in README.md,
AI_INDEX.md, SHA256SUMS and these release records changed. No script, data file, figure or recorded output changed.
Timing lines are never compared.

GitHub CI (Linux, CPython 3.12.11) runs on every push: the digests, `run.py` normally and with `PYTHONOPTIMIZE=1`, the six
independent scripts under `python -O` with pinned packages, and a comparison of their outputs with the record as described in
ENVIRONMENT.txt.
