# Internal review record

This file records how the report was checked before release and how each substantive objection was handled. The checking was AI-assisted and internal. It is not peer review, and no result is formalised in a proof assistant.

## What was checked

1. **Model match.** The problem was compared with the source of arXiv 2608.02231 (system model, problems P1 and P2, Table I and the numerical section). Fresh updates are generated at will, a delivered update resets the age to its blocklength, there is no feedback, and schedules are deterministic sequences; the report extends this to randomised open-loop schedules and unordered error rates.
2. **Attempts to break the headline claims.** Separately written code (`code/independent/`) recomputed every headline number with exact rationals, 50-digit arithmetic or interval arithmetic: the identities behind Theorem 1, the two boundary examples of Section 4.1, the ceilings and their extremal values (G(0.1) = 3/8120 exactly; exp(-T)/9 = 0.04215322996974), the Gamma table, the five-code fixed costs and common-sign certificates (350 = 51275/93 for mean age; 375 at alpha = 0.005), all transition, tie and peak values of Theorem 9, the divergence threshold and the 50/121 benchmark. About 300 random two-length menus were compared with all words up to period 12; 400 random menus were tested against the mean-age ceiling; hill-climbing searches started from the extremal menus never exceeded either ceiling (the mean-age search reached it). A brute force over all five-letter words of period at most five never beat the best pair at 41 values of alpha. Floating-point minimum-cycle-ratio bounds (Theorem 4) at six parameter points were consistent with the claimed optima.
3. **Proof reading.** Five independent readings (editorial, methodology and reproducibility, domain literature, practical use, and an adversarial reading of each proof step), followed by a separate AI-assisted adversarial audit of the two-length theorem, the two ceilings and the five-code certificates.
4. **Sources.** The transcendence theorem used in Lemma 3 (Loxton and van der Poorten 1977, Theorem 8) was read in the original; its hypotheses are restated where used. Every reference DOI was checked against Crossref or DataCite for title, first author and year.
5. **Replay.** The original exact suite was replayed; regenerated data matched the shipped bytes before revision.

## Objections and responses

| Objection | Response |
|---|---|
| The earlier draft lacked an abstract, introduction, system model, notation, figures and an explanation of why the absence of acknowledgements changes the problem. | Rewritten as one paper with a plain-language opening, claims table, notation table, four figures and a section on using the results. |
| The parameters z, g and R were uninterpreted. | Section 4 now interprets them; R is the long-run cost of one isolated use of the alternative, and equation (4) is presented as the practical test. |
| The answer to the necessity question was cryptic. | Section 4.1 states it plainly, with the two boundary examples. |
| Lemma 3 might use the transcendence theorem beyond its scope (polynomial weights). | Checked against the original: Theorem 8 allows any nonzero polynomial weight with algebraic coefficients. Hypotheses now mapped one by one in the proof. |
| Prior art on balanced sequences (Hajek; Altman, Gaujal and Hordijk) and on Sturmian optimisers (Bullett and Sentenac; Bousch) was missing, as was core age-of-information literature. | Added and credited; the "What is not new" paragraph states what is imported. |
| The "approaching 100%" exponential headline was misleading. | The exponential ceiling Gamma(B) now leads; the supremum of one is presented as a limiting family near moment instability. |
| The ceiling was never applied to the paper's own example. | Section 10 applies it: no schedule can beat 350 by more than 0.0991%. |
| Gamma(B) is loose or inapplicable at the five-code ties. | Stated in Section 9; at those ties the shortest code is near or past moment instability. |
| The calculator could print a constant under a "certified" heading when the grid schedule was worse, and failed on duplicate entries. | Fixed: it now also tries the best two-length schedule, labels the result as the best schedule found within a stated gap, and ignores duplicates. Two regression tests added to `run.py`. |
| Scripts failed under `python3 -I`. | Fixed with a sibling-path insertion. |
| `run.py` did not compare regenerated data with the shipped data. | It now reports any differing files. |
| Several proof steps were terse: the Q-function induction and x >= 2t (Theorem 6), the admissible interval when x' < x, pathwise dominance of the replacements, the range of the square-root inequality (Theorem 8), the shift-space metric and coboundary in Theorem 5, the mediant argument and the short-mode deletion in Section 10, and the infinite-cost case in Section 5. | Each step expanded in the text. |
| The sampling statement could be read as a probability that 425 is optimal. | Reworded as a minimax comparison of three fixed rules under stated sampling assumptions. |
| No treatment of continuous code length. | New Section 13: local dithering test (Proposition 10) and a fitted-curve analysis, labelled numerical and fit dependent. |
| The Bayes-optimal schedule under independent rate uncertainty is the optimum at posterior-mean rates. | Not adopted. For a fixed word the cost is a polynomial, not affine, in the error rate of a mode used more than once, so posterior means do not suffice. |
| Burst losses and calibration of alpha. | Burst losses are listed as outside the model; the width of each mixing window relative to alpha is now stated. |
| The two-source corollary is sketchy. | Expanded proof kept in an appendix and flagged as less independently checked. |

## Remaining limitations

See the Limitations section of the manuscript. In particular, the five-code results depend on five published simulated error rates; the continuous-menu conclusions depend on fitted curves; multi-length schedules on dense menus were bounded only numerically.
