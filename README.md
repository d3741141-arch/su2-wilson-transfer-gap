# Numerical certificates for SU(2) Wilson lattice gauge theory with 0 ≤ β ≤ 0.56

Daegeon Kang · Project coordinator · Manuscript v0.3.2

[Read the manuscript (PDF)](manuscript/SU2_Wilson_beta056_certificate_review_v0.3.2.pdf) · [LaTeX source](manuscript/SU2_Wilson_beta056_certificate_review_v0.3.2.tex)

This repository accompanies the numerical certificates for a four-dimensional SU(2) Wilson lattice calculation over 0 ≤ β ≤ 14/25, with the numerical features evaluated at the endpoint β* = 14/25. It reproduces the local conditional-angle estimate, Schur-complement comparisons, and the positive residual over the full energy triangle. The manuscript gives proofs of the non-Gaussian comparison and corrected local eight-star bound in Appendices A and B. The manuscript also gives the colour-sweep and gauge-projected transfer proof for the untwisted lattice, with a lower bound uniform over the stated even periodic spatial boxes. Twisted electric-flux continuation and the continuum limit are separate questions. The manuscript has yet to undergo independent human peer review.

| Check | Verified bound or result |
| --- | --- |
| Schur-complement comparisons | 47 positive-definiteness certificates |
| 12-block and 8-block Schur margins | Greater than 0.0068339 and 0.0053375 respectively |
| Energy triangle | Lower residual bound greater than 0.0002162 |
| Wilson conditional-angle envelope | Below 0.1412606 across 51,360 interval pairs |
| Slack to the comparison threshold | Greater than 0.0000494 |

The analytic transfer argument gives the two lower bounds below in units of a single time step. Both use the common heat-bath lower bound of 0.004 throughout the interval. The coupling-scaling calculation in Section 5 explains how the single endpoint certificate controls all smaller nonnegative couplings. The code checks the outward decimal values of the expressions, and the supporting inequalities are in the manuscript.

| Sweep estimate | Transfer mass lower bound |
| --- | --- |
| Product of colour updates | Greater than 6.94442 × 10⁻⁸ |
| Chebyshev filter on the sweep squared | Greater than 5.27045 × 10⁻⁵ |

## Reproduce the certificates

The recorded run used Python 3.12.14, NumPy 2.3.5 and SymPy 1.14.0. From the repository root, run these commands with assertions enabled.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install numpy==2.3.5 sympy==1.14.0
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B checks/replay.py
```

The checker runs locally after dependency installation. Candidate bounds and weights are proposed numerically. Final inequalities use exact integers and rationals or outward-rounded integer intervals. The default split produced 115 accepted boxes. Running `python -B checks/replay.py --split-ratio 1` in the same environment produced 120. Both runs verified the exact triangle area and the same rational inequalities. Box counts are diagnostics; the stopping criterion uses coverage and the prescribed residual bound. Floating-point libraries may produce different candidate weights and partitions.

| Material | Purpose |
| --- | --- |
| [Replay script](checks/replay.py) and [original code](original/) | Reproduce the numeric checks and verify the rational endpoints cited in the paper. |
| [Recorded replay](evidence/replay.log) and [alternate split](evidence/replay-alternate.log) | Outputs for the 115-box and 120-box partitions. |
| [Earlier audit excerpts and alternative Arb checks](upstream/) | Trace the proof corrections and rerun the two earlier β = 0.56 numerical checks. |
| [AI model attribution](evidence/AI_MODEL_PROVENANCE.md) | Identify the models, their roles and the two AI-assisted reviews. |
| [SHA-256 manifest](SHA256SUMS) | Check the integrity of the included files. Run `shasum -a 256 -c SHA256SUMS` from the repository root. |

The project code is under MIT, and the manuscript (PDF and LaTeX) is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE) for the scope of each license.

Build the PDF from the `manuscript/` directory by running `pdflatex -halt-on-error SU2_Wilson_beta056_certificate_review_v0.3.2.tex` twice in a TeX Live or MacTeX environment.
