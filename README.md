# Biased converting branching random walks: an explicit counterexample and quadratic failure scaling

Zenodo: [doi:10.5281/zenodo.24721104](https://doi.org/10.5281/zenodo.24721104) (all versions).

**Author:** Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

## Summary
Under the written standing assumptions of Deijfen and Vilkas (ECP 2023), nearest-neighbor support does not impose recurrence. We construct explicit binary displacement laws in every dimension $d \ge 2$ with $m_b \nu_b(A_r(e_1)) = 6 / 5 > 1$ for which:
- $q_d(0) = 1$,
- $5 / 9 \le q_d(p) \le 1 - c_d p^2 < 1$ for all $p \in (0, 1]$, and
- $c_d p^2 \le 1 - q_d(p) \le p^2 / (1 - p)^2$ for all $0 < p < 1 / 2$ (exact $\Theta_d(p^2)$ failure scaling).

## Contents
- `main.tex`, [`main.pdf`](main.pdf) — manuscript source and compiled PDF
- `figures/` — three vector PDF figures
- `explore.py` — exact rational checks, 5,020-instance parameter grid, first-step enumeration, and 192 envelope simulations
- `audit.py` — separate SymPy symbolic derivation and rational first-hit recursion checks
- `LICENSE`, `SHA256SUMS`

## Reproducing checks
```bash
python explore.py
python audit.py
pdflatex main.tex && pdflatex main.tex
```
