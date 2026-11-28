# Disproof of Bourin's 1999 Norm Inequality Conjecture and Sharp Universal Constants

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24632884.svg)](https://doi.org/10.5281/zenodo.24632884)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

**Author:** Sen Cao  
**Preprint DOI:** [10.5281/zenodo.24632884](https://doi.org/10.5281/zenodo.24632884)  
**Date:** November 29, 2026  

## Overview

In 1999, J.-C. Bourin conjectured that for every normal matrix $Z \in \mathbb{M}_n$, every monotone pair $(A, B)$ of positive semidefinite matrices, and every unitarily invariant (symmetric) norm $\|\cdot\|$,

$$\|AZB\| \le \sqrt{2}\,\|ZAB\|.$$

This repository provides the full preprint, LaTeX source, and standalone symbolic/rational verification scripts establishing:

| Regime | Matrix / norm class | Previously known | Proved result |
| :--- | :--- | :---: | :---: |
| Fixed $n = 2$ | Normal $Z$, all symmetric norms | $\le 8$ (conj. $\sqrt{2}$) | **$1$ (sharp)** |
| Fixed $n = 3$ | Normal $Z$, all symmetric norms | $\le 8$ (conj. $\sqrt{2}$) | **$\sqrt{2}$ (sharp)** |
| Universal (all $n$) | Normal $Z$, operator norm $\|\cdot\|_\infty$ | $\le 8$ (conj. $\sqrt{2}$) | **$2$ (sharp)** |
| Universal (all $n$) | Hermitian $Z = Z^*$, all symmetric norms | $\le 8$ (conj. $\sqrt{2}$) | **$2$ (sharp)** |
| Universal (all $n$) | Normal $Z$, all symmetric norms | $\le 8$ (conj. $\sqrt{2}$) | **$[2, 2\sqrt{2}]$** |
| Universal (all $n$) | Normal $Z$, Schatten $p$-norm ($p > 5.1571$) | $\le 8$ (conj. $\sqrt{2}$) | **$> \sqrt{2},\; \le 2 \cdot 2^{1/(2p)}$** |

### Key Highlights

- **Explicit $4\times 4$ integer counterexample** (Theorem 2.1): Strictly positive definite diagonal integer matrices $A = \mathrm{diag}(4,4,1,1)$, $B = \mathrm{diag}(16,4,4,1)$, and real symmetric tridiagonal integer matrix $Z$ achieving $\|AZB\|_\infty / \|ZAB\|_\infty \approx 1.42837 > \sqrt{2}$.
- **Exact minimum dimension $n = 4$** (Theorem 5.1 & Corollary 5.2): Complete proof that the conjecture holds for all symmetric norms whenever $n \le 3$ (sharp constant $1$ for $n=2$ and $\sqrt{2}$ for $n=3$ via the second compound matrix $C_2(AZB)$).
- **Staircase lower bound $C \ge 2$ & Schatten $p$-norm disproof** (Theorems 3.2 & 4.1): Explicit $2m \times 2m$ real symmetric tridiagonal family approaching ratio $2$ for the operator norm and every fixed Ky Fan $k$-norm, and refuting $\sqrt{2}$ for every Schatten $p$-norm with $p > p_0 \approx 5.1571$ (including an explicit $8\times 8$ integer counterexample for $p = 6$).
- **All-dimension upper bounds & sharp constant $2$** (Theorem 6.1): Concave-envelope harmonic-mean matrix compression and shared-modulus trace contraction proving sharp universal constant $2$ for the operator norm (all normal $Z$) and all symmetric norms (Hermitian $Z$), and $2\sqrt{2}$ for general normal $Z$.

## Repository Structure

```text
.
├── paper/
│   ├── Disproof_and_Sharp_Constants_for_Bourins_1999_Conjecture.pdf
│   └── Disproof_and_Sharp_Constants_for_Bourins_1999_Conjecture.tex
├── verification/
│   ├── run_all_checks.py
│   ├── verify_bourin_disproof_and_lowdim.py
│   └── verify_bourin_sharp_constant.py
├── CITATION.cff
├── LICENSE
├── .gitignore
└── README.md
```

## Running Verification

Requires Python 3 with `sympy` and `numpy`:

```bash
python3 verification/run_all_checks.py
```

## Citation

```bibtex
@misc{cao2026bourin,
  author       = {Sen Cao},
  title        = {Disproof of Bourin's 1999 Norm Inequality Conjecture and Sharp Universal Constants},
  year         = {2026},
  month        = nov,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24632884},
  url          = {https://doi.org/10.5281/zenodo.24632884}
}
```

## License

Licensed under the Creative Commons Attribution 4.0 International License (CC-BY-4.0). See `LICENSE` for details.
