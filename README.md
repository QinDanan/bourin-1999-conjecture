# Disproof of Bourin's 1999 Norm Inequality Conjecture and Sharp Universal Constants

An explicit four-by-four integer example disproves Bourin's proposed $\sqrt{2}$ bound for unitarily invariant matrix norms.

**Manuscript** [Read the paper](paper/Disproof_and_Sharp_Constants_for_Bourins_1999_Conjecture.pdf) · [TeX source](paper/Disproof_and_Sharp_Constants_for_Bourins_1999_Conjecture.tex)

**Status** Public preprint · **Archive version** v1 · 2026-11-28

## Problem and prior work

Bourin's 1999 conjecture compares $\|AZB\|$ with $\|ZAB\|$ for a normal matrix $Z$ and a monotone positive semidefinite pair $(A,B)$. Bourin [restated the conjecture in 2023](https://arxiv.org/abs/2307.03064). The [2026 survey by Bourin and Zhang](https://arxiv.org/abs/2610.30538) reports the prior general constant 8.

## Main result

The preprint gives an operator-norm ratio greater than 1.4283 in dimension four and establishes the conjectured bound through dimension three. It obtains sharp constant 2 for the operator norm with normal $Z$ and for all unitarily invariant norms with Hermitian $Z$. An explicit staircase family supplies the matching asymptotic lower bound.

**Scope** For the full class of normal matrices and all unitarily invariant norms, the preprint bounds the optimal constant between $2$ and $2\sqrt{2}$.

## Reproduce

From the repository root, install NumPy and SymPy and run the verification suite.

```bash
python3 -m pip install numpy sympy
python3 verification/run_all_checks.py
```

The suite checks the explicit counterexamples and identities used for the low-dimensional bounds and sharp constants.

## Records and versions

- [Zenodo preprint v1](https://doi.org/10.5281/zenodo.24632884) · `10.5281/zenodo.24632884`
- [Personal research archive](https://qindanan.github.io/Research-Archive/works/bourin-1999/)

## Citation

Use [CITATION.cff](CITATION.cff) to cite the preprint. Include the commit SHA when citing a specific verification run or implementation.

## License

See [LICENSES.md](LICENSES.md) for the materials covered by each license.
