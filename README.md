# Newton polygons of Fourier matrices of finite abelian groups

**Teo Banica and Santiago Pineda Montoya**

[Paper (PDF)](122.pdf) · [LaTeX source](122.tex) · [Hexagon 2612.07250v1](https://hexagonmath.org/abs/2612.07250v1) · [Code and reference tables](code122/) · [Zenodo 1.0.0](https://doi.org/10.5281/zenodo.25605101)

## Abstract

We study how column permutations and phases affect the Newton polygon of the Fourier matrix of a finite abelian group. We allow phases whose orders divide the exponent of the group. For a nontrivial group, a single choice attains the Hodge polygon simultaneously at every prime exactly when the group order has at least two distinct prime divisors.

For a finite $p$-group we determine the greatest common convex lower bound and give a mixed moment test for attaining it. Each integer abscissa can be reached separately, yet simultaneous attainment fails for cyclic groups of order $2^a$ with $a\geq 3$. For $\mathbb Z_8$ we find and count two incomparable minimal polygons. For elementary abelian groups we obtain two sharp bounds, phase counts and probability estimates for a growing interval of slopes.

## Reproduce the computations

Run the following commands from the repository root. The [software guide](code122/README.md) maps each calculation to the relevant section of the paper. The files in `code122/` are the unmodified contents of the [published software archive](https://doi.org/10.5281/zenodo.25605101).

### Check the tables against the paper

This quick check needs only Python 3.10 or later and its standard library. It compares selected rows and counts in Sections 4, 8 and 11 with the archived results and checks the program references and software DOI.

```sh
python3 -B code122/verify_tables.py 122.tex
```

### Rerun the computations

Use a POSIX shell and a C++17 compiler supporting `__int128` and `__builtin_ctz`. The following commands install the tested Python dependencies in a virtual environment.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r code122/requirements.txt
sh code122/check.sh
```

The script regenerates the ten CPU outputs and compares them with the archived files. It also checks the numerical contents of both CUDA tables against the CPU results. No GPU is required. Keep Python assertions enabled.

Two independent calculations recover all 14 Newton polygons and their multiplicities at order 7. The order 8 elementary abelian calculation covers all 645,120 cases with the permutation and phase exponent fixing zero. The order 32 tests use sampled phases.

## Build the paper

Compile with pdfLaTeX and repeat until the table of contents and cross-references are stable.

```sh
pdflatex 122.tex
pdflatex 122.tex
pdflatex 122.tex
```

## Citation

Teo Banica and Santiago Pineda Montoya, *Newton polygons of Fourier matrices of finite abelian groups*, [Hexagon 2612.07250v1](https://hexagonmath.org/abs/2612.07250v1) (2026).

For the software, see [CITATION.cff](code122/CITATION.cff) and [doi:10.5281/zenodo.25605101](https://doi.org/10.5281/zenodo.25605101).
