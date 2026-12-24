# Newton polygons of Fourier matrices of finite abelian groups

**Teo Banica and Santiago Pineda Montoya**  
[Software archive · version 1.0.0 · Zenodo](https://doi.org/10.5281/zenodo.25605101)

This archive contains the programs and reference outputs for the computations in the paper. The programs generate their own inputs or read the supplied text tables. They require no network access after installation. The article and its LaTeX source are distributed separately.

## Reproduce the results

Run the commands below from the extracted folder. Use a POSIX shell, standard utilities including `diff` and `mktemp`, Python 3.10 or newer with NumPy and SymPy, and a C++17 compiler supporting `__int128` and `__builtin_ctz`. The tested environment was Debian 13, GCC 14.2.0, Python 3.12.16, NumPy 2.3.5, SymPy 1.14.0 and mpmath 1.3.0. For an isolated environment with the tested dependency versions, use Python 3.12.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
```

With the dependencies available, the full CPU test is one command.

```sh
sh check.sh
```

Keep assertions enabled. Do not set `PYTHONOPTIMIZE`. Set `CXX` to change the compiler from `g++`. The script builds in a temporary directory, regenerates the ten CPU outputs and compares them byte for byte with the archived tables. It also compares the two CUDA tables against the CPU data, ignoring the device name in `gpu.txt`. A mismatch stops the run. The order 13 loops visit up to 39,916,800 normalized permutations each. A separate CUDA run is optional.

## Check the paper against the tables

```sh
python3 -B verify_tables.py
python3 -B verify_tables.py /path/to/main.tex
```

The first command uses only the Python standard library. It cross-checks the archived tables without rerunning the searches. The second also reads the matching article source as plain text. Supply the path to `main.tex` from the Hexagon source ZIP or to the identical standalone `Newton.tex`. The check expects the table layout of this release. It does not execute TeX. It checks selected numerical entries, script references and the software DOI. It is independent of the full CPU run.

| Article | Programs | Reference files |
|---|---|---|
| Sections 1–4, examples, group counts and products | `groups.py` | `groups.txt` |
| Section 8, Theorem F and Table 1, signed minors | `newton_census.cpp` | `newton_census.txt` |
| Section 8, independent reconstruction by traces | `newton_trace_check.cpp` | `newton_trace_check.txt` |
| Section 8, first failed pivot and least polygon | `reference.cpp`, `moments.cu` | `cpu.txt`, `gpu.txt` |
| Sections 6 and 8, rank profile multiplicities | `rank_cpu.cpp`, `rank_gpu.cu` | `rank_cpu.txt`, `rank_gpu.txt` |
| Sections 6 and 8, nonzero phase sum | `newton2_offset.cpp` | `newton2_offset.txt` |
| Section 8, independent residue checks | `newton2_trace.py` | `newton2_trace.txt` |
| Section 8, both branches for the second polygon | `strata.py` | `strata.txt` |
| Sections 9–11, binary examples | `spectra5.py` | `spectra5.txt` |
| Sections 9–11, exact order 8 and sampled cases | `check_newton.py` | `expected.txt` |

Two independent methods give 14 polygons among 592,950,960 normalized matrices at order 7, with orbit multiplicities restored. At order 8 the cyclic group and the three-dimensional binary vector space are different tests. In the cyclic case each minimal polygon occurs 2³³ times. In the vector space case each of the three events in Theorem 11.3 occurs 86,016 times among 645,120 choices with both maps fixing zero. For order 32 only the stated phase samples are tested.

The data checks concern finite computations. The asymptotic results in Sections 7 and 12 are proved in the paper. To verify all files on Linux, run `sha256sum -c SHA256SUMS` in this directory.

## Finite abelian groups

Use `python3 -B groups.py | diff -u groups.txt -` to check these results alone.

- Signed principal minors give the characteristic polynomials for $\mathbb Z_4$ and $\mathbb Z_8$ and the tensor product on $\mathbb Z_2\times\mathbb Z_3$. Coefficients are listed in descending powers. Valuations use the uniformizer of each cyclotomic field. At order 6 they come from the Eisenstein integer norm, accounting for the inert prime 2 and the ramified prime 3.
- For each listed prime power group, the code forms products of binomial coefficients and tests the leading mixed determinants at the ends of complete weight layers below the midpoint. The small censuses count permutations fixing zero and restore all output translations. The $\mathbb Z_8$ histogram uses three bits in increasing weight order. Separate examples test $\mathbb Z_8\times\mathbb Z_2$ and $\mathbb Z_8\times\mathbb Z_8$, with the first factor in the low three bits. A second check computes power traces in the eighth cyclotomic ring through the midpoint and uses Newton’s identities to verify contact at each vertex. The second order 64 example, with the interchange at 10 and 27, is the one used in the paper.
- The Gaussian Pascal factorization is checked in the integral cyclic group ring for each listed cyclic group $\mathbb Z_n$. For the digitwise inversion construction, elimination without pivoting tests every reduced leading minor. The auxiliary phase reduces to −1 at odd primes and to a primitive cube root in the four-element field at 2.

## Prime orders

- `newton_census.cpp` uses signed principal minors in the cyclotomic ring. It counts every phase at each affine representative in orders 5 and 7. The lines for inversion alone precede the weighted census.
- `newton_trace_check.cpp` recovers the 14 rows at 7 independently by power traces. Its triples give six times the first three slopes used in the paper.
- `reference.cpp` produces `cpu.txt`. After the prime and number of permutations the entries count first failures at each pivot, followed by the number passing every test.
- `rank_cpu.cpp` produces the prime, rank profile encoded in base n+1 and multiplicity, for n=(p-3)/2. Here the least significant digit corresponds to the first row.
- `newton2_offset.cpp` counts the complementary branch with nonzero phase sum. In its orbit lines, multiplicity counts permutations fixing 0 and 1, and phases is the count for a single permutation. The final weighted sum includes the factor p(p-1).
- `newton2_trace.py` checks the quadratic residues using Newton identities in 456 instances. `strata.py` combines the two branches with exact rational arithmetic. Both use the text files in this directory, which the full run first verifies.

## Extension fields

- `spectra5.py` checks 480 binary examples at orders 8, 16 and 32.
- `check_newton.py` is an independent check using integer power traces. It verifies both residues and the rank counts in Section 11 for all 645,120 cases at order 8 with the permutation and phase fixing zero. It checks inversion and 20 output interchanges at 32 with 12 phases each, and 800 sampled cases at orders 9, 27, 25, 11 and 13. Only the indicated order 8 calculation is exhaustive. The expected output is in `expected.txt`.

## Provenance and optional GPU checks

The prime-order and binary programs and recorded outputs come from Santiago Pineda Montoya's expanded manuscript. The independent Python check includes the order 8 residue and kernel tests. The finite abelian group computations are in `groups.py`. All twelve computational programs and their twelve reference files retain the contents supplied with the manuscript. The two CUDA tables are retained from the original computation. The main command reproduces their numerical contents on CPU and requires no GPU. For a separate CUDA run, adapt the architecture flag to your device.

```sh
nvcc -O3 -arch=sm_86 moments.cu -o moments
nvcc -O3 -arch=sm_86 rank_gpu.cu -o rank_gpu
./moments | tail -n +2 | diff -u cpu.txt -
./rank_gpu | diff -u rank_cpu.txt -
```

The first line of the moments output identifies the graphics card. Only the subsequent numerical lines are compared. The rank program writes the device name to standard error. The archived device was an NVIDIA GeForce RTX 3050 6GB Laptop GPU.

The sampled checks use fixed seeds. These are 261101151 in `newton2_trace.py`, 410573 in `spectra5.py` and 2359 in `check_newton.py`. The sampling frequencies are diagnostic checks of exact formulas.
