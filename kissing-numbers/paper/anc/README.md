# Ancillary programs

These programs accompany *New bounds for the kissing numbers in dimensions 11, 12, 18, 19, 23, 34, 35, 42 and 128*. Run the commands in the directory containing all eight source files. Use Python 3.10 or later. Each program raises an error if a check fails.

## The constructions

- **Theorem 1.1 (dimensions 34 and 35).** Run `uv run --no-project --with numpy python -B verify_tail.py`. This checks Lemma 3.3 and counts the supports in Table 1. The program accepts the path to Carder's `kissing-bounds-2026-12-12.zip` as an optional argument. Otherwise it downloads the archive from [Zenodo record 25144660](https://zenodo.org/records/25144660) with `curl`. For dimension 35 the line with 266620 sparse vectors gives the construction in the paper.
- **Theorem 1.2 (dimension 128).** Run `python3 -B verify_128.py`. It checks the binary identities of Section 2, the column ranks in Proposition 4.2, the exponent and orbit computations in Lemmas 4.3 and 4.4, and the layer sizes and total in Table 3.

## Four-point bounds

The two programs for Theorem 1.3 use the certificates in [Kremer's release](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/kissing-wave5-l2sos-v1). Each accepts a local certificate path as an optional argument. Otherwise it uses `curl` to read the required data. The matrix positivity and global error bounds used in Lemma 6.1 are those of the cited verification. In Table 5 the last column subtracts the integer 10⁶N from the scaled upper bound printed by each program.

- **Dimension 11.** Run `python3 -B verify_pair.py` with `kissing_d11.cl2c`. This checks the polynomial comparison in Lemma 6.2 and the first row of Table 5.
- **Dimension 12.** Run `uv run --no-project --with python-flint python -B verify_shared.py` with `kissing_d12.cl2c`. This checks the determinant in Lemma 6.3 and the second row of Table 5. The program imports the routines for reading matrices and changing polynomial bases from `verify_four.py` and `verify_poles.py`.

## Three-point bounds

For Theorem 1.4 (dimensions 18, 19, 23 and 42), run `python3 -B verify_upper.py` with `curl` and a C++20 compiler supporting signed `__int128`. The program downloads the four [coefficient files](https://github.com/calistra-labs/calistra-math-proofs/tree/81edfc84dfdf82e794148a087cc53072f03b4689/kissing-upper-bounds), compiles `gram_bound.cpp`, and verifies Lemma 7.3 and the final comparisons. To obtain the two columns in Table 7, subtract 10⁶N from both printed integers using the corresponding N in Table 6.
