# A new upper bound: z(14,20;3,3) ≤ 133

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25520098.svg)](https://doi.org/10.5281/zenodo.25520098)

This repository contains a computer proof that no 14×20 matrix of 0s and 1s with 134 ones is free of 3×3 all-ones submatrices. So z(14,20;3,3) ≤ 133, improving the previous upper bound of 134. With the known lower bound, **131 ≤ z(14,20;3,3) ≤ 133**.

The proof uses earlier upper bounds by other authors ([listed here](#what-the-result-depends-on)) and relies on the search programs being correct. It has no machine-checkable certificate, and no independent person has reviewed it yet. See [What is not claimed](#what-is-not-claimed).

## Definition

z(14,20;3,3) is the largest number of 1s in a 14×20 matrix of 0s and 1s with no 3×3 all-ones submatrix. The 3 rows and 3 columns of the submatrix can be any rows and columns. They don't have to be next to each other.

## Prior bounds

- **131 ≤ z(14,20;3,3) ≤ 134** is from [joaoamaro70/zarankiewicz](https://github.com/joaoamaro70/zarankiewicz). The grid with 131 ones is [results/Z_14_20.txt](https://github.com/joaoamaro70/zarankiewicz/blob/main/results/Z_14_20.txt) there. It is not copied here. The first grid with 131 ones that we know of is older: B. Borsik, [Z14_20_3_3_131.txt](https://github.com/balazsborsik/Zarankiewicz/blob/main/output/K33/graphs/Z14_20_3_3_131.txt), published in October 2025. (Added on 26 December 2026.)

## How the proof works

A matrix with more than 134 ones can be reduced to exactly 134 by deleting ones. In such a matrix every row has at least 9 ones, because z(13,20) ≤ 125, and every column has at least 6, because z(14,19) ≤ 128.

The programs search all such matrices:

- Rows are added one at a time, in non-increasing order of weight (number of ones).
- Canonical augmentation (McKay): a partial grid is kept only if its last row is an allowed removable row. All ties are kept, so duplicates are possible but nothing is missed.
- New rows are tried up to exchanging identical columns.
- The first 5 rows are deduplicated exactly, by a canonical form. These 5-row grids are the starting shapes.

Branches are cut only by necessary conditions. With s rows still to come:

1. Every column can still reach 6 ones.
2. For two earlier rows, the later rows add at most 2s ones in their common columns.
3. For one earlier row, pairs of later rows give at most s(s−1) incidences in its columns. Triples of later rows give at most 2·C(s,3). Weighted sums of such counts are also used.

The full argument is in [PROOF.md](PROOF.md).

## The runs

Both on one laptop (Intel Core Ultra 7 258V, 6 processes).

| | program 1 | program 2 |
|---|---|---|
| source | [src/rowsearch.c](src/rowsearch.c) | [src/second.cpp](src/second.cpp) |
| starting shapes | 272,880 | 287,300 |
| rows tried | 12,262,642,748 | 13,998,268,658 |
| grids found | **0** | **0** |
| CPU-hours | 2.60 | 2.48 |
| wall time | 26.6 min | 26.1 min |

In both runs every starting shape was finished exactly once. Program 2 was written separately and uses fewer pruning rules. The shape counts differ because the two programs prune differently: they use different rules and choose the removable row differently. `rowsearch.c` also has an option `prof=1` that is not used for this result.

The per-shape records are in [data/](data/).

## What the result depends on

| input | source |
|---|---|
| z(14,19) ≤ 128 | S. Iordanis, https://doi.org/10.5281/zenodo.24514126 |
| z(13,19) ≤ 120 (in fact = 120) | S. Iordanis, same record; also O. Fedorenko, https://doi.org/10.5281/zenodo.23637633 |
| z(12,20) ≤ 120 (in fact = 120) | K. Afrasyab, [arXiv:2608.08154](https://arxiv.org/abs/2608.08154); it also follows from z(12,18) ≤ 108, S. Hou, [arXiv:2608.08549](https://arxiv.org/abs/2608.08549) |

As far as we know, these inputs are preprints or deposits, not peer reviewed.

The bound z(13,20) ≤ 125 is also used. We re-proved it with program 1: there is no 13×20 grid with 126 ones (rows ≥ 6 since z(12,20) ≤ 120, columns ≥ 6 since z(13,19) ≤ 120; 47,889 starting shapes, 0 grids, 0.11 CPU-hours). The equality z(13,20) = 125 was first obtained by [joaoamaro70](https://github.com/joaoamaro70/zarankiewicz).

## How to check it

To check that the records are complete and add up to the numbers above (Python 3 only):

```
python verify_data.py
```

To build the programs and run the tests (a C and C++ compiler; program 1 needs a processor with AVX2. Without it, add `--program 2` to each command):

```
python run.py build
python check.py
python check.py --program 2
```

To repeat the runs:

```
python run.py 13x20 --jobs 6
python run.py 14x20 --jobs 6
python run.py 14x20 --program 2 --jobs 6
```

`run.py` checks that every starting shape was finished exactly once, prints any grid found, and compares the counts for each shape with `data/`.

## Tests of the programs

- Both programs give exactly the same classes of grids as a separate brute force on 16 small sizes.
- Both reproduce z(8,9) = 45, z(10,11) = 64, z(11,17) ≤ 96, z(12,17) = 103 and z(12,18) ≤ 108. These checks use row and column minimums taken from known smaller values.
- For the 103-one 12×17 case, every grid found had the same invariants. This is consistent with the known uniqueness, but it is not a proof of it.
- The pruning rules of `rowsearch.c` never rejected the known 131-one 14×20 grid in 2,000 shuffled copies (run with 131 ones, rows ≥ 6, columns ≥ 3).

## Consequences

Each follows by deleting a lightest line (row or column).

- **z(14,21;3,3) ≤ 139** (was 140). With 140 ones, some column of the 21 has at most ⌊140/21⌋ = 6. Deleting it leaves at least 134 ones in 14×20.
- **z(14,22;3,3) ≤ 145** (was 146). With 146 ones, some column of the 22 has at most ⌊146/22⌋ = 6. Deleting it leaves at least 140 ones in 14×21.
- **z(15,21;3,3) ≤ 148** (was 149). With 149 ones, some row of the 15 has at most ⌊149/15⌋ = 9. Deleting it leaves at least 140 ones in 14×21.

The previous values 140 and 146 are from the table of [joaoamaro70](https://github.com/joaoamaro70/zarankiewicz), and 149 is from S. Iordanis, https://doi.org/10.5281/zenodo.25012034.

## What is not claimed

- **Not an exact value.** 132 and 133 remain open.
- **No certificate.** No machine-checkable certificate is produced. The proof relies on the programs being correct.
- **Not fully independent programs.** Both programs were written by the same author with the same overall plan.
- **Not reviewed.** No independent person has reviewed the proof yet.

## Credit

Row-by-row orderly generation for this problem, and a partial run of exactly this case (9 of 120 parts), is by J. Amaro ([joaoamaro70/zarankiewicz](https://github.com/joaoamaro70/zarankiewicz), `approaches/orderly`). No code of theirs is used.

## Sources checked

Checked on 21 December 2026. No 14×20 upper bound below 134 was found.

- [joaoamaro70/zarankiewicz](https://github.com/joaoamaro70/zarankiewicz): files and issues
- [iscottyd/zarankiewicz](https://github.com/iscottyd/zarankiewicz) and [bardly123jsbn/zarankiewicz-k33-records](https://github.com/bardly123jsbn/zarankiewicz-k33-records)
- Recent Zenodo records, a GitHub search and a web search

## AI assistance

Both programs, and the written argument, were produced with the help of Claude Code (Anthropic).

## Author

Son Le, Undergraduate, University of California, Santa Cruz

## Citation

Son Le (2026). *A new upper bound for the Zarankiewicz number z(14,20;3,3)* (version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25520098

## License

[MIT](LICENSE)
