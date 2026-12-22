# Why the search is complete

This file explains why, if the programs are correct and every starting shape is finished with no grid found, no grid exists. It follows program 1 (`src/rowsearch.c`) and then says how program 2 (`src/second.cpp`) differs.

A **grid** is a matrix of 0s and 1s. A grid is **K33-free** if it has no 3×3 all-ones submatrix, that is, no three rows with three common columns. Two grids are **copies** of each other if one becomes the other by reordering rows and reordering columns. The **weight** of a row or column is its number of ones.

The search looks for an m×n K33-free grid with exactly T ones, every row weight at least rmin and every column weight at least cmin. Call such a grid **valid**.

## 1. Reduction

**14×20.** Suppose a 14×20 K33-free grid has more than 133 ones. Deleting ones keeps it K33-free, so there is one, X, with exactly 134.

- If a row of X had weight at most 8, deleting that row would leave a 13×20 K33-free grid with at least 126 ones. This contradicts z(13,20) ≤ 125. So every row has weight at least 9.
- If a column of X had weight at most 5, deleting that column would leave a 14×19 K33-free grid with at least 129 ones. This contradicts z(14,19) ≤ 128. So every column has weight at least 6.

So it is enough to show that no valid grid exists with m=14, n=20, T=134, rmin=9, cmin=6.

**13×20.** In the same way, z(13,20) ≤ 125 follows if no valid grid exists with m=13, n=20, T=126, rmin=6 (since z(12,20) ≤ 120) and cmin=6 (since z(13,19) ≤ 120).

## 2. The removable row

Let Y be any grid with k rows. Write t(a,b) for the number of columns that rows a and b share, w(a) for the weight of row a, and d(c) for the weight of column c in Y.

The program gives each row of least weight a pair of numbers (K1, K2). G1, G2 and H1 are fixed tables of pseudo-random numbers, `mix` is a fixed function, and all sums are taken modulo 2^64.

- For a row a of least weight: K1(a) is the sum of G1[w(b)][t(a,b)] over the other rows b, plus the sum of H1[d(c)] over the columns c of row a.
- For a heavier row b: K1(b) is the sum of G1[w(b')][t(b,b')] over the other rows b', plus w(b).
- For a row a of least weight: K2(a) is the sum of mix(K1(b) + G2[t(a,b)]) over the other rows b.

A **removable row** of Y is a row of least weight whose pair (K1, K2) is the largest, comparing K1 first. Every grid with at least one row has a removable row.

These numbers are built only from weights and intersection sizes, and sums do not depend on order. So **if Y' is a copy of Y, a row and its image get the same pair**. A collision between hash values can only make two rows tie. It cannot break this property. All tied rows count as removable.

The program accepts a new row r added to a grid M only if r is a removable row of M+r. (It computes K2, and K1 of the heavier rows, only when K1 does not already decide.)

## 3. The chain of a valid grid

Let X be a valid grid. Put X_m = X, and let X_{k−1} be X_k with one removable row deleted, down to X_0, the empty grid. Each step deletes a row of least weight. So when the rows of X_k are listed in the reverse order of deletion, their weights never increase.

**Claim.** For each k < m the search visits a partial grid M that is a copy of X_k, with rows in non-increasing order of weight. At k = m it reports a copy of X.

The proof is by induction on k. The case k = 0 is the empty grid. Let M be a visited copy of X_{k−1}. The column reordering that takes X_{k−1} to M takes the deleted row of X_k to a row r, and M+r is a copy of X_k. We check that the search does not reject r.

1. **Weight.** Let s = m−k+1 be the number of rows still to come, counting r, and R = T − (ones in M) the number of ones still to come. The weight w of r is at most the weight of the last row of M, and at least rmin. All later rows have weight at most w, so s·w ≥ R. The other s−1 rows have weight at least rmin, so w ≤ R − rmin·(s−1). These are the only weight limits used.
2. **Identical columns.** Exchanging two identical columns of M does not change M. So we may exchange them until, in every class of identical columns, the ones of r are in the lowest-numbered columns. The program tries only such rows, and this loses nothing.
3. **Candidate list.** The program does not try every row. It keeps a list from which it removes a row only if the row (a) has three common columns with two rows already placed, or (b) lacks a column that needs a one in every remaining row, or (c) uses a column that can take no more ones. No later row of a valid completion does any of these. A child's list is taken from its parent's list and includes all rows of the same weight as the last row, so repeated rows are possible.
4. **Removable row.** The removable property is the same for copies (section 2), so r passes this test in M+r.
5. **Pruning.** M+r is a copy of X_k, which is part of a valid grid. So it passes every necessary condition of section 5.

So M+r is visited. For the last row (k = m) the program ignores the result of the removable-row test and reports the grid if the column minimums and the total are met. This proves the claim. ∎

## 4. Duplicates and starting shapes

For the first 5 rows, the program keeps exactly one grid from each set of copies. It does this with a canonical form: over all row orders that keep the weights non-increasing, take the columns as binary numbers, sort them, and keep the smallest result. Grids with the same form are copies, so replacing a copy of X_k by another copy does not affect the induction. No graph isomorphism library is used.

Beyond 5 rows there is no explicit deduplication. Because all ties in section 2 are kept, the same grid may be visited more than once. This costs time, but nothing is missed.

The 5-row grids that survive are the **starting shapes**. Each is searched independently. The argument needs **every starting shape to be finished**, which `verify_data.py` checks in the recorded runs and `run.py` checks in a new run.

## 5. The pruning rules

Take a partial grid with k rows, and let s = m−k be the number of rows still to come. In any valid completion, let y(c) be the number of ones that column c gets in those s rows. Then lo(c) ≤ y(c) ≤ hi(c), where lo(c) = max(0, cmin − d(c)) and hi(c) = min(m − d(c), s), and the y(c) add up to R = T − (ones so far).

**Rule 1: every column can still reach cmin.** We need lo(c) ≤ hi(c) for every c, and the sum of lo(c) ≤ R ≤ the sum of hi(c). This is immediate from the line above.

**Rule 2: two earlier rows a, b.** A later row has at most 2 ones in the common columns of a and b, or the three rows would have three common columns. So the sum of y(c) over those columns is at most 2s. Hence the sum of lo(c) over them must be at most 2s.

**Rule 3: one earlier row, and later rows only.**

- Take an earlier row a. Two later rows together with a share at most 2 columns. There are C(s,2) pairs of later rows. So the sum of C(y(c),2) over the columns of a is at most 2·C(s,2) = s(s−1). Hence the same sum with lo(c) must be at most s(s−1).
- Three later rows share at most 2 columns. So the sum of C(y(c),3) over all columns is at most 2·C(s,3).

(Here C(x,j) is the binomial coefficient, 0 if x < j.)

**Weighted sums.** Each of the following counts pairs (column, three rows) with ones in all three places, where at least one of the three rows is a later row.

| count | left side | at most |
|---|---|---|
| two earlier rows, one later | sum of C(d(c),2)·y(c) | P = sum over pairs a,b of min(2s, sum of hi(c) over their common columns) |
| one earlier row, two later | sum of d(c)·C(y(c),2) | k·s(s−1) |
| three later | sum of C(y(c),3) | s(s−1)(s−2)/3 |

So for any weights A, B, C ≥ 0, A times the first left side plus B times the second plus C times the third is at most A·P + B·k·s(s−1) + C·s(s−1)(s−2)/3. The program computes the **smallest** value of the left side over all y with lo(c) ≤ y(c) ≤ hi(c) and sum R. If even that is too large, no completion exists. The smallest value is found by starting at y = lo and adding one unit at a time where it is cheapest. This is correct because the cost of each further unit in a column never decreases. The program uses (A,B,C) = (1,0,0), (1,1,1), (0,1,1) and (2,1,1).

When s = 0 only rule 1 is applied.

## 6. The unused option

`rowsearch.c` has an option `prof=1` that restricts the column weights to certain cases for 14×20 with 134 ones. It depends on results obtained elsewhere. **It is not part of this proof.** All runs claimed here use `prof=0`, and `run.py` and `check.py` always pass 0.

## 7. Program 2

`second.cpp` was written separately and uses the same overall plan. The argument of sections 3 and 4 applies with these differences.

- **Removable row.** A row of least weight with the largest value of (sum of t², sum of t³ over the other rows; sum of d(c)² over its columns). These are plain integer sums, again the same for copies, and all ties are kept. The test is also applied to the last row.
- **Identical columns.** The ones of a new row go to the highest-numbered columns of each class.
- **Starting shapes.** Deduplicated by a set of canonical strings, again over row orders that keep the weights non-increasing.
- **Pruning.** Each column can still reach cmin, and the number of remaining ones fits (rule 1, with R ≤ n·s as the upper limit). Rule 2. Then two counts: the old-pair count is bounded by P' = sum over pairs a,b of min(2, number of common columns)·s, and the total of all three counts is bounded by P' + k·s(s−1) + s(s−1)(s−2)/3. Both minimums are found by taking the cheapest units. The per-row form of rule 3 is not used.
- No vector instructions, and no column cases.

## 8. What this argument does not cover

It is an argument about the method. It does not prove that the C and C++ code does exactly what is described, and it takes the upper bounds in section 1 as given. See "What is not claimed" in [README.md](README.md).
