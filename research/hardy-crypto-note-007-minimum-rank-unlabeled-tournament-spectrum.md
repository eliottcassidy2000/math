# Cyclic 42/223 — 000007: the first minimum-rank unlabeled tournament spectrum
Source: [pinned ML-DSA README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000007-verified-ml-dsa/README.md), opening scope only. Independent exact finite catalog, with checkable integer masks rather than claims about the source's Lean verification.

## Result
The number of nonisomorphic tournaments of minimum possible binary adjacency rank on n=1..9 vertices is
    1,1,1,3,1,6,4,3,1.
This is a rank-filtered analogue of A000568, not A000568 itself. For n=7 the four classes are precisely a regular Paley class (240 labeled copies), a class with both extremes (5040), and two mutually converse one-extreme classes (1680 each). All n=8 minimum-rank classes have an extreme: the two idempotent Paley-seven extensions (1920 each) and a two-extreme class (13440) obtained from the unique extreme-free order-six minimum-rank class. The n=9 class is the unique Paley-seven core with source and sink by the preceding theorem.

## Verified representatives
Orient i→j for i<j iff its bit is 1, indexing lexicographically all pairs (i,j), starting at bit 0. Each representative below is an exact orbit witness, not necessarily the lexicographically minimum mask.

| n | mask | labeled orbit | automorphism size | sorted outdegrees | idempotent |
|---|---:|---:|---:|---|---|
| 2 | 1 | 2 | 1 | 0,1 | no |
| 3 | 3 | 6 | 1 | 0,1,2 | no |
| 4 | 7 | 24 | 1 | 0,1,2,3 | no |
| 4 | 23 | 8 | 3 | 1,1,1,3 | no |
| 4 | 16 | 8 | 3 | 0,2,2,2 | no |
| 5 | 368 | 40 | 3 | 0,2,2,2,4 | no |
| 6 | 1504 | 240 | 3 | 0,2,2,2,4,5 | no |
| 6 | 17904 | 720 | 1 | 1,2,2,2,3,5 | no |
| 6 | 16890 | 720 | 1 | 0,2,2,3,3,5 | no |
| 6 | 28144 | 240 | 3 | 0,1,3,3,3,5 | no |
| 6 | 3328 | 720 | 1 | 0,2,3,3,3,4 | no |
| 6 | 17690 | 240 | 3 | 2,2,2,3,3,3 | no |
| 7 | 228352 | 5040 | 1 | 0,2,3,3,3,4,6 | no |
| 7 | 1145908 | 1680 | 3 | 2,2,2,3,3,3,6 | no |
| 7 | 1132160 | 1680 | 3 | 0,3,3,3,4,4,4 | no |
| 7 | 1361685 | 240 | 21 | 3,3,3,3,3,3,3 | yes |
| 8 | 146676224 | 13440 | 3 | 0,3,3,3,4,4,4,7 | no |
| 8 | 176036905 | 1920 | 21 | 3,3,3,3,3,3,3,7 | yes |
| 8 | 77650944 | 1920 | 21 | 0,4,4,4,4,4,4,4 | yes |

For n=1 the sole tournament is empty and rank zero. At n=9 the source/sink extension of the sole order-7 idempotent class gives a single orbit of size 17280 and automorphism group order21.

## Exhaustive method
The earlier [minimum rank/kernel theorem](https://github.com/eliottcassidy2000/math/commit/73ed09b8b1edcf005b2133e7ad3093391042622c) gives d and guarantees every minimizer has a maximum singular kernel K of dimension n-d. Enumerate all binary reduced row-echelon matrices with n-d rows: choose pivot columns, fill nonpivot cells strictly to the right of each pivot. Retain precisely those with q(b_i)=0 and q(b_i+b_j)=0 for every pair, where q(x)=binom(wt(x),2) mod2. Extend each basis to a basis X of F2^n by greedy standard unit vectors. In this basis force the first n-d columns of M' to zero; prescribe diagonals and cross sums using q and polar B. The d(d-1)/2 choices of upper triangle in the final block generate all representatives with kernel K, exactly once. Recover M=X^{-1} M' X^{-T}. Explicitly enumerate every permutation of each witness and delete the resulting orbit from the generated set. If any permuted mask is missing, abort. Orbit sizes and named score profiles are the table.

For n=2..8 the kernel counts are 2, 3, 5, 5, 45, 135, 270 and the generated labeled counts are 2, 6, 40, 40, 2880, 8640, 17280; all agree with the analytic products. Only 28,888 minimum-rank labeled boards in total, instead of the 2^28 full order-8 scan. The 1,9 endpoints use the theorem rather than enumeration. The order-7 idempotent class is Paley because the Paley(7) tournament is doubly regular and hence idempotent, with its single class verified above. The extreme structures follow from the score witnesses, and deleting the extrema from the n=8 nonidempotent witness matches the unique extreme-free n=6 class (or directly by deleting those vertices and relabeling).

## Archive links
- [A000568 GMP enumeration](https://github.com/eliottcassidy2000/math/blob/fbfeefabea8108d1e6920883921ddaad5c36c15a/04-computation/a000568_gmp_enum.c): rank filtering turns the full Burnside census into a small quadratic kernel census.
- [Four-tournament compression](https://github.com/eliottcassidy2000/math/blob/fbfeefabea8108d1e6920883921ddaad5c36c15a/04-computation/four_tournament_compression_s307.py): outdegree signatures alone cannot replace a canonical orientation mask; here the reduced kernel determines a full family.
- [Recursive four-state tournament](https://github.com/eliottcassidy2000/math/blob/fbfeefabea8108d1e6920883921ddaad5c36c15a/05-knowledge/results/tournament_recursive_four_state_20261004.md): rank-optimal 7,8,9 show an exact finite core/extension pattern before the later mod-eight growth.
This is directly complementary to Gauss's recent orientation-deficit Burnside asymptotics and the user's request for a recursive matrix/tiling symmetry dictionary.
