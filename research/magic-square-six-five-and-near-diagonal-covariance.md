# Where 6 and 5 come from in the magic-square count, and when the diagonal estimate changes

In [Counting normal magic squares and sampling them exactly in polynomial expected time](https://hexagonmath.org/pdf/2612.02747), Thm. 1 and §§1–2, the two numbers in the asymptotic play different roles. Put N=n². One entry chosen uniformly from 1,…,N has variance (N²−1)/12. On the centered cell-weight space, sampling without replacement gives the exact covariance multiplier τ²=N(N+1)/12. One row has n positions, so the central quadratic scale is
```
2π n τ² = (π/6)n^5(1+n^−2).
```
**5=4+1:** a label has variance of order (n²)²=n⁴ and a line has n positions. **6=12/2:** 12 is the uniform-label variance denominator and 2π is the Gaussian normalization. The two row/column sums of line equations are redundant after fixing the total, so the row/column rank is 2n−2; the two diagonals restore rank 2n. Each measured direction gets the Gaussian square-root factor. The row and column Gram determinants, and the diagonal determinant, leave the extra n; the fourth-cumulant computation provides the separate e^−1, not another degree or line count. The source’s limit uses the uniform population’s fourth moment 9/5, the finite-permutation correction, and the Gaussian limits P₂/n→2 and P₄→12. Substitution gives [12(9/5−3)+12(1−9/5)]/24=−1.

## One twist in the diagonal chart changes the scale without changing rank

Use any two distinct permutation transversals A,B in place of the diagonals, and put s=|A∩B|. With the centered weights of the two line sums, their Gram block is
```
[[n−1, s−1], [s−1, n−1]].
```
Each is orthogonal to centered row and column weights, as it uses one cell from each row and column. The eigenvalues are n−s and n+s−2. The exact Gaussian diagonal-to-semimagic density **factor** is therefore
```
1 / (2π τ² sqrt((n−s)(n+s−2))).
```
For main and anti-diagonal, s is zero or one, which recovers the source’s factor and its limit 6/(πn⁵). If B swaps two positions of the main matching while leaving all others fixed, s=n−2. The two constraints still have rank two, but the determinant drops from order n² to order n. The Gaussian density at the center is larger by about √n/2, even before asking for a local limit. Concretely choose B to swap columns 0 and 1 of the main matching. The small-variance direction is exactly the four-cell relation
```
X₀₀ + X₁₁ = X₀₁ + X₁₀.
```

There is no hidden lattice-index change in these examples for n≥5. Integer differences of single-cell incidence columns generate the anchored row/column group. A rectangle's alternating sum of incidences changes neither rows nor columns. For main and anti-diagonal, rows {0,1} and columns {0,2} give diagonal pair (1,0); column reflection gives the other coordinate. For the swapped matching, rows {0,2} and columns {0,3} give (1,0); columns {1,3} give (0,1). These are unit generators of the remaining lattice in both examples.

## The narrow direction is exactly non-Gaussian at the target

For four ordered distinct random labels in [N], put plus signs on two positions and minus on the other two. Let k_t count unordered distinct pairs of sum t. Two different pairs of the same sum are automatically disjoint. The exact probability of zero defect is 4∑ₜ k_t(k_t−1)/(N)_4, since either pair can be the plus pair and its two internal orders are free. For N=2m the counts comprise four copies of each 1,…,m−1 and one copy of m. For N=2m+1 there are three copies of m instead. The result for N≥4 is
```
(2N−5)/(3(N−1)(N−3))    N even,
(2N−1)/(3N(N−2))        N odd.
```
Both are asymptotic to 2/(3N). The one-dimensional Gaussian density at zero using the exact variance 4τ² would instead give √(3/(2π))/N. Thus a rank-two, lattice-saturated diagonal pair can have a thin direction with a genuinely different local law. These are **unconditioned four-label probabilities**. They do not establish an asymptotic after imposing the row, column, and remaining diagonal equations; the preprint’s Fourier theorem for the standard diagonals is not extended here.

The [perpendicular tournament tilings](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/05-knowledge/results/hardy_overlapping_tilings_perpendicular_seams_20261212.md) likewise retain how the same port count is glued; here the marked matching overlap changes the Gram scale while leaving rank fixed. The [modular magic-square CRT chart](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/05-knowledge/results/session57_square_sum_magic_paths_20261025/inheritance/sources/S08.md) retains equality wiring for a different sample space (square residues, not permutations). The pair-sum count uses the same interval counting mechanism as the archive’s [Schur triple calculation](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/01-canon/theorems/LEM-015-interval-maximizes-schur-triples.md), but counts ordered two-pair collisions rather than triples. The six flags in the Beal preprint and the level-five flag symmetry are not explanations of this Gaussian 6 or exponent 5.
