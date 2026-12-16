# Magic squares: the 6, the 5, and what changing the marked diagonal actually changes

The [Hexagon preprint, Thm. 1 and §§1–2](https://hexagonmath.org/pdf/2612.02747v1) gives for **labeled normal** squares, with N=n² and S_n the row-and-column-only count,
```
M_n ~ (N! / e) · n · (6/π)^n · n^(−5n),
S_n ~ (N! / e) · n · (2πnτ²)^(1−n),   τ²=N(N+1)/12.
```
In particular the prefactor is n/e, not 1/(en). This note tracks which 5 and 6 are structural and gives exact finite transfers. It does not reprove the paper's local limit theorem or its sampler.

## What produces 6 and 5

The population {1,…,N} has variance σ²=(N²−1)/12; the centered sampling-without-replacement variance factor is τ²=Nσ²/(N−1). One line samples n entries with range n². Thus the line's variance scale is n·(n²)²=n⁵. The Gaussian factor is precisely
```
2πnτ² = (π/6)n⁵(1+n^(−2)).
```
So 5=1+2·2 measures line length and the squared label scale, while 6=12/2 uses the uniform interval variance and Gaussian normalization. The two anchors remove two row/column equations, leaving 2n−2 independent margin constraints; two transverse diagonals restore 2n. Hence 2n square-root factors give n^(−5n). The margin Gram determinant contributes the separate n prefactor in the chosen lattice coordinates. The two principal diagonal constraints together cost 6/(πn⁵) asymptotically relative to semimagic squares.

A **different 5** enters the paper's fourth cumulant. The limiting standardized uniform population has fourth moment 9/5 because its fourth-power integral over [−1,1] has the factor 1/5. The two cumulant contributions −3/5 and −2/5 sum to −1, giving e^(−1), not the exponent −5n. This is a normalization distinction too: scaling every label by an integer c multiplies both the standard deviation and lattice spacing by c, leaving the count unchanged, so replacing the variance in a Gaussian density without also replacing the lattice would give the wrong conclusion.

Beal's six flags arise from two triangles and a cubic cover, not population variance. Its threshold p≥5 comes from charging 2 and 3 separately, not the n² label scale. These are useful counterexamples to identifying shared numerals. The meaningful algebraic thread is the [marked diagonal/anti-diagonal exchange atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/b2d88d737ae784cc79e4ebc3e33e2be14a5cfcd8): a coordinate reversal can turn either single diagonal into the other, but their *relative matching* demands an additional read.

## Exact covariance for any two marked matchings

A transversal P chooses one cell in each row and column. Write L_P for the sum of its entries, W_P for its indicator minus 1/n in every cell, and c=|P∩Q| for a pair. The Gram entries are ⟨W_P,W_P⟩=n−1 and ⟨W_P,W_Q⟩=c−1, and both W's are orthogonal to all row and column reads. This extends the principal-diagonal Gram calculation in the preprint. The exact covariance **in a uniform normal semimagic square**, whenever this class is nonempty, is
```
Cov(L_P,L_Q | all margins) = [n²σ²/(n−1)²] · (c−1).
```
Indeed independent row and column permutations preserve the semimagic sample space, and make each cell marginal uniform (each label appears once). The exact centered margin constraints then force the covariance of distinct cells in a row or column to be −σ²/(n−1), and that of cells differing in both coordinates to be σ²/(n−1)². This is precisely n²σ²/(n−1)² times the orthogonal projector to zero margins. This conditional covariance is an exact finite identity; it is not an assumption that semimagic entries are independent or Gaussian.

The pair Gram determinant is (n−c)(n+c−2). The main diagonals have c=0 (even n) or 1 (odd n), explaining the paper’s marked distinction. Compare nearly coincident diagonals: if c=n−r with fixed r≥2, the determinant is r(2n−r−2), not of order n². The variance of the sum direction is still of order n⁵, but the variance of the **difference** is exactly 2r·n²σ²/(n−1)², of order n⁴. A Gaussian estimate would then suggest an n^(−9/2) penalty rather than n^(−5). That estimate for nearly coincident constraints is **not proved here**: finite covariance does not imply a local limit theorem.

## Exact rectangle and exact lattice tests

A swap of two partners in a transversal changes its marked sum by the 2×2 alternating sum. This is literally the elementary exchange in the [tournament–matrix dictionary](https://github.com/eliottcassidy2000/math/commit/968f25b5fec11ec640c4c68f471f8d262d12cfb9). Before imposing margins, the probability that such a swap preserves the sum of four distinct uniformly sampled labels is exactly
```
(2N−5)/(3(N−1)(N−3))  for N even,
(2N−1)/(3N(N−2))      for N odd.
```
Indeed for each sum s take the number h_s of unordered distinct label pairs with that sum. Distinct pairs of equal sum cannot share one label, so there are 4 Σ_s h_s(h_s−1) ordered quadruples. For N=2m, the levels h=1,…,m−1 occur four times and m occurs once; for N=2m+1, m occurs three times. Dividing by N(N−1)(N−2)(N−3) gives the formula. It is asymptotic to 2/(3n²), confirming the n² scale of the swapped contrast in the **unconditional** model; it is not a conditional all-margins probability. Exhaustively checked for 4≤N≤12.

For the **integral zero-margin lattice**, let H be the bipartite graph of cells not in the union of the marked transversals. The row/column imbalances caused by prescribed marked entries can be repaired by integers on H iff each connected component has net signed imbalance zero. Necessity is summation; sufficiency follows by routing the integer imbalances along a spanning tree and removing leaves. In particular if H is connected, every prescription of marked entries extends in this lattice. For k transversals with k<n/2 the complementary graph has minimum degree at least n−k>n/2 on both shores, hence is connected. The cutoff is sharp for arbitrary marked-cell freedom: at n=2m, use the m matching shifts partitioning two cross blocks of size m×m; the complement is two separate K_(m,m)’s. For just two distinct transversals at n≥5, choose one private cell in each; their sums therefore have the full Z² lattice, even when the real covariance is almost singular. This concerns the signed lattice, not completion by distinct positive labels.

That is the reusable distinction: **loss of real variance scale**, **loss of independent integer directions**, and **non-Gaussian correction** are three different effects. Here the first is controlled by the relative matching, the second by the unmarked repair graph, and the third by the fourth cumulant.
