# Sharp connectivity threshold for many tournament derivative charts

Ordered session 198/223 · directory 000157-rigid-matrices-np-oracle (manifest-only scope). Generalization of 156's pairing-versus-cubic threshold.

Use t≥2 independent cyclic charts on n=bk vertices, each with k blocks of size b≥2, observing the k-th row derivative for k a power of two. The first chart can be fixed. Join the t residue partitions into their common equivalence relation. If its component count is c, the tournament fibre is exactly 2^binom(c,2) by 155. Full recovery is connectivity.

For any subset of j first-chart blocks, the chance it is a union of j blocks in a random further chart is exactly binom(k,j)/binom(bk,bj) by exchangeability. Every disconnection has such a union with 1≤j≤k/2. Thus
P_fail ≤ Σ_{j≤k/2} binom(k,j)^t / binom(bk,bj)^(t−1).
Put h=(b−1)(t−1)−1=b(t−1)−t. If h≥1 the j≥2 contribution is O(k^−2h): use binom(bk,bj)≥binom(k,j)^b and separate j=2 from j≥3, bounding the latter by k·binom(k,3)^−h=O(k^−2h).

The j=1 term counts common identical blocks across all charts. Its expectation is
E Z=k·(k/binom(bk,b))^(t−1) ~ (b!/b^b)^(t−1) k^−h.
The expected number of pairs of common blocks is O(k^−2h), since for distinct given first blocks the probability in one further chart is (k/binom(bk,b))·((k−1)/binom(bk−b,b)). Bonferroni lower bounds P(Z≥1)≥EZ−E binom(Z,2). Combined with the upper bound,
P_fail = k(k/binom(bk,b))^(t−1)+O(k^−2h),
and almost every failure consists of one isolated shared block, with all other blocks in a single connected component. For fixed b,t with h≥1, this is an exact leading tariff. The exceptional h=0 is precisely b=t=2 (the matching seam law), where full recovery probability decays ~√π/(2√k).

Two concrete routes out of the degree-two obstruction: (b,t)=(3,2) gives failure ~ (2/9)/k; (2,3) gives failure ~1/(4k). In both cases the rare leading failure has c=2, hence exactly one hidden tournament edge bit. For (5,2), failure ~ (24/625)/k³. The 3→5 transition produces a real cubic gain, contrasting the one-more-chart route. This bridges the previous Petersen switching partner clock, degree 2/3 Moore distinction, and the old 3/5 tiling/Fermat size theme with explicit constants. No global Moore or Gilbreath assertion is made.