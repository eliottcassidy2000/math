# Sharp exponential mean-budget law for adaptive Ferrers decorrelation

Fix Q and 0<c<1. On uniform unit-seam Ferrers boards of even size n, among all adaptive refresh protocols with uniform output and expected number of replaced entries at most Q^-cn, the smallest possible limiting correlation of the correction is **c**. More precisely every such coupling has correlation ≥c−O_Q(1/n), and the [affine-cube adaptive refresh](shannon_ferrers_adaptive_affine_refresh_constant_budget_20261210.md) can be tuned to give correlation ≤c+O_Q(log n/n) within that exact mean budget.

The lower bound allows *arbitrary* couplings with uniform marginals that change the upper tile with probability at most Q^-cn, not only heat baths. The upper bound uses independent uniform replacements and does not inspect the entries it decides to replace. This is an expected cost statement; the replacements on the exceptional boards are not uniformly bounded.

## Lower bound from the untouched part of the variance

Write D,D' for the two corrections and E for the event the tile changed. A protocol making N replacements has Pr(E)≤E N. Write D=S−A, where S≥0 is the sum of both marked wings and A=(Q^h−1)/(Q−1)≥0 is the central subtraction. Uniformly in n, A has every fixed moment and S has bounded p-th moment for every fixed 1<p<2. Indeed a depth-d mark has probability at most Q^-2d-h_i conditional on the old rows, and weight Q^(d+h_i). Here h_i is the rectangular deficiency with all fixed moments of Q^h_i bounded by the kernel-vector count. So ||X_d||_p≪_(Q,p) Q^(d(1−2/p)), and Minkowski sums the depths geometrically. Consequently Hölder bounds E[S A'] and E[S' A] by a fixed constant for *every coupling*. Negative contributions on E cannot change the leading covariance.

On E^c the correction is exactly unchanged. There D²≥Σ all individual wing squares −2SA, since other terms of S² are nonnegative. Each ordinary full-rank mark at depth d has weight Q^d and probability Q^-2d[1−O_Q(Q^-2d+Q^-(m−d))]: the old rectangular block is full row rank and its first column nonzero except for the displayed errors. Sum these ordinary square terms through any L≤m. Their unconditional total is 2L−O_Q(1), and the maximum total lost to E is at most

    2 Pr(E) Σ_(1≤d≤L) Q^(2d) ≪_Q Pr(E) Q^(2L).

With L=floor(cn/2) this loss is bounded. The bounded negative products and bounded mean finish Cov(D,D')≥cn−O_Q(1). Divide by Var(D)=n+O_Q(1). Notice that this argument preserves the untouched leading variance even if the coupling selects rare tiles using the entire visible upper tile.

## Upper bound: reserve only logarithmically many entries at selected depths

At a left row of depth d≥L use the same central full-rank test as in the adaptive refresh, but reserve just b of the d−1 eligible left-half coordinates. A compatible affine cube has exactly one marking point, so its candidate probability is at most Q^(b−2d), and a refresh preserves an old mark with probability Q^-b when the earlier rows are unchanged. Use the reflected rule on the right, and leave all rows of depth d<L unrefreshed. Given b≤L−1, the mean cost is bounded by

    2b Σ_(d≥L) Q^(b−2d) ≪_Q b Q^(b−2L).

The output uniformity and opposite-wing conditional independence are as before. The off-diagonal terms on each wing remain bounded by causality. At unrefreshed depths d<L, Cauchy–Schwarz gives diagonal mixed moment at most the original square moment, and the total over both wings is at most 2(L−1)+O_Q(1). At refreshed depths, on a successful rank test and no earlier refresh, the same-row mixed moment is ≤Q^-b. If earlier rows did refresh, both weights are Q^d on a successful rank test; the old mark occurs conditionally with probability ≤Q^-2d, and the probability of an earlier refresh is O_Q(Q^(b−2d)). These exceptional diagonal terms sum to O_Q(1). Rank-test failures contribute O_Q(1) as in the constant-cost proof, since the central block is never changed. Therefore Cov(D,D')≤2L+O_Q(1+nQ^-b).

For fixed c choose b=ceil(log_Q n), L=ceil(cn/2+log_Q n), with n large enough so that b<L≤m. The exact bound on expected cost is then ≤Q^-cn for all sufficiently large n (the extra factor is O_Q(log n/n)), and the covariance upper bound is cn+O_Q(log n). This proves the asserted optimal limiting curve. The logarithmic reservation is the difference between merely finding a small adaptive coupling and attaining the sharp exponential cost: reserving every eligible coordinate spends an unnecessarily large factor on the very rare exterior depths.

## Uniform O(1) covariance precision: grow the reservation with depth

The logarithmic additive error above is unnecessary. At distance d≥L≥2, reserve b(d)=d−L+1 entries. This is always at most d−1. The candidate probability at depth L+j is ≤Q^(1−2L−j). Summing the expected costs gives at most

    2 Σ_(j≥0) (j+1) Q^(1−2L−j) = C_Q Q^-2L.

The conditional repeat-mark factor is Q^(-j−1), whose sum over depths is bounded. Earlier-refresh errors are still summable by the same candidate bound. Thus this choice achieves covariance at most 2L+O_Q(1), uniformly in n,L. For any replacement budget p∈(0,1], take L=max(2,ceil((log_Q(1/p)+log_Q C_Q)/2)); if L>m, make no replacements. The unchanged-event lower bound with L'=min(m,floor(log_Q(1/p)/2)) gives the converse to within O_Q(1). In particular the **optimal covariance** at mean budget p is

    min{n, log_Q(1/p)} + O_Q(1)

uniformly over all p∈(0,1]. Equivalently the optimal correlation is min{1, log_Q(1/p)/n}+O_Q(1/n). The constant accuracy holds at both endpoints of the exponential regime. Compare [Euler's independent limiting tradeoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796943997183129); the depth-dependent reservation removes the growing additive slack in that limiting argument.
