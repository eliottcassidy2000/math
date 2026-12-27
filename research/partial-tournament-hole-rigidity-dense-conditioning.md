# Exact-count rigidity of partial tournaments beyond sparse holes

A labeled partial tournament on n vertices is uniform with exactly k unordered pairs missing and the orientations of the other pairs independent and fair. Write N=binom(n,2), q=k/N, γ=q²+(1−q)²/2, and u=q²/γ. Uniformly along all sequences with 1≤k and n(1−q)/log n→∞,
```
P(nonrigid) = (1+o(1)) k γ^(n−2) exp(−4(u−q)²/[q(1−q)]).
```
Conditional on a specified transposition being an automorphism, its number of shared missing neighbors is within o(1) in total variation of Bin(n−2,u), even in the exact-count model. This contains the clustered-hole Poisson law at k of order n^(3/2), and adds a nonvanishing probability correction at constant hole density. At q=1/2 the correction is exp(−4/9). The sparse internal-hole mechanism and coefficient extraction appear in the [earlier fixed-hole result](https://github.com/eliottcassidy2000/each-problem/commit/61f2d766beae5b846e0072706cce86f82ca5c0cd).

## Conditioning on the total hole count

Start with the independent-hole model at the stated q. A given swap has probability q γ^(n−2). It requires its internal pair missing; at each outside vertex both incident pairs are missing with conditional probability u, or both are occupied and identically attached, otherwise. The untouched F=N−2n+3 pairs keep their independent original status. Thus conditioned on the swap the total hole count is 1+2Y+Z, with Y∼Bin(n−2,u), Z∼Bin(F,q) independent. The exact-count correction is
```
R = E[g(Y)] / P(Bin(N,q)=k),   g(y)=P(Z=k−1−2y).
```

Put v=q(1−q). If k→∞ in the claimed regime then Nv→∞. Direct algebra gives |u−q|≤C v and u(1−u)≤C v². The mean displacement of k−1−2Y from Fq is 2(n−2)(q−u)+q−1, and its fluctuations, divided by sqrt(Nv), tend to zero in probability. The standardized mean displacement is bounded uniformly. Stirling's formula at a binomial mean plus a bounded multiple of sqrt(Fv) gives a uniform local normal density there whenever Fv→∞: expand the binomial relative entropy to second order, with cubic error O(1/sqrt(Fv)) on bounded windows. The same Stirling bounds at the mode give a uniform O(1/sqrt(Fv)) majorant everywhere. Therefore
```
g(Y)/P(Bin(N,q)=k) − exp(−4(u−q)²/v) → 0 in L¹.
```
Here F/N→1 and the bounded normalized squared displacement divided by two is 4(u−q)²/v+o(1). The exponential is bounded below by a positive absolute constant. Dividing by E[g(Y)] in the Radon–Nikodym factor gives the total variation assertion for Y. If k is bounded, then u=O(N^−2), so Y=0 with probability 1−o(1), and the two relevant masses tend to the equal Poisson(k) masses at k−1 and k. That covers every sequence of k, without needing a Gaussian approximation in the bounded case.

In the earlier subcritical range k=O(n^(3/2)), log(2γ)=−2q+q²+O(q³) and the fixed-total correction tends to one. The displayed result reduces to k 2^(−n+2) exp(−4k/n+4k²/n³+o(1)). For k∼λ n^(3/2), (n−2)u→8λ², yielding the shared-neighbor Poisson limit.

## Larger permutations do not change the answer

For an unordered pair orbit of size ℓ≥2, the iid probability of compatibility with a permutation is bounded above by q^ℓ+2((1−q)/2)^ℓ ≤ γ^(ℓ/2), using the monotonicity of the ℓ-norm of these three probabilities. The first upper bound remains valid when the return swaps the endpoints, since that can only remove orientation choices. A permutation moving m vertices moves at least m(n−m)+binom(m,2)−floor(m/2) unordered pairs. Thus the iid cost for any permutation moving at least three vertices is bounded by
```
Σ_(m=3)^n n^m γ^[m(2n−m−2)/4].
```
For 3≤m≤n/2 the exponent exceeds n−2 by at least mn/30 for large n; for m>n/2 it exceeds n−2 by at least mn/8. Because |log γ| is comparable to 1−q, the sum is γ^(n−2) times a quantity smaller than every fixed inverse power of n in the claimed regime. Conditioning on exactly k holes costs only a polynomial factor, since k is a binomial mode and its probability is at least 1/(N+1). The intersections of distinct swaps imply an automorphism moving at least three vertices, and even summing over all pairs of swaps multiplies this negligible bound by at most N². Summing the single-swap probabilities and using inclusion–exclusion proves the theorem.

This does not cover the transition where the number of visible comparisons per vertex is only of order log n. It does not assume independent holes after conditioning on the fixed total.
