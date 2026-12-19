# The optimized ordinary height budget has an exact signed Sinkhorn gap

In the [ordinary square sector of the source transport](https://github.com/eliottcassidy2000/math/blob/d12730d2c9f627beb9ff2ddfd82c7762fa4da9c2/research/absolute-shtuka-source-height-transport-determinant-entropy.md), let B be the one marked invertible n-by-n matrix. Let F(W)=Σ W_ij log|B_ij|−Σ W_ij log W_ij for feasible doubly stochastic W on its nonzero support. The optimizing transport yields a sign-sensitive gap identity, not just the inequality log|det B|≤F(W) for some W.

Remove entries that occur in no supported permutation; they are used by neither determinant nor permanent, and the decomposition of a doubly stochastic matrix into permutation matrices shows that every feasible transport already vanishes there. On the remaining support there is a feasible matrix positive on every edge, by averaging supported permutations. The strictly concave F has a unique maximizer S, positive on this effective support: if an effective entry were zero, mixing in that positive feasible matrix would gain order −t log t there against O(t) losses at positive entries. At an interior maximizer, the gradient is a sum of row and column multipliers, giving S_ij=r_i |B_ij| c_j for positive row/column factors. Multipliers may have a separate gauge on each bipartite component; S itself is unique.

For every feasible W the difference is exactly the relative entropy
```
F(S)−F(W) = Σ W_ij log(W_ij/S_ij).
```
The formula follows by substituting the scaling: row and column constraints cancel all multiplier terms. If T is S with the original entrywise signs of B, then cancellation and the entropic overcount separate:
```
F(S) = −Σ log r_i − Σ log c_j
F(S)−log|det B| = −log|det T|
                  = −log per S + log(per |B| / |det B|).
```

Here per S is literally the probability that independent row choices according to S land in distinct columns. Their conditional joint law P on that event is exactly the original matching Gibbs law: row/column scaling multiplies every matching weight by the same number. Thus the sign-free loss −log per S has the exact split
```
D(P || independent S rows)
   = [Σ H(P_i)−H(P)] + Σ D(P_i || S_i).
```
The first summand is dependence between the conditioned rows; the second is the cost of using those conditioned marginals instead of the optimal transport. This distinguishes the feasible Gibbs-marginal witness from the optimal entropy budget.

By the [van der Waerden bound (Gurvits's proof)](https://arxiv.org/abs/math/0504397), the sign-free loss lies in [0,log(n^n/n!)], sharp at a permutation matrix and the uniform doubly stochastic matrix respectively. The full gap including cancellation is not bounded by that interval. The whole bound is exact only when the effective support has a unique perfect matching: equality forces per S=1, i.e. independent rows never collide, so their supports are disjoint and each must be a singleton. Conversely a unique effective matching gives both losses zero. These identities are for the ordinary integral square reconstruction and do not establish the arithmetic height axiom or apply automatically to source nonintegral quotas.
