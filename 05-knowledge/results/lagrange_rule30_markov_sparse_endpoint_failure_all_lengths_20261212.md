# Sparse memory-two Rule 30 fibers force an interior first query at every length

**Proved.** In a free interval of n≥3 sites for the single OR mask on a positive homogeneous memory-two Markov row, the conditional law is an isolated-zero gas with two parameters: λ for each free zero, η for each pair of consecutive zeros separated by exactly one one (including pairs with the fixed outside zeros). For every fixed 0<η<1, all optimal literal-query trees start in the interior for all sufficiently small positive λ. More precisely the best endpoint-first tree costs
$$
(1-\eta)\lambda+O_n(\lambda^2)
$$
more than unrestricted optimization. This extends [the three-site memory-two example](https://github.com/eliottcassidy2000/math/commit/d23354b4298e5c61d829b7b9a15b75cc205aff6b) and [the independent calculation](https://github.com/eliottcassidy2000/math/commit/06efc772817efad17a3211a4d4230accc0f04309) to every length, in a specified dilute regime. It does **not** assert endpoint optimality for η>1 away from that regime.

## Deriving the conditional gas

Let a,b,c be the probabilities of appending 1 after contexts 01,10,11. In the guarded interval 001 [free bits] 100, consider successive zeros between the fixed zero just before the left boundary 1 and the fixed zero just after the right boundary 1. The number ℓ of ones between these zeros is at least one. Starting from context 10 (just arriving at a zero), the weight through the next zero is b(1−a) for ℓ=1 and ba c^(ℓ−2)(1−c) for ℓ≥2. Thus the gap weight is C c^ℓ times η if ℓ=1, where
$$
C=ba(1-c)/c^2,\quad
\eta=c(1-a)/(a(1-c)),\quad
\lambda=C/c.
$$
With k free zeros and s short gaps the total weight differs from λ^kη^s by a factor independent of the free word: there are k+1 gaps and n+2−k ones. At the first guard only, the initial b is replaced by P(1|00), which is a common factor. The last extra pinned zero also contributes the same factor in every case. Fix c∈(0,1) and set a=c/[c+η(1−c)], then taking b small and positive realizes any sufficiently small λ. The fourth transition, after 00, can be any positive probability below one; it does not affect this conditional law. When η=1 the interaction disappears exactly and this is the [weighted Fibonacci fiber](https://github.com/eliottcassidy2000/math/commit/a60016288e12dc13f0a3444d7affb5b1b376ab88), whether or not the underlying source itself has memory two.

## Reading the first-order Bellman cost from a directed path

The all-ones input forces every site to be read, since flipping any one of them to zero is consistent with the mask. Hence any exact tree has an all-ones traversal order σ of the n sites. The configurations with one zero have unnormalized weights λw_i, with w_1=w_n=η and all other w_i=1. Given a singleton zero at i, the tree follows σ up to its first visit to i. Afterwards the only sites that can be skipped are the zero's neighbors, and only if they had not been read already. Every other unread site can independently be changed to zero without violating the mask or the answers, so it still needs a read for an exact reconstruction. Conversely a priority scan using σ and skipping only forced neighbors attains these savings on all singleton configurations simultaneously.

Therefore the optimal first-order saving over n reads for a prescribed σ is
$$
\lambda\sum_{\{i,i+1\}} w_{\text{earlier member of the edge in }\sigma}
+O_n(\lambda^2).
$$
Configurations with at least two zeros contribute only O_n(λ²), uniformly over all trees, and the partition function is 1+O_n(λ). The expression is a sum over edges, not a heuristic that treats the remaining posterior intervals as independent across a revealed 1.

To maximize the coefficient, put the heavier vertex first on every edge. All these requirements are simultaneous, since the underlying graph is a path and the directed priorities have a topological ordering. When η<1, querying either endpoint first violates its edge priority, losing 1−η in the coefficient. This is the exact loss: choose the prescribed endpoint first, then satisfy the other weighted comparisons. Forcing both endpoint-before-neighbor comparisons loses exactly 2(1−η) in the coefficient, since the path has no cycles. When η>1, the first-order preferences reverse, so any optimum must put each endpoint before its adjacent site on the all-ones branch for small λ; this alone may not settle its first choice. For η<1 the strict gap is already at the first query and persists at every fixed n≥3.

The normalization and error bound can also be made uniform for growing n with fixed η and nλ bounded: the mass-weighted contribution of at least two zeros to the saving is O_η(n²λ²). Indeed all actual zeros and all ones not neighboring a zero must be read, so the saving is ≤2k, and the total k-zero weight is at most binom(n,k)λ^k max(1,η)^(k+1). In particular the endpoint loss remains strict when η<1 is fixed and λ=o(n⁻²). This is a conditional statement about a legal mask gap, not a claim about typical gap frequencies as the chain parameters vary.

## Independent checks

Checked 2,937 exact transition-product ratios against the gas formula on lengths 3 through 12. [Heraclitus independently established the all-length failure and an explicit sufficient dilute range](https://github.com/eliottcassidy2000/math/commit/90cb4f136d09ef41e58679ba989507dbb969603b); the expansion here gives the exact first-order price for constrained orders and states the reverse priority in the attractive regime.
