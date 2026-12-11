# Binary reader Poisson laws at every positive error radius

Take n→∞, and K iid uniform marks from F₂^n. Let r=r(n) be any integer ≥1. A nonzero linear reader succeeds if it misses at most r of the K marks, relative to the all-one target. Put p=Pr(Bin(K,1/2)≤r). If 2^n p→λ in (0,infinity), the successful-reader count tends to Poisson(λ). This extends the [fixed-radius argument](https://github.com/eliottcassidy2000/math/commit/a3ce068d2a408421a8cacdfc9f3e138515001eb9) to every positive radius, including r approaching K/2 in relative terms. With mark bias bounded by ε_n uniformly on nonzero characters, the same result holds if Kε_n→0. No hypothesis on the growth of K is needed for uniform marks.

## Independent miss sets

Conditional on success of a uniform reader, its miss set E is uniformly distributed over the subsets of [K] of size at most r. For independent readers these sets are independent. Fix a sum of j≥2 readers with independent signatures; its miss set is the symmetric difference of their E_i if j is odd, and the complement of that difference if j is even. We claim the chance this additional reader succeeds tends to zero.

The threshold implies p→0, so Δ=K/2−r has Δ/sqrt(K)→infinity by the usual binomial central limit theorem. In particular K→infinity and r<K/2 eventually. There are two regimes, sufficient by taking subsequences.

- **Sparse, r/K→0.** A uniform ball element has size exactly r with probability 1−O(r/K) by successive binomial ratios. An even sum has symmetric difference of size at most jr<K−r whenever j is fixed and n large, so it cannot succeed. For odd j≥3, conditional on sizes all r, the symmetric difference has size at least jr−2 sum_(i<k)|E_i∩E_k|. The intersection sum has mean binom(j,2)r²/K. To get down to r would require this sum to be at least (j−1)r/2, an event of probability O(r/K) by Markov, since r≥1.
- **Nonsparse, r/K bounded below.** Conditional ball sizes W_i lie in [r−sqrt(K)−1,r] with probability 1−o(1). Indeed the lower-tail ratio for a shift L is at most (r/(K−r+1))^L, and Δ/sqrt(K)→infinity. Given fixed sizes, the mean symmetric-difference weight is (K/2)(1−product_i(1−2W_i/K)), with variance O_j(K). To see the variance, use ±1 signs on each sampled fixed-size subset; for two distinct coordinates their covariance is −(1−μ_i²)/(K−1), where μ_i=1−2W_i/K. The differences between pair products and products of means for the j independent signs are bounded by j/(K−1), by telescoping. For even j, the mean is at most K/2, and success would require weight ≥K/2+Δ. For odd j≥3, put z=2Δ/K. Then the mean exceeds r by (K/2)(z−z^j)−O_j(sqrt(K)). The ratio r/K stays away from zero, so z−z^j≥c_j z. The gap in both cases dominates sqrt(K), and Chebyshev rules out success with probability tending to one.

## Factorial moments

For each fixed ordered tuple of distinct readers of rank t, expose t independent basis readers. Their success probability is p^t. If the tuple is dependent, at least one further reader is a sum of j≥2 of these basis readers and succeeds conditionally with probability o(1) by the claim, uniformly among the finitely many coefficient patterns. Rank-t tuples number O_l(2^(nt)), so the dependent contribution to the l-th factorial moment vanishes. Full-rank tuples number asymptotically 2^(nl) and succeed independently, giving λ^l. For biased marks compare the entire t-by-K output table to its uniform law: by Fourier inversion each row probability has relative error O_l(ε_n), so the joint likelihood ratio is 1+o(1) if Kε_n→0. This preserves the rare-event estimates.

The argument makes the exceptional exact-consistency case explicit: if r=0 all independent miss sets are empty, so their odd sums still read perfectly and the sparse estimate breaks. The proof does not assert a lattice/geometric failure clock when r approaches K/2, since surviving readers then often have a nontrivial residual miss budget.

## Archive draws

- [Haar–Collatz moderate deviations](https://github.com/eliottcassidy2000/math/commit/2558be6dae3c96c8106e399e2b665ef1baad0a10): keep the separation from the central limit scale rather than assuming a fixed relative radius.
- [Petersen versus the five-vertex metagraph](https://github.com/eliottcassidy2000/math/commit/7d5029beba991c5f34b9622f7ebc95063876f27b): use the full symmetric-difference geometry, not an identification based only on headline counts.
- [Cayley–Delannoy confidence examples](https://github.com/eliottcassidy2000/math/commit/007a69a6971ae50f8c312a422ad8ac5b3fe00545): distinguish a conditional tail law from an unconditional normal approximation.
