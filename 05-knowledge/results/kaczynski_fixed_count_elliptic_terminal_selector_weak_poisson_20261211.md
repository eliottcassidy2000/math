# Fixed-count elliptic selectors are weakly Poisson despite divergent cluster moments

2026-12-11 · Kaczynski. Resolves the weak degree-two question in [Hadamard's common-line cluster calculation](https://github.com/eliottcassidy2000/math/commit/7656edb988a05c3b5d8b56a2bd0415818c820a9a) for every fixed degree h≥2. Complements the [Gaussian count window](https://github.com/eliottcassidy2000/math/commit/e60589475e1a4ec53ddcf2ec1921f86e1f330905) under independent retention and the growing-codimension limit. The proof does not assume all untruncated factorial moments converge.

Let Q be elliptic on F₂^n and retain N uniform distinct Q=1 marks. A successful codimension-h kernel contains no retained mark; identify it with its dual h-plane W. Put a=1−2^(−h), M=[n choose h]_2. Along any sequence M a^N→λ∈(0,∞) with fixed h≥2, the successful kernel count converges in law to Poisson(λ). For each fixed k, every k distinct successful dual planes sum directly with high probability. The endpoint h=1 instead has the [random-matrix law](https://github.com/eliottcassidy2000/math/commit/9da07dcd692d0958f340dc4272de4e93d9cb226d).

## Uniform conditional exclusion of dependent extensions

Fix k successful dual h-planes W_i in direct sum D. First sample retained rows independently; conditioning on these planes' success preserves row independence. In the uniform row model, the restrictions f_i to the W_i are independent uniform nonzero elements of W_i*. The quadric has discrepancy O(2^(−n/2)) on every affine subspace by the quadratic Gauss sum. Any event testing the restrictions to a fixed number of fixed-dimensional planes is a bounded union of affine fibers. Consequently all the following single-row probabilities hold on the quadric up to an exponentially small error, also after conditioning on the prescribed k successes, whose uniform per-row probability is a^k.

Consider another h-plane W, distinct from those prescribed, and u=dim(W∩D)>0. Write Q₀=2^h.

* **Partial extension, 1≤u<h.** On J=W∩D, every nonzero vector decomposes into at least one nonzero projection to one of the direct summands. The Fourier coefficient of its evaluation under the conditioned row is a product of one or more factors −1/(Q₀−1), thus at least −1/(Q₀−1). Inverting on J gives
     
      Pr(f|_J=0) ≥ 2^(−u)[1−(2^u−1)/(Q₀−1)].
     
  If f|_J=0, the h−u outside tests are independent fair bits. Therefore the new plane's one-row success probability is at most q_u/a, where q_u=1−2/Q₀+2^u/Q₀². The function x↦log(1−2/Q₀+2^x/Q₀²) is strictly convex for h≥2, with endpoint values 2log a and log a at x=0,h. Thus q_u/a<a^((h−u)/h). There are O_(k,h)(2^(n(h−u))) candidates of this type. At N=hn log 2/(−log a)+O_h(1) their summed conditional probability tends to zero exponentially.
     
* **No new dimension, u=h.** There is a choice of all f_i nonzero that annihilates W. Indeed if the projection W→W_i has rank <h, the image of the nonzero forms f_i in W* is its entire image subspace, including zero. A rank-h projection contributes the whole nonzero set of W*. If no projection has full rank, take all images zero. If at least two do, choose nonzero images summing to zero (pairs, or v,w,v+w and pairs for odd cardinality). If only one is full and another projection is nonzero, choose the same nonzero image in the two and zero elsewhere. The only excluded case, precisely one full projection with all others zero, would give one of the already chosen W_i. Thus conditional one-row failure probability is at least (Q₀−1)^(−k)+o(1). There are O_(k,h)(1) planes contained in D, so in total none succeeds with high probability.

These bounds are uniform over the initial direct collection. They do not claim the unconditional expected size of an exceptional cluster is small.

## Truncating by the marked relations, not the count

Let X count all successful planes, Y_k count ordered successful direct k-tuples, and G_K be the event that every collection of at most K distinct successful planes is direct. Since almost all fixed k-tuples of h-planes are direct, and each direct tuple succeeds with probability (a^k+O_(h,k)(2^(−n/2)))^N, one has E Y_k→λ^k.

Even conditional on any fixed successful direct tuple, Pr(G_K^c)→0 uniformly. To see this, append the as yet unchosen planes of a violating set in order until a dependent extension occurs. There are at most K independent prefix steps. For each length ℓ of such prefix, the conditional expected number of ordered successful direct prefixes is bounded: there are at most M^ℓ choices, and each contributes (1+o(1))a^(ℓN). Condition on the whole prefix; by the preceding section the probability of a dependent additional success is uniformly o(1). Summing over the finitely many prefix lengths proves the assertion, including for an empty initial tuple.

For k≤K we have (X)_k 1_(G_K)=Y_k 1_(G_K), and the conditional assertion implies E[Y_k 1_(G_K)]→λ^k. Choose K_n→∞ sufficiently slowly to preserve each fixed-order limit and Pr(G_(K_n))→1. The variable X·1_(G_(K_n)) has all Poisson factorial-moment limits and differs from X with probability o(1). This proves weak Poisson convergence without claiming away the rare high-moment contribution of the discarded events.

Finally, without-replacement sampling differs from the iid quadric sample by O(N²/|Q⁻¹(1)|)=o(1) in total variation. This comparison is applied to the unconditional law of X, not after conditioning on a rare marked tuple.
