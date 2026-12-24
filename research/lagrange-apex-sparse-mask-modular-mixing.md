# Sparse close pairs mix the apex residues without free blocks

Consider the same transitive-chain apex resolutions as in the [whole histogram transfer](https://github.com/eliottcassidy2000/math/commit/80be761ca396ed895ff18141fadae231465a35cb). Fix a modulus 2^k on Y=(H−1)/2, k≥1, and put q=k+1. In a uniformly random resolution, mark any m pairs of free sites at separations 1 or 2 so that endpoints of different pairs are more than q sites apart. Then the law of Y modulo 2^k has total variation distance from uniform at most

    (2^k−1) ρ_k^m / 2,       ρ_k=sqrt(1−sin²(π/2^k)/16)<1.

Thus an increasing number of short free contacts is enough: no long all-free blocks or zeros at the edges are required. In fact if there are A free pairs at distances 1 or 2, a greedy choice finds at least A/(16q+8) marked pairs, rounded up. Conversely arbitrarily many widely spaced free sites can leave Y deterministic modulo 2^k when the last q sites are fixed zero. This is a sufficient contact criterion, not an if-and-only-if statement.

## Exact finite-range quadratic

The odd cycles through the apex give

    Y = Σ_(i<j) f(j−i) s_i(1−s_j),
    f(1)=1,     f(d)=2^(d−2) for d≥2.

Expand this as a linear field plus −Σ f(j−i)s_i s_j. At position i of a word of length N, the linear coefficient is 2^(N−i−2) if i<N−1 and zero otherwise (index starts at zero). Modulo 2^k all interactions with distance >q vanish. The linear field vanishes at each site followed by at least q other sites. The quadratic identity was checked for all 4,094 binary words of lengths 1 to 11 against the prefix transfer.

## Fourier proof

After conditioning on every bit except the marked pairs, no surviving cross-pair interaction remains. Each pair contributes a polynomial a x+b y−xy for independent fair bits x,y; the linear coefficients can depend on the exterior, but do not matter for the bound. At a nontrivial character ζ modulo 2^k the ratio of the phases z_11/z_10 and z_01/z_00 is ζ^(−1). By triangle inequality, one of those unit phase pairs differs in chord distance by at least |1−ζ|/2≥sin(π/2^k). The square of the modulus of the mean of the four phases is 1 minus 1/16 times the sum of all six squared chord distances. Thus the conditional character has modulus at most ρ_k per pair, and the product bound survives removing the conditioning. Fourier inversion gives the TV estimate.

To choose the pairs greedily, selecting one removes candidate edges with an endpoint within q of either selected endpoint. There are at most 2(2q+1) such sites and each is on at most four short edges; this proves the count. In the sparse obstruction, all free sites are pairwise more than q apart and followed by at least q sites, with all other bits forced zero. Both the free linear coefficients and free interactions vanish modulo 2^k. By contrast a family with pairs at positions a,a+2, separated by long fixed-zero gaps, mixes despite never having two consecutive free bits.

This uses the same weighted contacts as [the periodic-apex drift](https://github.com/eliottcassidy2000/each-problem/commit/002930ba6f33280bbe3283ffcb2abd5578cb01a4), but a random rather than extremal statistic. In [Plasma's first-letter comparison](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L698-L725), the changed bit with the same parameters reveals the slope. The second difference of the four apex phases instead reveals a fixed unit contact regardless of the exterior. The independence of the chosen free bits is essential to our factorization; neither result provides Collatz convergence.
