# A coprime Möbius rectangle has a coherent logarithmic collision loss

December 10, 2026. The [exact diagonal on a short irrational rectangle](dirichlet_grh_irrational_bilinear_rectangle_exact_diagonal_20261210.md) is an internal estimate. This result shows why its rectangles cannot generally be reassembled at the same scale of energy: on a large actual Möbius box, the off-rectangle product coincidences cost a logarithm and their signs reinforce. Unlike the [formal prime-phase or semiprime rectangle comparison](dirichlet_grh_hybrid_3power_prime_moments_parity_and_mobius_rectangle_20261210.md), this example counts all coprime squarefree factorizations of one whole dyadic box.

Fix any Dirichlet character χ modulo q, with q fixed. For large integral X set
    P(t)=Σ_(X≤m,n≤2X, gcd(m,n)=1) μ(m)μ(n)χ(mn)(mn)^(−it).
For the nonnegative probability time kernel K_T with transform (1−T|ξ|)_+ and any center τ, if T≥4X² then
    ∫ |P(t)|² K_T(t−τ) dt ≍_q X² log X.
By contrast the sum of squared coefficients *before* grouping equal products is ≍_q X². This exhibits an unavoidable logarithmic factor at exact long-time diagonalization, with no conductor averaging and no assumption on zeros.

## Signs and the energy upper bound

Writing r(N) for the number of ordered coprime factorizations in the box, the coefficient on squarefree N is μ(N)χ(N)r(N); nonsquarefree N have coefficient zero. Every decomposition of one squarefree N carries precisely the same sign and phase. Because the products are integers ≤4X², the stated T kills Fourier cross terms of different products. The integral is therefore Σ_(N squarefree, gcd(N,q)=1) r(N)².

Parametrize an exact product coincidence as
    m=da,   m'=db,   n=bc,   n'=ac,    gcd(a,b)=1.
The representation is unique for ordered original pairs: d=gcd(m,m'), and c follows. If R=max(a,b), there are O(R) choices at each R for a,b, and O((X/R)²) choices for c,d when R≤2X (an extra +1 is absorbed since X/R≥1/2). Summing X²/R gives O(X² log X) without using signs or squarefreeness.

## Positive density of genuinely coherent coincidences

For each disjoint dyadic scale R with R large fixed or larger and R≤√X, choose a,b in [R,1.1R] and c,d in [X/R,1.1X/R], all squarefree, pairwise coprime, and coprime to q. Every product of one number from each group is in [X,2X], and every contribution is counted in the exact energy. There are ≫_q X² such quadruples at each scale, with a uniform lower bound when both lengths tend to infinity. Here is an elementary verification of the density assertion.

Sieve a fixed finite set of primes ℓ≤z as well as primes dividing q. At each ℓ not dividing q require no coordinate divisible by ℓ² and at most one divisible by ℓ. Its measure among residue vectors mod ℓ² is 1−O(ℓ^−2) and is strictly positive; for ℓ|q require all units. CRT gives a lower bound by a product bounded away from zero as z grows, once the shortest interval length tends to infinity. For large primes, a violation of squarefreeness in an interval of length comparable to L has proportion O(Σ_(ℓ>z)ℓ^−2 + L^−1/2), by counting multiples of ℓ² up to ℓ≪√L. A common prime of two coordinates in lengths L_1,L_2 contributes total proportion
    ≪ Σ_(ℓ>z)ℓ^−2 + (log(2L_min))/L_min + 1/L_max,
since only primes up to O(L_min) can divide both coordinates and expanding (1/ℓ+O(1/L_1))(1/ℓ+O(1/L_2)) bounds each contribution. Sum over the six pairs. First pick z large enough, then a uniform lower cutoff on R and X/R; the remaining density is positive. Each dyadic scale thus contributes ≫_q X², and there are ≍log X disjoint scales. This proves the lower bound. The raw pair count ≍_q X² follows from the same two-coordinate argument.

## Consequence for the fixed-character program

The logarithm is real and cannot be eliminated by sign-blind independent-box energy, even though the Möbius signs look oscillatory before pairing. Grouping by the product is not optional: on squarefree products it produces perfect coherence. This does not show the precise signed Vaughan or long-Möbius linear combination has no cancellation; its additional coefficient structure might cancel exactly this multiplicity. A next useful step is to center the divisor multiplicity explicitly on the long row and estimate the *centered* product Gram form without replacing the prescribed character by a family average. No fresh GRH proof is claimed.
