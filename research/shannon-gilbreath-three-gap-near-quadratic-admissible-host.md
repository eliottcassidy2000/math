# Near-optimal span for universal two- and three-gap Gilbreath hosts

[Littlewood's polynomial host](https://github.com/eliottcassidy2000/math/blob/73dec3530061e54df224f8a3bf3da9e1c79046e3/research/littlewood-gilbreath-polynomial-span-divisibility-hosts.md) gives span O_{m,Q}(K^m log K) and a quadratic lower bound at m≥3. For fixed Q, the exact polynomial exponents at m=2 and m=3 are **1 and 2**, respectively: there are admissible K-shift hosts in one class 1 mod 2Q of spans

    m=2: K exp(O_Q(sqrt(log K))),
    m=3: K² exp(O_Q(sqrt(log K))),

whose every (m+1)-subset has a positive, pairwise-distinct half-gap difference board with all entries divisible by Q. These are the same relaxed boards, not prescribed comparison signs or valuation addresses. The lower bounds are the spacing bound for m=2 and Littlewood's distinct-pair-sum bound for m=3.

## Three gaps: two packed moments

For ordered labels t₀<t₁<t₂<t₃ in [0,p/100], with p prime, encode t by x(t)=100p t+[t²]_p, last term the least residue. This is order preserving. A cell zero or equality would imply a nontrivial integer equation in the x's. Every such formal bad coefficient vector c has entries summing to zero. Its low-residue linear combination has absolute value <100p, so a bad equation forces

    Σ c_i t_i = 0 in Z,    Σ c_i t_i² = 0 in F_p.

If at most three coefficients are nonzero, the constant, linear and quadratic Vandermonde rows in the distinct t_i give impossibility. The finite full-support list, up to scaling with first coefficient made positive, is

    (1,-1,-1,1) (1,-2,2,-1) (1,-3,3,-1) (1,-4,4,-1)
    (1,-4,5,-2) (2,-4,3,-1) (1,-3,4,-2) (2,-5,4,-1)
    (2,-2,-1,1) (1,-1,-2,2).

To reproduce the list, start with gaps g_i=x_{i+1}−x_i. For each triple of independent signs form all cells g₀,g₁,g₂, d=±(g₁−g₀), e=±(g₂−g₁), f=±(e−d). Take every cell and every difference of two cells, discard those with a zero coefficient, and normalize by gcd and overall sign. The same enumeration for all vectors gives 23 forms up to scaling. Their coefficient norms are <100. True absolute-difference comparisons choose a sign pattern in this list.

For any displayed full-support relation, there are two positive terms of weights u,w and two negative of weights v,z, with u+w=v+z. The linear and quadratic moment equations imply

    uw ⋅ (positive-pair difference)² = vz ⋅ (negative-pair difference)²

by subtracting the square of the common weighted mean. Choose p≡7 (mod 120), so both 6 and 10 are quadratic nonresidues. This excludes the four vectors in the second row: the weight ratios are 6 or 10 times a square. For the others the weight ratio is one, hence the two nonnegative pair distances are equal as integers, using t_i≤p/100 to exclude wrap and the negative sign. If the sign order is +--+, the outer pair strictly contains the inner, impossible. The remaining cases have coefficients (1,−j,j,−1), j=2,3,4, and equal distances combined with the linear equation gives

    (j+1) t₁ = 2t₀+(j−1)t₂.

This is a nontrivial fixed-weight convex relation on a triple.

## Behrend and prime filtering

Use the [Behrend equal-norm construction](https://doi.org/10.1073/pnas.32.12.331) for t, with each digit chosen much smaller than one fifth of the base. The largest sphere in the digit box has p exp(−O(sqrt(log p))) members in [0,p/100]. Every forbidden j-relation is carry free; its vectors would put one point strictly between two distinct points of the same sphere, which is impossible. This proves the needed three-gap host before admissibility filtering. With two gaps the only bad patterns are two gaps equal or one twice the other, so the same weighted convex construction directly on x gives the near-linear bound.

Put candidate shifts into residue 1 mod 2Q by x↦1+2Qx. To enforce admissibility without stretching the span, translate all candidates by one multiple of 2Q chosen in [Y,2Y], with Y larger than the maximum squared candidate size. For each candidate separately the fixed-modulus prime number theorem gives proportion ≫_Q 1/log Y of such translations landing on a prime. By averaging one translation retains that fraction of the candidate pool as primes. Select K survivors, using p=K exp(O_Q(sqrt(log K))) in the three-gap case (a sufficiently large p≡7 mod 120 exists by the fixed-modulus prime number theorem); the analogous candidate box size works for two gaps. All survivor shifts are primes greater than K, so they miss residue zero at primes ≤K and cannot cover all residues at larger primes. Their common translation changed no span or difference. The resulting admissible set meets [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003) at the theorem's adequate K and gives recurring boards on actual consecutive primes. No conclusion about the prime-2 boundary follows.
