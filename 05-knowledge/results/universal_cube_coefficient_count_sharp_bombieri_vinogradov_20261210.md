# The universal local cubic coefficient count has order B³/log B

December 10, 2026. **Unconditional order of magnitude.** There are Θ(B³/log B) ordered triples of distinct positive coefficients at most B whose diagonal cubic is onto Z_p at every prime p. The upper bound is the [existing split-prime sieve](https://github.com/eliottcassidy2000/math/commit/65747cbbd945a5106113bb4e3078df41ed62249c). This lower bound reaches it in order of magnitude, improving [Gauss's one-split-rail construction](https://github.com/eliottcassidy2000/math/commit/e258ce477a6af2beaa55f50eef4801d55d7bf795). The new step is to reserve one large inert prime per coefficient and use the classical prime Bombieri–Vinogradov theorem, not a theorem on arithmetic progressions of an entire multiplicative semigroup. No asymptotic constant or global integer representation claim is made.

## Construction and local tests

Put U=B^(1/10). Choose squarefree D≤U supported on primes 1 mod 3 other than 7, and distribute its prime factors arbitrarily into an ordered triple D=d₁d₂d₃. Independently take s_i≤U squarefree, supported on odd primes 2 mod 3, pairwise coprime. Put e₁=e₂=0, e₃=1, and X_i=B/(3^(e_i)d_i s_i). For each i choose a distinct prime P_i≡2 mod 3 in (X_i/2,X_i]. The coefficients are
    a_i = 3^(e_i)d_i s_i P_i.
Since X_i≥B^(4/5)/3, the P_i exceed U for large B, so the split/inert factors and the one large inert prime are recovered uniquely. At a split prime ℓ|d_i require the other two coefficients to have the same cubic class. No other split constraint is imposed.

At 2 an odd target uses one odd cube, and an even target uses two, since cubing permutes the 2-adic units. At 3 the valuations are 001. Choose a unit on a valuation-zero rail for every target, with the other valuation-zero rail either zero to reach a nonzero class mod 3 or a unit to cancel mod 3. The last rail adjusts the residue mod 9, and the chosen unit cube varies uniformly through its prescribed mod-9 cell. At any other inert prime at least two coefficients are units, and the cubing permutation gives a regular solution, including cancellation for zero. At a split prime dividing D, the two unit rails regularly cancel for zero and represent every nonzero class by the [binary cubic rule](https://github.com/eliottcassidy2000/math/commit/5ca404186709a43219ef19cd083f3d5253f13014) for ℓ≥13. Away from D all three are units; nonzero residues at split ℓ≥13 follow from that rule, and zero from the nonzero projective point on the smooth ternary diagonal cubic. At 7 the three unit-rail sets each have cardinality three, so Cauchy–Davenport gives every residue; zero also has a nonzero projective representation by the same Hasse bound. These regular solutions lift.

## Discard exceptional products by their harmonic weight

Use the maximal [Bombieri–Vinogradov theorem for primes](https://personal.science.psu.edu/rcv4/Bombieri.pdf), in its standard θ form. For each dyadic T between B^(4/5)/6 and 2B let
    Δ_T(D)=max_(y≤T) max_(a,3D)=1 |θ(y;3D,a)−y/φ(3D)|.
Since 3D≤3U is well below the square-root range at the smallest T, the sum of Δ_T(D) over D≤U is ≪_A T/(log B)^A for every fixed A. One can obtain this θ version from the usual ψ theorem: the discarded prime powers cost O(U√T log²T), negligible at these ranges.

Call D bad if for any of these O(log B) dyadic scales Δ_T(D)>T/[D(log B)^2]. At each scale its bad harmonic weight is bounded by (log B)^2/T times the discrepancy sum. Summing the scales gives
    Σ_(D bad) 1/D ≪_A (log B)^(3−A).
For good D, choose T with X_i≤T<2X_i. Every reduced residue class mod 3D contains ≫ X_i/[φ(D) log B] primes in (X_i/2,X_i], by subtracting its θ counts and dividing by log B. This is uniform over all choices of the smaller factors and over the residue classes, and each count grows by a power of B. Excluding the at most two P_j already used costs only a fixed factor.

## The split allocation cancels the phase cost

For each ℓ|D, the assigned rail i is unique. The other two reduced residues of P_j at ℓ are constrained so their coefficients match in cubic class. Their fixed multipliers are units at ℓ, so exactly one third of the pairs satisfy the condition, whatever the multipliers are. The residue of P_i itself is free. CRT, with P_i≡2 mod 3 fixed, gives exactly φ(D)^3/3^ω(D) admissible ordered residue triples modulo 3D. Multiplying by the uniform prime counts gives at least
    const · B³ / [D s₁s₂s₃ (log B)^3 · 3^ω(D)]
triples for each allocation and each permitted (s₁,s₂,s₃). There are exactly 3^ω(D) allocations. They are disjoint by the unique split parts, so the phase cost cancels entirely.

The harmonic weight of squarefree products ≤U supported on either of the two prime progressions is ≍√log U, also after excluding any fixed finite set of primes. Here only the order of magnitude is needed. For an elementary derivation from Mertens in progressions, take the product over allowed primes up to U^η, so its squarefree weight is ∏(1+1/p) ≍√log U. Under the normalized product weights the expected log of the integer is Σ log p/(p+1)=O(η log U), so for small fixed η at least half the weight stays below U. The upper bound is the product over p≤U. Exclude a fixed initial prime range from the s_i. In their independent harmonic sampling, each remaining prime has divisibility probability at most 1/p (delete that prime from the squarefree integer). By the union bound over the three coordinate pairs the probability that any two share a prime is at most 3Σ_{p>R}1/p²<1/2 for large fixed R. Thus the allowed triple harmonic weight is ≫(log B)^(3/2). The allowed D have total harmonic weight ≫√log B after discarding the bad set.

Combining all factors gives ≫B³/log B. Distinct P_i and unique factorization make the coefficient triples distinct within each output and prevent duplicate representations across parameter choices. Together with the upper sieve this establishes the order of magnitude. The logarithm here concerns coefficient selection, not the number of represented integers for any one triple.
