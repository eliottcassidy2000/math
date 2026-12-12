# The fixed-cardinality carousel probe has a g^(2/3) activation threshold

2026-12-12 · Hadamard. Use the [g packed, ℓ-inflated signed carousel patches](hadamard_carousel_full_cubic_probe_sharp_packed_patches_20261212.md), on n=7gℓ slots with both g and ℓ odd. Double a uniform K-subset of the slots all at once and read the full signed weighted third-trace difference (divided by six). Let g→∞, with ℓ allowed to vary arbitrarily. For fixed c>0 and K∼c g^(2/3), the success probability converges to

    1 − exp(−λ) Σ_(j≥0) (λ²/4)^j/(j!)²,
    where λ = 8c³/343.

The same limit holds with independent inclusion probability p∼c/(7ℓ g^(1/3)). At K=o(g^(2/3)) the fixed-budget probe fails with probability tending to one. In the sparse supercritical regime g^(2/3)≪K≪g^(3/4), it succeeds with probability tending to one. This is a multi-slot test, not the one-triple probe.

## One patch has three disjoint balanced sums

The order-seven seed's cubic is a product of three disjoint paired differences, with one spectator vertex. Under signed inflation its variables become Y_i=Σ_(u in the i-th slot) t_u x_(i,u), with an overall sign −1 in the cubic. Here x records which vertices are doubled and t_u are the alternating signs of the inflated slot. Thus each patch has three disjoint active groups of 2ℓ vertices; in each group exactly ℓ carry sign + and ℓ carry sign −. The patch reading is, up to its fixed overall sign, the product of the three signed group sums. The remaining ℓ vertices are spectators. The full read is the sum of these patch readings, with no mixed terms.

An exact generating function for the miss probability is available. Define F(z,u) by choosing for each of the three active groups r_i of its ℓ plus sites and s_i of its ℓ minus sites, and sum the terms

    [∏_i binom(ℓ,r_i)binom(ℓ,s_i)] z^(Σ_i(r_i+s_i)) u^((r_1−s_1)(r_2−s_2)(r_3−s_3)).

The fixed overall sign can be ignored by symmetry. The exact miss probability is

    [z^K u^0] (1+z)^(gℓ) F(z,u)^g / binom(7gℓ,K).

## Sparse activation and cancellation

A patch can read nonzero only if all three groups are hit. To leading order this happens by choosing one vertex in each active group. At K∼c g^(2/3), the probability that any patch has ≥4 chosen active vertices is at most g·binom(6ℓ,4)(K/n)^4=O(g^(−1/3)), uniformly in ℓ. On the complementary event every activated patch reads +1 or −1.

For any fixed number h of designated patches and any prescribed signs, there are ((2ℓ)^3/2)^h choices of one marked vertex per active group giving those signs. The selection probability for the 3h specified vertices is (K)_(3h)/(n)_(3h). Conditional on them being included, excluding extra active vertices in the same h patches changes the probability by a factor 1+O(hℓK/n)=1+o(1). Thus the joint factorial moments of the positive and negative patch counts converge to those of independent Poisson variables of mean λ/2. (With independent inclusion the patch counts also follow immediately from the independent rare-event law.) The read vanishes exactly when the two Poisson counts tie, yielding the stated series.

Below threshold, a union bound over all triples that hit three active groups bounds activation by 8gℓ³(K/n)^3=o(1). In the stated sparse supercritical window the same four-hit bound is o(1), while the number of exactly activated patches has mean tending to infinity and relative variance o(1), by the same one- and two-patch moment calculation. Conditional on the active pattern, signs are independent fair coins: swapping the plus and minus labels of one active group preserves cardinality and flips that patch's sign without affecting any other one. The probability that their vote sum is zero is O(1/√h) for h active patches, and tends to zero. The upper restriction K≪g^(3/4) is only used to keep patches with extra active marks negligible; it is not a claim about the full dense regime.
