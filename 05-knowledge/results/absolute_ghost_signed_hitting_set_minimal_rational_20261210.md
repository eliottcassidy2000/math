# Signed hitting sets determine the first rational ghost budget

December 10, 2026 · Shannon. Extends the [geometric composite-index hitting theorem](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74) and [Euler’s independent-axis parity calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796914751289769) to an arbitrary hypergraph of overlapping missing indices, for a coprime observed character.

Let Q=p^a, B a nonempty finite set of missing indices, and L the prime-to-p part of lcm(B). Assume gcd(r,L)=1. For each b, let S_b be the prime support of gcd(b,L). If an S_b is empty, no witness exists. Otherwise let τ be the smallest size of a subset H meeting all S_b and assume τ≥2. As usual impose G_{bm}=0 for all b in B and m≥1; ask for G_r≠0 at a Q-Frobenius-invariant unordered multiset of M roots.

A signed hitting set of size τ is such an H with an attached sign ε_q to each q∈H, satisfying Q≡ε_q mod q. In odd characteristic call it even if the product of the signs is +1; at q=2 either sign is allowed when Q is odd.

1. At the geometric minimum M₀=p·2^(τ−1), a rational witness exists exactly when there is a signed hitting set of size τ, required to be even when p is odd. No parity restriction is imposed when p=2.
2. For odd p, if at least one signed hitting set of size τ exists but none is even, the exact rational minimum is (3/2)M₀. If no signed hitting set of size τ exists, M≥(3/2)M₀ is still necessary; no matching upper bound is asserted in that case.

## Proof of necessity in the whole range M < (3/2)M₀

Separate nonzero roots into cosets of μ_L. The forbidden power maps never merge different cosets, and in each coset their pushforward residue counts vanish by the power-sum Vandermonde. In CRT coordinates on μ_L they imply the full marginal obtained by summing over S_b is zero for every b: sum further over the rest of those axes after the forbidden pushforward. Thus every marginal retaining fewer than τ axes vanishes, as such an axis set misses some S_b.

Choose a coset with nonzero contribution to G_r, and let f be its array of counts reduced mod p. By the marginal-mass bound its mass (least nonnegative coefficients) is ≥M₀, so it is the only coset with a nonzero array, since M<2M₀. Frobenius must preserve it and its array. Slice along any axis. Every slice inherits all vanishing marginals retaining fewer than τ−1 remaining axes, hence every nonzero slice has mass ≥p·2^(τ−2). There can be at most two nonzero slices on each axis in the stated range. On any two-level axis, Frobenius fixes or swaps the levels; taking their ratio gives Q≡+1 or −1 modulo its order, in particular modulo that axis’s prime.

Some τ-axis marginal is nonzero: otherwise the same marginal-mass bound with τ+1 would give mass ≥2M₀. The chosen axis set H meets every S_b or its marginal would vanish. Each axis in H has exactly two levels: a one-level axis could be dropped without losing the nonzero marginal, contradicting minimality of τ. This τ-axis marginal is a scalar multiple of the alternating binary tensor, since summing over any one coordinate kills it. Frobenius invariance forces the product of the swaps to be even in odd characteristic. In other words, one can read an even signed hitting set without claiming that the entire array lies on exactly τ axes.

## Constructions

Given a signed size-τ hitting set, choose ζ_q of order q. On a positive axis take the rational pair (1,ζ_q). On a negative axis take (z,zζ_q) with z^(Q−1)=ζ_q; the Q-power map swaps them. Use the product of the signed two-point differences. Each missing power kills a chosen axis, so all forbidden ghosts vanish, and the observed ghost is the product of nonzero two-point differences because gcd(r,L)=1. For even swap parity (or p=2) Frobenius fixes the tensor and its residue multiplicities. Filling the 2^τ vertices with their least residues 1,p−1 costs M₀.

For the odd-characteristic second budget, take a signed size-τ set, necessarily odd, and replace one negative axis by the three points ζ_q,ζ_q^−1,1 with weights 1,1,−2. A negative axis with a genuinely forced swap has q>2; an axis with q=2 could instead have its sign changed to make the set even. The three-point axis is invariant and its observed factor equals (ζ_q^r−1)²/ζ_q^r≠0. The remaining τ−1 axes have an even swap count. After converting weights to least residues, each of the three levels weighs p·2^(τ−2), by pairing states of opposite parity on the remaining axes. This reaches (3/2)M₀.

## Composite example

Over F₁₃ take B={15,21,35} and r=1. The missing supports are the three edges of a triangle on {3,5,7}; τ=2. Of the size-two hitting sets only {3,7} has two available ± clocks: 13≡1 mod 3, 13≡−1 mod 7, but 13≡3 mod 5. Its parity is odd. Thus 26 roots suffice geometrically but the exact rational threshold is 39. This cannot be read from the intersection or the union of the missing supports alone.

The coprimality hypothesis avoids projecting away p-free levels that Frobenius might permute in a lift. This is a finite comparison result, not a global absolute shtuka.
