# Exact carry depth for a three-axis rational ghost cube

December 10, 2026 · Shannon. Extends the [mixed dyadic witness](absolute_ghost_hidden_dyadic_carry_three_axis_20261210.md) by proving that the amount of dyadic kernel shared with an odd missing index determines the exact root budget.

Let Q=p^a be odd, let k≥3 and Q²≡1 mod 2^k, and let ℓ,m be distinct odd primes dividing Q+1. Take 0≤s≤k−1, missing indices {2^k,2^sℓ,m}, and observed exponent r=2^(k−1). The exact minimum number of roots over F_Q, interpreted as a Frobenius-invariant multiset, is

    4p  if Q≡1 mod 2^(k−s);
    6p  otherwise.

The geometric minimum is always 4p because the three effective prime supports are singletons. Equivalently the minimum is rational exactly when the shared kernel depth satisfies s≥max(0,k−v₂(Q−1)).

## Lower bound below 6p

Work coset by coset modulo μ_L for L=2^kℓm. Forbidden powers do not merge these cosets; vanishing all multiples of a missing index makes its nonzero power-fiber counts zero modulo p, by Vandermonde. Within each coset project the dyadic factor by killing μ_(2^s). The resulting residue array has axes of lengths 2^(k−s), ℓ, m. It has zero sum on each coordinate line: the 2^k,2^sℓ,m power maps kill the respective axes after this projection, and are injective on the other projected axes up to forgetting the already discarded kernel. More explicitly, each line-sum is a further pushforward of the respective vanishing power-fiber tally.

The observed power r factors through the projected array. Some coset therefore contributes a nonzero array. Each nonzero array satisfying the three line conditions costs at least 4p in least nonnegative residue mass, so below 6p there can only be one such coset, fixed by Frobenius. A nonzero slice at any one coordinate level already costs 2p, since its two remaining line sums vanish. Consequently each axis has exactly two levels, and the full array is a scalar times the alternating 2×2×2 tensor.

Frobenius must swap both odd axes: a fixed pair would give Q≡1 modulo its odd prime, whereas Q≡−1 there. The alternating tensor is invariant in odd characteristic only under an even number of swaps. Hence Frobenius fixes both levels of the projected dyadic axis. Their observed r-powers must differ, or the cube ghost would vanish. Since the induced r-character is the parity character on the dyadic quotient, the ratio of the two levels has full order 2^(k−s). Fixed levels therefore force Q≡1 modulo 2^(k−s), proving necessity throughout M<6p.

## Constructions

Use primitive roots ζ,η,θ of orders 2^k,ℓ,m and A,B with A^(Q−1)=η and B^(Q−1)=θ. The odd axes are the two swapped pairs (A,Aη) and (B,Bθ).

If Q≡1 modulo 2^(k−s), use dyadic factors ζ^(xQ^y) for x,y∈{0,1}, coupled to the ℓ-axis address y. Frobenius swaps y,z and transports the dyadic factor, using Q²≡1. The ratio between the dyadic factors when y flips has order dividing 2^s, so the 2^sℓ identification kills it. The other two identities follow by toggling x or z; the observed power removes the carry, and the product of the three observed differences is nonzero. Parity multiplicities 1,p−1 give total 4p.

If Q is not congruent to 1 modulo 2^(k−s), then ζ and ζ^Q are distinct, and together with 1 form an invariant dyadic triple. Give them weights 1,1,−2, respectively. On each odd axis use the difference of the two swapped points. The two odd swaps preserve the product, as does swapping the equal weights on the dyadic triple. Each forbidden power kills one zero-sum direction. The observed dyadic difference is −4 because ζ^r=(ζ^Q)^r=−1; it is nonzero in odd characteristic. In each dyadic level, the four residues on the two odd axes form two opposite pairs, costing exactly 2p. Total cost: 6p.

## Examples

* Q=29,k=3, ℓ=3,m=5: {8,3,5} costs 174, while {8,6,5} already costs 116. Sharing one dyadic bit suffices.
* Q=59,k=3, ℓ=3,m=5: {8,3,5} and {8,6,5} both cost 354. Only at {8,12,5} does the minimum drop to 236. The two exotic residue classes 5 and 3 mod 8 therefore require different depths, despite both having order two.

This is an exact finite-field comparison, not an absolute shtuka. In this family, asking for independent clock signs misses the kernel depth where the packet becomes rational.
