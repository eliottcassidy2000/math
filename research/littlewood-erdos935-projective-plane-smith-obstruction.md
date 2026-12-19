# Why one shared remainder cannot repair a projective-plane Smith bank

For the [projective-plane comparison bank](https://github.com/eliottcassidy2000/math/blob/af4c85a663e498f4c0f30e2d09f546c29d7bf719/research/littlewood-erdos935-projective-plane-channel-erasure.md), let the plane have prime order q, v=q²+q+1, and point-by-line incidence M. The integer cokernel is

    Z^v / M Z^v ≅ (Z/q)^((v−1)/2) ⊕ Z/(q+1).

This is fundamentally different from the cyclic obstruction of the [all-but-one neutral repair](https://github.com/eliottcassidy2000/math/blob/13b5db839d018685dac70ceaba50c40a1c85d188/research/littlewood-erdos935-one-column-smith-repair.md).

Indeed MMᵀ=qI+J and M⁻¹=(Mᵀ−J/(q+1))/q. Thus the exponent divides q(q+1). The determinant is of absolute value q^((v−1)/2)(q+1), so the q-part is elementary of the stated rank. For primes dividing q+1 the entire primary order already equals that in q+1. The full-coverage column 1 has exact order q+1 since M⁻¹1=1/(q+1)·1. Consequently it generates precisely the cyclic second summand and cannot repair any nonzero q-primary obstruction. In fact no fewer than (v−1)/2 new arbitrary integral columns can saturate the full lattice; this bound is attained by unit coordinate columns whose classes form a basis of the q-primary projection. Their images also generate the q+1-part: summing the coordinates modulo q+1 gives its quotient and each unit column maps to 1.

For the Fano bank on (101,103,107,109,113,127,131), clear by the least common denominator 885502800. In the line order (012,034,056,135,146,236,245), 6 M⁻¹a equals

    (21835721,19046246,12248201,15889937,14362742,14258417,14028662).

Both parities occur. Adding any integer mass of a full-coverage column subtracts the same multiple of 2 from all seven numerators, so it never makes the allocation integral. The entire q-primary component in this Fano lattice is three bits, versus only the cyclic three-part that the full column removes.

The price constraint points in the same direction for a different reason. The old positive dual prices sum to (Σ c_ℓ)/(q+1), because every line has q+1 points. With c_ℓ=r+s_ℓ this is greater than v r/(q+1)>2r for q≥2. Every legal full-cover remainder costs r+s<2r, so its reduced cost is **strictly negative**. The old primal has all masses positive, so inserting a small amount of the new column and subtracting M⁻¹1 times that amount from old masses is feasible and strictly lowers the fractional price. Thus this column fails both as a neutral comparison repair and as a standalone cure for the integer q-primary obstruction. These are distinct LP and exact-fill facts, not integer-start obstructions.
