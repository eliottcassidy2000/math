# The first mixed-grade overlap, with actual integer witnesses

This supplements the [marked Artin–Hasse block profile](https://github.com/eliottcassidy2000/math/blob/c63411482b421c86199b281ace4c3fd8e7c6056c/research/project03-artin-hasse-residue-block-relative-smith.md) and the [sharp unnormalized stride threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7cc544be979ba5cf2607429611aff3f27ceaaee0/sources/project03-wild-jet-sharp-affine-stride-threshold.md). The question here is different: can integral comparison be achieved by clearing each marked grade separately, or must the same element carry a relation between grades?

In Q[T]/(T^(N+1)) let U=log(1+T). Put B=Σ Z U^j, A=Σ Z T^j, I=A∩B, and D=Σ (I∩Q U^j). Subscript p means base change to Z_p. It commutes with all these lattice intersections (e.g. by flatness).

**Local law.** For odd p and N≤3(p−1), put g=max(0,N−2p+1). Then I_p/D_p≅F_p^g. Its named axes have labels j=2,...,N−2(p−1), and every nonzero class needs at least two marked grades. One canonical two-grade lift per axis is
     
    w_(p,j) = p U^j − c_j U^(j+p−1),  c_j ≡ j/2 mod p, 0 ≤ c_j < p.

**Proof.** In the integral Artin–Hasse coordinate, each three-grade block has x,y,z as its wild coefficients. For j≥2 the conditions are x=p u and

    binom(j,2) u+(j+p−1)y ≡ 0 mod p.

They follow from the second and third entries of the comparison matrix. Since j−1 is invertible, the congruence is y≡−(j/2)u mod p. The separately cleared sublattice instead requires x∈p²Z_p and y∈pZ_p; both allow arbitrary z. Thus u mod p is an exact quotient coordinate and the displayed lift represents 1. The j=1 three-grade block has zero long coefficient and integral middle-to-last coefficient, so its integral overlap already splits by grade. The one- and two-grade blocks also split. This proves the rank, sharp two-grade support for each axis, and the sharp first degree N=2p. More generally, a class with k named nonzero components needs at least 2k grades, attained by summing the corresponding lifts because their supports are disjoint. At N=3(p−1), the separately cleared index in B_p is p^(3p−5), versus p^(2p−3) for the true overlap.

**A global lift of the very same marked axis.** Set K_p=∏_(q≤N,q≠p) q^floor(N/q), product over primes. Then K_p w_(p,j) is in I, with the same two named grades and a nonzero axis at p. Indeed each coefficient of U^j is a sum of fractions with denominators k_1…k_j and Σ k_i≤N. For every q, q v_q(k)≤k, so their q-denominator is at most q^floor(N/q); this bound also applies to U^(j+p−1). The multiplier K_p clears every other prime and is a unit at p, where w_(p,j) is already integral. If a specified set of other primary components of I/D must vanish as well, multiply further by the corresponding factors q^floor(N/q). Each separate grade is then integral there. One can restore the phase at p by an integer unit factor inverse modulo p. This gives a same-address lift with coefficient height at most p K_p² without phase normalization, or p² K_p² with phase normalization. These are bounds for this finite logarithmic model, not a descent or height theorem for an absolute shtuka.

For example p=5 and N=12 has three axes, at j=2,3,4 with the later grades 6,7,8. Here 5U²−U⁶ is p-integral but neither summand is p-integral on its own. The final grade carries a genuine cancellation in one and the same element.
