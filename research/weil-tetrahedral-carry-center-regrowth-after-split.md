# A split center can return with a nonzero defect on the next ordinary Aut rung

**Exact, conditional on the companion's abelianization when applied to the perfect-rotation family.** The [second-rung calculation](https://github.com/eliottcassidy2000/math/blob/89389f9929d6d5bca0c87da350fb688fd3cecfbc/research/automorphism-tower-perfect-rotation-second-center-splits.md) supplies a group of the form C_(p^T) × J for e ≥ 2, with J centerless and p odd. Here is the entire center map on the next ordinary rung, for any centerless finite J.

Write C = Z/p^T additively, B = J_ab, V = Hom(B,C), U = (Z/p^T)^×, and s = min(T, log_p exp(B_p)), with s = 0 when B_p = 0. Then

    Aut(C × J) = V ⋊ (U × Aut J)
    Z(Aut(C × J)) = { (0,u,1) : u ≡ 1 mod p^s }
    Aut(C × J)_ab = U × (Aut J)_ab.

In the center formula the congruence is vacuous for s = 0. The marked map is inclusion into U and zero into the companion factor. For 1 ≤ s ≤ T the p-part reads C_(p^(T−s)) → C_(p^(T−1)), multiplication by p^(s−1) in compatible coordinates. At s = T the source is trivial. The full center splits for s = 0 or 1. It is centerless at s = T > 0, and is a nontrivial nonsplit center for 1 < s < T. In particular the size of the new nonsplit defect, when the center is nontrivial, is s−1, not the earlier rotation exponent minus one.

**Proof.** C is the full center and is characteristic. Passing to the quotient gives an automorphism β of J. Every automorphism therefore has a unique form S_f D_(u,β), with S_f(c,j) = (c + f([j]),j) and D_(u,β)(c,j) = (uc,βj). The action on the shear parameter is f ↦ u f β_ab^(-1). Since J is centerless, Aut J is centerless: an automorphism commuting with all Inn(j) must satisfy Inn(βj) = Inn(j) for every j. Thus a central element projects to (u,1) in U × Aut J. Commuting with (−1,1) forces the shear coordinate to be zero since p is odd. Now commutation with every shear is equivalent to (u−1)V = 0, and exp V = p^s by the cyclic decomposition of B_p. This proves the center assertion. Also [D_(−1,1),S_f] = S_(−2f), so the entire shear group dies in abelianization. For 1 < s < T, a retraction onto the center would induce a retraction in abelianization, and restricting to the cyclic Sylow p-subgroup of U would retract a proper nonzero subgroup of a cyclic p-group, which is impossible. For s = 1 project onto the Sylow p-factor of U; for s = 0 project onto all of U.

## The fourth operation is a mixed measurement, not a fourth independent scalar

For the [historical addition/multiplication/powering ladder](https://github.com/eliottcassidy2000/math/blob/04c5cd934c8ca8ad7bcfe27aadf7c09a2f69d6b0/07-reflections/multiplication-as-repeated-addition-the-hyperoperation-ladder-of-lrc-s548o.md), the three visible operations here are adding shears, multiplying scalars, and powering a principal unit. Use f for the shear and define the candidate fourth read g(u,f) by transporting the shear with the scalar and subtracting its starting value. Exactly,

    [D_(u,1), S_f] = S_g,    g(u,f) = (u−1)f.

For u = (1+p)^(p^j) and f of order p^s, g has exact order p^max(0,s−j−1) by the binomial valuation v_p((1+p)^(p^j)−1)=j+1. Thus the named mixed face measures the entire contact depth even though its value is zero after abelianization. This is an operational instance of the [marked-parent Berggren tetrahedron](https://github.com/eliottcassidy2000/math/blob/04c5cd934c8ca8ad7bcfe27aadf7c09a2f69d6b0/research/berggren-tetrahedron-child-minors-recover-parent-pythagorean-triangle.md) analogy: a marked comparison recovers a separation depth lost by a coarse read. It is not a literal Pythagorean metric or a claim that all historical f,g definitions coincide.

**Sharp real example.** Let p=3, T=3 and J=C_19 ⋊ C_9, with generator acting by multiplication by 4 (order 9 modulo 19). This J is centerless and its abelianization is C_9. Thus one starts with the split center C_27 and the next ordinary Aut has center C_3 mapping as 1↦3 into C_9, nonsplit. The input is an explicit split group, not a claim that this J is the perfect-rotation complement. The unresolved finite calculation for that particular family is exp((J_ab)_p): s=0,1 gives another split, 1<s<T regenerates a nonzero defect, and s=T kills the center. An independent check tested 7,028 commutations on the scalar/shear component for six small parameter triples, including both threshold cases; the proof handles all companion automorphisms.
