# The rotating perfect core has no extra p-primary abelianization at the next rung

Use the notation of [the exponent-character and defect calculation](./automorphism-tower-perfect-rotation-exponent-character-and-defect-countdown.md), with e≥1, odd p, m=p^e, q=ℓ^f and f=ord_(p^e)(ℓ). In this field choice the previously unspecified p-primary abelianization complement is trivial. In fact there is a formula for the full abelianization for any such finite field q with m|q−1.

Let S=PSL_m(F_q), U=(Z/p^(T+e))^×, and let Ω=Out(Q), Q=SL_m(F_q). Use the [diagonal–field–graph description of finite linear-group automorphisms](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/16023F257E0F21D57873B1450E9F15E4/S0008414X00010245a.pdf/automorphisms-of-finite-linear-groups.pdf): diagonal outer group D≅C_m, field group C_f and graph C_2, with Ω=D⋊(C_f×C_2). Passing between the projective quotient and Q does not add any central automorphism, by perfection, and each of the stated types lifts. The center action θ is trivial on D, field raises to ℓ, graph inverts. Graph also inverts D (determinant classes of diagonal conjugators).

The conjugation subgroup I=Inn(P)≅S^m of Aut G is normal and perfect. The untwisting calculation gives an exact description
```
(Aut G)/I = {(d,ω,v): d∈Z/m, ω∈Ω, v∈U, θ(ω)=v mod m}.
(d,ω,v)(d',ω',v')=(d+v d', ωω', vv').
```
Here d is the offset of the factor permutation i↦vi+d, and v is the full exponent character. These parameters are unaffected by I. Conversely every compatible triple is realized by a uniform lift of ω, the affine permutation, and x↦x^v. A triple with d=0, ω=1, v=1 has only inner transport from P, so the description does not require arbitrary coherent choices of local sections.

The element (0,graph,−1) inverts both the offset C_m and the diagonal outer D. Each therefore lies in the derived subgroup because m is odd (commuting with that element gives the square or inverse square). After removing these two groups the quotient is abelian. Since I is perfect, it too was in the derived subgroup. This proves
```
(Aut G)_ab ≅ {(a,b,v)∈C_f×C_2×U : ℓ^a(−1)^b ≡ v (mod m)}.
```
For the selected field, C_f→(Z/m)^× via ℓ is injective, and its p-primary image is the entire p-primary unit group at modulus m. On the p-primary part b=0 and v∈U_p, so the unique p-primary a is determined by v. Thus the p-part is exactly the character group U_p≅C_(p^(T+e−1)), with no residual K. The center is the single cyclic C_(p^T) and the next seam is therefore **one actual unequal rail**, not a direct factor of a larger unknown p-primary bank. This is a calculation of an ordinary first step and not a classification of the second step.
