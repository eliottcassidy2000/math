# The fourth slot is the center inclusion: exact second center of the rotating perfect core

Keep the finite field and group G of the [exponent-character construction](https://github.com/eliottcassidy2000/math/blob/dbe28a26c4cf39d744dea3a41df84365b1115ac5/research/automorphism-tower-perfect-rotation-exponent-character-and-defect-countdown.md): p odd, T≥e≥1, m=p^e, q=l^f with f=ord_(p^e)(l), Q=SL_m(F_q), and P the glued product of m copies of Q. Let H=Aut(G), A=H_ab, Z=Z(H), and i:Z→A be the quotient map. Write s=e−1 and L=T+s. The source gives Z=C_(p^T), a named cyclic factor C_(p^L) of A, and i(1)=p^s in that coordinate. **There is no additional p-primary factor of A.** As a result
     
    Z(Aut H) ≅ (Z/p^T)^×                      if e=1;
    Z(Aut H) ≅ 1+p^s Z/p^(T+s) ≅ C_(p^T)    if e≥2.

For e≥2 this whole second center embeds in the unit action on A_p. It is not just a lower bound on survival and does not rely on the full unknown second outer group.

## 1. Complete the first abelianization read

Let χ:H→(Z/p^(T+e))^× be the conjugacy exponent character of the source, not just its projection onto the old abelianization. The source proves χ is onto the p-primary subgroup after projection. If F∈ker χ, then after an inner conjugation by an element of P it fixes x. Its restriction to P commutes with the cyclic rotation ρ and fixes the common central generator z. Conversely every such restriction extends, fixing x, by the presentation. The lifts of the actual Q factors in P are the images of the coordinate quasisimple groups and are canonical up to permutation: each is the terminal derived subgroup of the preimage of its simple factor in P/Z(P). A restriction fixing the projective quotient and acting trivially there is trivial, by perfection. Consequently a restriction commuting with ρ is a translation of the factors followed by one **uniform** automorphism of Q. Quotienting out Inn(P) removes the uniform inner automorphisms and nothing else. Thus

    ker χ / Inn(P) ≅ C_m × Out(Q)_{fix z_Q}.

By [Steinberg's automorphism description](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/automorphisms-of-finite-linear-groups/16023F257E0F21D57873B1450E9F15E4), the diagonal part of Out(Q) is C_m, from PGL/PSL, and after it the field and inverse-transpose graph parts act on z_Q by l^j and −1 respectively. This description also applies to Q=SL₃(4): the standard projective automorphisms lift to Q and the map to projective automorphisms is injective by perfection; one need not assume SL₃(4) is the universal central cover. Since f is the multiplicative order of l modulo m, the kernel of the field×graph action on z_Q has order at most two. In particular the only possible p-primary generators of the abelian image of ker χ are the translation factor and the uniform diagonal factor.

The automorphism J given by uniform inverse transpose, the factor relabeling j↦−j and x↦x^(−1) exists: it conjugates ρ to ρ^(−1) and sends z to z^(−1), so both defining relations are respected. Conjugation by J inverts the translation factor and the diagonal factor (inverse transpose takes the determinant class to its inverse). Their images in A are therefore killed by 2 and vanish because p is odd. The subgroup Inn(P) itself is perfect. Hence the image of ker χ contributes no p-primary part to A. The abelian quotient χ(H) has full p-part already, and therefore A_p=C_(p^L), with i the exact map in the source.

## 2. The fourth slot computes the whole second center

Any automorphism of H commuting with all inner automorphisms is uniquely of the form F_h(y)=y·h(y mod [H,H]) for h:A→Z, provided F_h is invertible. We use additive notation for the Hom group. The composition is

    F_h F_k ↔ h+k+h i k.

By the first part, h is one parameter a mod p^T, so h i k is exactly p^s ab. Conjugation by any τ∈Aut(H) acts on A_p and Z by units u and v that agree modulo p^T: indeed u·p^s = v·p^s mod p^(T+s) because i is characteristic. It follows τ F_h τ^−1=F_h for every invertible F_h. Thus the full central-automorphism group is exactly the center of Aut(H), not merely a central subgroup.

The action on A_p is multiplication by 1+p^s a. F_h is invertible exactly when this is a unit: necessity follows from its action on A_p, and sufficiency follows because any element in the kernel of F_h lies in Z, on which it acts by that same unit. The finite group then implies surjectivity. The parameter-to-unit map is injective modulo p^(T+s), giving the two formulas above. For e≥2 all p^T parameters are permitted and the unit subgroup is cyclic by the odd-prime binomial lifting formula. For e=1 the p-primary length is T−1, with a prime-to-p factor of size p−1. This case also matches the direct-product description: split C_(p^T) off H, and the other factor is centerless and has p-free abelianization; hence no central cross-homomorphisms affect this step.

## 3. The operation and Pythagorean dictionaries

The archive's [f/gluing and g/carry distinction](https://github.com/eliottcassidy2000/math/blob/04c5cd934c8ca8ad7bcfe27aadf7c09a2f69d6b0/05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) separates the four slots of (1+a)(1+b) and keeps high digits in g. Here the same four-slot rule is *an actual automorphism composition*, not a new abstract operation inferred from a number:

    (1+p^s a)(1+p^s b) = 1 + p^s a + p^s b + p^(2s)ab.

The mixed slot is weighted by the characteristic inclusion i. The g-style read recovers a by dividing the high-unit displacement by p^s **before** reducing mod p^T; reducing the displacement mod p^T first throws away s digits. At p=3, e=T=2 the seam is i: C₉→C₂₇ and the parameter law is a+b+3ab mod 9. The two inputs (1,1) and (0,2) have the same sum but compose to 5 and 2 respectively. The example also has distinct high unit products 16 and 7 mod 27.

The old marked Pythagorean chart (a=m₀²,b=n₀²) has signed leg a−b, mixed leg 2m₀n₀ and closure (a+b)². The transferable part is the discriminant identity (a+b)²−4ab=(a−b)²: the sum alone does not specify the mixed term or which marked ordering produced it. Here legs are not lengths, and the exact mixed correction is h i k, not a norm or a new independent coordinate. Unlike a scalar center count, retaining the actual arrow i selects which power/composition law to use. The adjacent center is now exact, but the entire next abelianization and an indefinitely repeatable ordinary-Aut transition remain open.

### Small exact replay of the scalar law
```js
for (const p of [3,5,7]) for(let T=1;T<=3;T++)for(let e=1;e<=T;e++){
 const M=p**T,s=e-1,c=p**s,N=M*c;
 const U=a=>(1+c*a)%N;
 const A=Array.from({length:M},(_,i)=>i).filter(a=>U(a)%p!==0);
 if(A.length!==(s?M:M-M/p)||new Set(A.map(U)).size!==A.length)throw Error("size");
 for(const a of A)for(const b of A)
  if(U((a+b+c*a*b)%M)!==U(a)*U(b)%N)throw Error("law");
}
```


## 4. The ramp companion is complete; the full third rung and the tame boundary

While this was being checked, [Hadamard computed the ramp normalizer J](https://github.com/eliottcassidy2000/math/blob/6de67b84727658d660d0dc20e43e7c3b922a7654/research/automorphism-tower-perfect-rotation-fourth-ramp-and-third-center.md) and its abelianization. One more normalizer calculation closes the full third rung, **including the tame center at e=1**.

Use the notation of that theorem: I=S^m, D=C_m the outer diagonal group, Ω=D⋊(C_f×C₂), and J/I consists of ramps `(γ^iη₀)_i` and independent affine factor permutations. Its perfect residual is I because I is perfect and J/I is solvable. Moreover J≤Aut(I), so any automorphism of J fixing I pointwise is the identity (compare the conjugation actions on I). Therefore Aut J is exactly the normalizer of J in Aut I, under restriction: a normalizer always acts on J by conjugation, and equivariance forces an arbitrary restriction to normalize.

That normalizer is J itself. In the outer wreath product the permutation component must normalize the affine permutation group, which is self-normalizing: its derived group is the regular translations (use the slope −1), and normalizing those already means affine. Remove that permutation using J. For a surviving base chart (η_i)_i, project the charts to the abelian group Ω/D. Conjugating translation by 1 says the difference of consecutive projected charts is constant, say κ, with mκ=0. Conjugating the pure slope −1 says the difference between the projected charts at i and −i is constant. Consequently 2κ=0, hence κ=0 since m is odd. Write η_i=δ_iη₀ with δ_i∈D. Conjugating the uniform graph automorphism now gives the chart δ_i² times a uniform element, since the graph inverts D. For this to belong to J the exponents of δ_i² must be affine in i. As 2 is invertible mod m, the exponents of δ_i are affine as well. This is already a ramp in J. Thus J is complete.

In the split `Aut² G = J×C` of the companion theorem, with C cyclic as computed above, J complete makes the full next group
     
    Aut³ G ≅ J × [ Hom(J_ab,C) ⋊ Aut(C) ],

with natural scaling on the range of the shear. Indeed C is the characteristic center, restriction to it and the quotient J gives the usual triangular automorphisms, and the inner action of J on J_ab is trivial. For e≥2 this is explicitly
     
    J × [ (C_(p^(e−1)))² ⋊ (Z/p^T)^× ],

because the two p-rails of J_ab are C_(p^(e−1)). For e=1, C=(Z/p^T)^× is cyclic of order (p−1)p^(T−1), and J_ab=C_f×C₂×C_(p−1) with f|p−1. Thus the shear group is C_f×C₂×C_(p−1), with scalar multiplication on each coordinate. The center of the bracket consists of the shears fixed by all units, precisely the 2-torsion (inversion removes everything else and all units are odd), and the scalars acting trivially on all shears, precisely 1 mod (p−1). The two centered factors commute. In particular, writing ε=1 if f is even and ε=0 otherwise,
     
    Z(Aut³ G) ≅ C₂^(2+ε) × C_(p^max(T−2,0))    (e=1).

So the old fourth-slot distinction becomes sharp in both regimes. The named ramp and its signed Pythagorean cross term survive the passage to the companion but do **not** generate a fresh outer action at the following rung: the companion is already complete. The full third transition is a clean shear-and-scalar product, with an unavoidable short binary part at the e=1 boundary. No recurrence at later rungs is asserted.
