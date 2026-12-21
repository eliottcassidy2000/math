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
