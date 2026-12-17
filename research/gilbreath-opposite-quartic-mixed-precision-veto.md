# The quartic 3-adic veto does not require uniform precision

For primitive opposite alternating stencils write F_j=3(a^j+u^j−b^j−v^j)+c^j+w^j, with k=min(v₃(c),v₃(w))≥2. The [sharp uniform veto](https://github.com/eliottcassidy2000/math/blob/ee85684d0afc6ffca41148ba40d2708932076545/research/gilbreath-opposite-quartic-stencils-sharp-3-adic-precision.md) uses modulus 3^(3k+1) in each slot. A cheaper sufficient **mixed** vector of exponents for (F₁,F₂,F₃,F₄) is
```
(2k, 2k+1, 3k+1, 3k).
```
In this vector the cubic exponent cannot be lowered even by taking the other three equations exactly, by the [forced cubic syndrome and independent lifting](https://github.com/eliottcassidy2000/math/blob/92e0ea24da50f8f6a717781d0993ff98b99cb4e0/research/gilbreath-last-quartic-digit-fiber-and-cubic-syndrome.md). No coordinatewise optimality is asserted for the other exponents.

Proof. Suppose these four congruences hold and put Δ_j=(F_j−c^j−w^j)/3. The quadratic gives v₃(Δ₂)=2k−1 and the quartic gives v₃(Δ₄)≥3k−1. The linear/cubic combination gives Δ₃≡CΔ₁ mod 3^(3k), with C=c²−cw+w². Indeed Δ₁ is known from the linear equation modulo 3^(2k−1), but v₃(C)≥2k, so its precision after multiplying reaches 4k−1≥3k. In particular the two middle pairs agree as unordered residues mod 3.

For two unit pairs use the [original identities](https://github.com/eliottcassidy2000/math/blob/91682964be95ea025f1faee5eaca96b83be9eb9a/research/gilbreath-four-site-quartic-rational-injective-3-adic.md): division of the cubic congruence by 3h, h=Δ₂/2, leaves k digits. The quartic formula then gives v₃(Δ₄)=2k−1, impossible. For one unit per pair, label a,b the matching units. Put r=min(v₃(u),v₃(v)) and L=v₃(u²−v²). The quartic gives v₃(a−b)≥min(3k−1,L+2r); if L is infinite the quadratic already fails. The quadratic also forces L=2k−1, as in the original proof. Hence r≤k−1, and u,v have the same valuation r. Since 2k−1+2r≤4k−3, in this precision range we use the exact bound min(3k−1,2k−1+2r), not an unconditional claim of 2k−1+2r.

Write J=v₃(u−v). The bound on the unit displacement exceeds J, so v₃(Δ₁)=J. For opposing unit parts the nonunit cubic has valuation 3r; for agreeing parts it has valuation 2k+r. In both cases this is less than 3k and 2k+J. The unit cubic has valuation at least min(3k,2k+2r), strictly greater than either appropriate nonunit valuation. Thus the cubic congruence fails. This accounts for the lower quartic precision without giving up the exact discrimination at the cubic digit.

This is an anisotropic local read bound for the formal four-site observer, not an improvement of the actual prime-2 wall.

## Sharp linear precision in this vector

In fact the linear exponent can be reduced to **k+1**, and this is sharp with the other three exponents as above. The first derivative of x³ is not needed to transport F₁ to full cubic precision. The cubic equation alone gives Δ₃ divisible by 3^(3k−1), since c,w have valuation at least k. It consequently gives equal middle sums modulo 3. In the two-unit case, the relation dK=−3th holds modulo 3^(3k−1) already with C=0, and dividing by 3h leaves k−1≥1 digits. In the one-unit case the quadratic and quartic argument is unchanged. Opposing nonunit parts, or agreeing parts with r≤k−2, yield cubic valuation strictly below 3k−1, a contradiction without the linear equation. In the remaining case r=k−1 with agreeing parts, J=k and the bound on a−b gives v₃(Δ₁)=k. Now F₁≡0 mod 3^(k+1) forces c+w divisible by 3^(k+1); therefore (c³+w³)/3 has valuation at least 3k. The remaining cubic valuation is 3k−1, impossible at F₃ precision 3k+1.

To see sharpness, set c=w=3^k, a=b=1, D=u−v=3^k, S=u+v=−2·3^(k−1). Then F₂=0 exactly, F₁=5·3^k, and direct substitution gives F₃≡0 mod 3^(3k+1) and F₄≡0 mod 3^(3k). Here u,v=(S±D)/2 are integral in Z₃; lift the six residues to opposite strict positive chambers as in the linked terminal-seam result. Therefore (k+1,2k+1,3k+1,3k) is sufficient, and at fixed quadratic/quartic precisions neither the first nor the third exponent can be lowered individually.
