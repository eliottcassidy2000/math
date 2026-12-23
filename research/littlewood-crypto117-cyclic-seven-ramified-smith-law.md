# All-depth cyclic seven-tournament Smith law, including the ramified prime 7

Ordered session 158/223; pinned crypto-notes manifest directory 000117 (manifest only). Independent cyclotomic integer algebra extending 115–116. Contrast the regular7 carousel (winning differences {1,2,3}) with the polarized7 seed and DRT seed.

Write P for the seven-cycle permutation. The fixed shifted seed Gram K=G+J+I is 8I+4(P+P^-1-P³-P^-3). Let t=2^h, a=8t-1=n_h, Q=64t³-80t²+24t-1. **Theorem:** the fixed-size block B_h=tK-I has
coker(B_h) ≅ Z/Q ⊕ Z/(aQ),
for all h>=1. In particular at h=1, the doubled signed tournament torsion is (Z/239)², contrasting the polarized seed's (Z/495)² and the DRT seed's (Z/15)^6.

## Spectral arithmetic away from 7
At trivial seventh root K eigenvalue8. For nontrivial ζ, put y=ζ+ζ^-1, which satisfies y³+y²-2y-1=0. Then K eigenvalue λ=4(y+1)². The three distinct such λ (each twice) satisfy λ³-24λ²+80λ-64=0, whose discriminant is 4^6*49. Thus det B=a Q². Mod any odd p≠7 the three λ remain distinct, and the trivial mode is disjoint at a zero because Q(1/8)=7/8. Diagonalize the circulant over an unramified extension containing the seventh roots (7 prime to p). At a prime dividing Q, exactly two eigenvalues of B vanish mod p and both have p-adic valuation v_p(Q), since the other two conjugate λ are distinct units in the norm product. At a prime dividing a instead only the trivial eigenvalue contributes. Smith valuations are unchanged by unramified scalar extension. At p=2, B≡-I, no torsion.

## Exact ramified seam at 7
If h not divisible3 then t≠1 mod7, a and Q are units. If h divisible3, t≡1 mod7, a is divisible by7 with arbitrary higher valuation, while Q≡7 mod49 (Q'(1) divisible7), hence v7(Q)=1.

Represent B as multiplication by its symmetric Laurent polynomial in Z_7[X]/(X^7-1). Multiplying by the unit X³ yields
f(X)=a X³-4t(X²-1)²(X²+1).
At X=1+y modulo7, f has exactly order2 in y. Its leading coefficient is a unit, so Hensel factor it as a unit leading scalar times monic quadratic P(y)≡y² mod7 times a factor invertible modulo y. In the quotient by g(y)=(1+y)^7-1 the latter factor is a unit (g≡y^7). Thus the presentation reduces to the free rank-two Z_7 module Z_7[y]/P, further quotiented by multiplication by g.

In that rank-two module y² is divisible by7, and therefore
g=7y+21y²+35y³+...+y^7 ≡7y mod49.
The multiplication matrix of g has every entry divisible7 and at least one entry exactly valuation1 (its action on 1). Hence its two Smith valuations are 1 and v7(det B)-1=v7(a)+1. This handles the entire ramified obstruction rather than pretending the constant and cyclotomic coordinates split integrally at p=7.

Combining primary data gives exactly the stated global two factors Z/Q and Z/(aQ).

For h>=2, apply 115: full skew torsion is (Z/Q)^(2^(h-1)) ⊕ (Z/(aQ))^(2^(h-1)) ⊕ (Z/a)^(2^(h-1)-2), plus one free Z. At h1 cancel its split Z/a factor and obtain (Z/239)². At h=3, a=63, Q=27839=7*3977, the seed block has 7-primary Z/7⊕Z/49, not two independent trivial/cyclotomic reductions.

Three historical roots: cyclic-vs-field Paley7 charts, mod7 ramified marked determinant seams, and the ordinary automorphism/Smith distinction at regular7. This gives complete integral fixed-seed arithmetic for all three regular-seven isomorphism classes when combined with 115 and 116.
