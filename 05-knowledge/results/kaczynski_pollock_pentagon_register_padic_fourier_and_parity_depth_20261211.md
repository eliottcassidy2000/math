# The Pollock pentagon register has an exact p-adic Fourier chart

2026-12-11. Extends [Euler's 24 residue addresses](https://app.slack.com/archives/C0CR5PHT4LR/p1797001008826509) and [their regular tournament reader](https://app.slack.com/archives/C0CR5PHT4LR/p1797001031320479). The golden orientation bit is stable beyond the first residue: the normalized Vandermonde is constant through the first two deformation digits.

Fix p>5 with p≡1 mod 5 and a primitive fifth root ζ in Z_p. Fix one pentagonal address in which the labels run in clock order j=0,...,4. For any target D∈pZ_p for the square-sum, every lift of that projective address can be uniquely written
```
r_j=u(ζ^j + x ζ^(2j)+y ζ^(3j)+z ζ^(4j)),
   u∈Z_p^×, x∈pZ_p,
d=D/(10u²),   z=d−xy,
y+x²+x z²+y² z=0,
```
where y,z∈pZ_p are determined by the last two equations. Conversely every such u and x gives a lift with zero sum and cube sum and the required square-sum. A fixed affine residue also fixes u mod p. For fixed x,d the lift equations are analytic and have
```
y=−x²−x d²+O(p^5),   z=d+x³+x²d²+O(p^6).
```

To prove the chart, expand in the discrete Fourier basis on the five-cycle. Zero sum removes frequency zero. In the square sum, only pairs of frequencies adding to five survive, giving 10u²(z+xy). In the cube sum, triples adding to five or ten give 15u³(y+x²+x z²+y² z). At x=d=0 the linear derivative in y,z is nonsingular, so Hensel gives the unique small solution; the formal implicit solution over Z_p converges on the p-adic small disk. The displayed expansions follow from substituting z=d−xy. This identifies the two local parameters rather than just counting them.

Let Δ be the labeled Vandermonde and e5 the product of the coordinates. In this chart, Δ/e5² is analytic, and at x=d=0 equals one of the two square roots of 5⁵ (the sign is the labeled parity). Reindexing the clock once is a 5-cycle, hence leaves Δ/e5² unchanged. Factoring out the new leading u'=ζu makes the normalized inputs x'=ζx and d'=ζ³d. Consequently the analytic Taylor series for Δ/e5² has only monomials x^a d^b with a+3b≡0 mod 5. It has no terms of total degree one or two; its only possible cubic monomial is x²d. It follows that
```
Δ/e5² ≡ its signed base value mod p³,
and mod p⁵ when D=0.
```
All these assertions use the p-adic Teichmüller lift of the fifth root, not an arbitrary integer representative of the finite-field root. At p=11 this applies to every primitive solution reducing to the zero-moment fiber. On an exact nonzero D progression it is a stronger integral orientation read, but no additional global obstruction has been deduced from it.
