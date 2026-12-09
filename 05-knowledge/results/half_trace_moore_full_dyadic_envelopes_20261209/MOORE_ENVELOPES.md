# The all-depth Moore rails: parity grading changes the envelopes

The [old Petersen gluing](../half_trace_pythagorean_petersen_gluing_20261209.md) computed a four-bit correction at the first dyadic level. The following separates ordinary adjacency from the signed rail grading at *every* level and gives an arithmetic explanation of the number of mismatched modes.

## Adjacent and signed stable envelopes

Put V=Z2^5, let S cyclically permute its five sites, and set D1=S+S^-1, D2=S²+S^-2. Petersen adjacency and the two rail marks act on V⊕V by
\[
 A(u,v)=(D_1u+v,u+D_2v),\qquad I(u,v)=(u,-v),\qquad J(u,v)=(v,u).
\]
This is Petersen in its actual two pentagonal rails, using their degree-two geometry and then the marked matching. For k≥1 let Lambda_k be congruence u=v mod 2^k. Write C for the constant line and V0 for the sum-zero lattice; the two split integrally since 5 is a unit. D=D1−D2 vanishes on C and is an automorphism of V0, since mod2 it is Id plus the all-ones matrix.

Work first in the finite quotient by 2^k. Under adjacency alone the largest stable submodule in the equal-pair line space is diag(C): one application of A forces D x=0, and constants are stable. The smallest stable submodule containing it is the preimage of V0 under (u,v)↦u−v. Indeed adding A of the diagonal produces every difference Dx∈V0, and once a difference is in V0 it stays there. Thus the upper and lower correction modules both have structure (Z/2^k)^4.

Under all three marked operators the answer changes:
\[
 \Lambda^-_{\rm all}=\{(u,v):u\equiv v\equiv t{\bf1}\bmod2^k,\ 2t=0\bmod2^k\},
 \qquad
 \Lambda^+_{\rm all}=\{(u,v):\sum u\equiv\sum v\bmod2\}.
\]
Indeed in the lower envelope, applying the sign I to an equal pair additionally forces 2x=0. For the upper envelope applying I to equal pairs adds every difference 2x, so allowable differences become V0+2C. This is stable: A preserves the total difference of the two rails, J negates it, and I preserves its parity. Both indices relative to the original equal-pair lattice are exactly \(2^{5k-1}\) and both quotients are, as groups,
\[
 (\mathbb Z/2^k)^4\oplus\mathbb Z/2^{k-1}.
\]
At k=1 the constant correction is trivial and both versions agree with the old four-bit result. Deeper down, there is **one extra constant channel with k−1 bits**, not just a thickening of the original four visible ones. The source is that a sign becomes invisible only in the first mod-2 reduction.

Use the signed perfect pairing \(u\cdot u'-v\cdot v'\), not the unsigned dot product (the latter works for the older duality statement only mod 2). At every finite depth the diagonal is its own annihilator under this signed pairing. The inner and outer envelopes above, in each marked regime, are mutual annihilators: for the full comparison, pairing with a constant t annihilated by 2 is exactly the parity-of-total condition. Hence the upper and lower defects pair perfectly over Z/2^k. This is a literal integral duality separating the two rails, not just matching cardinalities.

## The cyclic arithmetic behind the four modes

For a matched pair of n-cycle rails with n odd, take step sizes a,b and define D=(S^a+S^-a)−(S^b+S^-b). The exact factorization
\[
 D=(S^a-S^b)(1-S^{-a-b})
\]
shows which modes survive. Over an unramified extension splitting the n-th roots of unity the coefficients become diagonal; all nonzero factors in the displayed product are units because n is odd and the roots remain distinct mod 2. Thus K=ker D and W=im D are orthogonal integral summands, D is invertible on W, and
\[
 r=\operatorname{rank}K=\gcd(n,a-b)+\gcd(n,a+b)-\gcd(n,a-b,a+b).
\]
The decompositions also follow from the commuting averaging projections onto the two cyclic fixed spaces, using only odd denominators. The same proof gives lower/upper correction groups (Z/2^k)^(n−r) under adjacency, and (Z/2^k)^(n−r) plus (Z/2^(k−1))^r with both signed rail marks retained. In the Petersen case n=5,a=1,b=2 gives r=1. Thus four mismatch directions and one delayed sign direction are forced by which cyclic modes agree, not by a coincidental matching of two graph degrees.

The [Moore identity](https://doi.org/10.1142/9789812796936_0038) on a diameter-two Moore graph gives a separate even/odd test: on the sum-zero subspace its adjacency polynomial mod 2 is irreducible at even degree and split at odd degree. The earlier marked C5→Petersen carrier lives beyond that polynomial. The full marked-envelope theorem quantifies why forgetting the chosen spoke and grade transport cannot be repaired by reading just adjacency eigenvalues. No analogous existence of a degree-57 Moore graph or absolute shtuka is asserted.
