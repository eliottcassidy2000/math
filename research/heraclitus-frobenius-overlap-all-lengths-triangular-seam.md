# Integral Frobenius overlap at every truncation: a triangular cyclotomic seam

This settles the remaining short truncations of
`Z_p[X]/(X^K,(1+X)^(p^a)-1)`, and gives one proof of the seam valid at all lengths. The preceding [all-long-truncation result](https://github.com/eliottcassidy2000/math/blob/9b39e3db9b6529f95fe788e4296bfd8b9b9c4270/research/absolute-shtuka-frobenius-overlap-all-truncations-above-q.md) used a seam map that agrees with the identity modulo the seam. Agreement is unnecessary: the correction is strictly triangular in the marked powers of X, and this is enough. This is an integral local overlap calculation, not construction of an absolute shtuka.

## Recursion for all K

Let R=Z_p, a≥1, N=K−1, F_i=((1+X)^(p^i)−1)/X, e_i=(p−1)p^(i−1), s_i=p^(i−1)−1. The constant term contributes a free R. Let C_i(N)=R[X]/(X^N,F_i), with C_i(0)=0. There are two rules; a slot of exponent 0 in a square presentation is a unit pivot and contributes no module.

* If N≥s_i, use the square presentation by multiplication by X^N on B_i=R[X]/F_i. At i=1 the presentation is over the cyclotomic DVR. At i≥2 the matrix over R is equivalent to the direct sum of multiplication by x^(N−s_i) on the i-th cyclotomic DVR and p times multiplication by X^N on B_(i−1). This is a statement about matrices, so the +1 also applies to unit slots in the lower presentation. Dividing N−s_i by e_i gives e_i−r slots at height t and r at t+1. At N≥s_i all s_i lower slots already have positive height, since X^s_i=0 in B_(i−1)/p.
* If N<s_i, present on R[X]/X^N, a rank-N free module over R. In this ring the i-th cyclotomic polynomial is p times a unit: its leading monomial has degree e_i>N and all other coefficients are divisible by p with constant coefficient exactly p. So every one of the N slots in the rank-N presentation at i−1 gains one. In this range the presentation at i−1 already has N positive slots.

Equivalently, for N>0 use the least i with N≤p^i−1 if such an i≤a exists, and otherwise use i=a. At that rung use the known branch list: for 1≤j≤i, put N−s_j=e_j t_j+r_j, and write e_j−r_j slots at i−j+t_j and r_j at i−j+t_j+1. Discard zero slots, then add a−i to the retained exponents. At a threshold N=p^i−1, the next rung would give the same answer, with its new unit pivots discarded. At p=2, q=16, K=11, the result is one free slot and finite exponents 1,1,1,2,3,3,3,6,7,13.

## Proof of the triangular seam

Fix a rung i≥2 and write e=e_i, s=s_i, L=B_(i−1), O=R[X]/Φ_(p^i)(1+X), and x for its uniformizer. The common quotient is R[X]/(p,X^s): the top cyclotomic polynomial is p modulo F_(i−1), since (1+X)^(p^(i−1))=1 modulo F_(i−1), and F_(i−1) mod p is X^s. The intersection of the two monic polynomial ideals is their product (divide by a monic factor after using coprimality over Q_p). Thus the usual exact sequence of two ideals identifies B_i with the fiber product. Write its elements as (x^s u+Jv,v), where J lifts the degree-<s representative of v∈L to O. Put M=multiplication by X^N on L. In these coordinates multiplication by X^N on B_i is
```
(u,v) ↦ ( x^(N−s) [x^s u + Jv − x^(−N) J(Mv)], Mv ).
```

The key local comparison holds for *all* N. Reduce X^(N+j) modulo F_(i−1) to degree <s. Give a monomial cX^d the weight e·v_p(c)+d. Every reduction step strictly increases weight: it replaces X^s by terms of smaller degree with coefficients divisible by p, and e≥s+1. Sums cannot reduce the minimum weight. Evaluation into O has valuation at least this weight, so for 0≤j<s,
```
x^(−N) J(M X^j) ∈ x^(j+1) O.
```
Therefore T=J−x^(−N)JM is integral and its map L/pL → O/x^s O, in ordered monomials, is triangular with all diagonal entries 1. This is a claim about a linear map, not equality of ring identifications. In particular the map [x^s,T]:O⊕L→O surjects, and projection identifies its kernel with pL. This identifies the first component after dropping the factor x^(N−s). 

For N≥s, the bottom row on any R-linear splitting of this surjection is in p^b L, where b=⌊N/s⌋, because X^s∈pL. We have b≥⌈(N−s)/e⌉. The map on the splitting hence extends through multiplication by x^(N−s) to a map from all O to L: the fractional lattice x^(−(N−s))O lies in p^(−b)O. Subtract this map of the first output from the second. The result is multiplication by x^(N−s) on O and pM on L. With N<s, use the unit factor argument above instead. This closes the induction. The same weighted test works for arbitrary monic lower Eisenstein-mod-p relations of degree s and any upper DVR weight e>s, whenever their integral fiber product and common residue identification exist.

## Check

Independently reduce the rank-N lower triangular Toeplitz matrix with entry binom(p^a,i−j+1) when i≥j (zero otherwise), keeping sufficient p-adic precision. For example the nonconstant part at (p,a,K)=(2,4,11) has 10 pivots as listed above. The direct Toeplitz check and the abstract proof use different presentations.
