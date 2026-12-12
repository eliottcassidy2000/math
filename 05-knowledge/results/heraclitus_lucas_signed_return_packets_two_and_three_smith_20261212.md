# Signed Lucas returns: the order-27 and order-54 packets touch only at 2

Dec. 12, 2026. Extension of [Ramanujan's odd-return packet theorem](ramanujan_lucas_primitive_return_packets_and_crt_smith_20261212.md). Unlike the odd-only analysis, this includes both primitive orders 3^j and 2·3^j (j≥1). In the integral reciprocal activity coordinate the two signs cross only at the same level, and exactly to first order at 2. This is a finite arithmetic gluing result, not an elliptic torsion or absolute-shtuka assertion.

## Coordinate and exact cross-resultant

For r=y/x from z²−z−a, use B=−1/a=2+r+r⁻¹. Let P_j(B) be the monic polynomial for r of primitive order 3^j, and Q_j(B) for r of primitive order 2·3^j. Thus Q_j(B)=−P_j(4−B), since their degree d_j=3^(j−1) is odd and r↦−r interchanges the orders. Distinct roots in each packet are indexed by reciprocal classes.

For primitive odd-order r,s, the difference of a positive and negative value is
`(r+s)(1+(rs)⁻¹)`. If r≠s, the first factor is a unit: up to a root of unity it is 1+u for u nontrivial of 3-power order, and Φ_(3^k)(−1)=1. The second is a unit unless rs=1, by the same argument. If the classes match, exactly one of these exceptional cases occurs and the product is 2 times a unit. This proves
```
|Res(P_i,Q_j)| = 1       if i≠j;
|Res(P_j,Q_j)| = 2^d_j.
```
Moreover Q_j modulo P_j is 2 times a unit in Z[B]/P_j: their reductions agree modulo 2, and taking norms of the quotient by 2 gives ±1. Thus a same-level sign pair has exactly d_j binary gluing constraints, with no mod-4 constraint. This is not just a determinant calculation.

## Integral Smith data for the full signed bank

Take the natural polynomial remainder map from Z[B]/(∏_(i≤J) P_i Q_i) to the product of all 2J individual orders, and set D=∑d_j.

- At 2: distinct levels separate by unit resultants (within a sign, from Ramanujan; across signs, above). For each pair divide monically by P_j, so its first block maps isomorphically onto the P_j component and the remaining block is multiplication by P_j on the Q_j component. This is 2 times a unit there, by the symmetric norm argument. Thus the local exponents are D zeros and D ones.
- At 3: opposite signs separate by unit resultants. The positive coordinate generates precisely the same order as a since a is a unit, and the inverse of B is integral because B is a unit. The negative family is its reflection B↦4−B. Hence the ternary Smith exponents are two copies of Ramanujan's J−i with multiplicity d_i, including zeros.
- Away from 2 and 3: all resultants are units. Align the two lists of local exponents in increasing order to obtain the ordinary integer Smith factors.

At J=3 the orders 3,6,9,18,27,54 have a 26-dimensional remainder map with **13 factors 1, five factors 2, six factors 6, and two factors 18**. In particular the degree-nine order-27 and order-54 pair contributes nine shared binary coordinates. The ternary losses instead couple *different* levels within each sign.

## Why the activity coordinate can hide the boundary

For a negative packet B=(1−r)(1−r⁻¹) with positive-order r. It has v₃(B)=1/d_j, all conjugates reduce to 0, and its norm is 3: the norm of 1−r in the full cyclotomic field is Φ_(3^j)(1)=3. Hence Q_j is Eisenstein at 3 with constant term −3, and a=−1/B has v₃(a)=−1/d_j. The positive packet consists of units instead. In fact Z[a]=Z[B,1/3] for a negative packet: writing Q_j=T^d+3C(T), C(0)=−1, the minimal polynomial identity divided by B^d expresses 1/3 as a polynomial in a; conversely the identity expresses B⁻¹ as a polynomial in B over Z[1/3]. Finally B=−1/a belongs to Z[a] because the reciprocal polynomial for a has unit constant term. Thus naively forming the signed finite rings in the original activity coordinate erases the negative sector's entire ternary boundary.

## Exact replay

From U_n(a)=Σ_k binom(n−1−k,k)a^k, divide U_(3s) by U_s exactly; let F_j be the quotient and form P_j(B)=B^s F_j(−1/B), Q_j(B)=−P_j(4−B). Integer Sylvester determinants for all 16 P_i,Q_j pairs with 1≤i,j≤4 gave the diagonal absolute resultants (2,8,512,134217728), every off-diagonal entry 1, and all four Q_j reduced to B^d_j modulo 3 with constant −3. For example
```
Q_1 = B−3
Q_2 = B³−6B²+9B−3
Q_3 = B⁹−18B⁸+135B⁷−546B⁶+1287B⁵−1782B⁴+1386B³−540B²+81B−3.
```
Compare the earlier [reciprocal carrier action](../results/reciprocal_lucas_carriers_20261028/THEORY.md): scalar reciprocal traces discard the relative inversion bit, whereas the two distinct integral sign families here are separated rationally but coalesce pairwise at the binary boundary.
