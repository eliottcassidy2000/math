# Modulo 16 separates all six ramified dyadic quadratic registers

The [odd-slope relative groups](https://github.com/eliottcassidy2000/math/blob/a640ad711f3956c6725f8c30e1bb4db41c03e08c/research/lagrange-hodge-odd-dyadic-slope-relative-unit-returns.md) and [quadratic unit norms](https://github.com/eliottcassidy2000/math/blob/b56b01655f67c2894dd09d25ac60ce73df4884f8/research/cauchy-hodge-ramified-quadratic-conjugation-and-norm-all-fields.md) keep different parts of the local coefficient data. Retaining norms of valuation-one elements as well as units gives a short **complete discriminator** of the six ramified quadratic rings. The first uniform modulus at which their ambient truncated coefficient rings are pairwise nonisomorphic is **16**, not 8. The claim is about the quadratic coordinate ring (D) used in the partially ramified model, not an assertion that the crossed quotient alone retains this norm of a nonunit.

Use representatives (d=-1,3,2,-2,10,-10) for the six ramified fields, with (D=\mathbb Z_2[\sqrt d]). For the ring (D/16D), let (U) be the set of odd determinant residues modulo 8, and (V) the set of residues (N(z)/2\bmod8) from determinants of valuation exactly one. The determinant is that of multiplication on the free rank-two module over Z/16; every unital ring isomorphism fixes the scalars and preserves both sets.
```
d         U           V
-1        {1,5}       {1,5}
 3        {1,5}       {3,7}
 2        {1,7}       {1,7}
-2        {1,3}       {1,3}
10        {1,7}       {3,5}
-10       {1,3}       {5,7}
```

For even d, a unit (a+b\sqrt d) has a odd, and (a^2-db^2\bmod8) is either 1 or (1-d\bmod8). The ramified uniformizer (\sqrt d) has (N(\sqrt d)/2=-d/2). Every other valuation-one element differs from it by a unit, so V is the indicated coset of U. For (d=-1,3), units have one coefficient odd and one even, which gives the norm set {1,5}; (1+\sqrt d) is a uniformizer of normalized norm ((1-d)/2). This gives the other two rows. Direct enumeration of all 256 pairs of coefficients per field modulo 16 gives the same table.

The six signatures are distinct. Sharpness follows from the literal presentations for d=2 and 10: both (D/8D) are ((\mathbb Z/8)[t]/(t^2-2)), so no invariant of that abstract ring can separate them at modulus eight. At modulus 16 the normalized nonunit norms do separate them. Thus the distinction comes from one extra marked norm digit, not from another analysis of the abstract unit group. This is local coefficient arithmetic, not an integral Hodge statement.
