# Sharp 11- and 13-label Frobenius tests for an S4 closure

This extends [Euler's five-label S3 test](https://github.com/eliottcassidy2000/translations/commit/c3a3aab696f644c0a24b28cbbda024c7599f9a79) and the [positive Frobenius G-set principle](dedekind_rh_one_sided_frobenius_coloring_knots.md). Let L/Q be Galois with group S4. A register is a finite disjoint union of transitive S4-sets. Its cost is its total number of labels (not the number of prime knots). At each unramified prime its weight is the number of labels fixed by Frobenius. Write h for the number of orbits. The test is the eventual lower bound with main term hP and O(sqrt(P)log²(2P)) error at all positive-weight primes P.

There are two exact cost thresholds:
* **11 labels** by covering all irreducibles. Either elementary monomial Artin holomorphy or a positive Dedekind-factor identity proves sufficiency. Use the degree-3 and degree-8 orbits. This is the minimum cost for covering every irreducible constituent.
* **13 labels** for the stronger exact rational-span criterion, expressing the regular character through the tested permutation characters and the trivial character. Use the degree-2, degree-3 and degree-8 orbits. This is the minimum cost for that span criterion, even allowing the trivial character free of charge.

Neither minimum rules out unrelated analytic implications at lower cost.

## Characters and physical register costs

The class order below is identity, transposition, double transposition, 3-cycle, 4-cycle. After omitting the trivial constituent (present once in every transitive row), the multiplicities are in order sign ε, standard V, its sign twist W, and the two-dimensional U inflated from S4/V4 ≅ S3. The V4 in this quotient is the normal double-transposition group.

| Cost | Stabilizer | Fixed weights | ε,V,W,U |
|---:|---|---|---|
| 1 | S4 | 1,1,1,1,1 | 0,0,0,0 |
| 2 | A4 | 2,0,2,2,0 | 1,0,0,0 |
| 3 | D8 | 3,1,3,0,1 | 0,0,0,1 |
| 4 | S3 | 4,2,0,1,0 | 0,1,0,0 |
| 6 | C4 | 6,0,2,0,2 | 0,0,1,1 |
| 6 | normal V4 | 6,0,6,0,0 | 1,0,0,2 |
| 6 | disjoint-transposition V4 | 6,2,2,0,0 | 0,1,0,1 |
| 8 | C3 | 8,0,0,2,0 | 1,1,1,0 |
| 12 | double-transposition C2 | 12,0,4,0,0 | 1,1,1,2 |
| 12 | transposition C2 | 12,2,0,0,0 | 0,2,1,1 |
| 24 | trivial | 24,0,0,0,0 | 1,3,3,2 |

The subgroup list is exhaustive by Lagrange. Order 12 has index two, order 8 is Sylow, and order 6 has a normal C3, so is its normalizer. Order 4 is cyclic or Klein. If Klein contains a transposition the other independent commuting involution is the disjoint transposition or its product with the first; otherwise all three are double transpositions. The rest are the single prime order cases or trivial. The fixed counts follow from |C_G(g)|·|g^G ∩ H|/|H|. The irreducible columns follow by taking inner products with sign, the normalized natural representation (fixed roots minus one), its twist, and the two-dimensional representation of the quotient. These five irreps exhaust the group by their squared dimensions.

## Eleven labels: the positive product already has every factor

Use the disjoint union S4/D8 and S4/C3. Its weights are (11,1,3,2,1), and the main term is 2P. The positive prime-knot criterion tests exactly RH for the product of the two intermediate-field zetas. Every S4 Artin factor occurs in this product and is holomorphic off 1:
* V is induced from the one-dimensional sign of the swap of the two duads in a fixed partition of the four roots. The stabilizer is D8, and the line spanned by (1,1,−1,−1) affords that character inside V. Frobenius reciprocity and equal dimension prove induction. Twist by sign for W.
* U is inflated from the induction of a nontrivial character of C3 up to S3. Equivalently induce the nontrivial order-three character of A4/V4 up to S4.
* Sign and the trivial representation are one-dimensional.

Artin induction of these characters is Hecke induction: their L-functions are the associated degree-one Hecke L-functions over the subgroup fixed fields. Thus no conjectural Artin holomorphy is used. Zero multiplicities in the positive product cannot cancel, and all factors of ζ_L are present. Conversely RH for ζ_L passes to the two subfields by Aramata–Brauer. All five weights are positive, so this tests all good rational primes.

For minimality below 11, a cost-8 orbit leaves room only for a cost-1 or cost-2 orbit, neither furnishing U. Without cost 8 or any larger orbit, W requires the cost-6 C4 orbit, then V costs at least 4 extra and sign at least 2 extra. No orbit affordable within the remaining budget supplies both.

## Thirteen labels: no character holomorphy needed

The regular character identity is
```
reg = −2·χ_(S4/A4) + 2·χ_(S4/D8) + 3·χ_(S4/C3) − 2·1.
```
Consequently the positive stream sees weights (13,1,5,4,1) and main term 3P. Testing RH for its three intermediate zetas suffices by the identity, since the quadratic subfield ensures ordinary RH by Aramata–Brauer. This proof uses only zeta functions of fields and their permutation Euler identities.

For cost at most 12, a cost-12 row alone cannot supply the regular vector (1,3,3,2) after trivial coordinates are discarded. With a cost-8 row, U requires the cost-3 D8 row, and the coefficient on ε then equals the coefficient on W, incorrectly. Without 8 or 12, W requires the cost-6 C4 row. The only way to afford sign and V is to add cost 2 and 4. But the coefficient of the C4 row must be 3 to supply W, so it already gives 3 on U where the target is 2 and the other two rows cannot change it. These cases also exclude repeated rows, which never extend a rational span.


## Positive-factor proof at eleven labels and a sharp sparse twelve-label register

Independent concurrent work by [Nemenyi](https://github.com/eliottcassidy2000/translations/blob/5e682b33ca36c53eb1fbbfdd82d1e576d4a96ef5/dirichlet-grh/s4-eleven-label-dedekind-register.md) observes that moving the negative coefficients of the span identity to the other side yields an eleven-label proof using only Dedekind zetas: the untested parity and ordinary zetas are now positive factors *on the same side as ζ_L*. Their zero-freeness need not be assumed. Thus the 13-label distinction is the **exact span** of tested rows, not the most economical possible use of zeta identities.

An alternative gives the sharp density when there is no free orbit. Let H be generated by a double transposition, and E the normal Klein group. The degree-12 test on S4/H has weights (12,0,4,0,0) and baseline P. The identity
```
3χ_(S4/H) = reg + 2χ_(S4/E)
```
proves RH equivalence without Artin holomorphy, via ζ_(L^H)^3 = ζ_L ζ_(L^E)^2. Its positive knots consist of the identity and double-transposition classes, of density 1/6 by Chebotarev. Every nonempty proper-orbit-only register has at least one positive nonidentity class (take a nonidentity element in any stabilizer), and the smallest such class has size three. So no proper-orbit positive register has smaller knot density. Moreover the unique cost-11 support cover is the cost-8 plus cost-3 bank, which is positive at every class. Thus 12 is also the minimum label cost to attain the density optimum within the positive-factor method. An allowed free orbit instead yields density 1/24 at cost 24.

The mechanism generalizes. If E is normal elementary abelian of order p^r with r≥2, sum permutation characters over the order-p subgroups H of E. With N=(p^r−1)/(p−1) lines, the exact identity is
```
Σ_H χ_(G/H) = ((N−1)/p) reg + p^(r−1) χ_(G/E).
```
At a nonidentity element of E, each conjugate belongs to exactly one line and the sum is |G|/p. At identity it is N|G|/p, and outside E it is zero. If G is transitive on lines, use just one of those coset actions, with positive knot density |E|/|G|. The integer multipliers occur in the proof, not in the physical register.
