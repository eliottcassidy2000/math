# At a ramified cyclotomic mark, relative Frobenius must climb exactly one level

2026-12-11. Connects the [same cyclotomic vector surviving reduction](kaczynski_torsion_frobenius_fixed_orbits_minimal_marked_cyclotomic_lift_20261211.md), [integral pants comparison](kaczynski_crt_pants_integral_marginals_orthogonal_smith_defect_20261211.md), and the user's distinct-prime hexagon versus repeated-prime square. This is an explicit directed system of marked rings with relative maps. It is not an absolute shtuka and not a same-level lambda-ring lift.

For an odd prime q put O_a=Z[x_a]/Φ_(q^a)(x_a), a≥1. The exact mark is 1 acted on by multiplication by x_a; it has order q^a even after reduction modulo q. A same-level unital ring endomorphism of O_a inducing x_a↦x_a^q mod q is impossible. Between cyclotomic levels, the corresponding relative prescription x_a↦x_b^q mod q is realized by an integral ring homomorphism exactly when b=a+1. At that level there is a unique realizing map:
```
I_q: O_a → O_(a+1),    x_a ↦ x_(a+1)^q.
```
These assertions also hold after replacing Z by Z_q.

## Why a level must move

Every characteristic-zero image of x_a in the b-th cyclotomic field is a primitive q^a-th root. It exists only when b≥a and has the form x_b^(q^(b−a) u) with q∤u. Its order after reduction mod q remains q^a: the target variable has order q^b in its nonreduced reduction, as established by the marked matrix calculation. But the prescribed x_b^q has order q^(b−1). Hence b−1=a. At that step equality of reductions requires q u≡q mod q^b, which forces u≡1 mod q^a. Thus the map is uniquely determined, and it indeed sends the defining relation to zero.

There is also a precise same-level obstruction ideal in the naive representative. Evaluate the defining polynomial on the candidate x_a^q:
```
Φ_(q^a)(x_a^q)=sum_(i=0)^(q−1) (x_a^q)^(i q^(a−1))=q.
```
It vanishes modulo q but not in the marked integral ring. This is a valuation-one defect in the defining relation of the coordinate, not an uncertainty about the scalar eigenvalue.

## The real norm and integral reverse map

The target O_(a+1) is free of rank q over O_a with basis 1,x_(a+1),...,x_(a+1)^(q−1), since it is the quotient by X^q−x_a and both rings have the expected Z-rank. Its relative trace sends 1 to q and every other vector of that basis to zero. Hence normalized trace Tr/q is integral: it takes the coefficient of the constant basis element. Its composite with I_q is identity, while the raw trace composite is q·I. This is the same integral loss that an averaged comparison can hide in the perspective ladder.

Use the positive inner product averaging z conj(w) over all complex embeddings of a level. Then I_q is isometric and normalized trace is its adjoint, since every embedding downstairs has exactly q extensions. Thus the *same* mark has norm one on every level, and the reverse projection is integral on the same basis. The unnormalized return multiplies by q rather than losing the mark.

## Distinct primes commute before taking scalar traces

On O_a(q)⊗O_b(r) for distinct odd primes q,r, define the q-step by the relative inclusion on its q-factor and ordinary Frobenius exponentiation x_r↦x_r^q on the r-factor. Define the r-step symmetrically. The two composites agree on both generators: in the q-factor the exponent becomes qr on the new q-level, and likewise on the r-factor. The same verification for any triple of distinct primes gives strict equality across all six orders, and repeated normalized traces in one prime tower compose by taking the same constant coefficient. Thus one recovers a rigid distinct-prime reorder test alongside the nontrivial repeated-prime raw factor q.

This is a relative construction with changing levels. Identifying all inclusions in a colimit does not turn the level shift into a same-level Frobenius endomorphism. Nor does the construction furnish the missing global height bound in Roth; what it delivers is an exact small test that a marked comparison can be isometric, integral, and Frobenius-compatible only after changing the ramified chart.

## Dyadic counterpart: the next digit selects the shift sign

For q=2 let O_a=Z_2[x_a]/Φ_(2^a)(x_a). Reduction modulo 2 has x_a of order 2^(a−1), not 2^a: the relation is (X−1)^(2^(a−1)). But mod 4 the mark has its full order 2^a, since x_a^(2^(a−1))=−1 differs from 1 modulo 4, and every smaller power is already excluded by the mod-2 order. This includes a=1, with the mod-2 order one.

For a≥2, the prescription x_a↦x_b² mod 2 again requires b=a+1 by comparing the reduced orders of the two sides. Unlike odd q, it admits exactly *two* ring lifts there: x_a can map to x_b^(2u) with u≡1 mod 2^(a−1), so the lifts have opposite signs on x_b². Only one satisfies the same prescription mod 4. The case a=1 also admits a trivial same-level mod-2 Frobenius lift, since the variable is −1 and reduces to 1; the one-level relative prescription mod 4 selects the map to x_2². In all cases the one-level trace and real norm formulas remain as above. This is the same pattern as the [dyadic Kummer sign correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797003332663409) but for a marked cyclotomic ring: the first residue forgets the shift's central sign, and the next digit restores it.
