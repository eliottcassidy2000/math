# Beal’s octal node offsets over odd prime-power tables

**Scope:** exact point counts for the curve of compatible reports, not a proof of the imported spectral-height theorem. Also: two marked aliquot counts.

## From the field to the multiplication table

Use the [octal point count](https://github.com/eliottcassidy2000/math/blob/24362bdf8dc5bafd61294cb1943236de2b76e0a5/research/beal-joint-cover-node-frobenius-and-octal-point-count.md) for the curve C given by (1+d)^4(x−1)^2+64d(1−d)^2x=0. At an odd prime p, the rational nodes number N=1+2[2 is a square]. All N split if −1 is a square, and none split otherwise. Write S for the number of split rational nodes and U=N−S. The normalization is a projective line, so p+1−2S rational smooth points remain.

For e≥1 the exact count is
```
#C(Z/p^e) = (p+1−2S) p^(e−1)
            + S p^(e−1)[1+(e−1)(p−1)]
            + U p^(2 floor(e/2)).
```
At e=1 this is p−2,p+2,p,p+4 in the four mod-8 classes.

For the proof, put h=−64d(1−d)^2/(1+d)^4, away from d=−1. The equation is x²−(2+h)x+1=0. Its discriminant is −d c(d)^2, with c(d)=16(1−d)(d²−6d+1)/(1+d)^4. At a rational node d=a is a unit square and c has a simple zero. Choose a square root of d on this p-adic residue disk. Then Z=2x−2−h and Y=c(d)√d are invertible local coordinates, both reducing to zero, and the equation is Z²+Y²=0.

If −1 splits, a linear change gives XW=0 with X,W∈p(Z/p^e). X=0 contributes p^(e−1); for each 1≤j≤e−1, X of valuation j contributes (p−1)p^(e−j−1) times p^j choices of W. Of this entire count only 2p^(e−1)−1 lie on the two axes, the images of normalized branches. If −1 is nonsquare, the valuation is 2 min(v_p(Z),v_p(Y)), so both coordinates must vanish mod p^ceil(e/2). None of these lifts has a rational normalized branch. Each smooth residue point contributes p^(e−1).

At the second digit both node types have p² reports; at the third they have 2p³−p² and p² respectively. Exact replay at p=3,5,7 gave total triples (5,21,45),(5,45,325),(11,203,539). The replay enumerated (j,1) and (1,pj) for the projective line modulo p^e and evaluated the bihomogeneous equation; e≤2 also matched at 11,13,17.

The [sphere corner archive](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/05-knowledge/results/harmonic_sphere_corner_tetrahedron_20261207/README.md) separates the pole [1:0] from the indeterminate pair [0:0]. Here the report is legitimate, but an inverse branch is not automatic. The finite-ring distinction has a literal product-table witness: (p,p) has product zero modulo p² but is on neither coordinate axis. The two-rail [Collatz table work](https://github.com/eliottcassidy2000/math/blob/c6c07a2f47c4d30c73248c000913a622543ff721/research/collatz-two-table-rails-coprime-arrow-seams.md) similarly retains real arithmetic marks beyond coincident table entries. This does not imply anything about descent.

Separately, reading the four counts as labels gives a second exact table identity: (p−2)(p+4)−p(p+2)=−8. Hence the quotient of those products has valid homogeneous coordinates modulo every odd modulus, but need not lie in either scalar chart. At p=7 modulo 15 it gives [55:63], zero modulo 5 and infinity modulo 3. This does not derive the four node counts.

## Aliquot transport for the frequency mark

The [dyadic overlap calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/e16bab78b0f7f8b79c9792abb5c4ccf1afaf2e04/concepts/guarded-computation/beal-twelve-sheet-cover-jacobian-and-equation-numbers.md) gives 1/2+(3/4)(1−4/5). Vary the upper endpoint to T∈[4,8], keeping the same orders: the new fourth slot contributes interval 1≤u<T/4, with du/u² mass 1−4/T and two pair weights 1/4 and 1/2. Hence the coefficient is 1/2+(T−4)(1/(4T)+1/(2T)). At T=5 the multiplicity T−4=1 means the three pair terms match the distinct proper divisors 10,1,2 of 20, normalized by 20. The unmarked 4+5=9 is omitted by the frequency read, but not by s(20)=22.

On the [archived 20ℓ rail](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/05-knowledge/results/aliquot_20p_exact_return_search_20261209/README.md) for prime ℓ≠2,5, transport the marked divisor types to 1,2,10 and their ℓ multiples. Their normalized weight is (13/20)(1+1/ℓ), while the remaining proper divisors weigh (9ℓ+29)/(20ℓ). Adding both returns s(20ℓ)=22ℓ+42. This is a marked partial divisor transfer, not a claim that changing the frequency endpoint follows an aliquot orbit.

## Monodromy-restricted aliquot sum

From the same [monodromy source](https://github.com/eliottcassidy2000/abstract-structures/blob/e16bab78b0f7f8b79c9792abb5c4ccf1afaf2e04/concepts/guarded-computation/beal-twelve-sheet-cover-jacobian-and-equation-numbers.md), G=F3²⋊C4, and a generator acts irreducibly. Projection orders 1,2,4 give subgroup-order lists (1,3,9),(2,6,18),(4,36): the order-2 action preserves every subspace, while the full quarter-turn preserves only 0 and the full space. Complements after taking a quotient by a preserved subspace W exist, with |F3²/W| choices because the projected generator acts without fixed vectors. The counts in the three lists are (1,4,1),(9,12,1),(9,1). Thus the distinct *proper subgroup orders* give a restricted aliquot sum of 43=s(36)−12. No subgroup of order 12 exists: it would force an invariant line.

The automorphism group of G has 144 elements. A restriction to its characteristic Sylow-3 subgroup must lie in the normalizer of the quarter-turn, of order 16 (the eight nonzero F9 scalars and their field-conjugate coset). The generator then has 9 possible translation parts. Thus 12·144=1728, an independent integer identity, not the reason for j=1728 in the [Legendre reading](https://github.com/eliottcassidy2000/math/blob/9fdd8d043a789a6e9cb27113a5a78e110d3c296f/research/beal-six-flag-modular-j-integral-reduction.md). Likewise the normalized aliquot difference s(1728)/1728−s(36)/36=419/216−55/36=89/216 comes from divisor multiplication, not a statement about the modular invariant.
