# Four-point zero autocorrelation is a seven-subgroup phenomenon

[Riemann's cyclic crown obstruction](./riemann-gilbreath-crown-cyclic-prime-power-descent-obstruction.md) uses one Frobenius orbit. At prime orders with two orbits, there is a different obstruction: a four-point shore would need zero binary autocorrelation, and that forces a literal subgroup of order seven.

## Exact four-point lemma in any finite odd abelian group

For a four-element set A in a finite abelian group of odd order, let a be its binary indicator in the group algebra over F2. Then
```
a^- a = 0  iff  A = x + {0,d,2d,4d} for some d of order 7,
```
where inversion reverses differences. Consequently there are no such sets when 7 does not divide the group order, and there are exactly 14 such sets in each coset of every subgroup of order seven. The generating subgroup and its coset are unique.

**Proof.** Color each edge of the four-point complete graph by its unoriented difference {d,-d}. The coefficient at either nonzero member of a color is the number of these unordered edges. For a fixed d, its full color graph is a disjoint union of odd cycles of length ord(d) (or, on the four chosen points, induced subgraphs of those cycles), so there are at most three edges of a color. Zero autocorrelation therefore partitions the six edges into three pairs of equal colors.

If all three pairs are disjoint edges, set one vertex at 0 and the others at a,b,c. The pairs through 0 give c=b±a, c=a±b, and c=±(b-a). The first two force c=a+b since the group has no 2-torsion and the points are distinct. The third is then impossible. Thus there is an adjacent repeated color. Translate and orient it as 0,d,2d. Its order is not 3, since a triangle would give three edges of one color. The third edge of the triple has color {2d,-2d}, so the fourth point must be one of -2d,-d,3d,4d (discarding repeats). The middle two add a third edge of color d and are excluded. Reflecting about the middle of the triple interchanges -2d and 4d. For 4d, its distances to the triple are the colors of 4d,3d,2d; the first two must be equal. This forces 7d=0. Conversely, in order 7 the set {0,d,2d,4d} has every nonzero color twice. On C7 the 35 normalized four-sets containing 0 include exactly 8 such sets (check the six colors), hence 14 in the coset by translation incidence. This last count can also be read from the affine orbit of the displayed set.

## A two-copy crown consequence at safe primes

Let p=2l+1 with l an odd prime and p>7 prime. Then **no single cyclic translation orbit** of binary rectangles gives exactly two copies of every off-diagonal ordered pair on C_p and zero copies of diagonal pairs. This includes p=23 and 47, where the primitive-root obstruction with base 2 does not apply.

Indeed, for disjoint shores A,B a putative orbit must satisfy
```
a^- b = 2(J-1),       |A| |B| = 2(p-1)=4l.
```
The sum of the two sizes is at most p. Factor pairs (1,4l) and (2,2l) are therefore impossible, leaving a four-point shore. The order of 2 modulo p is either l or 2l (orders 1 and 2 would force p<=3). In the latter case the single-Frobenius-orbit argument already excludes the orbit. In the former case primitive p-th roots have exactly two Frobenius orbits. The reduced product a^-b is zero modulo 2. Neither factor can vanish in both orbits: divisibility by all of Phi_p would force its degree-<p binary coefficients to be all constant, impossible for the proper nonempty shores. Thus each factor vanishes on exactly one orbit. Since l is odd, inversion exchanges the two Frobenius orbits. Hence the four-point shore multiplied by its inverse vanishes on both orbits; at 1 it also vanishes since its size is even. The p roots are simple in characteristic two, so its binary autocorrelation is zero in F2[C_p]. The four-point lemma contradicts p>7.

The two-orbit part applies whenever the cyclic prime-order crown has a four-point shore and the order of 2 is (p-1)/2 odd; the size reduction to four used the safe-prime hypothesis. This is only a cyclic single-orbit obstruction, not a lower bound on arbitrary fresh-port rectangle covers.

## Archive links and small check

* [Synchronized Fano affine Moore spectrum](../05-knowledge/results/micro_macro_descent_atlas_20261205/FANO-42-COLLATZ-AND-AFFINE-MOORE-SPECTRUM.md): the seven-point symmetry here is forced by doubled difference colors, not inferred from the numeral.
* [Quadratic character of two and tournament converse](../05-knowledge/results/character_of_two_records_20261111/README.md): inversion distinguishes the two primary factor shores. The orbit exchange here determines which spectral zeros the autocorrelation inherits.
* [Divisor balance and tournament factor boards](./cauchy-many-height-determinant-seams-exact-center-map.md): a product constraint can force a specific marked factor size while leaving its geometry unresolved. Here the factor size is four, and the color proof supplies the missing geometry.

For a direct check, enumerate sets {0,a,b,c} in C_p and XOR the counters at min(d,p-d) for their six unordered differences d. The numbers of zero syndromes for p=7,11,19,23,31,47 are 8,0,0,0,0,0. No implication for the prime-gap wall is asserted.
