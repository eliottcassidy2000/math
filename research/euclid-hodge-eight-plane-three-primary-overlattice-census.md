# The eight-plane Gram permits only four maximal 3-primary saturations

Combine the [exact nine-class Gram and projector](https://github.com/eliottcassidy2000/abstract-structures/blob/6e78f1d8781fbc1c6596fe021090996e486a9460/abstract-concepts/eight-plane-face-coherence-blind-characters-and-cycle-projector.md) with the [Fermat ruling comparison](https://github.com/eliottcassidy2000/math/blob/169b16834c612404b0e344b3757765186c54fa31/research/littlewood-hodge-fermat-cube-ruling-eight-plane-projection.md). This classifies all possible integral local enlargements at 3 allowed by the pairing, rather than choosing which enlargement occurs in geometric cohomology.

Work over Z₃. The eight Walsh rows X_J=Σ_s χ_J(s)[L_s] give a basis because the change determinant is a power of two. Their squared values are 8·12, 8·16, 8·24, 8·36 at degrees 0,1,2,3, respectively. The degree-zero row couples to H, and the two-by-two determinant is (8·12)·6−8²=512, a unit at 3. Singletons are also units. Therefore the discriminant module has only the three pair rows and the triple row:
```
D = (Z/3)^3 ⊕ Z/9,
pairing diagonal 1/192, 1/192, 1/192, 1/288  in Q₃/Z₃.
```
Here inverse squared norms name the dual generators; changing each displayed unit by a square gives the same conclusion.

A 3-integral overlattice is exactly a totally isotropic subgroup of D (take its inverse image in the dual). No element of exact order nine can be isotropic: a nonzero mod-3 coordinate in the Z/9 component gives a self-pairing of denominator nine, which the ternary coordinates cannot cancel. Thus every candidate lies in D[3]. The line R=3(Z/9) is the radical of the pairing on D[3]. Quotienting by R leaves the nondegenerate ternary dot product on three binary-named pair rows over F₃, up to a common unit since 192/3=64. A nonzero vector is isotropic exactly when all three coordinates are nonzero. This gives exactly four projective lines. There is no two-dimensional totally isotropic plane in that nondegenerate three-space, by dimension and orthogonality.

Consequently there are **13** possible index-three local enlargements: R itself, or three lifts of each of the four isotropic lines (a line in the two-dimensional preimage that is not R). There are **four** possible index-nine enlargements, the respective full preimages. There are no larger ones. The remaining local discriminant types are as follows:
- adjoining R leaves (Z/3)^3;
- adjoining any of the other 12 lines leaves Z/9 ⊕ Z/3 (there is an order-nine class in the orthogonal complement whose triple gives R modulo the chosen line);
- adjoining any maximal plane leaves Z/3.

## The actual global sign mark narrows the candidates

Simultaneous sign reversal fixes the three pair rows and negates the triple row. Of the 13 lines exactly five are stable under it: R and the four pure pair lines. The two mixed lifts above each pair line are exchanged. All four maximal planes are stable. In particular the triple-ruling read and the pair-row ternary contrasts distinguish genuinely different allowable forms of saturation. If one additionally insists on full coordinate-pair permutation symmetry of the *abstract Gram*, the only surviving projective ternary line is the equal-coordinate line; this last symmetry is not being asserted for the pinned polynomial.

These candidates depend only on the integral intersection pairing and the sign mark. Selecting the actual geometric overlattice still needs a topological or geometric lattice calculation; no residue lift or additional cycle is claimed.

## The actual saturation at 3 is trivial: four dual tests and transport

The potential enlargements above can all be excluded on the actual marked lattice. Work first on the complex Fermat sextic, and name the three marked pairs (01),(23),(45) with ratios x_(2j+1)=i s_j x_(2j). Let ζ be a primitive twelfth root with ζ³=i. In the following three test planes each listed directed pair (a,b) imposes x_b=ζ x_a:
```
test       alternate matching          (W_12,W_13,W_23,W_123) pairings
 A         (02)(13)(45)                (4,0,0,0)
 B         (04)(15)(23)                (0,4,0,0)
 C         (01)(24)(35)                (0,0,4,0)
```
One can compute each row without listing the 3,240 planes. The unchanged pair gives no free coordinate because its ζ ratio is not ±i. On the other four coordinates the two matchings form a four-cycle; following the constraints gives one free coordinate exactly when the two marked signs agree, and none otherwise. Thus the two planes meet in one point with pairing 1 precisely when those two signs agree. Summing the eight signs already yields the table, with cancellation in the third independent sign. This supplies three single-channel 3-adic unit reads at the pair rows.

For the triple row use the [real-sphere idea of Riemann](https://github.com/eliottcassidy2000/math/blob/4eb2b4e3993c4cc0ac947f5368f4db43710b047b/research/riemann-hodge-fermat-cube-ruling-integral-scale-real-sphere.md), but pair the sphere directly with the eight **marked plane classes**, not with their ruling projections. In the affine chart x₅=i take S⁴ defined by real x₀,…,x₄ with Σ x_i⁶=1. The plane L_s meets it transversely at the pole x₄=s₃ and x₀=⋯=x₃=0. Its local sign is ±s₁s₂s₃, with the same overall ± for all planes: in the local complex chart x₀,…,x₃ the intersection of the real coordinate two-plane with y=i s x has sign proportional to s for each of the two pairs, while the real sphere orientation between the two poles changes by s₃. Thus this sphere's pairings in the four channels are (0,0,0,±8).

Every possible 3-primary saturation element is killed by 3 modulo the marked lattice, by the anisotropy of order-nine elements proved above. Such an element therefore differs from an integral marked class by (aW_12+bW_13+cW_23+dW_123)/3: the unit Gram summands cannot contribute. Pairing with A, B, C, and S⁴ forces a,b,c,d all zero mod 3. **So no nontrivial 3-primary enlargement is realized on the Fermat fiber.**

Finally the Fermat sextic and the pinned smooth sextic belong to the same projective linear system containing the same eight fixed planes. The smooth locus is a nonempty Zariski open in a projective space and hence connected over C. Along a path in it, smooth proper transport carries the hyperplane class and all eight marked classes to their counterparts (the planes occur as constant subfamilies). Primitivity in integral cohomology is preserved under this transport. Therefore the pinned nine-class lattice is **already saturated at 3**, not just at primes ≥5. The 2-primary saturation and the missing complementary residue remain open. The transported sphere and alternate planes are used as integral test classes; they need not be algebraic at the pinned parameter.
