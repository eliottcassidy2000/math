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
