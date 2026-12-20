# Prime-power dihedral pencil bounds keep the same three-direction ceiling

The [prime-length Fourier/cross-ratio argument](https://github.com/eliottcassidy2000/math/blob/392d20fb1938beb5c8b80cc1259c5300bfdec205/research/bsd-degree-twice-prime-dihedral-pencil-cross-ratio.md) extends to an odd prime-power rotation p^a with p≥5. More precisely, take a characteristic-zero planar point P generating a field F/Q, and a named subgroup D_(2p^a) of Aut_Q(F) acting faithfully on its coordinates. Then at most **three distinct rational pencil directions** can be fixed at P by reflections of this subgroup. In particular for a point on a Weierstrass cubic whose coordinate field is Galois with full group D_(2p^a), any four directions contain a primitive pencil. For a general degree 2p^a field this statement does not infer a full dihedral group from two bad directions.

First choose a Fourier component of the rotation r with **primitive order p^a** that is nonzero on at least one of the two coordinates. This is automatic in the prime-power case: otherwise r^(p^(a−1)) fixes both coordinates, hence all of F, a contradiction. In the scalar extension tensor, the reflection fixing a rational pencil gives the same fractional-linear comparison as in the prime-length proof. If that comparison degenerates, at most two directions can occur. If it is nondegenerate, four rational directions would force four distinct p^a-th roots of unity to have a rational cross-ratio.

## The residue-block obstruction

After multiplying out such a cross-ratio relation and reducing exponents modulo M=p^a, the resulting rational polynomial P(T) has degree <M, at most six nonzero coefficients, and P(1)=0. At least four terms remain uncanceled: collisions can only come from complementary pairs of indices, and two complementary-pair collisions would force two of the original exponents to be equal because 2 is a unit modulo M. In particular P is nonzero.

If it vanished at a primitive M-th root, it would be divisible by
```
Φ_M(T)=1+T^B+⋯+T^((p−1)B),  B=p^(a−1).
```
The quotient must have degree <B. Its monomials therefore generate disjoint residue blocks: every nonzero coefficient of the quotient gives exactly p nonzero coefficients in P, all equal within that block. Since P has at most six nonzero coefficients, at most one block is active. But a single active block has P(1)=p times its coefficient, nonzero over Q. Contradiction. This is an exact cyclotomic-array analogue of the same named block-versus-pooled distinction.

For the cubic application, every nonprimitive rational pencil has relative degree at most three by intersecting a line with the cubic, and 3 does not divide 2p^a. Hence every bad pencil has relative degree two and a canonical involution over the pencil-value subfield. For odd rotation order, all involutions of the full dihedral group are reflections, so the subgroup result covers every bad direction. The rationality-step sector transfer remains separate.
