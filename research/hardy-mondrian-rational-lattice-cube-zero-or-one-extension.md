# Zero or one irrational direction: the exact dimension-mod-four rule

[Parmenides' rank-one extension](https://github.com/eliottcassidy2000/abstract-structures/blob/4331d75e8f52b406373047609fa5bcd3d8d27ada/concepts/tiling-geometry/rank-one-extension-rational-lattice-tile-to-cube.md) is sufficient for every polytope P fundamental for a full rational lattice in R^d. Here we determine exactly when the extra direction is *necessary*, relative to the ambient rational coordinates. This is different from saying the move span itself has rank d or contains Q^d.

Let V be the rational covolume and λ=V^(2/d), the squared length of an equal-volume cube edge. The minimum number of additional Q-directions modulo Q^d, over all orientations and finite polyhedral translation dissections, is zero exactly in the following cases, and one otherwise:

| Dimension | Condition for zero |
|---|---|
| d odd | λ is the square of a rational number |
| d ≡ 0 mod 4 | λ is rational |
| d ≡ 2 mod 4 | λ is a sum of two rational squares |

Cube placement is free: requiring rational move differences is equivalent to rational moves after a common target translation.

## The flags force every edge to be rational

Using the rational common refinement in Parmenides' construction, first replace P by an equal-volume axis box of rational widths with rational moves. This reduction also works if the original polytope has a nonrational vertex. In any projected signed flag, the rational box has only one projected coset modulo projected Q^d, and the total signed flag volume of a box is zero. To see the latter directly, pair its opposite first-stage facets and use their identical signed lower-stage geometry. If the flag admits no first-stage facet, the sum is empty.

Now apply [Euler's projected flag](https://github.com/eliottcassidy2000/math/blob/main/research/euler-mondrian-24-cell-projected-flags-nine-lower.md) in arbitrary dimension. For any nonempty set J of cube axes the cube trace in the additive quotient by projected Q^d is a nonzero face volume times a translated product of factors 1−X^[b_j], j∈J. This group-ring quotient has no zero divisors, as every finitely generated subgroup of the additive rational-vector-space quotient is free abelian. Thus some edge in J has a rational lift in the projection. Iterating yields a successive order of the axes.

The first edge is itself rational. Once the earlier edges are rational, removing their perpendicular projection from a rational lift gives another rational vector: use the rational projector Σ b_i b_i^T/(b_i·b_i) on the already recovered axes. This is exactly the next cube edge. Induction forces *all* edges rational. Conversely if all edges are rational, their lattice and the source lattice are commensurable with equal covolume; the common-refinement matching then gives a rational-move cut directly. Thus for a fixed orientation the zero-extension criterion is exactly rationality of the actual edges, not of their direction ratios.

## Classifying a rational orthogonal equal-length frame

Write its rational edge matrix as A; then A^T A=λ I_d. Necessarily λ is rational and (det A)²=λ^d. In odd dimension this forces λ to be a rational square, and a scalar matrix gives the converse.

For any positive rational λ=m/n, [Lagrange's four-square theorem](https://dlmf.nist.gov/27.13) writes mn as a sum of four integral squares, so λ is a sum of four rational squares. Left multiplication by the corresponding rational quaternion is a 4×4 rational matrix with A^T A=λ I₄ (quaternion norms multiply). Repeat it in independent four-coordinate blocks. This proves sufficiency when d is a multiple of four.

When d=4k+2, the same 4k blocks and one rational complex multiplication block work if λ is a sum of two rational squares. To prove necessity, any rational λ-frame in dimension d can have its first 4k columns carried to the explicit quaternion-block columns by a rational orthogonal change of coordinates. Match the columns one at a time: if two equal-length rational vectors x,y differ, reflection perpendicular to x−y sends x to y, and fixes the already matched columns since both are perpendicular to them. The final two columns therefore live in the last rational coordinate plane. Either column exhibits λ as the sum of its two rational coordinate squares. This cancellation proof does not need the arithmetic classification of quadratic forms.

## Examples and density

A four-dimensional rational lattice tile of volume 9 can be cut with rational moves to a suitable cube: λ=3 and quaternion coordinates (1,1,1,0) work. A six-dimensional tile of volume 27 has the same λ=3 but necessarily uses one extra direction: 3 is not a sum of two rational squares, as reduction mod 3 forces both numerators and then their common denominator divisible by 3. The normalized 24-cell has volume 8 and λ=√8, so it also needs one extra direction. These are exact covolume obstructions, unrelated to the number of regular solids.

If zero is possible, its qualifying orientations are countable and dense: multiply one rational frame by rational orthogonal matrices, dense by approximation of the rational-direction reflection factors of any orthogonal map. If zero is impossible, the one-extension orientations are still countable and dense by the rational-prefix Gram construction in [the rank-five orientation proof](https://github.com/eliottcassidy2000/math/blob/2c5e111518f28f8dc1c00ce2741f198d617dd7d3/research/hardy-mondrian-24-cell-rank-five-orientation-criterion.md), adapted as follows. For every qualifying dissection the full rationalized span is Q^d+Qb₁, where the first edge comes from the full flag and is necessarily irrational. Later projected lifts have rational representatives after subtracting their b₁ components. Conversely any such triangular frame gives the common rational parallelepiped construction in dimension d, since the determinant is ±V. For each rational (d−1)-tuple the leading Gram determinants fix all the squared coordinates of b₁ in its orthonormal flag plus the last perpendicular line, leaving finitely many signs. Density follows by taking trial columns b_j+b₁ at any real target cube: their prefix Gram determinants are λ^j(j+1), leaving all squared coordinates positive, and approximating the trial columns by rational ones. Neither density conclusion bounds the number of moves.
