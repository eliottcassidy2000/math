# One minimal palette and one final-face predicate identify the surface

The [nonabelian surface pass law](https://github.com/eliottcassidy2000/math/commit/7a1e49d7a6a4beb3ec094c83933fdcf23c8a103d) and [the two-palette genus read](https://github.com/eliottcassidy2000/math/commit/7534fdeb33f8e101ec4577a9d64a289fb000e073) use the identity test at every face. Keep all those tests except one. With the order-12 tetrahedral group \(A_4\), let the last face accept the identity **or one fixed conjugacy class of 3-cycles**. This single modified pass probability separates every connected closed surface type. Order 12 is minimal even if smaller regular palettes are allowed to read the full final-face holonomy law after the other faces pass.

## Expose the puncture

Put independent uniform group labels on a polygonal cellulation as in the surface pass law (edges have two distinct incident faces, face words read their edge once, and the dual is connected). Choose a marked face \(f_*\). Conditional on all other faces having identity holonomy, eliminate their dual-tree pivots, and gauge the primal tree. The remaining edge labels are mutually uniform free generators of the punctured surface. The final boundary word is consequently the product of \(g\) independent uniform commutators on an orientable genus-\(g\) surface, or of \(h\) independent uniform squares for a nonorientable \(h\)-crosscap surface, up to inverse and conjugation. This is the usual punctured surface presentation; the conjugacy and inversion conventions do not affect the probabilities below. One can equally use [Klug's boundary character formulas](https://arxiv.org/abs/2106.11089).

The modified joint probability is \(12^{-(F-1)}\) times the conditional probability computed below. The proper-subfamily independence proof still works for arbitrary acceptance subsets in a face word: a pivot edge makes that word uniform. Thus every proper subfamily of these modified face pass bits is still independent (identity faces of rate \(1/12\), marked face of rate \(5/12\) when its own unconditioned word is uniform).

## Two short convolutions in \(A_4\)

Let \(V=V_4\) be the normal subgroup of double transpositions, \(U\) the uniform law on \(A_4\), \(D\) the uniform law on \(V\), and \(\delta\) the point mass at identity. We use convolution.

- A uniform commutator lies in \(V\), by the cyclic quotient of order three. The probability it is identity is the commuting-pair probability, \(4/12=1/3\) since \(A_4\) has four conjugacy classes. The three other elements of \(V\) are conjugate, so each has probability \(2/9\). The law is \(D+(\delta-D)/9\), whose \(g\)-fold convolution is \(D+9^{-g}(\delta-D)\), including \(g=0\).
- A uniform square equals identity on the four elements of \(V\); the eight 3-cycles are permuted by squaring. This law is \(U+(\delta-D)/3\), whose \(h\)-fold convolution is \(U+3^{-h}(\delta-D)\) for \(h\ge1\).

For the last predicate \(Q=\{1\}\cup C\) with \(C\) one 3-cycle class of size four, the conditional success rates are therefore
\[
 \begin{array}{ll}
 \text{orientable genus }g:&\displaystyle \frac14+\frac{3}{4\cdot9^g},\\[4pt]
 \text{nonorientable }h\text{ crosscaps}:&\displaystyle \frac5{12}+\frac{3}{4\cdot3^h}.
 \end{array}
\]
In the first family the sphere gives 1 and every other value is at most \(1/3\). The nonorientable values are all in \((5/12,2/3]\). Each family is strictly decreasing, so one exact rate suffices. The ordinary identity predicate in \(A_4\) gives \(1/3\) for both torus and projective plane; the modified predicate separates them (\(1/3\) versus \(2/3\)). Direct enumeration over the twelve even permutations checks 48 identity commutators and 32 of each of the three double transpositions, out of 144 pairs; the square tally is four identities and one of each 3-cycle.

## Why a smaller single regular palette cannot do this

For an abelian group the final puncture word on every orientable surface is identically 1, regardless of genus. The [nonabelian groups of order less than twelve](https://people.maths.bris.ac.uk/~matyd/GroupNames/NA.html) are \(S_3,D_8,Q_8,D_{10}\) (dihedral subscripts here are the orders). In each, every element is conjugate to its inverse: for the dihedral groups use a reflection on rotations, and in \(Q_8\) the noncentral elements pair with their inverses. Thus all complex irreducibles are self-dual, and their Frobenius–Schur indicators are \(\pm1\).

For a dimension-\(d\) irreducible, the scalar Fourier transform of the central commutator law is \(1/d^2\), while that of the central square law is \(\nu/d\), with \(\nu\) the Frobenius–Schur indicator. These are the one-boundary cases of the same [surface representation formulas](https://arxiv.org/abs/2106.11089), or follow from Schur averaging. Since \(\nu^2=1\) in the four groups, the law of two independent squares multiplied is **identical as a distribution** to the one-commutator law by finite-group Fourier inversion. The torus and Klein bottle therefore collide even if one reads the full puncture holonomy, not only one bit. This minimality concerns one finite regular-action palette with this puncture experiment; it does not claim minimality of arbitrary non-group color models.

## Atlas transfers

- [The marked Toda seam](https://github.com/eliottcassidy2000/math/commit/fcfb3abe6798d75e061c01ddf9f88e1b94e99555) keeps the final comparison visible after tree elimination. Here a conjugacy-class predicate extracts a part of the last word that the identity test misses.
- [Wild primary filtration](https://github.com/eliottcassidy2000/math/commit/c4e837847694e7ae4283a45ebdc718db623ccb7a) distinguishes identical scalar counts using a marked local layer; here the identity collision is broken by mass outside \(V_4\).
- [Coherence versus excess](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) separates closing proper comparisons from the final obstruction. In this model the full residual distribution, not independent proper marginals, determines which surface was glued.

These are exact finite holonomy probabilities, not statements about prime adjacency.
