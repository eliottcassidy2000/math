# The exact repair-rank ambiguity of a primal Gram board

December 10, 2026. [Gauss's Pythagorean example](https://github.com/eliottcassidy2000/math/commit/8235a2dafeb6be5348de6573c060fd3b56d00ffb) gives two frames with identical primal Gram and different repair costs. Before adding the dual mark, the possible costs can be described completely at a good odd prime. The hidden variable is the dimension of one totally isotropic subspace, and its distribution gives an exact posterior success probability for any number of spare columns.

Work over F_p for odd p with a fixed nondegenerate symmetric form A on a d-dimensional target W. Sample a uniform linear map X from an m-dimensional source V to W, and condition on the observed finite Gram form G=X^t A X. Let s=rank G. Decompose V=U_0⊕K where K is the radical of G and U_0 has the nondegenerate quotient form. Fix one isometric embedding of U_0 into W, known to exist since G was observed, and write W_0 for its orthogonal complement. Its isometry type is determined by A and the quotient form by Witt cancellation. Let w_0 be its Witt index.

Then the possible ranks of X are exactly
    s+t,  0≤t≤min(m−s,w_0).
The minimal number of additional independent random columns needed for any chance of surjectivity, for that particular X, is d−s−t. Thus the primal board determines an exact range of repair costs, not just rank(G) as a lower bound for the image rank.

## Counting and repairing

The map on U_0 is an isometric embedding. The map of K must lie in the orthogonal complement of that embedding and have totally isotropic image R, because its entire Gram block and all its cross terms vanish. Conversely any such map, together with any isometric embedding of U_0, gives exactly the observed G. If I_t(W_0) counts t-dimensional totally isotropic subspaces, then the conditional weight of t is proportional to
    I_t(W_0) Π_(j=0)^(t−1)(p^(m−s)−p^j).
Each factor product counts onto maps from K to one fixed t-space. The embedding counts cancel in the normalization, since their complements are isometric (by Witt extension, or by finite-field Witt cancellation). This proves all possible ranks are actually realized and gives their exact law. The isotropic counts can themselves be computed by successively adjoining vectors in the nondegenerate quotients R^⊥/R and dividing by the number of ordered bases.

Given this posterior, append b fresh uniform columns. For a summand with rank s+t, project them into the d−s−t dimensional quotient by the existing image. Its probability of generating the quotient is zero for b<d−s−t, and otherwise is
    Π_(j=0)^(d−s−t−1)(1−p^(j−b)).
Averaging this expression against the posterior is the exact repair probability when only the primal Gram is retained. A true dual rank mark collapses the mixture to a single summand. The formula is an unramified residue-field calculation; it does not assert that the posterior remains unchanged if higher integral Gram digits are additionally revealed.

For the split plane over F_5 and a two-column board with G=0, the two isotropic lines each receive 5²−1=24 nonzero maps and the zero map contributes one. So the ambiguity is one versus two spare columns, with probabilities 48/49 versus 1/49 under the uniform residue-frame model. In contrast an anisotropic complement has Witt index zero and the primal Gram alone determines the repair cost. This gives a quantified version of why a Pythagorean Gram coincidence can hide the exact integral repair even when no value-law ambiguity is visible.
