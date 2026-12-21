# A ternary counterpart to the halves–evens–odds tree

The [binary midpoint tree](https://github.com/eliottcassidy2000/math/blob/bd18ab20118aa9c4b7280cf0fd5a21ff85d86a55/research/euler-halves-odds-evens-dyadic-pythagorean-gluing.md) keeps one ancestor sum and one child difference per node. A ternary tree is different: its two contrasts share an integral third and a non-diagonal norm. Here is the exact general arity result.

Take a complete b-ary rooted tree of height h, b≥2, with integer numerators on the leaves. At each internal node let x_i be the sums of the b child blocks. Keep d_i=x_i−x_b for i<b, and retain only the root sum across the whole tree. Given its sum s and d, a node lifts exactly when s≡Σ_(i<b)d_i mod b, since x_b=(s−Σd_i)/b. Reconstruct in order from the root. The same integer rule applies to vector numerators coordinate by coordinate. These are not b independent congruence tests; the single residue controls every child.

The energy splits by the elementary identity

    Σ_i x_i² = s²/b + (Σ_(i<j)(x_i−x_j)²)/b.

For b=3 the second numerator is d₁²+d₂²+(d₁−d₂)². It is the hexagonal (A₂) norm, not a pair of independent square axes. At each node its contribution to leaf energy has denominator b^height(node); the root-square contribution has denominator b^h. Sum over nodes to telescope, or polarize to obtain the same identity for Gram forms.

The precise Smith factors of the full integer recording map are b^j occurring (b−1)b^(h−1−j) times for j=0,…,h−1, and b^h once. At the bottom use the unimodular change from x_1,…,x_b to d_1,…,d_(b−1),x_b. The bottom output identifies all those differences with unit pivots. Eliminate their effect on the upper-register recording, leaving exactly b times the height-(h−1) map on the remaining x_b variables. Iterate. Thus for two ternary levels the cokernel is (Z/3)^2 ⊕ Z/9; for two binary levels it is Z/2 ⊕ Z/4.

This is a ternary local operation with a square/hexagonal distinction that can be read directly in the lattice. It is not a claim that the Pythagorean triple tree is the same rooted tree, and not an extension of the paper's *dyadic* list syntax to exact thirds: the ternary recording uses a different share denominator. The link is through the same parent–children comparison and its exact inverse, with the branch-dependent norm and integer residue retained.
