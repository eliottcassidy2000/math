# 2355 positive depth-six ties at the conditional far Moore endpoint

The previous eight-branch mechanism ([proof with correct original tree size](https://github.com/eliottcassidy2000/math/blob/844fd82a8dadb1e11bfcb47752c6fce85cb09ced/research/erdos-moore-depth-six-eight-branch-pins.md)) generalizes beyond the threshold where the deleted adjacency is 7-regular. Use 26 branches and replace the component pins by a bank of coordinates that still spans after removing any one pin. This gives at most **2355** positive-depth-six ties, conditional on a degree-57 Moore graph. It does not attain 1730.

Let Q be the leaves of 26 selected breadth-first branches, N=1456. Let C be their induced adjacency. The graph is a 56-sheet cover of K_26, by the perfect matching between each pair of branches, hence 25-regular with no triangles or squares. Write P for the ambient −8 projector: 15P=7I−A+J/65. A vector supported on Q with P y=0 has sum zero by the root equation, so its restriction is in ker(C−7I). Conversely every local 7-eigenvector has sum zero (since C is 25-regular) and its zero extension has y^T P y=0, hence belongs to ker P. Denote this local ambiguity space by V.

## Fourth-moment bound

The space of functions constant on each of the 26 branches has spectrum 25 once and −1 with multiplicity 25; remove it. On the orthogonal complement the first five traces (powers 0 through 4) are respectively

    1430, 0, 35750, −15600, 1392950.

Indeed the unadjusted traces for a d-regular graph on N vertices with girth at least five are N,0,Nd,0,Nd(2d−1). The last expression counts either backtracking to the starting vertex after two steps or retracing a length-two path of two distinct edges. Subtract 25^j+25(−1)^j in power j. With g(x)=11x²+44x−135, the trace of g(C)^2 on this complement is 142542400. Each eigenvalue 7 contributes g(7)^2=712²=506944. Thus dim V≤281 exactly by the inequality 281×506944≤142542400<282×506944.

## Repair the rank and all the cuts at once

Write m=dim V. The coordinate functionals of Q span V*, and they sum to zero. Take m coordinates forming a basis of V*. For each basis coordinate choose one extra nonbasis coordinate whose expression has a nonzero coefficient on that basis element: this exists because the sum of all coordinates is zero. Keep this bank of at most 2m pins, deleting the rest of Q. After removal of any one pin the remaining pins still span V*: deleting a nonbasis pin leaves the basis intact, while deleting a basis pin can be repaired by its chosen extra. A vector in ker P supported on the deleted set is therefore zero. This guarantees the projected edge differences of the retained tree span the far endpoint's affine kernel, by subtracting the constant value of any annihilator on the tree.

For every retained cut the linear form on −8 flows vanishing at deleted coordinates is nonzero:
- For a saved pin's leaf cut, a dependence would put a vector in V supported on deleted leaves plus that pin, impossible by the one-erasure property.
- A leaf in an untouched branch is not in the span of the removed projector columns: evaluate any proposed kernel relation at the root for sum zero, then at its parent to force its coefficient to vanish.
- For the downward cut at child a_i, modulo the removed columns its projector is P(−7e_(a_i)−e_o) by the −8 eigen-equation. A proposed kernel relation built from those coefficients plus removed leaves has sum zero by the root equation, but violates the equation at any untouched child different from a_i (which sees the −1 at the root and sees none of the removed leaves).

Choose a rational −8 flow off the finite union of these cut hyperplanes. Orient by its signs and weight by its absolute cut amounts. The sum of the (A+8I)-projected incidence vectors vanishes; the projected relations still span. Each has mass 63 on either sign. The [common-displacement construction](https://github.com/eliottcassidy2000/math/blob/914eeb796a4554ce38313a8d0258abfde8344fd6/research/gauss-moore-weighted-tree-ties-depth-six.md) uses denominator 64 and the positive weights to force all these relations with one positive tie per edge. The full Moore graph has 3250 vertices, so the count is at most 3249−1456+562=2355. The pin selection uses no symmetry assumption and no existence assertion.
