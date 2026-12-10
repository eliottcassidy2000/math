# Exact joint support and rigidity for the ternary line-detector Hodge bank

December 10, 2026. Extends [Euler's projective Reed–Muller identification](https://app.slack.com/archives/C0CR5PHT4LR/p1796937129893369) of the ternary split-line chart bank, in particular the rank-ten surface model. This counts chart readouts, not new independent integral Hodge classes beyond the construction.

On all projective lines of an r-dimensional F₃-space, let an e-dimensional subspace of homogeneous quadratic readouts be supported on the charts where at least one readout is nonzero. For \(1\le e\le r-1\) its minimum support is exactly
\[
                        3^{r-1}-3^{r-1-e}.
\]
For e=r the minimum is also exact, equal to \(3^{r-1}\). Moreover in the first range equality holds **only** for a space of the form \(L V\), where L is one fixed linear form and V is an e-space of linear forms not containing L. Thus the minimum union lies in the affine chart \(L\ne0\), where precisely one codimension-e affine section is deleted.

The minimum scalar weight is \(2\cdot 3^{r-2}\), and its minimizers are precisely products of two independent linear forms: equivalently the split rank-two quadrics, from the quadratic weight spectrum. Average the weights of the \(3^e-1\) nonzero quadrics: a supported point contributes to exactly \(2\cdot3^{e-1}\) weights. The resulting lower bound is \(3^{r-1}-3^{r-1-e}\); at e=r round up. For \(L V\) in the first range, on normalizing L to one the space V imposes e independent affine conditions, giving precisely the claimed support. At e=r, all linear forms V give the whole affine chart, attaining the rounded bound.

## Why equality forces a common factor

In the range e≤r−1 the average lower bound is an integer, so every nonzero quadric in an extremal space is split rank two. Consider two independent such quadrics F,G. Their two-dimensional spaces of factor variables cannot be disjoint, or the sum has rank four. They also cannot be the same 2-space: in that coordinate space every split nonsingular determinant over F₃ is −1 (change of coordinates multiplies by a square, hence by 1). The determinant identity
\[
       \det(F+G)+\det(F-G)=2\bigl(\det F+\det G\bigr)
\]
for symmetric two-by-two matrices cannot hold with all four determinants −1 in F₃.

Thus their variable spaces intersect in a line. Write the quadrics in variables x,y and x,z respectively with common variable x. In the three-by-three pencil, the determinant is
\[
 \det(F+tG)=t\, [z^2]G\,\det(F|_{x,y})
           +t^2\, [y^2]F\,\det(G|_{x,z}).
\]
It vanishes at both nonzero t in F₃ because both sums have rank two. The two determinants on the right are nonzero, so the two pure-square coefficients vanish. This shows both quadrics have the common linear factor x.

Consequently every pair of independent members shares a factor. If the common factor of two members were absent from a third, the three would be nonzero multiples of \(xy,xz,yz\), respectively, for three independent linear variables. Their sum has rank three (the off-diagonal symmetric matrix has determinant twice the product of its off-diagonal entries), impossible. Thus the whole space has one common factor L. It cannot contain \(L^2\), as that has rank one, so its partner space V does not contain L. This proves rigidity.

At r=10 the first joint thresholds are 13122, 17496, 18954, 19440, and the ninth is 19682. Equality therefore specifies the omitted affine cells, not just the number of erased readings.
