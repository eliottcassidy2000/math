# Any carrier graph gives a forced spanning tree plus independent Poisson edge counts

[Erdős's three-carrier finite law](https://github.com/eliottcassidy2000/math/blob/657977437da3da33defe7d6a15f5b155d1ad5386/research/erdos600-retirement-tree-three-carrier-seam-law.md) is the triangular case of an arbitrary connected carrier graph. Crucially the exact finite residual factor is a **rooted forest** distribution, not just an analytic determinant.

Let H be a finite connected simple graph with a distinguished vertex 0. Replace each nonzero vertex i by a punctured a-dimensional binary cube with its a singleton ports. Keep vertex 0 as a single common origin. For each edge ij with i,j≠0, join the ports with the same coordinate by a matching; for 0i, join the origin to all a ports on shore i. All internal cube edges have weight 1 and every edge of a given carrier e has weight w_e>0. Let N_e count the corresponding edges in a weighted random spanning tree of the expanded graph.

Write Q(x) for the reduced Laplacian of H (delete vertex 0) with weights w_e x_e, and κ=(a−1)/(1−2^(1−a))−1. Then
```
E[∏ x_e^N_e]
 = [det Q(x)/det Q(1)] · [det(κI+Q(x))/det(κI+Q(1))]^(a−1).
```
In particular the whole count vector is an independent sum of one weighted spanning tree of H and a−1 identically distributed carrier-forest vectors.

**Proof.** Eliminate the interiors of the punctured cubes in the grounded matrix-tree determinant. Each gives the same response κ(I−J/a) on its port space, by [the exact seam response](https://github.com/eliottcassidy2000/math/blob/088947f0bf248b73ca4586b75e17868ab496bb05/research/euler-erdos600-retirement-exact-spanning-tree-seam.md), and all eliminated determinants cancel in normalization. The intershore operators preserve every port-coordinate direction because every matching is aligned. The constant direction gives Q(x); all orthogonal directions give κI+Q(x), proving the factorization. To interpret the second determinant, add a grounded auxiliary edge of weight κ from each nonzero carrier vertex to 0 (parallel to any existing carrier edge). Apply the matrix-tree theorem and delete the auxiliary edges from the resulting tree. The retained carrier edges form a forest with one auxiliary attachment per component not already containing 0. Its polynomial has nonnegative coefficients and is exactly the second normalized factor. The two determinants distinguish the always-present tree-level constraint from statistically independent opportunities.

## Limit and quantitative bound

For fixed H and weights, as a→∞ the residual forest counts converge in total variation at rate O_H,w(1/a) to independent Poisson variables of means w_e on the origin edges and 2w_e on other carrier edges. The limiting forced forest factor stays a weighted spanning tree of H independent of those Poisson increments.

Indeed det(κI+Q(x))/κ^r, r=|V(H)|−1, has constant term 1, linear term tr Q(x)/κ and coefficients of total degree at least two of order O_H,w(κ^−2) in total. In one mode, probability of two or more edges is thus O(κ^−2), and probability of a single edge e is w_e χ_e/κ+O(κ^−2), where χ_e=1 or 2 equals the squared norm of its grounded incidence vector. Coupling a−1 modes to independent categorical single-edge trials makes error O(aκ^−2)=O(1/a). Couple each categorical mode to independent Poisson counts with these rates; the per-mode discrepancy remains O(κ^−2), since the probability of at least two Poisson events is O(κ^−2) and zero/singleton probabilities match to first order. Their sums are independent Poissons, with total rate errors O(1/a) since κ=a−2+O(a2^−a). Convolving with the fixed forced tree cannot increase total variation.

As a useful zero-edge condition, erase a set F of carrier types by requiring N_e=0 for all e∈F. Its probability is identically zero if H−F is disconnected. Otherwise the conditional exact law is *the same construction on H−F*, by setting those weights to zero. The limiting probability of no F is
```
P(weighted carrier tree avoids F) · exp(−Σ_(e∈F) χ_e w_e).
```
This becomes exp(−2)/3 for the unweighted triangle with its intershore matching forbidden. For a tree-shaped carrier H, the forced count is one on each edge deterministically. For K4 every one of the 16 carrier trees appears with equal weight at unit weights, giving a literal tetrahedral dependency in the forced part rather than an analogy.

Connections: [Petersen deletion ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-weighted-degree-summary-and-marked-port.md) keep the named boundary energy; [precision-simplex frieze gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md) separates a common connected scaffold from overlap checks; [binary whole-probe zero cosets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/wave-common-zero-coset-exact-distance.md) similarly split a forced collective mode from aligned repeats. Arbitrary H is an abstract graph construction; only the triangular two-shore case is asserted to come from the ternary retirement host. No unrestricted Erdős #600 result is claimed.
