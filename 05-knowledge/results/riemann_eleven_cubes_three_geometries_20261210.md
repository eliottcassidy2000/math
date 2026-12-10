# Three possible geometries for eleven distinct rational cubes in rank four

Suppose eleven nonproportional nonzero rational linear forms span dimension four and their cubes sum to zero. Their projective directions lie in exactly the following search geometries (these are necessary geometry, not assertions of rational existence):

1. Eleven points on a split twisted cubic.
2. Seven points on a smooth split plane conic and four on a line transverse to its plane, meeting the conic at an **unselected** point.
3. Three lines in a chain, with skew outer lines, carrying respectively four, three, and four selected points. Neither node is selected.

In the last two cases rational cube-class matching at the nodes is necessary and sufficient. In particular a four-plus-seven gluing cannot use a seam weight which is itself a rational cube in any rational normalization. This separates the symmetry construction on the twisted cubic from two nonsymmetric geometries: ruling out a transitive rational orbit does not rule out even the possible geometries of a rational identity.

## Isotropy and the plane cut

Write [v_i] for the directions and allow any nonzero real weights w_i initially. Cubic cancellation means that the diagonal form with entries w_i pairs linear evaluations orthogonally to quadratic evaluations. Thus the dimension of the quadratic evaluation code is at most 11−4=7. More locally, for a hyperplane H cut by l=0, contraction of the cubic tensor with l gives
\[
\sum_{i\notin H} w_i l(v_i)v_i^{\otimes 2}=0.
\]
The linear evaluation space on the exterior points is totally isotropic for a nondegenerate diagonal form of size equal to their number, so an exterior spanning vector dimension r requires at least 2r points. (This last bound also follows just from inclusion in its orthogonal complement.)

If no four points are coplanar, the points are in linear general position and [Castelnuovo's lemma, Proposition 5.2 and the discussion following it](https://arxiv.org/pdf/1712.04211) puts them on the unique twisted cubic cut out by the quadrics. Those quadrics are defined over Q. A smooth genus-zero curve with a rational point is split, so the cubic can be rationally parametrized.

Otherwise take a plane H containing at least four points. Its exterior contains at most seven points, hence spans vector rank at most three, and is contained in another plane K. The exterior of K is in H. If both exclusive sets had rank three, there would be at least twelve selected points. Therefore there is a plane B with its nonempty exterior contained in a line L: the exterior cannot have rank one, since with distinct projective directions it would have size one, contradicting isotropy. Set P=L∩B. The sum of the exterior cubes is c P^3 for some rational c, after choosing a rational vector for P: indeed Sym^3(L) and Sym^3(B) intersect in precisely the span of P^3, as is seen in a basis adapted to L and B. The exterior has size at least four by isotropy.

## Pinning the exterior to four and eliminating a selected seam

We use the known [binary five-form rational obstruction](https://github.com/eliottcassidy2000/math/commit/b501a49bf63c4aab538f96dccdda0189e6cccac0): a rank-two zero sum of unweighted rational cubes at distinct directions needs at least six. For weighted plane relations of rank three the minimum is eight; here is a short independent argument. With no three collinear and at most seven points, pair up the other points, using at most three lines avoiding the distinguished point. Their product, padded to degree three if needed, separates that point, contradicting full-support cancellation. If three are collinear and there are at most seven points, the exterior has rank at most two by isotropy, so there are two lines. Their exclusive cubic sums are supported at the common direction. Binary interpolation forces at least four exterior points on each line (whether or not their node is selected): at most three exclusive points plus the node are independent. Either way fewer than eight is impossible.

* If c=0, the exterior needs at least six points by the binary rational obstruction. The selected points in B independently cancel, and they span at least two dimensions since the full rank is four. They also need at least six points (binary rational or weighted ternary bound). This exceeds eleven.
* Now c≠0. The selected points in B together with P span rank three: the tensor equality in B forces P into their span, and their whole span together with L must have rank four. If P is not selected in B, adjoining it yields a full-support rank-three relation, and hence at least eight points. This forces exactly four on L outside B and seven in B.
* If P is already selected and its coefficient after merging is nonzero, B would give a rank-three relation on at most seven points, impossible. If its coefficient vanishes, the relation on B without P is unweighted on at most six points. It cannot be empty or rank one, and rank three would require eight. It therefore uses six binary directions, leaving four exterior points. Those four together with the original rational cube at P give a five-direction unweighted binary identity, also impossible.

The seam c in the four-plus-seven case is not a cube, since otherwise the four exterior directions and P would again give an unweighted binary quintet.

## The eight planar points and exact arithmetic tests

The eight planar points (including P) are a full-support relation of rank three. Their quadratics have evaluation dimension at most 8−3=5, so a conic contains them. If there is no collinear triple the conic is smooth, and split since it has rational points. If there is a collinear triple, the exterior of its line has at most five points, spans rank two by isotropy, and lies in another line. The interpolation argument above forces exactly four exclusive points per line, with their node not selected among the eight. In particular P is on just one of the two lines. Adding L through P produces the chain, and its outer lines are skew because L meets the plane only at P. On the chain the unselected first node is P and the unselected second node is the intersection of the planar lines.

All the geometric cases have exact tests for **prescribed rational directions**:

* On the twisted cubic take all parameters finite and distinct, with monic root polynomial f of degree 11. The unique relation has weights 1/f'(t_i) in the standard rational normal parametrization (degree nine after cubing). They must all have the same class in Q*/Q*³. This is sufficient as well, by scaling the relation so every coefficient is a rational cube.
* On the smooth conic, use that same inverse derivative recipe on its eight points, with degree six after cubing. On the exterior line use the recipe at its four points plus P, with degree three after cubing. On each curve, all nonseam weights must share one cube class; divide by any of those weights to normalize it. After expressing both coefficients against the **same** rational representative of P, the two normalized seam coefficients must have equal cube class. They can then be scaled by rational cubes to cancel exactly (−1 is a cube).
* In the chain, use the binary five-point recipe on each line: each outer line has four selected points and one seam, and the middle line has three selected points and two seams. Normalize as above on each line. Compare the middle weight with its corresponding outer weight at each node, in common rational representatives of those nodes. Each outer line may be scaled independently by a rational cube. Necessity follows by cutting the outer lines first, forcing their sums along their respective seams. Sufficiency is direct addition.

The inverse derivative identity here is polynomial interpolation: the leading coefficient in interpolation at n distinct nodes of a polynomial of degree at most n−2 is zero. The evaluation matrix has rank n−1 since all powers through n−2 occur in the symmetric power of the parametrizing monomials. A change of rational direction representative multiplies the associated tensor by a cube and does not affect the tests.

**Scope.** The split twisted cubic admits a cyclic construction over the real eleventh-cyclotomic quintic, but the above does not establish a rational eleven-form identity in any of the three cases. It does not assert any new Pollock coverage.
