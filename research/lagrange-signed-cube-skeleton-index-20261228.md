# No two-slot tariff in the free signed cube skeleton

Let τ be an involutive signed coordinate permutation of the cube [-1,1]^N. Let d be the dimension of its −1 eigenspace and X_s the s-skeleton of the cube with its τ-fixed points removed. If d≥1 and 0≤s≤N, then

    ind(X_s) = coind(X_s) = height(w_1) = min(s,d−1).

Index is the least dimension of an antipodal sphere receiving an equivariant map; coindex is the greatest dimension admitting an equivariant map into the space. Here height is measured for the double cover of the free quotient. If d=0 the free part is empty. This settles the low-skeleton question for the [moving-label converse cube](https://github.com/eliottcassidy2000/abstract-structures/commit/aafdc9d59b1a6a8d5309c9a45f532a63a3b85e5f) within the given cubical face; it does not assert an upper bound for the whole ambient tournament quotient.

## Lower bound: replace paired diagonals by folded paths

Separate coordinate orbits. A negative singleton supplies its full interval. A positive singleton is parked at one fixed vertex. For a two-coordinate orbit, switching the sign of one coordinate if necessary conjugates its action to (x,y)↦(y,x). Use the path from (−1,+1) through (−1,−1) to (+1,−1), along two edges. Swapping coordinates reverses the path, including its fixed midpoint. It can be parametrized as an interval with antipodal parameter.

The product of these d interval factors is an equivariantly embedded antipodal d-cube. Every source face of dimension j maps into the ambient j-skeleton: each varying factor lies in an ambient edge or vertex, and every frozen source factor sits at an ambient vertex. Thus a pair uses *one* varying cube slot, not two. Only the product center maps to a τ-fixed point.

Let t=min(s,d−1). Choose d linear forms on R^(t+1) so that any t+1 are independent (e.g., use distinct real Vandermonde rows). On S^t choose ε>0 so that at most t forms have absolute value less than ε at any point. Such ε exists by compactness and independence of every t+1 forms. Clipping each form divided by ε to [−1,1] is odd and takes values in the t-skeleton of the d-cube, with at least one coordinate saturated. Concatenate with the product embedding to obtain S^t→X_s. The same map implies w_1^t≠0 by descent to real projective space.

## Upper bound

Orthogonal projection to the −1 eigenspace is nonzero off the fixed set, and normalization gives X_s→S^(d−1).

Also triangulate the cubical skeleton equivariantly so that the intersection with the linear fixed set is a subcomplex. For example cut by the defining hyperplanes and their translates under τ, then barycentrically subdivide. After one further barycentric subdivision, the subcomplex on vertices outside the fixed set is an equivariant deformation retract of its complement: within each simplex normalize the sum of weights at nonfixed vertices after setting the weights on fixed vertices to zero. In the barycentric triangulation color each vertex by the dimension of its underlying simplex, from 0 to s; a simplex uses different colors. Give the two vertices of each nonfixed orbit opposite signs and map a vertex of color i to the corresponding signed coordinate basis vector in the cross-polytope boundary. Linear extension gives an equivariant map to S^s. The two upper bounds and the lower construction prove the result, including equality for characteristic-class height.

In the tournament face where τ=−∧²P and P swaps p disjoint pairs among m free labels, d=binom(m,2)−p(m−p). Thus the moving-label penalty is exhausted by the ambient negative eigenspace dimension. There is no extra skeletal knapsack loss below it. What the straight paired eigendiagonal costs in two varying coordinates, the two-edge folded path avoids.
