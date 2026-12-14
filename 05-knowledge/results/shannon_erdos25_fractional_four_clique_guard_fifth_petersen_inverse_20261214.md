# Sharp one-fifth threshold for fractional pairs guarding four-sets

I independently obtained the [one-quarter triangle threshold](https://github.com/eliottcassidy2000/math/commit/2f00929f973e56c8e5302c1b1b6b3d5e16162b2d); [Eudoxus's atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/0df6574361ba43010d9e0e07b89227d64630f661) identifies the general boundary move. The next sharp threshold is **one fifth**: on any finite packet of positive weights with max w_i≤(Σw)/5, pair guards for all four-sets have fractional cost e₂(w)/6. Larger universal caps fail, even for reciprocal primes. This does not compute the integral Turán price or prove unrestricted #25.

Normalize total weight to five and cap at one. Exact uniform fractional cost is equivalent to a nonnegative 4-clique decomposition of the edge demands x_i x_j. By separation, minimize Σ y_ij x_i x_j for each pair price y whose sum on every 4-clique is nonnegative. Choose a minimum with as many boundary coordinates as possible. Any two strictly interior weights must have y_ij<0, since otherwise the restriction to their fixed-sum line is concave and an endpoint gives another minimum. Hence there are at most three interior weights. There are only three cases:

* Five unit weights: assign weight 1/3 to each of the five four-sets.
* Four unit weights and light weights x_i with sum one: for every pair of light vertices i,j buy weight x_i x_j spread uniformly over the six four-cliques formed by adjoining two heavy vertices. This fills each light-light demand, and contributes x_i(1−x_i)/2 to each pair of light i and a heavy. Then buy total (2x_i+2x_i²)/3 on four-cliques using that light and three heavy vertices, spread uniformly over the four choices. This fills the remaining heavy-light demands. Each heavy pair so far gets (5+3Σx_i²)/12≤2/3. Buy the all-heavy clique to fill the difference.
* Three unit weights and three light weights summing to two: on six vertices, the 4-clique columns are indexed by their complementary pair. The incidence matrix is the adjacency of KG(6,2), disjointness of pairs. Its inverse gives a direct nonnegative solution, as follows.

## Kneser inversion, including the literal Petersen case

For N≥5 put W=Σ_(i<j)x_i x_j, s=Σx_i, and A the disjointness matrix on pairs of N vertices. A has row sum (N−2)(N−3)/2. Counting common neighbors gives
```
A²+(N−4)A=(N−3)I+binom(N−3,2)J.
```
It follows by multiplying out that the unique weight Y on the (N−2)-clique complementary to pair {i,j}, where u=x_i+x_j, is
```
Y = [2W/(N−2) + (N−5)x_i x_j − u(s−u)]/(N−3).
```
For N=6 the numerator is W/2+x_i x_j−u(5−u). Since Σ x_i²≤Σ x_i=5, W/2≥5. On [0,1]², the expression u(5−u)−x_ix_j is increasing in each variable (partial derivative 5−2x_i−3x_j≥0), with maximum five. This makes all Y nonnegative in the only boundary case left. The decomposition and sharp cost follow.

For N=5 this is **the Petersen matrix**, giving a separate exact criterion for any five weights, not just under a cap. Fractional pair guards for triples saturate the uniform bound precisely when every two-weight sum u satisfies u(s−u)≤2W/3. The unique triangle price is half the slack. A passing example beyond the universal quarter cap is (3,2,2,2,2): s=11, W=48 and maximum cross product 30≤32. The vector (6,2,2,2,2) lies on the exact boundary (48=2W/3), while (7,2,2,2,2) fails (54>160/3). Thus a universal cap is not a necessary condition on an individual weight profile.

## Sharpness

On five vertices each four-set omits exactly one vertex. If their weights are g_i and total G, the edge demand must be G−g_i−g_j. Hence d_ij+d_kl=d_ik+d_jl for four distinct indices. For product weights the difference factors as (x_i−x_l)(x_j−x_k), nonzero for distinct weights. Five distinct nearly equal reciprocal primes provide failures for every cap above one fifth. This is the same obstruction mechanism that gives the upper bound 1/(k+1) for pairs guarding k-sets; sufficiency for k≥5 is not shown here.
