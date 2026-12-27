# Two common fluctuations of fixed odd cycle counts in a uniform tournament

Let C_L count simple directed L-cycles in the uniform labelled n-vertex tournament, where L is fixed and odd. Set X_L=(C_L/E C_L−1)/L. All limits are for a fixed finite list of lengths and unconditioned independent edges. There is a single standard normal Z such that jointly
```
n^(3/2) X_L  ->  sqrt(2) Z                    (every odd L>=3)
n^3 (X_L-X_K) -> (L-K)(Z^2-1)                (fixed odd L,K>=5).
```
In particular the residual does not supply a new independent fluctuation. The lower cutoff 5 matters: the 3-cycle read can lose the single four-edge path before the two-wedge term is exposed.

## Extracting the two scales

Use the [exact signed even-path Walsh support law](https://github.com/eliottcassidy2000/each-problem/commit/baf09485263ee83e52357e975a968ee9ed05197c). The mean is (n)_L/(L2^L). Thus the coefficient of any nonempty admissible forest with r edges and c components in X_L is its orientation sign times
```
2^c (L-r-1)! / ((L-r-c)! (n)_(r+c)).
```
It is zero off the admissible range. There are O_L(n^(r+c)) supports for each type. The only type with r+c=3 is a two-edge wedge, with coefficient 2/(n)_3 independent of L. If L,K>=5, the r+c=5 type (one four-edge path) also cancels in the difference because its coefficient is 2/(n)_5 on both. There is no four-vertex type, and the six-vertex type is specifically two vertex-disjoint wedges, with coefficient 4(L-5)/(n)_6 (zero at L=5). Write W for the signed sum of wedges and D for the signed sum over unordered vertex-disjoint wedge pairs. Parseval gives
```
X_L = 2W/(n)_3 + O_L2(n^(-5/2)),
X_L-X_K = 4(L-K)D/(n)_6 + O_L2(n^(-7/2)).
```
Here O_L2 means an L2 norm bound for the error, with constants depending on the fixed lengths only.

## The joint random limit

Use skew signs A_ij for arcs. The product along i→v→j is −A_vi A_vj, so W=−(sum_v s_v^2−n(n−1))/2, where s_v is the signed score. Its variance is the exact wedge count (n)_3/2. To see its normal limit directly, replace independent edge signs by independent standard Gaussians one at a time, and test W/n^(3/2) against smooth functions with bounded third derivative. In each coordinate the normalized quadratic form is affine, with linear coefficient an independent sum of at most 2(n−2) centered signs or Gaussians, each of magnitude coefficient n^(−3/2). Its third absolute moment is O(n^(−3)) by the bounded fourth moment expansion. Taylor expansion matches the first two moments and sums total error O(n^(−1)). For Gaussian edges g the multilinear form is −(||Bg||²−2||g||²)/2, where B is the incidence matrix. The difference between 2||g||² and its expectation has L2 norm O(n), negligible at scale n^(3/2). Since BB^T=nI−J, the remaining centered score-square term is distributed as −n(chi-square_(n−1)−(n−1))/2. This yields W/n^(3/2) -> Z/sqrt(2) after naming the sign of Z accordingly.

Expanding W^2 gives
```
W^2 = (n)_3/2 + 2D + R,    ||R||_2=O(n^(5/2)).
```
For overlapping wedges sharing no edge, their four-edge union has at most five vertices and only boundedly many decompositions into a pair. For those sharing one edge, the remaining Walsh support has two edges. If the residual edges are disjoint, the shared edge has O(1) possibilities on the four named vertices. If adjacent, the shared edge has O(n) possibilities on O(n^3) residual supports. Parseval gives the stated bound in both cases. It follows that D/n^3 -> (Z^2−1)/4 jointly with W/n^(3/2), proving both assertions.

These are fixed-length, unconditioned central fluctuation statements. They do not address Hamilton length, conditioning on exact score classes, or cycle extrema.