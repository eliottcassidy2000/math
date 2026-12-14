# The smallest physical Hall gauge error can have arbitrarily high algebraic degree

In the compact Hall model, choose a positive gauge and row coefficients jointly to minimize the physical induced column error. A rational LP decides feasibility at any rational error threshold. **The optimum itself need not be rational:** on a single n-cycle with positive integer coefficients, it can have algebraic degree exactly n−1. This is an obstruction to rational reconstruction for the *gauge-approximation problem*, not for the rational active-tree leakage optimum of a fixed rational matrix. On every weighted simple cycle there is an independent explicit feasibility test.

## Which error is being optimized?

On each unmarked row e choose a common gauged weight w_e, retaining all marked rows unchanged. For positive gauge μ_v the proxy coefficient is w_e/μ_v. Let d_v>0 be the original physical source mass. The error certificate is
```
E(μ,w) = max_v [ Σ_{unmarked e∋v} |c_ev − w_e/μ_v| ] / d_v .
```
It is the exact weighted induced column norm of the matrix perturbation. The independent [joint LP and general attainment proof](https://github.com/eliottcassidy2000/math/blob/61a83241eca360ee413bc07ad100101a57d0ba1e/research/erdos600_hall_optimize_approximate_gauge_by_lp_20261214.md) and [triangle example](https://github.com/eliottcassidy2000/math/blob/b9dedb3a418e1bcba72b1f8d3af891ef380386f5/research/erdos600_hall_optimize_approximate_gauge_by_lifted_lp_20261214.md) cover the base optimization. The advance here is the degree bound and the Eisenstein family, not the joint LP or the individual triangle. The [fixed-gauge error LP](https://github.com/eliottcassidy2000/math/blob/01cd5fde0bc5a693aa05f073b96fe7bc8e46bb8c/research/erdos600_hall_approximate_gain_defects_certified_decoder_20261214.md) explains the norm and the consequent error bounds for leakage. The [coherence-vs-cost atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/coherence-vs-cost) warns that cheapest local repairs need not glue; the [earlier tournament seam proof](https://github.com/eliottcassidy2000/math/blob/d6e16e5cc6835ff8f33e48b6ad7facb6bb756f36/research/chan-pak-rotating-seams-threefold-holonomy.md) shows why closing one named cycle can be the obstruction. In the present setting, closure is a product, so the boundary of the minimax problem can be algebraic.

At each fixed t, multiplying through by μ_v gives
```
 |c_ev μ_v−w_e| ≤ z_ev,
 Σ_{unmarked e∋v} z_ev ≤ t d_v μ_v,
 μ_v≥1, w_e≥1, z_ev≥0 .
```
The first constraint is two linear inequalities. The lower bounds of 1 lose nothing: a feasible strictly positive gauge and row weights can be simultaneously scaled upwards. Thus a rational threshold has a rational feasibility check and supplies certified rational proxies by bisection. This threshold LP also works with higher-arity rows when the proxy has one common gauged coefficient per row (that extension alone does not give the two-parent decoder). Marked rows require no variables and no charge.

More generally, for N gauge vertices the infimum is algebraic of degree at most N unless it is zero. Indeed the LP feasible polyhedron is pointed (uniform lower bounds on all variables); if nonempty it has a vertex supported by a square nonsingular active basis. For each candidate basis, Cramer's rule and testing every original inequality depend only on the signs of basis determinants and singly bordered determinants. In each such determinant, only per-vertex budget rows contain the parameter t, and a bordered test can be taken with distinct rows (if the test row is already active its slack is zero). Hence every nonzero determining polynomial has degree at most N. On any open interval avoiding their zeros, every basis and its feasibility remain constant. The error infimum is finite (take any positive gauge and weights); if positive it is a root of one such polynomial. This is a degree bound, not a polynomial-count enumeration of those determinants; general attainment is proved in the linked companion.

## Independent cycle test and an Eisenstein family

Orient a simple cycle cyclically. At vertex i denote the outgoing coefficient by a_i and the incoming coefficient by b_i. Give every vertex physical source mass one. For candidate proxy endpoint coefficients A_i,B_i>0 the gauge exists iff
```
                 ∏ (A_i/B_i) = 1.
```
Indeed the ratio on each edge sets the transport from one endpoint to the next, and their product telescopes. At budget t each vertex independently has (A_i,B_i) in the positive part of the diamond |A_i−a_i|+|B_i−b_i|≤t. Its attainable ratios make a connected interval, so the cycle is feasible iff the product interval contains 1, taking care about unattained endpoints if the diamond touches an axis. For t<min(a_i,b_i) no endpoints are open and the lower endpoint is
```
m_i(t) = min( (a_i−t)/b_i , a_i/(b_i+t) ).
```
To minimize A_i/B_i one need only decrease A_i, increase B_i, and use the full budget. Along that segment the derivative has constant sign, giving the two endpoint alternatives. Swapping a and b and inverting gives the upper endpoint.

For any n=m+1≥3, put b_i=1 throughout, set a_0=1, and let the other m outgoing coefficients be one odd prime p and m−1 copies of 2. Write C=p·2^(m−1). In 0<t<1 the first vertex achieves its lower ratio by decreasing a_0, and all the others achieve it by increasing b_i. The product upper endpoint is above 1 because the original ∏ a_i/b_i=C>1. The product lower endpoint is exactly
```
                 C(1−t)/(1+t)^m.
```
It decreases strictly from C to zero. Thus the infimum is attained at the unique t in (0,1) for which this equals 1, by strictly positive real coefficients and some positive real gauge. Writing y=1+t gives
```
                        y^m + C y − 2 C = 0.
```
The polynomial is Eisenstein at p: the nonleading coefficients are divisible by p and the constant is not divisible by p². Its degree is precisely m, unchanged by the shift back to t. In the triangle with outgoing coefficients (1,2,3), the exact error is sqrt(21)−4, between 0.58 and 0.59. The pure bipartite version is available too: take n even. Bipartiteness makes exact leakage easy, but does not rationalize the best gain-balancing radius.

This finite result neither chooses an optimal set of marked exits nor changes [either all-order target of Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean). It tells a certified implementation to return an error bracket and a feasible rational proxy, not to infer a rational optimizer from rational input.
