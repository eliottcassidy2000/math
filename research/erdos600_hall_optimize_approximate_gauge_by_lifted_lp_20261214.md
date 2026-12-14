# Optimize the approximate Hall gauge itself

The [fixed-gauge error-routing LP](https://github.com/eliottcassidy2000/math/blob/01cd5fde0bc5a693aa05f073b96fe7bc8e46bb8c/research/erdos600_hall_approximate_gain_defects_certified_decoder_20261214.md) has an exact lift: for any fixed set of marked rows left unchanged, feasibility of a physical column-error tolerance ε can be decided by a linear program **without supplying a gauge**. The optimal error is attained over real positive gauges, and certified additive-η approximations with rational gauges take polynomial time in the data and log(1/η). The optimum itself can be irrational.

## The lift

On every unmarked two-parent row e and each of its parents v, the old coefficient is c_ev>0. Use unknown gauge masses μ_v, unmarked common row masses s_e, and load variables d_ev. For fixed ε impose
```
μ_v ≥ 1,     s_e ≥ 0,     d_ev ≥ ±(c_ev μ_v − s_e),
sum_(e incident to v, unmarked) d_ev ≤ ε μ_v.
```
All conditions are linear. The physical proxy row is s_e/μ_v at parent v; untouched rows remain as they were. Feasible proxy gauges can be scaled so every μ_v≥1, because the underlying constraints are homogeneous. Conversely any LP solution gives exactly the asserted physical ℓ¹ column-error bound after division by μ_v. If any s_e is outside the interval between its two gauged old coefficients, project it into that interval. Both endpoint errors weakly decrease and the new row is strictly positive. Thus allowing nonnegative s_e in the LP does not introduce any spurious solution.

Feasibility is monotone in ε. An upper bound is the maximum original unmarked column mass: use μ=1 and on each row the smaller of the two coefficients as common value. Bisect a feasible/infeasible bracket rationally; each LP is polynomial in input bits and the precision requested. Keep a certificate for each bracket endpoint and output a rational proxy at the feasible end. The [marked decoder](https://github.com/eliottcassidy2000/math/blob/21f5b70e621932791d1865e0ca63e926af92b396/research/erdos600_hall_unequal_exit_fpt_marked_gain_defects_20261214.md) then gives the usual ±ε optimum leakage certificate and 2ε regret bound for its returned input, now with ε within η of the best error over every gauge for these marks.

## Even escaping scales do not prevent attainment

Take a minimizing sequence of positive gauges and clamp every row to its two gauged old coefficients. The physical new coefficients are bounded (each is within the column error of its original coefficient). Pass to a subsequence on which those coefficients and all pairwise gauge ratios converge, the latter in [0,∞]. Vertices whose ratio has a finite positive limit form equivalence classes, ordered by relative scale. Inside each class normalize at one vertex and use the limiting relative gauges and the limiting internal rows; they remain compatible and positive by the clamping condition. On a row between a lower-scale parent l and higher-scale parent h, the limiting physical coefficient at h is zero, because the coefficient at l was bounded and both products with the corresponding gauges were equal.

Now pick finite scale factors between the ordered classes so that on every cross-class row μ_l c_el ≤ μ_h c_eh (a sufficiently steep common geometric progression across classes suffices). Use the smaller gauged old coefficient as s_e. This incurs no error at l, and at h incurs at most c_eh, its former limiting error. It leaves the internal rows unchanged after physical division. Thus no vertex exceeds the limiting error budget, and a finite positive real gauge attains the infimum.

## Three rows already need an irrational optimum

Take a directed 3-cycle whose outgoing endpoint coefficients are 1,2,3 and whose incoming endpoint coefficients are all 1. For an error budget 0≤ε<1, a physical proxy is gauge-consistent iff the product of its outgoing coefficients equals the product of its incoming coefficients. At each vertex, to minimize the ratio of the outgoing product to the incoming product one may only decrease the outgoing coefficient and increase the incoming coefficient, and use the full column budget. If the outgoing original is a, the smallest local ratio is the minimum of (a−t)/(1+ε−t), 0≤t≤ε. Its derivative has constant sign, so the minimum is at an endpoint. For a=1 choose t=ε; for a=2,3 choose t=0. The smallest global product ratio is therefore 6(1−ε)/(1+ε)². The original product ratio is 6. By continuity a ratio of one is feasible exactly when the minimum is at most one, so the optimal error is sqrt(21)−4. In particular an exact rational optimum need not be returned by one rational LP with free ε; the fixed-tolerance lift and certified bisection are materially different.

The marks are fixed throughout. This does not solve the combinatorial choice of which exceptional rows to preserve, nor Erdős #600.
