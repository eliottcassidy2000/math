# Odd cycles are the fractional pieces of overlapping higher-full channels

The [isolated-channel calculation](https://github.com/eliottcassidy2000/math/blob/2b02df2b275298afa7bfe9a12e44301652645223/research/littlewood-erdos-higher-full-minimal-degree-weighted-channels.md) has a different analogue when each remainder is read by **two** minimal degrees. The exact optimum on identical site menus becomes a weighted fractional edge cover on the *comparison degrees*, not on the original sites.

Fix odd r≥3. On each of k≥2 named sites use the same allowed nonzero remainders, with each allowed remainder s indivisible by exactly two distinct prime divisors of r. Draw an edge e for those two primes; if several remainders have the same pair, use the cheapest one, namely the least s. For each edge set c_e=r+s_e, and for each prime p|r set a_p=1/(p−1).

The exact leading LP exponent for the product of the k named coefficients is k/2 times the value of
```
minimize Σ_e c_e t_e
subject to t_e ≥ 0 and Σ_(e incident to p) t_e ≥ a_p at every p.
```
An isolated prime makes the LP infeasible; in the bounded-discard stratum this is also an effective fixed-pair exclusion. Indeed the remainders would make the two marked integers fixed bounded cofactors times p-th powers. To prove the formula, average any feasible original LP point over all site permutations. With mass z_e common to each site, the degree-p pair condition is 2(p−1)Σ_(e incident to p) z_e/c_e ≥ 1. Set t_e=2z_e/c_e. All nonminimal degrees are redundant by the coefficient domination in the linked theorem. Conversely any edge-cover solution gives a symmetric feasible point of exactly the stated cost. This reduction is about the comparison LP, not arithmetic attainability.

## The exact cycle distinction

In an optimal extreme point the positive-edge support has components that are trees or unicyclic graphs with an **odd** cycle. A tree can have at most one slack vertex, and an odd unicycle has none. Proof: in each component, its positive edge columns must be linearly independent on the tight vertex rows; otherwise a small signed perturbation would produce two feasible points on either side. Thus the number of edges does not exceed the number of tight vertices. A connected component therefore has at most one cycle, and even cycles have an explicit alternating null vector on *all* vertex rows. The row count gives the two slack restrictions. Positive costs guarantee that a finite feasible problem has an optimal extreme point. A purely even cycle therefore never needs its complete support; an odd cycle can be genuinely indispensable.

Example: r=385=5·7·11, take remainders {11,7,5}. The triangle edges 5–7, 5–11, 7–11 have costs 396,392,390 and demands (1/4,1/6,1/10). The unique solution is t=(19,11,1)/120, saturating all three vertices. The exact dual potentials are (199,197,193): each pair sums to its edge cost and each potential is positive. Thus all three constraints must be tight, yielding uniqueness. For three named sites the leading exponent is 6113/40. Even the smallest edge (cost 390) is indispensable.

Every odd length m≥3 can occur as a required cycle: choose m sufficiently large distinct odd primes in a sufficiently narrow fixed relative interval around P, and take r their product and s_e=r/(pq) on consecutive prime pairs pq in the cycle. The odd cycle incidence matrix is invertible. As the relative window shrinks and P grows, the demands after multiplication by P tend uniformly to 1 and the costs after division by r tend uniformly to 1. Hence both the rescaled primal and dual solutions are positive by continuity from the all-halves solution. Any fixed positive-width relative interval contains arbitrarily many primes as P grows by the prime number theorem. The positive dual enforces all vertex constraints at equality, and invertibility forces the unique full-support optimum. This gives an exact odd-cycle versus even-cycle mechanism, not a pointwise solution of #935.
