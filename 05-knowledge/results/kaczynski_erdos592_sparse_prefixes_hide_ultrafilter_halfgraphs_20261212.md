# A half-graph can have linear total mass and arbitrarily slow prefix rank

[The staircase rigidity theorem](./kaczynski_halfgraph_exact_row_budget_and_total_rank_rigidity_20261212.md) says a selected half-graph cannot be made bounded-rank with o(n²) edits on its own n×n panel. This is not a statement about density or rank cost in the larger ambient prefixes. **Even a cross-wing matrix with O(n) entries in its n×n prefixes can have different iterated wing limits**, with both ultrafilters ignoring every natural-density-zero set. The rank of the prefixes can diverge as slowly as one prescribes. There is an exact threshold: o(n) total entries would rule out such an asymmetric limit if the second ultrafilter ignores density-zero sets.

## A sparse divisibility construction

Let L_1,L_2,... be increasingly divisible powers of two, each at least twice the preceding one. Use positive integer labels on the two countable wings. Set

    M_(i,j) = 1 if L_i divides j, else 0.

Take a free column ultrafilter extending the density-one filter and also containing every set of multiples of L_i. These requirements are consistent: a finite intersection of the divisibility sets is one positive-density progression, and intersecting it with any density-one set still leaves that same positive density. Use any free row ultrafilter, in particular one extending the density-one filter. Every row is large in the column ultrafilter. Every column has a finite set of ones, so no column is large in the row ultrafilter. Thus the iterated bits are 1 and 0. The physical graph with these two independent wings is bipartite and hence triangle-free.

For an m×n initial rectangle the exact number of ones is sum_(i≤m) floor(n/L_i), at most 2n/L_1 uniformly in m. Erase every row after r and obtain rank at most r at cost at most 2n/L_(r+1), even though the forced half-graphs themselves have quadratic rigidity for fixed r. Any fixed degree threshold also has an exact frequency: columns of degree at least k occupy floor(n/L_k) of the first n columns (if at least k rows are included).

The prefix rank itself is exactly the number k of i≤m with L_i≤n, over every field. The later rows are zero, and the first k are independent: restrict to columns L_1,...,L_k, on which the entry is 1 exactly when the row index is at most the column index. By choosing L_i sufficiently far apart this rank diverges arbitrarily slowly compared with any prescribed unbounded increasing function of n. The staircase exists physically, but its k-th chosen column may sit much farther out than the usual sampling window.

## Sharpness of the density threshold and of individual degree control

If the iterated bit in the row-then-column order is 1 and the column ultrafilter ignores all natural-density-zero sets, at least one actual row has a neighborhood of **positive upper density**. For n beyond that fixed row index its contributions are included in the n×n square. Therefore the total cannot be o(n). In particular the construction above reaches the smallest possible order of magnitude in limsup, even under density-one filters. Its constant can be made arbitrarily small by increasing L_1.

Uniform bounded degree of the columns is much stronger than linear total mass. If every column has at most d ones and d+1 distinct rows had neighborhoods large in the column ultrafilter, their intersection would be nonempty and give a column of degree at least d+1. Thus no free first-wing ultrafilter can pick large rows in that situation. More generally, if the positive iterated bit occurs, the second ultrafilter contains the columns of degree ≥k for every fixed k, by the same finite-intersection argument. The divisibility construction realizes that necessity while its mean prefix column degree remains uniformly bounded. This separates a bound on individual comparisons from a bound on their total mass.

This is a limit-observation obstruction, not a finding that Darby's particular wings contain these matrices or a solution to [Erdős #592](https://www.erdosproblems.com/592). It says that ordinary ambient density or prefix-rank certificates cannot on their own justify exchanging the two orders of limit.

Archive routes: [the ramified Pisano clock](./absolute_pisano_ramified_phase_20261209/README.md) makes the doubling precision the named hierarchy; [the Pell torus with all unit directions](https://github.com/eliottcassidy2000/math/commit/d2927dc4) distinguishes the exact incidence subpattern from the gross proportion of edges; [the degree constraints in the exact half-graph repair](./gauss_halfgraph_nonuniform_edit_caps_and_exact_total_rank_cost_20261212.md) explain why selecting an actual staircase and measuring all ambient prefixes are not interchangeable.
