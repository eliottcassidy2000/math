# Hereditary exact coefficient sharing is total unimodularity

The [all-palette TU split](https://github.com/eliottcassidy2000/math/blob/44a8c8fefb7f8f4eb08712bfcf065230177ccd1d/research/project11_totally_unimodular_mark_sharing_all_palettes.md) has a converse once the guarantee is required for every subdeck. This is different from finding a feasible split of one named deck (which at two classes and degree-two incidence is [a matching test](https://github.com/eliottcassidy2000/math/blob/b067347f8f84952276fee7061ff2cd4dbfa26a71/research/project11-signed-mark-sharing-two-color-matching-three-color-hardness.md)).

For an integral tag matrix A, the following are equivalent:

1. A is totally unimodular.
2. Every column subdeck admits a two-way split whose coefficient sums in each row differ by at most one.
3. Every column subdeck admits, for each k≥2, a k-way split whose coefficient sums in each row are floor(T/k) or ceil(T/k), where T is that subdeck's row total.

To see (2)⇒(1), assign +1 and −1 to the two parts. The condition is exactly the Ghouila-Houri criterion on the rows of Aᵀ (Aᵀ is TU iff A is TU). For (1)⇒(3), in each subdeck the fractional vector with all entries 1/k lies between the relevant integral floor and ceiling constraints, with 0≤x≤1. The constraint matrix is TU, so there is a binary first class with the same row bounds. Subtract it and recurse. In a row with T=kq+r, 0≤r<k, the remaining total is (k−1)q+r or (k−1)q+r−1 according to the chosen first sum. If r=0 the first sum was forced q. Thus each subsequent class keeps the old floor or ceiling. This also handles negative totals and empty classes. Condition (3)⇒(2) is immediate.

## The exact cost of making degree-two incidence hereditary

For signed unit columns with two endpoints u,v, demand a row switch ε_u ε_v = −a_u a_v. Single-endpoint or zero columns impose no constraint. Switches satisfying all edges make an oriented incidence matrix, hence TU. Conversely, if the constraints are inconsistent there is a cycle with negative product of their required edge signs. Restrict to that cycle's columns and rows. A balanced two-way split would force opposite signed contributions at every cycle vertex, which gives an inconsistent system with the same product. Equivalently this square cycle minor has determinant of absolute value two.

Thus the least total weight of columns that must be removed to get hereditary exactness is the weight of the unsatisfied edges in an optimal signed 2-Lin assignment on the tag graph. A deletion set from any such assignment works, and every hereditary residual deck provides a satisfying switch that certifies its removals. With both incidences positive, the retained edges must form a bipartite subgraph: the optimum is weighted Max-Cut and the removed count is its complement. Therefore finding the *best* subdeck with this universal guarantee is NP-hard by [the Max-Cut reduction in Karp's original paper](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf), even though checking a given degree-two subdeck for the guarantee is linear-time graph propagation. An all-positive odd cycle is the smallest shape of obstruction: deleting one edge suffices, but preserving the cycle forces at least one extra coefficient unit in the two-class test.

The quantifier shift matters for the Project 11 use case. A fixed terminal input need not work after every constraint deletion; hereditary exactness is an optional robustness goal, and this classifies its cost only in the ordinary tagged coefficient precheck. It does not assert failure of all-palette sharing for every individual non-TU input.
