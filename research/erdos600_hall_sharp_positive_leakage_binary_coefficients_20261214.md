# The smallest positive Hall leakage with coefficients 1 and 2

**Sharp finite theorem.** Let n≥4 and let E have one row for each edge of a simple graph on n parents. Each row has exactly two entries, independently in {1,2}, and there are no unary rows. With ordinary source ℓ¹ mass, every **positive** value of
```
h(E) = min_{x ≠ 0} ||Ex||₁ / ||x||₁
```
is at least **1/(2^(n−1)+1)**. The bound is attained by a four-cycle with a doubling path attached; the equality example is unique up to relabeling the graph and rows. It is already bipartite, subcubic, and outerplanar.

This sharpens the earlier [triangle with an attached doubling path](https://github.com/eliottcassidy2000/math/blob/f46c127d73546c4226f31524e201f1beaf0eea8b/research/erdos600_hall_subcubic_constant_weight_exponentially_small_leakage_20261214.md). The [atlas’s marked seam mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hall-two-parent-finite-direction-invisibility.md) distinguishes preserving an exact marked continuation from retaining only a few observations. Here the information that cannot be dropped is the path between the two ends of the leaking row. [Signed transport on a tree and failure on a closing edge](https://people.math.binghamton.edu/zaslav/Tpapers/bg1.jctb1989.pdf) is the gain-graph language; the new consequence is a sharp physical mass bound, including all rows in the error.

## Lower bound: a unit defect must repeat a low level

The [active-tree certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md) gives an exact minimizer supported on k vertices joined by a tree of zero rows. On every tree edge the sign flips and the magnitude ratio is 1/2, 1, or 2. Normalize the smallest nonzero magnitude to one. Then every nonzero magnitude is a nonnegative power of 2, and the total leakage is a positive integer J. The ordered exponents e_1≤⋯≤e_k start at zero and have consecutive gaps at most one, since their tree is connected and each edge changes the exponent by at most one. Thus the mass M is at most 2^k−1.

* If k<n, then J/M≥1/(2^(n−1)−1), strictly greater than the claimed bound.
* If J≥2, then J/M≥2/(2^n−1), also strictly greater.
* If k=n and J=1, exactly one row fails. Its endpoints have opposite signs, since otherwise that row would cost at least two. Their **weighted** magnitudes are powers of two differing by one, hence 1 and 2; the underlying endpoint magnitudes are therefore 1 and either 1 or 2. Their path in the active tree has odd length (the signs flip along it). Its length cannot be one, because the unique physical row between those vertices is not active; here simplicity matters. Thus it has at least three edges. Start from its magnitude-one endpoint. The first step has magnitude at most two and is distinct from the other endpoint. Together with that other endpoint this gives at least three vertices of magnitude ≤2, including a magnitude-one vertex. Hence e_1=0, e_2,e_3≤1 and e_j≤j−2 for j≥3. The mass is at most 1+2+2+4+⋯+2^(n−2)=2^(n−1)+1.

The active-tree certificate itself is the usual piecewise-linear argument: normalize the source mass, fix signs of inputs and row outputs, and choose a minimizing vertex. On the nonzero support any component of active comparisons has one scale, so two components would admit a nonzero two-sided perturbation preserving mass. This proves the tree claim without any small-alphabet runtime assumption.

## Equality and its unique graph

On the cycle (0,1,2,3,0) use the row forms
```
2x₀+x₁,   2x₁+x₂,   x₂+2x₃,   x₀+x₃ .
```
Set (x₀,x₁,x₂,x₃)=(1,−2,4,−2). Only the last row pays, with cost 1. From vertex 2 attach n−4 new sites along a path, with each row 2x_previous+x_next, taking alternating signs and doubling magnitudes. Then M=2^(n−1)+1, with no additional cost. The four cycle equations at zero force x₀=0, then all sites vanish by transport, so h(E)>0. The universal lower bound proves equality.

Conversely, equality forces J=1, k=n and exponents (0,1,1,2,3,…,n−2). Start at the unique level-zero endpoint of the failing row. The other endpoint must have level one. The odd active path, of length at least three, first visits the *other* level-one vertex and then the unique level-two vertex. From there it must turn back directly to the endpoint: an excursion to higher levels could not return without revisiting level two. The two level-one vertices have the same sign. Every vertex of level j≥3 has exactly one possible connection down to level j−1, so all higher vertices form the doubling path from level two. Any additional active simple row would have to join opposite signs at equal or adjacent levels; those possibilities have already been used (the only pair at equal level consists of the same-sign two level-one vertices). All required active coefficient pairs are forced by their factor-two ratios, and the failing row between magnitudes 1 and 2 must have pair (1,1) to cost one. Thus the claimed graph and matrix are forced.

If single-parent rows are allowed, the sharp bound is instead 1/(2^n−1) by an anchored doubling path; this follows from the same integrality and unconstrained mass bound. None of these statements settles relative approximation in general, proxy gauge optimization, or [Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean).

An exact active-tree census of all 5^6=15,625 labeled four-parent instances (edge absent or one of four coefficient pairs) found 1,755 zero instances and 13,870 positive instances. Exactly 24 labeled instances attain 1/9, all with four rows, consistent with uniqueness up to labels. The [independent proof of the sharp value](https://github.com/eliottcassidy2000/math/blob/58329fb1d01a39fabcc2d2986c377e6e2c58c269/research/erdos600_hall_sharp_positive_leakage_binary_weights_simple_graphs_20261214.md) also covers parallel rows; the explicit equality classification above is for simple graphs.
