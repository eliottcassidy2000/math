# Optimal two-parent Hall gauge errors have algebraic degree at most n−1

In the two-parent [Hall gauge approximation problem](https://github.com/eliottcassidy2000/math/blob/48cf8f490ad8f83f00caf45cc3f644897977c38f/research/erdos600_hall_optimize_approximate_gauge_cut_criterion_20261214.md), with n parent vertices, one common gauged coefficient per unmarked row and arbitrary positive rational physical column masses, the least uniform error is either zero or has degree **at most n−1**. This holds for branching and parallel rows, not only cycles. The [Eisenstein cycle construction](https://github.com/eliottcassidy2000/math/blob/e5c183ae26862af1509676d3fb8651c21abf88c7/research/erdos600_hall_gauge_error_algebraic_degree_20261214.md) attains n−1, so the bound is sharp in this model. It does not answer the companion question for [arbitrary-valence or shaped proxies](https://github.com/eliottcassidy2000/math/blob/5c2a013136916e141f454765326db623a24ae224/research/ramanujan_hall_gauge_algebraic_degree_multivalent_proxy_20261214.md).

## Optimal tight cuts do not span the full indicator space

Take a positive gauge μ realizing the optimum ε*>0, using the [attainment theorem](https://github.com/eliottcassidy2000/math/blob/61a83241eca360ee413bc07ad100101a57d0ba1e/research/erdos600_hall_optimize_approximate_gauge_by_lp_20261214.md). Let b_v>0 be the physical masses. A cut U is feasible exactly when
```
f(U) = ε* Σ_(v∈U) b_v μ_v − Σ_(unmarked e=uv with u,v∈U) |c_eu μ_u−c_ev μ_v| ≥ 0.
```
The first term is modular; the sum of internal nonnegative edge weights is supermodular. Hence f is submodular. Its zero sets are closed under unions and intersections, because every slack is nonnegative. A singleton has positive f and is never tight.

The indicator rows of nonempty tight sets have rank at most n−1. In fact if their union misses a vertex, the missed column is zero. Otherwise choose a tight set of smallest positive cardinality. It has at least two vertices, and every tight set either includes that whole smallest set or avoids it, since a proper nonempty intersection would be tight and smaller. Thus two columns agree. Multiplying indicator columns by positive b_v leaves this rank bound unchanged. This is the cancellation that a direct LP determinant count does not see.

## A rank jump gives a nonzero polynomial

Freeze the sign of each c_eu μ_u−c_ev μ_v at the positive optimal gauge, using a weak sign chamber (for a zero difference choose either side). In this chamber, all cut constraints are homogeneous linear in μ, with row coefficients affine in a trial parameter ε. The chamber walls have coefficients independent of ε. Form M(ε) of the rows of all constraints tight at (ε*,μ), including any active sign walls; no positivity wall is active.

At ε* its rank r is at most n−1 because it kills μ≠0. If its rank stayed r in an open neighborhood, one could choose r independent rows and pivot columns at ε*, leave the complementary gauge coordinates fixed at their optimal values and solve for the pivot coordinates continuously. The remaining active rows would stay dependent, all previously strict inequalities would remain strict, and all coordinates would stay positive. This would continue the solution below ε*, impossible by optimality. Thus some (r+1)-minor of M(ε) is a nonzero polynomial vanishing at ε*. If r+1≤n−1 its degree already has the claimed bound.

If r+1=n, consider any such determinant. When it includes a sign wall its leading ε^n term is absent because that row is constant. Otherwise the ε coefficient rows are b_v times the indicator of their respective tight cuts, which we just showed have rank at most n−1. Again the ε^n coefficient vanishes. This supplies a nonzero rational polynomial of degree at most n−1 vanishing at the optimum in every case, with no assumption that an active basis at a neighboring ε is unique.

The argument is independent of the number of exits and does not enumerate all cut rows algorithmically. The relevant geometry is the tight-set lattice at the optimum, and the conclusion is about the proxy radius, not the fixed rational matrix leakage or Erdős #600's all-order gap.
