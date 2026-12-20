# Finite-lane rounding below the heterogeneous deficit transition

Fix a mean deficit 0<d<z*, with Δ(z), M and z* as in [the full continuum envelope](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md). Write F_Q(d) for the largest mean Δ over Q equal-weight lanes with mean deficit d. The exact continuum value is Md. For all sufficiently large Q, an optimizer has only zero-deficit lanes and k equal positive-deficit lanes, with k either floor or ceiling of Qd/z*. In particular
```
 Md−F_Q(d) =
   [−Δ''(z*) z*³/(2d)] dist(Qd/z*,Z)²/Q² + O_d(Q^(−3)).
```
The corresponding logarithmic loss of the normalized testing crossover coefficient is a third of this expression.

Let g(z)=Mz−Δ(z). It has exactly two zeros at 0 and z*; near zero g'(z) is positive, and near z* it is strictly convex with g'(z*)=0. Taking k to be a nearest integer to Qd/z* and giving its active lanes deficit Qd/k gives total loss Σg=O_d(1/Q). Therefore at any optimum each lane lies in one of arbitrarily small fixed neighborhoods of those two zeros as Q grows: the maximum individual loss is at most the total loss. There must be an active lane near z* since d is fixed positive. A strictly positive lane near zero cannot occur in an optimum: transfer an infinitesimal deficit from that lane to an active lane. The first marginal cost is at least M/2, and the latter at most M/4 if the neighborhoods are sufficiently small, contradicting optimality. Hence the inactive lanes have deficit exactly zero. Jensen in the strict convex neighborhood of z* then forces the k active lanes to be equal.

The mean loss at such a count is d g(z)/z with z=Qd/k. This function decreases up to z* and increases afterwards in that neighborhood because g has a nondegenerate quadratic minimum there. So it suffices to compare the two adjacent integer counts, both admissible for large Q. Write k=Qd/z*+δ; then z=z*−z*²δ/(Qd)+O_d(Q^−2). Taylor expansion yields the formula with the squared distance to the nearest integer. The exact minimizing count can differ from nearest at near ties; the result identifies the two candidates and the leading error, not a tie-breaking rule.

This finite rounding applies to the Gaussian crossover coefficient, not finite prime data.
