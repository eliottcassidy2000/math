# The marked transport's first excess is a minimum-cycle-mean law

**PROVED in the ordinary square assignment model.** In the [source entropy bound](https://github.com/eliottcassidy2000/math/blob/d12730d2c9f627beb9ff2ddfd82c7762fa4da9c2/research/absolute-shtuka-source-height-transport-determinant-entropy.md), the row and column labels are fixed. Even when the largest matching is unique, the optimized transport budget and the permanent approach it on different scales. The first transport exponent is a **mean cost around a cycle**, not the cost of a competing whole matching. Its prefactor keeps the overlap between the critical cycles.

Take a finite support with a unique largest-magnitude permutation and at least one other supported permutation. Relabel the winner to the diagonal and divide each row by the winning entry's magnitude. Write supported off-diagonal weights as exp(−c_ij), leaving diagonal weights 1. For β>0 maximize
```
F(β) = max_(doubly stochastic w on the supported board)
        [−β Σ_(i≠j) c_ij w_ij − Σ_(i,j) w_ij log w_ij].
```
This is a variation of the ordinary model, raising all magnitudes to power β while keeping the same column marks. Set γ=min_C (Σ_(e∈C)c_e)/|C| over supported directed simple cycles in the off-diagonal graph. Then γ>0 by uniqueness of the largest permutation. Let E_* be the union of all cycles attaining that minimum. The exact first excess is
```
F(β) ~ e^(−βγ) · K,
K = max_{x≥0 circulating on E_*} Σ_e x_e(1−log x_e).
```
Here a circulation has equal incoming and outgoing total at each vertex. The maximizer is unique and positive on E_*; K equals its total mass. By contrast the log permanent of the entrywise-powered normalized board has first exponent min_C Σ c_e, at least 2γ. The signed determinant can have additional cancellation. If no supported off-diagonal cycles exist, the only feasible transport is the diagonal and F is identically zero.

## Proof

The off-diagonal entries q of any feasible transport form a nonnegative circulation with outgoing masses u_i≤1, and the diagonal entries are 1−u_i. Conversely every such circulation produces a feasible transport. A circulation decomposes into directed simple cycles: follow a positive edge until a vertex repeats, subtract the minimum edge mass on that cycle, and repeat. In particular Δ(q)=Σ(c_e−γ)q_e≥0. Equality holds precisely for circulations supported on E_*. For the last direction, costs c−γ have no negative cycles; shortest-path potentials from an added source make all their reduced costs nonnegative. Every critical cycle then consists of zero reduced-cost edges; so any circulation supported on their union has Δ=0.

Write ε=e^(−βγ), q=εx and s=Σx_e, and let m denote the number of supported off-diagonal edges. Since −(1−u)log(1−u)≤u, the objective is at most ε s(1+log m−log s) by entropy concavity, after dropping −βεΔ(x). It is zero at the diagonal, so the scaled optimizing mass is bounded by em. On this bounded set expansion of the diagonal entropy gives uniformly
```
F(β)/ε = max_x [Σ x_e(1−log x_e) − βΔ(x) + O(ε)].
```
Any fixed critical circulation is feasible after scaling at large β and gives its entropy functional in the limit. In the other direction the uniform bound implies Δ(x_β) tends to zero, and every cluster point is a critical circulation. The entropy functional is continuous at vanishing coordinates; this gives equality of the limits. Strict concavity gives a unique maximizer on the critical cone. It has no zero on E_* since adding a small critical cycle through a zero gives a positive −t log t gain that exceeds the differentiable changes. Scaling that optimum gives Σ x_e log x_e=0, hence the prefactor is Σx_e.

For the permanent, every nonidentity permutation partitions its moved vertices into disjoint supported cycles, each with positive total cost. The smallest nonzero total is therefore exactly the cheapest one cycle, and the log has the same first exponent. Compare the general theory of exponentially converging entropic LPs in [Cominetti–San Martín](https://www.ceremade.dauphine.fr/~carlier/Cominetti-SanMartin.pdf); this direct calculation identifies the exponent and coefficient for the marked square board without invoking general convergence as a black box.

## Overlap example

One isolated length-k cycle, all costs γ, gives F(β)=k·log(1+exp(−βγ)); its permanent contribution is log(1+exp(−βkγ)). Now take arcs 1→2, 2→1, 2→3, 3→1, all at cost γ. The two critical cycles share 1→2. Write x_12=u+v, x_21=u, x_23=x_31=v. The optimum satisfies (u+v)u=1 and (u+v)v²=1, so u=v² and v³(1+v)=1. The prefactor is **2v²+3v**, not the sum of independent cycle lengths and not the edge count. If all matrix signs are positive the signed powered determinant is 1−exp(−2βγ)+exp(−3βγ), while the permanent has both plus signs. The [marked matrix-halves register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) must retain the shared edge for the entropy coefficient and the signs for the determinant. This calculation supplies no arithmetic height axiom or Frobenius transport.
