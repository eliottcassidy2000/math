# The entropy optimizer itself obeys the sharp quota path bound

[Riemann's quota-lifting lemma](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c9a5800b27c3cd672717a675ed4947134b4a9e3d/sources/riemann-fixed-support-height-quota-stability.md) moves a feasible transport between prescribed quotas at path-length cost. On a **fixed support with fixed nonzero weights**, the two actual entropy optimizers already obey that same bound, even on the boundary. No square-root loss is needed for fixed quotas.

Fix row sums one and write T(b) for the unique optimizer of Σ x_e log|v_e|−Σ x_e log x_e with column quota b. If L is the greatest number of row vertices on a simple support path with column endpoints (take L=0 for no such nontrivial path), then
```
||T(b')−T(b)||₁ ≤ L ||b'−b||₁ .
```
In particular L≤min(number of rows, number of columns−1). The bound also holds for arbitrary common coordinatewise strictly concave separable objectives on the same fixed support.

## Why the optimizing difference has no directed cycle

Direct the negative entries of T(b')−T(b) from their columns to their rows, and the positive entries from their rows to their columns, assigning absolute magnitudes. Suppose the resulting marked flow has a directed cycle. Choose a positive ε strictly below the smallest magnitude on that cycle. Move ε along the cycle in the first optimizer, and −ε along it in the second. Each move preserves all quotas and stays feasible: on each cycle coordinate both new values are between the original two, and their sum is unchanged. Strict concavity strictly increases the sum of the two objective values at each moved coordinate. Linear log-weight terms cancel. This contradicts optimality on the two separate fibers. The argument never differentiates at zero.

With cycles absent the entire difference is a sum of simple column-to-column flow paths, whose total carried mass is ||b'−b||₁/2. Each visits at most L rows and moves at most 2L entries per unit mass. The bound follows without discarding any cycles or choosing a merely nearby feasible substitute. A chain board where all rows are forced to reroute from one endpoint quota change to the other has a unique feasible transport at every prescribed quota, so it attains the constant exactly.

## Changing log weights as a separate operation

For comparison, hold b fixed and change supported log weights from u to v. Put τ=||u−v||∞ and r equal to the number of rows. Then the optimizer moves by at most rτ in entrywise ℓ¹. For proof, all entries which can be positive somewhere on the quota fiber are positive at either optimum: a small move toward a feasible point where such an entry is positive gains Θ(t log(1/t)) there and loses at most O(t) at formerly positive entries. Other entries are identically zero. The two first-order inequalities on this common active face give
```
Σ_e (x_e−y_e)(log x_e−log y_e) ≤ (u−v)·(x−y).
```
The left-hand side is the sum of the two rowwise relative entropies. Pinsker in natural logs bounds it below by Σ_rows ||x_i−y_i||₁² ≥ ||x−y||₁²/r, proving the claim. Combining the two moves gives a global comparison when both quotas and weights change with support fixed. It does not assert stability when feasible quota *sets* jump or when the identity of the maximizing quota changes.

[Exact vs. noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) separates the regularity of the optimizer from that of its entropy value: the latter still has a boundary logarithm. [Shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) uses one cycle on the same marked support in both optimizers. [Local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) turns the two local concavity improvements into the absence of circulation and hence the sharp global path bound. This is a fixed finite height transport result, not cross-prime comparison or recovery of the source quota sets.
