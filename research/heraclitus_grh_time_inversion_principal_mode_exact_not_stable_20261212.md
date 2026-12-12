# Time inversion restores the principal prime mode exactly, but not stably

The [permutation and palette translation](https://github.com/eliottcassidy2000/translations/blob/b5a2d78ba99ec0abf5af0cc52a59197a3a58774c/dirichlet-grh/permutation-bank-and-palette-contrasts.md) needs one extra total-mass scalar to invert a *single* centered residue read. Across the whole ordered time bank the arithmetic input has a further mark: at each integer time at most one residue fires. With this mark, all exact nonprincipal rows alone recover the entire prime stream, including its principal mode. The analytic prime-cancellation implication still does not follow.

## An exact translation between two chronological readouts

Fix q with d=φ(q)≥2. For the nonprincipal part of the weighted tournament relay, take its identity row
```
Y_m = Σ_(n≤m,(n,q)=1) (1−n/m) Λ(n) (e_{n mod q}−1/d).
```
Here 1/d denotes the constant row. Set F_m=mY_m, with F_0=0. Second differences give
```
F_{m+1}−2F_m+F_{m−1} = Λ(m)(e_{m mod q}−1/d)
```
if the increment is supported on a unit prime power, and zero otherwise. This follows by taking the second difference of each ramp (m−n)_+. Every nonzero event has a unique *positive* coordinate; multiplying that coordinate by d/(d−1) gives its full mass. Thus the entire history of exact nonprincipal rows recovers the residue, the unit prime-power mass, and its full uncentered cumulative total. No factorization conjecture is needed. In the prime-only [unweighted three-card tower](https://github.com/eliottcassidy2000/translations/blob/d2e877b609416afa9b3bff45f46a73f97ad6df47/dirichlet-grh/unweighted-chan-pak-three-cards.md), the analogous inverse takes first differences of the mean-centered residue counts (the common reference clock cancels). Both chronological readouts therefore recover one another exactly on the arithmetic input, after prime powers are inserted or removed using their named times. For d=1 there is no nonprincipal information at all.

This differs from the single-time linear projection: it uses the one-residue-per-birth promise before integrating the recovered masses, and requires readings at consecutive times, not just sparse dyadic stations.

## Why the principal estimate cannot be dropped

The inverse differentiates and then uses a nonlinear positive-coordinate read. For a direct hostile stream, give every integer coprime to q one unit event (not the prime-power weight). A whole block of length q has each residue exactly once. Its centered cumulative row is bounded uniformly in time; averaging over time shows the same for the smoothed Y_m. Yet its principal count is (d/q)m+O_q(1), not of logarithmic-integral size, with a discrepancy linear in m. Choosing different bounded gaps between complete residue blocks keeps the centered rows bounded while changing even the linear principal density.

Thus exact data at every time determine the principal mode, but the *analytic bound on the magnitude* of nonprincipal rows does not control it in this representation. The counterstream keeps the single-residue event rule and can be fed into the same literal tournament compiler. No claim is made that it is a genuine arithmetic counterexample or that a separate ζ estimate is unnecessary in a GRH equivalence based on those norms.
