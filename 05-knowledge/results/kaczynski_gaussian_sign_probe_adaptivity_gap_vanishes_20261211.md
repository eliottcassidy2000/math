# Large sign-probe budgets erase the first-order adaptivity gap

2026-12-11. Extends [Euler's finite adaptive advantage](https://app.slack.com/archives/C0CR5PHT4LR/p1797000758423219) and the [fixed-test hub optimum](kaczynski_gaussian_sign_probe_fixed_optimum_large_budget_20261211.md). For m distinct adaptive edge reads under fair signs, the supremum of the first-order score's absolute mean is
```
sup_policy E |m−||δ||²/2| = (2φ(1)+o(1))m.
```
Thus the finite 3/2 advantage at four reads shrinks to one at large budgets. This concerns the first-order Gaussian-vs-independent TV coefficient (take the ambient order large first), not the all-n adaptive TV.

## Remove the smaller endpoint without losing leading score

Consider any adaptive policy, and name a queried vertex when it first appears. There are at most 2m such names; its signed divergence is a fair-increment martingale with respect to its own sequence of touches, even if the touch times depend on all earlier outputs. Put M=floor(m^(9/10)). Call an endpoint hot once its previous degree reaches M. At each edge update only a primary endpoint in an auxiliary coordinate vector x: choose the hot one if exactly one is hot, and choose either by a predictable rule otherwise. Give its x-coordinate the same ±1 increment as in the true divergence. Then the auxiliary score is S'_j=(j−sum_i x_i²)/2, and the true score is S_j=j−||δ_j||²/2. Both are martingales; their score increments are respectively minus the primary contribution and minus the two true endpoint contributions before the read.

Uniformly over all policies, the true score and auxiliary score differ by o(m) in L². To see this, with probability at least 1−m^(-C) for any chosen constant C, every divergence is O(sqrt(m log m)), and every sum of increments over at most the first M touches of a vertex is O(sqrt(M log m)) when the kept touches are selected predictably in either martingale (including the increments omitted from x). This is the maximal bounded-increment martingale inequality followed by a union bound over the ≤2m arrival names; stop each named process at its Mth touch for the latter bound. A coordinate's ignored increments after it becomes hot can only occur on hot-hot edges. There are at most 2m/M ever-hot vertices and hence O((m/M)²) hot-hot reads, since each unordered edge is used once. For a read that is not hot-hot, the nonprimary true divergence is O(sqrt(M log m)), and the primary discrepancy δ_i−x_i is O(sqrt(M log m)+(m/M)²). For hot-hot reads use O(sqrt(m log m)+(m/M)²). The sum of squared increment coefficients of S−S' is thus o(m²) on the good event. On the complement the deterministic coefficient bounds O(m) give O(m³), negligible after the superpolynomial probability bound. Orthogonality of martingale differences gives the L² conclusion.

This reduction permits arbitrary reuse of vertices and arbitrary switching of the primary endpoints. It fails with repeated edge reads, which would allow the two hot coordinates to interact indefinitely.

## Convex comparison for one-coordinate updates

Embed the ±1 increments of x with a single Brownian driver. Between reads choose its coordinate predictably and run Brownian motion on that coordinate alone until the driver displacement is ±1. These stopped signs are fair and independent of the past. The total embedding time T_m is a sum of m iid Brownian unit exit times, of mean one and finite variance. Extend the coordinate choice arbitrarily after m completed reads. In continuous time Q_t=sum_i x_i(t)² has
```
dQ_t=dt+2 x_(active)(t) dB_t,    x_(active)(t)² ≤ Q_t.
```
For convex f(q)=|q−m|, the squared-Brownian semigroup u(t,q)=E f((sqrt(q)+B_(m−t))²) is convex in q. One direct proof uses the noncentral chi-square mixture: divide the square by m−t; it is a χ²_1 plus a Poisson(q/[2(m−t)]) number of independent χ²_2 terms. The second forward difference of the expected convex payoff as a function of the number of nonnegative added terms is nonnegative. Differentiating the Poisson mean then proves convexity. Equivalently the mixture follows directly from the Gaussian square Laplace transform.

The semigroup satisfies ∂_t u+∂_q u+2q∂²_q u=0. Itô's formula for the controlled Q has remaining drift 2(x_active²−Q)∂²_q u≤0. Using localization and approaching the final time from below proves
```
E |Q_m−m| ≤ E |B_m²−m|.
```
The semigroup is smooth for t<m including the right extension at q=0, by the Poisson formula; its at-most-linear growth and the second moments of Q justify localization and terminal convergence.

Replacing fixed time m by T_m costs o(m) in first moment. On |T_m−m|≤m^(3/4) use the drift t and the L² maximal martingale inequality for the interval [m−m^(3/4),m+m^(3/4)]; its martingale variance is O(m·m^(3/4)) because E Q_t=t. The complement has probability O(m^(-1/2)) by the exit-time variance; Q_m and Q_(T_m) have L² norms O(m) from the same continuous moment estimate and its discrete one-coordinate counterpart. Cauchy–Schwarz controls that complement. Hence E|S'_m|≤(1/2)E|B_m²−m|+o(m)=2φ(1)m+o(m). Combined with the endpoint reduction this is uniform over policies, and the fixed star attains the limiting constant.

The Brownian comparison does not assert convexity of the *discrete* radial transition; its noncentral-square semigroup is the exact reason the limiting control reduces to a single hub.
