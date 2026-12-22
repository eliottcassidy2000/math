# Two different global convexification losses: fixed-prime deep gap vs growing-prime activation

2026-12-22. Extends [the sharp all-profile local disjoint-ramp formula](https://github.com/eliottcassidy2000/math/blob/bbd1546c3857ce3196cc9e1b0e1c2e8e19303708/research/shannon-erdos-all-orders-disjoint-ramp-sharp-convexification.md) and [Erdős's physical first-threshold sieve](https://github.com/eliottcassidy2000/math/blob/018b804eff493eff880764f9d462ffc6e93f5261/research/erdos-powerful-period-convexification-mixed-four-site-threshold-and-global-sharp-sieve.md) to arbitrary fixed profiles. Positive truncated period scores only; no pointwise #367 result.

**Theorem 1 (global fixed-prime deep sharpness).** For every fixed profile r_1,...,r_n, the sharp structural coefficient C in our all-profile theorem is attained globally by actual integer offsets, with one fixed p>n providing all growing score, and a positive fraction of the separating shifts allowed. For X the diameter and E_frac the fractional period score, there are budgets with E_frac-E(M)=C log X+O(1). (If C=0 there is no unbounded structural loss.)

**Theorem 2 (uniform homogeneous activation sharpness).** Let every order equal r>=2 and alpha=1-1/r. If the prime may grow, the supremum of E_frac-E(M), divided by log X, is asymptotically **max(0,n alpha-1)**, a different and generally much larger coefficient. This is attained by a single pure trunk from the first activation packet, with K=r and p→infty, no competing branches at all. In the fixed-prime deep limit its normalized contribution vanishes. Thus these two sharp statements should not be conflated.

## Proof of global structural sharpness

If C>0 choose disjoint I,J attaining the maximum. They exhaust the names: adding an unused name to the faster set increases A and strictly increases d(A-d)/(sqrt A+sqrt(A-d))² for fixed d. Write m=|I|,k=|J|; choose fixed prime p>n, deep K and h nearest (1-sqrt(1-d/A))K. Let
```
I offsets: i p^h, 0<=i<m
J offsets: v+j p^K, 0<=j<k
T=p^K, v in [T,2T], v=1 mod p.
```
At the selected prime the two branches are exactly the sharp ramps, since all coefficients i,j are below p and v is a unit. Need prevent other primes from providing a compensating budget.

Choose fixed z0>=max(n,mk). At any q>z0 other than p, require all mk cross differences v+jT-i p^h to be squarefree at q. The forbidden residue count is <=mk<q². At the finitely many q<=z0 choose fixed integers R_q with q^R_q>mk and R_q>log_q n, and forbid cross differences 0 mod q^R_q instead. These choices may depend on h,K but the finite-prime surviving density has a uniform positive lower bound, since each local forbidden fraction is bounded strictly below one, and the infinite product over q>z0 of (1-mk/q²) is positive. Include v=1 mod p. For any fixed larger cutoff z the CRT counts admissible v in [T,2T] with error O_z(1), uniformly over h,K. Cross differences are nonzero and O_n(T); the omitted tail q>z removes at most O_n(T/z+sqrt(T)) choices by summing T/q²+1 up to O_n(sqrt(T)). Choose z fixed sufficiently large and then K large. A positive fraction of the separating shifts survives. This elementary sieve avoids a squarefree-value conjecture and is uniform over the actual height profile.

For q>z0 other than p, the intra-group differences have q-valuation zero (their non-p factors are index differences smaller than n), and cross differences have q-valuation at most one. No pair can activate a powerful reward at depth 1, and at greater depth at most a singleton activates; its slope is negative and score nonpositive. So the local true positive score is identically zero. At each q<=z0 other than p the maximum pair depth is bounded by R_q-1, hence the total positive score over all these primes is O(1), regardless of budget, by the untruncated bound.

The primal integral score at the physical budget log M nearest (A h/d)log p is at most its selected-prime score plus O(1); the fractional relaxation includes the sharp selected-prime chord at the same budget, up to activation and rounding O_{profile,p}(1). Since X=Theta_n(T) and the selected-prime structural gap is C K+O(1) depth units, the gap is C log X+O(1). The upper direction on this family also follows from the earlier all-profile upper law: all other p have zero score or bounded depth, and fixed selected p has only an O(1) activation tax.

## Proof of sharp global homogeneous activation coefficient

Fix homogeneous r. At an active prime q the maximum pair depth K_q must be >=r: otherwise at every depth before r no mark contributes, and afterwards at most one contributes. Its exponent alpha t-t is negative. Thus such a prime cannot offer positive actual score. The untruncated tree curve bounds every actual score, and all its slopes are at most max(0,n alpha-1), so the local maximum is <=max(0,n alpha-1) K_q. At a globally optimal fractional slope fill only one prime occupies a nonintegral hull segment; simply discarding that prime loses at most its maximum score times log q. Since K_q log q<=log X, the global upper bound follows, even when primes grow. This also shows why the activation-rounding bound from the fixed-prime result can be sharpened in this different limit.

For sharpness take p>n tending to infinity, offsets 0,p^r,2p^r,...,(n-1)p^r and M=p^r-1. At p every actual depth <r has zero stopped score; depth r yields (n alpha-1)r. The actual integer budget excludes depth r. The fractional hull on the other hand buys almost the entire activation segment at log M = r log p+o(1). Any other active prime divides a fixed index difference, with bounded depth, thus contributes O(1). Since log X=r log p+O(1), the global gap equals (n alpha-1)log X+O(1). If n alpha<=1 there is no positive path at any prime, so both sides are zero identically. No shared-scale hypothesis or prime distribution beyond infinitely many primes is used.

This is an activation obstruction, not a new structural nonconcavity threshold. In particular three square sites already have an order-log X activation discrepancy when the prime grows, even though the untruncated curve is always concave at three sites.

## Three archive routes

- [September Collatz blueprint energy and simultaneous short-interval squarefree shifts](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/05-knowledge/results/collatz_blueprint_20260921_energy.md) explicitly takes the fixed-prime CRT cutoff before bounding the omitted square-divisor tail; the same order of limits lets moving p^h and p^K coexist here.
- [June LRC activation-depth Bonferroni correction](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/07-reflections/lrc14-activation-depth-bonferroni-correction-codex.md) distinguishes the first live packet from the later structural correction. The growing-prime theorem shows why first activation cannot be hidden in O(1) globally.
- [Full Teichmüller cluster sharp largest Smith slot](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/research/hermite-full-teichmuller-cluster-sharp-largest-smith.md) retains all marks when a shared depth saturates precision; the pure trunk here likewise achieves the full fractional activation loss, without pair-only fragmentation. No Smith identity or Collatz proof is inferred.

Small exact sieve illustrations for p=11,K=4: (n,m,k,h,v)=(8,5,3,1,16039),(10,6,4,1,22716),(5,3,2,1,14785),(7,4,3,2,15907). In each case direct trial division checks the large-prime squarefree cross conditions and the bounded small-prime conditions with z0=max(n,mk). These are illustrations of the sieve, not asymptotic sharpness tests (small K may precede activation).
