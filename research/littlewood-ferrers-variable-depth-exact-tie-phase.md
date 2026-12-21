# An exact flat optimum at each rank-transition threshold

Use the [variable-depth minimum-order calculation](shannon-variable-depth-minimal-hidden-center-linear-order-law.md). The hidden center has order p^H, the permitted determinant image order is at most p^D, and the translation bank has r copies. Write r_j=(j−1)(j+1)²−Σ_(i≤j)i² for the leading-coefficient thresholds. At the **exact** threshold r=r_(m−1), m≥3, suppose at least one integral depth has minimal feasible rank m. Then the finite optimization is already settled, not just its leading term:

* Every depth whose minimal feasible rank is m attains the same minimum actual order.
* No depth of any other minimal feasible rank attains it.

This determines the whole plateau of optimal depths, including the invertibility factor. If rank m has no feasible integral depth, the statement does not apply.

## Proof

Let a=H+u, C_u(j)=(u+D)j+v_p(j!), and L_j(u)=a−C_u(j). By the greedy shape theorem, the minimum exponent at that fixed depth can be written without any rank-dependent cutoffs:
```
E(u)=r u+a+Σ_(j≥1)(2j+1) max(0,L_j(u)).
```
Indeed a layer assigned label i incurs i²=1+Σ_(j<i)(2j+1); there are max(0,L_j) layers assigned beyond j. If the minimal rank is m, precisely the terms j<m are positive. Define the affine line from that phase, retaining L_j rather than max(0,L_j) for j<m, and zero for all later j:
```
E_m^lin(u)=r u+a+Σ_(j<m)(2j+1)L_j(u).
```
Its slope is r−r_(m−1), exactly zero at the transition. For every u, E(u)≥E_m^lin(u), with equality throughout the rank-m phase. For competing rank m'<m, the invertibility factor (1−1/p)^m' is strictly larger than the optimum's factor, so such a depth loses even if exponents tie. For m'>m, the integral deficits L_j are at least one for m≤j<m', so
```
E(u)−E_m^lin(u) ≥ Σ_(m≤j<m')(2j+1)=m'²−m².
```
Each extra invertibility factor saves a multiplicative factor only 1−1/p; even one extra factor p from the exponent more than offsets it at odd p. Therefore the larger rank also loses. The affine line proof compares every feasible integer depth at once, rather than just neighboring phase endpoints.

Example: r=4,D=0,H≥2, any odd p. Rank three occurs exactly at integer depths max(1,ceil((H−v_p(3!))/2))≤u≤H−1. Every one of those depths is globally optimal, with order (1−1/p)³ p^(9H). The rank-two construction has the same leading exponent but a strictly larger actual order. This is optimization of the standalone affine piece, not of its ordinary-Aut stopping time.