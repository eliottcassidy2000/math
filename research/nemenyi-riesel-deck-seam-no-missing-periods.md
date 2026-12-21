# Every compatible deck period occurs over each seam

Use the [exact fixed-stride census](https://github.com/eliottcassidy2000/math/blob/f77ec3d6bdd1a237da70628274bce27f86ffb4d9/research/cauchy-riesel-deck-seam-all-lift-period-counts.md) of the finite genus-two deck-character gluing quotient, for odd d. Let z be a seam element of order n, and put r=n/rad(n). The effective deck order D is d for mixed-prime d and d/p for d a power of the odd prime p. Then the exact deck periods occurring over z are **all divisors k of D with r|k**, with no internal holes.

More quantitatively, among lifts of z fixed by stride k, at least 8/9 have exact period k for prime-power d. The fraction is at least **1−1/625−1/6480 > 99.82%** for mixed-prime d. These are finite gluing lifts, not points on a Prym fixed locus.

## The ratio between adjacent divisor strides

Write F_z(k) for the fixed count. For each q^a exactly dividing d, the local exponent in the census is twice
```
Σ_(j=0)^(a−1) gcd(k,(d/q^a) q^j) − min(a,1+v_q(k)).
```
Assume r|k. A lift fixed by k but of smaller period is fixed by k/p for some prime p|k. If r does not divide k/p, that sub-stride contributes no lifts. Otherwise compare the displayed exponents. Making k larger adds nonnegative terms in every local exponent: for q≠p the subtracted term is constant, and for q=p the sum gains at least p−1 from its top layer while the subtraction increases by at most one. For this last assertion use that if d is mixed and the p-valuation of k is already a, then the subtraction stays constant and the p component need not gain anything. At all lower p-valuations the top layer has the needed p-power.

For a pure p-power clock, only p can reduce k. Since k|d/p, a proper step from k/p to k gains at least p−1 in the sum, then loses at most one to the subtraction. Including the two copies, F_z(k/p)/F_z(k)≤p^(−2(p−2))≤1/9. When k=1 there is no proper sub-stride.

For mixed d and p|k choose any other prime q|d. The top q-layer has length d/q, which contains the entire p-power of d, so its gcd grows by at least p−1 from k/p to k. The subtraction H_q has no p-dependence. Thus the proportion fixed by k/p is at most q^(−2(p−1)). For p=3 choose q≥5, giving at most 1/625. For all other p use q≥3 and sum even over every odd integer p≥5; the geometric series is 1/6480. The union bound over maximal proper divisors gives the stated proportions, proving positivity of every compatible exact-period class without evaluating its Möbius sum.

For the pure nine-clock, a seam of order dividing three has 9 stride-one lifts and 81 stride-three lifts, exactly 8/9 of the latter of period three. Thus the uniform pure-power fraction is attained. In mixed clocks the strong proportions come from a prime *other* than the one whose stride is shortened: that other local block still sees the full shortened clock.
