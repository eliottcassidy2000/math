# Unbounded Grassmann norm reversals over every fixed finite field

Let q=p^f≥3 be fixed. In the two-plane [transvection-circuit construction](https://github.com/eliottcassidy2000/math/blob/74363d69620ec79a5ca973ecf1416e19e6759154/research/ramanujan_grassmann_duality_arbitrary_arity_transvection_circuit_20261214.md), take m→∞. Compare log_p image sizes of the full-group norm modulo p^(fa), smaller chart minus larger. The sign is exactly (−1)^(m+a) throughout the late range
```
ceil((1−1/q)m+2√m)+1 ≤ a ≤ m−1
```
for all sufficiently large m depending only on q. At a=m the sign is positive and remains positive. Thus in **every fixed odd field** there are at least m/q−O(√m) precision reversals. The [strict alternation at every depth for q=2](https://github.com/eliottcassidy2000/math/blob/1905576abbcf741257e342fced11d5c75427d843/research/ramanujan_grassmann_binary_circuit_unbounded_precision_reversals_20261214.md) is special; the late alternating run is not.

## Sum the orbit polynomial before testing its sign

With G=(q^(m−1)−1)/(q−1), H=(q−1)^(m−1), the signed Smith orbit polynomial, where t^i denotes one entry q^i, is
```
O(t) = q^(m−1)(−1)^(m−1)/(q−1)
       [(qt−1)(1−t)^m+(1−q^(1−m)t)(1−qt)^m]
       + H G (qt²−t).
```
Indeed in the [support-count formula](https://github.com/eliottcassidy2000/math/blob/2f84386da7963096cae69c80d92e987a271fe4c5/research/ramanujan_grassmann_circuit_fixed_gap_but_equal_norm_rank_20261214.md), the full-support line-count difference at support size h is H_h−q E_h=(−1)^(h−1). Provisionally keeping h independent images for h=m gives the two binomial powers by replacing h with m−i. The actual full-support circuit lowers the image rank by one, yielding H G(qt²−t). Both the formal h=0 correction and the omitted rank-zero contributions are supported only at degree m. The displayed formula already vanishes at t=1; orbit totals agree by Burnside, so the missing coefficient is zero.

The log-image difference at mod p^(fa), divided by f, is [t^a] t O(t)/(1−t)^2. At a=j+1, after sign change t↦−t, the main term for the desired sign is the degree-j coefficient of
```
(1+q^(1−m)t)(1+qt)^m/(1+t)^2 − (1+qt)(1+t)^(m−2).
```
Expand (1+qt)^m as ((1+t)+(q−1)t)^m before dividing. For j≤m−2 every contributing term has nonnegative coefficients, and the coefficient is at least
```
Σ_(i≤j) binom(m,i)(q−1)^i = q^m Pr[Bin(m,1−1/q)≤j].
```
Here each residual binomial coefficient binom(m−i−2,j−i) is at least one. For j≥(1−1/q)m+2√m, Chebyshev gives a lower bound (15/16)q^m. The subtracted coefficient has absolute value at most (q+1)2^(m−2)=o(q^m). After dividing out q^(m−1)/(q−1), the separate circuit term in the log-image coefficient is bounded by O_q(m(q−1)^(m−1))=o(q^m). The main sign therefore wins uniformly in the indicated range. This gives m/q−O(√m) successive strict reversals, not just one obstruction at a selected precision.

For a≥m the log-image difference divided by f is −O'(1)=H[((m−2)q+1)G−1], positive. This also closes the final reversal. The same formula gives early negative comparisons over odd q, so switching the entire binary sign rule to odd characteristic would be false. All quantities here are for finite marked return banks, not an absolute shtuka.
