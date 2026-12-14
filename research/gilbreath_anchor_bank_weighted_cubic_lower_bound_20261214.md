# A weighted capacity lower bound for the cubic-scale anchor saving

The [crossed-triple construction](gilbreath_anchor_bank_cubic_scale_offline_savings_20261214.md) shows a cubic-scale saving below the baseline 2m/3 for the universal offline proper-GCD bank. The [unweighted lower bound](https://github.com/eliottcassidy2000/math/blob/4f165e6c8f10342b267d48006d5c7c69a9d0beb2/research/gilbreath_optimal_online_anchor_banks_and_multiplicative_codes_20261214.md) discards every prime below T=X^(1/3). Keeping their weights fractionally narrows the other side of the bracket. For a fixed wheel cutoff and h equal to the number of eligible primes ≤T, write the optimum as 2m/3−S_X. Then
```
 (0.45428...−o(1))h ≤ S_X ≤ (0.56096...+o(1))h.
```
The lower endpoint is (2/3)(81/256)^(1/3), using the crossed-triple construction with any fixed alpha below its threshold. The upper endpoint is two thirds of the minimum over u>0 of (exp(u/3)−exp(−2u/3))/u, about 0.841434 times two thirds. The decimals are not used in the proofs; taking u=2 already gives an explicit upper bound.

## Row inequality

Assign a nonnegative weight w(p)≤1 to every eligible prime p≤sqrt(X). In a valid bank each incidence word has ≥2 ones unless it is a singleton; each row can host at most one singleton word. Consequently
```
 2 sum_p w(p) ≤ sum_rows [sum_(p in row) w(p) + max_(p in row) w(p)].
```
Empty rows can be discarded. This inequality treats a bit used as an entire word as a separate scarce role, rather than charging all incidences identically.

At fixed u>0 assign
```
 w(p)=clip_[0,1](2/3 + log(p/T)/u).
```
The smallest positive-weight primes are above e^(−2u/3)T. For sufficiently large X no anchor ≤X contains four such primes. With ≤2 positive weights a row costs ≤3. With three, their product is ≤X=T³, so the sum of their **unclipped** affine log weights is ≤2. All three are positive before clipping, and clipping only lowers the sum; the maximum contributes at most one. Thus every row costs ≤3.

## Converting lost weight to a cubic coefficient

The log-profile is constant at 1 above e^(u/3)T. The prime number theorem, approximating the continuous bounded deficit by step functions on this fixed multiple of T, gives
```
 sum_p (1−w(p)) = (D(u)+o(1))h,
 D(u) = integral_0^1 exp(u(t−2/3)) dt
      = (exp(u/3)−exp(−2u/3))/u.
```
Here the integral expression is the layer-cake identity: the length of normalized coordinates x for which w(Tx)<t is exp(u(t−2/3)). Hence the minimum number of anchors is at least 2m/3−(2/3)(D(u)+o(1))h. The best u in this family is unique, as the displayed integral is strictly convex, has negative derivative at 0 and grows without bound at infinity. A direct derivative check brackets it between 2.148 and 2.150. This is a weighted lower bound, not proof that this profile is the optimal dual or that the cubic coefficient has a limit.

Three atlas transfers: [the two-scale inverse modulus](https://github.com/eliottcassidy2000/math/commit/34e8fb7c33fcc0403456a30ab82efd756626f0a1) suggests isolating the cubic scale rather than rolling it into little-o of m; [the aliquot landing classification](https://github.com/eliottcassidy2000/math/commit/ef2c71a010b254eedd897624638d0fa9cd5d861c) suggests separating the multiplicative budget from the combinatorial test; and [the marked Golay separating regions](https://github.com/eliottcassidy2000/math/commit/17682f06f64d0392168768bee52f32213acaba0e) suggest charging the unique singleton role to the most expensive position on that row. This does not supply a factor certificate at the actual fold-selected address.
