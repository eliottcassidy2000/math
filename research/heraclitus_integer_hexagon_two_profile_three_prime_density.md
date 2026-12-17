# The two-profile scale has two different asymptotic geometries

The [exact three-prime classification](https://github.com/eliottcassidy2000/math/blob/71045dbe2461907d04306d4b9ed2beb9ae17443e/research/heraclitus_integer_hexagon_three_prime_scale_profile_count.md) shows that at scale pqr with 3≤p<q<r distinct primes there are at most two optimal integral hexagon profiles up to cyclic rotation. Put w=log(4/3). The number of scales up to X with **exactly two** profiles is
`(34 w²+o(1)) X/(log X)^3`.
The contributions are 18w² when both profiles arise from comparing two primes, and 16w² when one compares a prime against a semiprime. Thus the limiting type proportions among double-profile scales are 9/17 and 8/17. Among all occupied three-prime scales, the two-profile fraction is asymptotic to 34w²/(C log² X), with C the reciprocal-pair sum in the classification. There is no assertion about the distribution of tilings.

## Three comparable primes
Write a=log(q/p), b=log(r/q), and I=[log(3/2),log 2]. A qualifying single-prime comparison means a∈I, b∈I, or a+b∈I. Requiring exactly two gives three disjoint regions: a,b∈I (area w²), a,a+b∈I with b>0 (area w²/2), and b,a+b∈I with a>0 (area w²/2). There cannot be a third because 2 log(3/2)>log 2. In coordinates u=pqr,a,b, ordinary volume dp dq dr is du da db/3 (logarithmic Jacobian has determinant 3). The total sector volume for u≤X is 2w²X/3. All three primes are comparable. On fixed rectangular boxes after normalization by X^(1/3), the PNT gives density 27/(log X)^3, and a Riemann approximation applies off the origin. The portion with p<ε X^(1/3) has all coordinates ≤4ε X^(1/3), so its normalized limsup is O(ε³) by the prime bound. This gives the 18w² coefficient.

## Comparable prime and semiprime
Write a=pq and t=r/a. The two profiles require q/p∈[3/2,2], while t∈[1/2,2/3]∪[3/2,2]. The exceptional p=3 case q≤2p forces q=5 and cannot create a duplicate here: the same-rotation collision would need r∈[7.5,10], which contains no prime. More generally, a cross split and r/q produce only one profile at p=3, and a cross split cannot qualify with r/p. Thus no overlap is present in the two-profile count.

By the [odd semiprime wedge theorem](https://github.com/eliottcassidy2000/math/blob/30d38f7b144fca2bd6272f67c374f9edbee3e084/research/integer-hexagon-odd-semiprime-prime-product-wedge.md), the measure of qualifying a up to Y is asymptotic to 2wY/(log Y)^2. On fixed normalized intervals at sqrt(X) the joint density of (a,r) is therefore (8w·2)/(log X)^3. In normalized coordinates the two sectors with ar≤X have total area w by the Jacobian du dt/(2t) for u=ar/X. Distinct factorizations cannot represent the same scale (r>q since r≥pq/2). The portion a<ε sqrt(X) has r≤2ε sqrt(X) and normalized limsup O(ε²), by multiplying the initial-interval PNT and semiprime bounds. The coefficient is 16w². The lower and upper cross strips each contribute 8w², though their finite counts can be quite different.

## Exact census
The column order is (q/p and r/p), (q/p and r/q), (r/p and r/q), (q/p and pq/r), (q/p and r/pq). Rows for cutoffs 10^4, 10^5, 10^6, 10^7 are:
```
 2     8    1     6     3
14    44    7    30    48
124  266  108   185   270
844 1823  795  1645  1361
```
To replay, take the three-prime sieve in the linked classification and increment these five counters by their two Boolean comparisons, checking 3a≤2b≤4a for the corresponding ratio b/a. Their row sums 20, 143, 953, 6468 agree with the independent coprime-divisor count. At cutoff 10^7, 3462 double-profile scales lie on the comparable-three-prime region, and 3006 on the mixed region.
