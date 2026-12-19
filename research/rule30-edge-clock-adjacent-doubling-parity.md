# A parity guard forbids three consecutive Rule 30 edge-clock doublings

Let m_s be the first moving-edge column of period 2^(s+1) on the single-seed orbit, as in the [record-column clock theorem](https://github.com/eliottcassidy2000/math/blob/89b9d50adc599e996c5e62b0b8e988c5ca5c58d0/research/rule30-record-edge-columns-read-dyadic-clock.md). Put j=m_s and T=2^s. For s≥1 the exact criterion is
```
m_(s+1) = j+1  iff  Σ_(0≤t<T) b_(j−1)(t) is odd.
```
Indeed b_j(t+T)=1 XOR b_j(t), while b_(j−1) has period dividing T. The moving-edge recurrence forces column j+1 by b_j OR b_(j−1). Pair the two halves of a 2T lap. The XOR of their two ORs is 1 XOR b_(j−1)(t). Since T is even, its total XOR is precisely the displayed weight parity. A nonzero total doubles the extended prefix period, and a zero total does not.

In particular, a double at j+1 requires column j−1 to have exact period T; a proper power-of-two divisor of T would make its repeated weight even. If s≥2 and the preceding record is at j−1, that record has exactly T/2 ones over its period, hence even weight. Therefore no triple of consecutive record columns ends with an index m_(s+1) for s≥2. Adjacent doubling requires the intermediate full-period column whose weight stays odd, not just clock speed alone. In particular m_s≥(3/2)s−O(1).

On the affine Rule 90 control the same moving frame has recurrence b_j(t+1)=b_j(t) XOR b_(j−2)(t), so b_(2k)(t)=binom(t,k) mod 2 and odd columns vanish. Its records are exactly at 2^(s+1), by the binary binomial identity. This separates the two edge clocks without asserting a comparable bound on the Rule 30 stationary center. The temporal parity here belongs to a named column; it is not an average over initial seeds.
