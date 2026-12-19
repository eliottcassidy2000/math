# Independent prime remainder channels: exact arbitrary-width packing

The [residue-resolved packing](https://github.com/eliottcassidy2000/math/blob/142915adc449df653d48ea8bb8745eb52c6fe1ae/research/erdos-higher-full-residue-resolved-ramification-packing.md) extends from two degrees to any number of independent degrees. Let r be a squarefree product of distinct odd primes, and at each of k≥2 marked sites allow only nonzero retained remainders from {s_p=r/p:p|r}. Any site may omit some of these channels. Assume a fixed positive retained fraction, so discarded cofactors stay bounded. Write w_p=(r+s_p)/(p−1) and F_p(X)=log X/(log log X)^(2p−1).

If a prime channel p is missing at two or more sites, there are no sufficiently large starts in this stratum, effectively. Otherwise put
```
c_p = k/2 if nobody omits p, and c_p = k−1 if one site omits p.
```
Then for the product of the k named higher-full coefficients,
```
∏ A_i ≫ ∏_(p|r) F_p(X)^(c_p w_p).
```
The power Σ_p c_p w_p of log X is the exact optimum of the residue-resolved leading LP, even allowing every composite divisor of r as a comparison degree.

## Proof

For distinct primes p,q dividing r, the remainder s_q=r/q is divisible by p, whereas s_p is not. Thus every degree-p test sees exactly one channel, with coefficient (p−1)/(r+s_p)=1/w_p. If two sites omit that channel, each site is a bounded discarded cofactor times a p-th power: absorb all retained prime powers into the root. There are finitely many such pairs of cofactors and the [effective fixed-pair Thue height bound](https://github.com/eliottcassidy2000/math/blob/c0af3e04ee7e4e7dde9e59ee5371e83f0e808b36/research/erdos-higher-full-effective-pointwise-remainder-fence.md) excludes large starts. The argument is unconditional and applies even with no coefficient box.

In the polylogarithmic coefficient box the degree-p pair tests, by the preceding residue-resolved bound, force z_(i,p)+z_(j,p)≥w_p log F_p−O(1), where z_(i,p)=(r+s_p)log b_(i,s_p) for a present channel and zero for a missing one. If none is missing, multiply all pair tests (add their logarithms and divide by k−1) to get the k/2 cost. If one is missing, compare it with each of the others to give k−1 independent costs. Summing across channels is valid since distinct channels are distinct factors of each original coefficient. A single coefficient above the polylogarithmic box already suffices if its box exponent is greater than Σ c_p w_p.

For optimality in the *leading LP*, put z_(i,p)=w_p/2 at all sites in a full channel, or w_p on every site where a channel with one missing site is present. This attains the asserted total. For any divisor d≥3 of r choose a prime p|d. The coefficient at a p-channel is
```
(d−gcd(d,s_p))/(r+s_p) = (d/p)(p−1)/(r+s_p) ≥ 1/w_p.
```
The two sites of every degree-d comparison have total p-channel cost at least w_p. Thus even the composite-degree pair constraints all hold at the same optimum. No assumption about existence of integer starts realizing this LP point is made.

For instance r=15 with three named sites of supports {3}, {5}, {3,5}: remainder 5 is the cubic channel and remainder 3 is the quintic channel. The resulting product is ≫F_3^20 F_5^9, so the leading exponent is exactly 29 in these tests. This is a structural separation of named exponent channels, not an all-start solution of the Erdős problem.
