# A tuple sieve charges consecutive Gilbreath rail runs beyond the marginal barrier

The [one-gap rail sieve and its length-budget barrier](https://github.com/eliottcassidy2000/math/blob/687583e9d29123944b809a9cd72393f8a684122b/research/heraclitus_gilbreath_weighted_gap_rail_banks_and_marginal_barrier_20261215.md) controls the fraction of isolated on-rail gaps at a square-root scale. Keep the shared endpoints of contiguous runs instead.

For each fixed k≥2, take the consecutive primes wholly in [X,X+2X^(21/40)]. Call a gap on a fixed rail of integer height H≥1 if it equals 2(1+Ht), t≥0. Uniformly in H, the fraction of starts of k consecutive gaps for which **all k gaps lie on that same rail** is
```
O_k( H^(−k/(k+1)) + [ (log(2+log log X))^(k(k+1)/2) / log X ]^k ).
```
In particular, two consecutive on-rail gaps cost O(H^(−2/3)+(log(2+log log X))^6/(log X)^2), rather than the single-gap H^(−1/2) scale. Constants and the sufficiently-large-X threshold may depend on k; there is no uniform-in-k assertion or claim about isolated on-rail gaps.

## Average the simultaneous singular factor

Truncate each gap at D≤(log X)^(k+1). There are K=1+floor((D−2)/(2H)) choices when D≥2. A run gives k+1 marked prime offsets
```
D_0=0,    D_j=∑_(i≤j)2(1+Ht_i),       0≤t_i<K.
```
They are distinct, with positive differences of the form 2(h+Hs), 1≤h≤k. For p>k+1 let ν_p be the number of distinct offsets modulo p and n_p the number of colliding unordered pairs. Relative to the no-collision factor, the singular-series factor is
```
(p−ν_p)/(p−k−1)
 ≤ (1+1/(p−k−1))^(k+1−ν_p)
 ≤ (1+1/(p−k−1))^n_p.
```
The finitely many small primes can be bounded by a k-dependent factor or make the tuple inadmissible. The product of no-collision factors over larger primes converges. Thus the full singular series is O_k of the product over its m=k(k+1)/2 differences of
```
A(d)=∏_(p>k+1, p|d)(1+1/(p−k−1)).
```

Put B=log(2+log(2kD)). For each fixed h≤k, the sum of A(2(h+Hs))^m over the possible contiguous sums s∈[0,k(K−1)] is O_k(K+B^m). Indeed expand using squarefree divisor weights g(p)=(1+1/(p−k−1))^m−1=m/p+O_k(p^(−2)). For p>k+1 dividing H the progression has no root, because p cannot divide h. Every other modulus in this expansion gives one residue class. The main sum is O_k(K) from convergence of ∏(1+g(p)/p). For the rounding error restrict primes to those dividing the product P of the positive progression values; log(2P)≪_k K log(2kD). The resulting product ∏_(p|P)(1+g(p)) is O_k((log(2+log(2P)))^m) by splitting primes at max(3,log(2P)) and Mertens' estimate. The log(2+K) term to power m is O_k(K). For any prescribed contiguous sum, at most K^(k−1) choices of the k variables have that sum. Applying Hölder to the m difference factors proves
```
∑_(0≤t_1,…,t_k<K) singular_series(D_0,…,D_k)
       ≪_k K^(k−1)(K+B^m).
```
These are sums of the **joint** tuple factor, not products of averaged one-gap probabilities.

## Return to the actual consecutive tape

The standard interval upper-bound sieve for k+1 distinct translates bounds each admissible tuple by O_k(X^(21/40) · singular_series /(log X)^(k+1)); see [Green–Tao's enveloping sieve for prime tuples](https://jtnb.centre-mersenne.org/item/?id=JTNB_2006__18_1_147_0). Its local residue count is uniform in the interval origin and in these polylogarithmic shifts. It counts all prime tuples, which upper bounds the subset of consecutive ones. [Baker–Harman–Pintz, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) supplies ≫ X^(21/40)/log X actual prime endpoints in the enclosing window. Long gaps are disjoint in physical space: every gap >D removes at most k starting blocks, so their fraction is O_k((log X)/D).

Write ℓ=log X. The total bound is
```
O_k(ℓ/D + K^(k−1)(K+B^m)/ℓ^k).
```
Choose D=min(ℓ^(k+1),ℓ H^(k/(k+1))). Then ℓ/D≤H^(−k/(k+1))+ℓ^(−k), K/ℓ≪ℓ^(−1)+H^(−1/(k+1)), and Young's inequality absorbs the mixed term (K/ℓ)^(k−1) B^m/ℓ into O_k((K/ℓ)^k+(B^m/ℓ)^k). Since B=O_k(log(2+log log X)), this proves the quoted estimate.

This uses genuine shared endpoints to pass the earlier one-gap marginal barrier **for consecutive runs**. It does not improve the bound for the individual on-rail fraction, does not supply an explicit location cutoff for a selected plateau shorter than the analytic window, and does not settle Gilbreath. There is no Hardy–Littlewood or Cramér assumption.
