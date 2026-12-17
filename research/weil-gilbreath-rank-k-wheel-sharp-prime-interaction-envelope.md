# The sharp rank-k wheel envelope costs k/log k, with constant one

The [subexponential interaction bound](https://github.com/eliottcassidy2000/math/blob/0386b5b1bca2fcc99c4ba094e0cbbba03e9a24e1/research/gilbreath-rank-k-wheel-interaction-subexponential.md) used only the number of primes in a range of length k. Counting them on shorter scales removes the log log k loss. In the [synchronized bridge family](https://github.com/eliottcassidy2000/math/blob/5668eb1a7cec64df0c63803c05d250fb659d4be1/research/gilbreath-arbitrary-rank-synchronized-bridge-singular-series.md), with m=k+12 mandatory sites and k optional sites, its joint-to-marginal interaction J satisfies uniformly
```
0 ≤ −log J ≤ (1+o(1)) k/log k.
```
The universal local envelope giving this estimate is attained exactly by a freely placed wheel packet. This does not assert attainment for two fixed five-gap windows or any consecutive-prime occurrence.

## Integral of the prime-weighted envelope

The linked local inequality gives the envelope
```
S_(k,m) = sum_(p>m+k) f_k(p−m),
f_k(n) = −log(1−k/n) + k log(1−1/n).
```
Where t=n/k stays on a compact subset of (1,∞), f_k(kt) converges uniformly to f(t)=log(t/(t−1))−1/t. By the prime number theorem, for fixed 0<δ<1 and A>2, the normalized sum (log k)/k over 1+δ≤(p−m)/k≤A tends to the integral of f over [1+δ,A], provided m=O(k). This follows by partitioning the t interval into fixed meshes: prime counts for each mesh interval are its length times (1+o(1))k/log k, uniformly for bounded m/k.

Two estimates allow the cutoffs to tend to their endpoints. For p>m+Ak the summand is bounded by k²/(p−m)². On each dyadic length band, the number of primes is O((p−m)/log(p−m)) by the ordinary prime-count upper bound when m=O(k), and also by the interval bound below without that restriction. The resulting normalized tail is O(1/A).

At the lower boundary put u=p−m−k. For 0<u≤δk, f_k≤log(2k/u). Terms with u≤√k cost O(√k log k) in total. For √k≤u≤δk write N(x) for the number of primes with 0<u≤x. The interval case of the [Montgomery–Vaughan Brun–Titchmarsh inequality](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Theorem 2 with modulus one, gives N(x)≪x/log x≪x/log k. Summation by parts against log(2k/u) bounds the rest by
```
O((δ k/log k) · (1+log(2/δ))).
```
In particular it is uniformly negligible after letting δ→0. This is the improvement over charging the same prime count all the way down to the nearest possible distance.

The exact integral is
```
integral_1^∞ [log(t/(t−1))−1/t] dt
 = [(t−1)log(t/(t−1))]_1^∞ = 1.
```
Thus S_(k,m)∼k/log k for m=O(k); without that restriction the same interval estimates still give S_(k,m)=O(k/log k).

## Exact attainment in the free wheel model

Take m+k consecutive integer offsets, multiply them by the primorial through m+k, and call any k interior offsets the ports (leaving at least two mandatory endpoints). At every p≤m+k all offsets have the same residue, so the interaction factor is one. At every larger p multiplication by the primorial is invertible and all m+k offsets are distinct. There are exactly p−m permitted phases and all k ports impose distinct new vetoes, so equality holds in every local envelope factor. Hence −log J=S_(k,m) for this packet. The primorial makes the packet admissible but large; the construction prescribes neither the rigid fold windows nor a realization by primes.

The [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) keeps track of where the near-threshold singularity lies; [reciprocal exterior budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/reciprocal-exterior-budgets/README.md) suggest separating it from the quadratically decaying tail; [prime-ending current](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) separates this product of local veto phases from actual prime occurrence.
