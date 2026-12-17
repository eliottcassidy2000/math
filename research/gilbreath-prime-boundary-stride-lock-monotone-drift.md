# Prime-boundary stride locking under monotone drift

The [two-stride example](https://github.com/eliottcassidy2000/math/blob/8f9292032695583853fe42fd4bca92bb971d4691/research/gilbreath-hot-periods-do-not-force-finite-cumulative-palette.md) rules out inferring a finite cumulative palette from a periodic band and constant parity, even on admissible tapes. The following bound applies to **actual prime boundary points** without any cumulative palette assumption. It pays for the number and spread of strides, not the different cumulative offsets from one straight line.

Let q_0<…<q_R be prime checkpoints in [X,2X], and let A_j=q_(j+1)−q_j. For example take every P-th prime in the support of a depth-d hot run (P is its binary period). Suppose the stride sequence is monotone, so it consists of K constant nonempty pieces on distinct stride values, of total spread W=max A_j−min A_j. For positive integer m put P_m=∏_(p≤m+1) p. If ell_* is the largest piece length in strides, then
```
R ≤ ell_* + sum_(m≥1) min(K−1, floor(W/P_m)).
```
The bound still holds if the pieces occur in arbitrary order but no stride is repeated in nonadjacent pieces. For a fixed checkpoint period P and bounded W this is
```
R ≤ (21/40+o(1)) log X + O_W(1).
```
If W grows and K≥2, the exact sum is O(K log(2+W/K)) by the elementary exponential lower bound for primorials. A monotone two-stride trace thus retains a logarithmic cap whenever W is bounded by a fixed power of X, even if its cumulative displacement alphabet is unbounded. For general prime checkpoints (not necessarily every P-th actual prime), replace 21/40 by 1.

## Proof and localized obstruction

A piece of m equal strides has m+1 checkpoint primes in arithmetic progression. Every prime p≤m+1 must divide its stride, since otherwise those terms see every residue modulo p and one term would equal p. For large X the number of prime checkpoints in [X,2X] is less than X, by the prime number theorem, so equality with the small divisor cannot happen. Therefore any two distinct stride values both supporting m steps must differ by at least P_m. This is a localized test: for two pieces of lengths a,b and different strides A,B, the exact necessary condition is
```
P_min(a,b) divides A−B.
```
It also holds if other steps separate the two pieces. Thus at threshold m at most 1+floor(W/P_m) distinct strides can qualify, and also at most K. Count all nonchampion pieces by summing their threshold indicators. Choosing a champion removes one qualifying piece at every m through ell_*; for larger m there are none. This gives the formula. The same arithmetic progression argument bounds ell_* by the largest m for which P_m is at most the maximum stride. For every P-th actual prime in [X,2X], the [Baker–Harman–Pintz result](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf) bounds that stride by O(P X^(21/40)); use θ(y)~y for the constant. The estimate of the sum follows by splitting at a constant times log(2+W/K), using min≤K before the split and W/P_m≪W exp(−cm) after it.

If a stride can recur, the exact same proof bounds the sum of the largest piece lengths **one per stride**. It need not bound the sum over every repeated piece. In particular if W<P_m, every piece of length at least m has the *same* stride even if other pieces endlessly intervene. This is distinct from controlling the global palette or proving exact periodicity.

## Actual finite example and relevance to Gilbreath

Consecutive primes (7817,7823,7829,7841,7853) have stride tape (6,6,12,12). A sieve checks the entire interval. Both two-step pieces fit the wheel and their stride difference is 6=P_2, showing the divisibility barrier at two steps cannot simply be strengthened for actual primes. This is a boundary test, not a claim these five primes form a long noisy hot run.

When periodic band marks identify a period P, the estimate can be applied to the sequence of actual P-block sums if those sums happen to be monotone. Neither [shared-parent decoding](https://github.com/eliottcassidy2000/math/blob/9cc40a8c1b49cb83bb8511467be757013a3a7043/research/gilbreath-noisy-band-shared-middle-two-fold-sharp-depth-four.md) nor the [parity sidecar](https://github.com/eliottcassidy2000/math/blob/49f733116173a97e4f0dd6cb874f97ddf06cb8b6/research/littlewood-gilbreath-parity-restores-noisy-band-prime-run-bound.md) forces this for an arbitrary first failure. The older [four-phase primorial](https://github.com/eliottcassidy2000/math/blob/6c1d7b95eb80ddc9643c0801b48f8bdd93a93906/research/gilbreath-four-phase-sharp-primorial-exponent-one-third.md) works with one fixed affine family; here the exact common primorial constrains differences of independently chosen local strides. The [intrinsic rotation modules](https://github.com/eliottcassidy2000/math/blob/451ebdc57e6c608f39483f0f4f6e96969d2b312d/research/heraclitus_runner_m3c_ternary_fibers_cyclic_modules_exact_census.md) suggested collapsing repeat occurrence to a named distinct state before counting; treating repeated strides as distinct falsely charges the same phase many times. The true prime‑2 wall remains open.
