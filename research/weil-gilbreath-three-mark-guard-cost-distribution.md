# The three named two-spike guards have three distinct cost regimes

Consider the early-edit two-spike tape at depth K. In half-offset units let s=3(K+1)(K+10)/2 and mark only the three omitted sites 6,21,s+6. Use the [exact guard classification](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-two-spike-exact-missing-endpoint-guard.md). Let Q_K be the least product of distinct guard primes which force all three marked sites composite without forcing any listed endpoint composite. This measures only those three holes; a full consecutive-prime realization needs the remaining guards as well.

Then, uniformly within the indicated regimes as K→∞,
```
log Q_K = 2 log K + o(1)
  if K+10 or K+11 is prime;
log Q_K = 3 log K + o(1)
  if neither is prime but [K+6,K+9] contains a prime;
log Q_K = 3 log K + log 2 + o(1)
  if [K+6,K+11] contains no prime.
```
The three regime counts for K≤X are (2+o(1))X/log X, (4+o(1))X/log X, and X−(6+o(1))X/log X, respectively. In particular the additive term log 2 is the density-one cost of the long tail mark, not a constant applying to every K.

## Cost proof

The two early sites have no usable guards below their cutoffs K+10 and K+11, and cannot share. In each early site's admissible range above its cutoff there are at most four exceptional large primes: two listed endpoint differences of order O(K²) can each contain at most two prime factors exceeding K. Hence after excluding any one other chosen guard, a prime (1+o(1))K is always available for either early site, by the prime number theorem. The tail can share a guard with an early site only at prime K+10 or K+11, and those candidates work. In that case a pair of guards near K attains the lower bound to relative 1+o(1).

If sharing fails, the three primes must be distinct. When a short-window guard for the tail exists, it is in [K+6,K+9] and hence already distinct from any early guard. If none exists, the usable tail primes are above 2K+10, subject to two exceptional endpoint differences from the classification. A prime (2+o(1))K survives after avoiding those exceptions and the early guards, again by the prime number theorem. All simultaneous residue requests are compatible since they use distinct primes unless the classification certifies a common residue. Taking logarithms proves the three assertions, including the factor 2.

## Frequency of the cheaper regimes

For each fixed shift a, the prime number theorem gives (1+o(1))X/log X depths where K+a is prime. For distinct shifts among 6,…,11 the overlap has size O(X/log²X), using the standard two-form upper-bound sieve for a fixed even shift (for odd shift, at most the exception involving 2). See [Kevin Ford's sieve notes, prime-pair estimates](https://ford126.web.illinois.edu/sieve2023.pdf#page=75). The estimate is only an upper bound, so no prime-pair conjecture is needed. Inclusion–exclusion in the two intervals gives the displayed counts. In fact the shifts 10 and 11 cannot both be prime for K≥12, making the first count exactly the appropriate sum of two prime-count differences.

## Archive connections

- [CRT guard compression](https://github.com/eliottcassidy2000/math/blob/cbe2223b5259776cdcae0438e536ed9580448b98/research/gilbreath-two-spike-composite-guard-selberg-compression.md): a total guard budget can hide the exact scale at one marked endpoint. This note does not change the all-holes O(span) upper bound.
- [Fixed-base relocation size](https://github.com/eliottcassidy2000/abstract-structures/blob/25e5f78cffb932b8051781a6a2d4cbb080f03e55/abstract-concepts/gilbreath-fixed-base-relocation-six-gap-minimum.md): distinguish the physical count of marks from the information lost on a modular tape.
- [Sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md): averaging only over the rare short-window cases would give the wrong typical additive cost.

The cost is unconditional for the stated composite guards. Producing actual consecutive-prime windows from the guards still requires prime-tuple input. No claim is made about the prime-2 boundary.
