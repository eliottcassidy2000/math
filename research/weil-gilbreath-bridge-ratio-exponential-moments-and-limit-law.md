# The optional bridge site's singular-series ratio has an exponential tail

Use the [bridge B ratio R_(12j)](https://github.com/eliottcassidy2000/math/blob/0745aa2a872758f534d4da12be9681e4ae4c4a7a/research/gilbreath-optional-bridge-unbounded-singular-series-boost.md), where the optional site is added to a fixed-size marked pattern at q=2^(12j). The previously established unboundedness and bounded average logarithm can be strengthened: there exist absolute ε>0 and K such that
```
sup_X (1/X) sum_(1≤j≤X) exp(ε R_(12j)) ≤ K.
```
Moreover the empirical ratios converge in distribution, and in every fixed power moment, to the Euler product obtained with a Haar-uniform profinite exponent j. That distribution has unbounded support. These are properties of sieve factors, not prime-tuple counts.

## Group collisions by order, not by prime size

For p≥17, the gain from a collision is (1−1/p)^(-1), and the factor otherwise is at most 1. The small-prime factors have a uniform upper bound. Write t_p=ord_p(2^12); the collision event is a union of at most five classes modulo t_p. Hence under Haar exponents its probability is at most 5/t_p. Under uniform j in {1,…,X} the same bound holds with 10/t_p for p≤X, since t_p≤p−1<X. For any nonempty conjunction of collisions, the same bound applies with the *maximum* t_p in the conjunction, by keeping just that prime.

Here is the gain over counting by prime size. All p with t_p≤T divide the positive integer product of 2^(12k)−1 for k≤T. This product has logarithm O(T²). Consequently
```
prod_(t_p≤T) (1−1/p)^(-1) ≤ C log(2T).
```
Indeed split at Y=max(3,T²). The product over p≤Y is O(log Y) by the Mertens product upper bound; the remaining primes weigh O(1), since there are O(T²/log Y) prime factors beyond Y and each has reciprocal ≤1/Y. The proof uses a logarithmic size bound on the common multiple, not a claim of probabilistic independence among orders.

For integer h≥1, expand the hth power of the collision product as a sum over subsets, giving prime p nonnegative weight (1−1/p)^(-h)−1. If F_h(T) is the total subset weight with max t_p≤T, including the empty subset, the preceding bound gives F_h(T)≤(C log(2T))^h. Sum the nonempty terms with their probability bounds. Partial summation in t then gives
```
E[collision product^h] ≤ 1+10∫_1^∞ F_h(t) dt/t² ≤ C_1^h h!.
```
For the finite empirical average this applies with p≤X, and is uniform in X. All omitted primes p>X contribute only a bounded deterministic product: they divide the five factors (q+17)(q+16)(q+10)(q+14)(q+18), whose combined logarithm is O(X) for j≤X, and their reciprocal mass is O(1/log X) for X≥3. This and the bounded small-prime factors can be absorbed into C_1. The Haar proof uses finite subsets followed by monotone convergence for the positive collision product. Summing the exponential series for ε small proves the stated estimate and exponential upper tail.

## A limiting law, with no truncation dependence

For each fixed prime cutoff Y the log ratio is periodic in j modulo a finite least common multiple of the t_p plus the small-prime periods. Its empirical distribution converges to the corresponding Haar distribution. The omitted noncollision log contributions are bounded in absolute value by O(∑_(p>Y)p^(-2)), uniformly. The omitted collision terms have Haar or limsup empirical expected absolute size bounded by
```
C_2 sum_(p>Y) 1/(p t_p),
```
as the empirical p>X part tends to zero. This tends to zero since t_p≥log₂(p+1)/12 and the prime-count upper bound makes the series convergent. Thus the limit Euler product is well-defined almost surely and the periodic finite products give the weak limit. Uniform exponential moments give uniform integrability of each power and hence the asserted moment convergence.

Finally, the simultaneous collision packet in the linked bridge B proof holds on an entire finite congruence class of j. The remaining normalized product has a uniformly positive lower bound, so for each finite H there is a positive-Haar-measure cylinder on which R>H. The law has unbounded support despite its exponential upper tail. This does not prove any prime occurrence, or a scale-uniform bound on the original fold.

Three archive checks: [fixed-fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) retain the full periodic response, [prime-ending current](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) separates wheel phases from actual primes, and [the staircase address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) holds the optional site fixed before summing over collision orders.
