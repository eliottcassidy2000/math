# Polylogarithmic boxes for mixed-tape admissibility

[Euler's translation argument](https://github.com/eliottcassidy2000/abstract-structures/blob/312ee9d82ff718fd52f80610be761c3f6c62df74/cards/marked-ray-escape/gilbreath-mixed-strip-subpower-admissibility-overhead.md) uses fixed even moments to reduce [the robust box overhead](https://github.com/eliottcassidy2000/math/blob/f93e7ed4efe78399dcd0d924c0b3cfa42dd01d98/research/gilbreath_mixed_strip_robust_boxes_and_polynomial_admissibility_20261214.md) to subpower. Splitting the wheel at two scales yields a stronger uniform estimate: **for each fixed ε>0, K=O_ε((log(2n))^(2+ε)) slots per box suffice** for all n marked sites. No independence between boxes is asserted or needed.

Consequently for the exact Gauss base cap B_0, residue modulus M=3·2^s, and longest directed comparison path h, the admissible gap cap is
```
 B ≤ B_0 + O_ε(M(1+h)(log(2n))^(2+ε)).
```
For the random tape model with h=O(log n), this is an admissible cap O_ε(M(log n)^(3+ε)), almost surely under the model. As before, Dickson would realize the same finished gap word consecutively, but nothing here makes that assertion unconditional.

## The three wheel scales

Choose a uniform common translation T modulo the squarefree wheel W consisting of primes ≤n not dividing M. In a fixed box of K positions z+M(T+j), 0≤j<K, each p|W chooses one independently uniform forbidden residue of j mod p. These choices are independent **across primes within the box** by CRT. Different boxes share the same T and can be strongly correlated.

Fix δ<1/2, close enough to 1/2 that (2+ε)δ>1, and put y=K^δ. For large n we have y<K<n.

1. **Primes ≤y: a deterministic supply.** Whatever the translation, the interval of K slots has ≫_δ K/log K survivors after these primes. One forbidden class per prime is a translate of the ordinary wheel by CRT; adding omitted small primes can only reduce the number. The [dimension-one lower sieve](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=) gives the stated lower bound uniformly in the starting point: take level K^(1−η) with (1−η)/δ>2 and sufficiently small η>0. Residue count errors are O(1), so their total is O(K^(1−η)); the lower sieve main term is a positive multiple of K/log y. This is why the exponent δ is taken below one half.

2. **Primes y<p≤K: bounded-difference concentration.** Conditional on the exact small-prime survivors, the expectation of the number remaining after the intermediate primes is still ≫_δ K/log K, by the product of 1−1/p over that fixed-ratio log interval. Changing just one intermediate prime's residue can change the number by at most 2 ceil(K/p) ≤4K/p. The sum of squared change bounds is O(K²/y), by summing over all integers >y instead of only primes. The bounded-difference exponential inequality (or its Doob-martingale proof) therefore bounds the probability of fewer than a fixed c_δ K/log K survivors by
```
 exp(−c'_δ y/(log K)²).
```
The bound is uniform in the entire small-prime configuration.

3. **Primes K<p≤n: one hit per prime.** Conditional on the preceding survivors, each such prime strikes at most one slot, since any two slot indices differ by <K. Its hit vector is one-hot, with each individual slot having probability 1/p of being struck. The final killed indicators for different slots are negatively associated. For one prime, increasing functions of disjoint coordinate blocks have nonpositive covariance because their nonnegative increments from the all-zero vector cannot both occur. Independence across primes preserves this inequality by conditioning; taking the OR over the disjoint prime-coordinate sets belonging to each slot also preserves it. Thus if m slots reached this stage, the probability that all are killed is at most the product of their individual kill probabilities:
```
 (1−s)^m ≤ exp(−ms),   s=prod_(K<p≤n,p|W)(1−1/p) ≫ log K/log n.
```
On the preceding good event m≫K/log K, so this is ≤exp(−c''_δ K/log n).

Combine the two failure terms. With K=ceil((log(2n))^(2+ε)), their sum is o(1/n), since (2+ε)δ>1. A union bound now makes one common T work for **all** n boxes, without any inter-box independence. For finitely many small n a larger constant suffices (or take a full wheel). The mixed tapes do not change under T or the subsequent within-box choices, and the robust edge padding pays at most 2M(K−1)(1+h) in the largest gap.

For the one-hit stage, an exact survivor-count recurrence is q_next(j)=q(j)(1−j/p)+q(j+1)(j+1)/p. I checked its zero-count probability against the product bound on 3,150 small finite starts and prime banks. This confirms the one-hit calculation separately from the sieve argument. The main result concerns integer admissibility, not a law for the actual sequence of prime gaps. Reaching an O(log n) cap with both marked tapes, or proving the genuine prime-wall bound, remains open.

## An explicit iterated-log refinement and a lower bound for arbitrary box starts

The same three-scale argument gives the slightly stronger bound
```
 K = O((log(2n))² (log log(3n))^6).
```
Use [Iwaniec's quantitative Jacobsthal theorem](https://www.researchgate.net/publication/247044626_On_the_problem_of_Jacobsthal), not just its corollary for one survivor. For r distinct sieve primes it guarantees ≫r² survivors in any interval of length O(r² log(2r) prod_(p in wheel)(1−1/p)^(-1)). Taking all primes through y, this length is O(y²) and the supply is ≫y²/log² y, by the Chebyshev estimates and Mertens. Omitted primes only help. Choose y=c sqrt(K) with a sufficiently small fixed c. The first-stage supply, and the conditional intermediate mean, are now ≫K/log² K. In the intermediate bounded-difference estimate use the actual primes: Σ_(p>y) 1/p² ≪1/(y log y) by dyadic Chebyshev bounds. Its failure probability is therefore at most exp(−c' sqrt(K)/(log K)^3). The late one-hit stage gives exp(−c''K/(log K log n)). Choosing the constant in K large makes both o(1/n). This replacement avoids relying on any estimates for growing even moment constants.

There is also a genuine logarithmic obstruction if box starts are completely arbitrary. Let y be a small constant times log n and initially cover every j in [1,y] divisible by a prime p>3 by setting the translation zero at each such p≤y. The remaining j have the form 2^a3^b, of which there are O(log² y). Give each one its own distinct prime between y and 2y and pin the translation to hit it. This produces an empty interval of y slots for a subwheel Q using primes ≤2y and excluding 2,3, with log Q=O(y). Take the constant in y small so Q≤n, and let the n box starts include every residue mod Q after normalizing by M. For every common translation some box then lands on this empty interval. Thus a theorem uniform in arbitrary box locations cannot always use o(log n) slots. This is **not** a lower bound about the special minimum robust base or the actual prime gaps: it concerns the arbitrary-box common-phase subproblem.

## Stronger arbitrary-box obstruction from long prime covers

The logarithmic lower bound above is elementary. The residue-cover theorem in [Ford–Green–Konyagin–Maynard–Tao, *Long gaps between primes*, Theorem 2](https://arxiv.org/abs/1412.5029) strengthens it to
```
 K ≫ log n · log_2 n · log_4 n / log_3 n
```
for a common-phase theorem that is to hold on **every** configuration of n box starts. Here log_j denotes the j-fold iterated logarithm, and this is a lower bound on the guarantee, not on every configuration.

Indeed their one-class-per-prime cover up to x has length ≫x log x log_3 x/log_2 x. Retain the single arithmetic progression b mod 6 whose class avoids both the chosen 2-class and the chosen 3-class (one of the available classes mod 3 may be selected). On writing the retained positions as b+6j, they form an interval of j's of about one sixth the length, and the other chosen prime classes pull back to one class per p≥5. By CRT this is an empty box in a wheel having no factors 2 or 3. Its phase period Q is at most the primorial through x, hence Q≤n with x a sufficiently small constant times log n. As above, include all Q normalized box starts among n named boxes. Whatever common phase is chosen, at least one box is translated onto the empty interval. This works even if the labels in different boxes have prescribed 2-power and mod-3 residues, since M is invertible in this subwheel. It still says nothing about whether the very special least robust base realizes those adverse starts.
