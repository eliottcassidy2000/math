# The quadratic phase bias survives actual Type II divisor collisions

Fix m>=4 and a unit cofactor 1<s<m. In the [conditioned composite row bank](https://github.com/eliottcassidy2000/each-problem/blob/fda18c78d3fec76ea09bb97f8151da87388fd40e/erdos-242/type-ii-composite-cofactor-conditioned-miss-law.md), write M_b(K) for the miss probability of just the s-lane given the input prime class b modulo s. Take any nonprincipal quadratic character chi of the units modulo s. Then

    sum_(b mod s, unit) chi(-b/m) [-log M_b(K)] = Theta_(m,s)(log K),

with **positive** sign for all sufficiently large K. This is a quadratic Fourier coefficient, not a separate positive claim for every individual phase comparison when there are more than two phases. For m=4,s=3 it says M_(b=2)/M_(b=1)=K^(-Theta(1)): the phase bias is polynomial even though the two miss probabilities are both exp(-Theta(log² K)). All classes here are the *distinct physical classes*, not a raw count of witnesses. The [large-window transfer](https://github.com/eliottcassidy2000/math/blob/769d8d9105a3dd34dae3ef058f566180cabfe675/research/erdos_straus_composite_type_ii_miss_transfer_large_window_20261214.md) gives the same conclusion for actual primes in its range.

## Every part of the dividing line can be counted

On a prime-letter row D=sq with q>m, put Y=(sq+1)/m, and let Y_+ keep the prime powers of Y at primes with chi(l)=+1. Since Y is coprime to s, the raw signed witness sum is
```
sum_(d|Y²) chi(d) = tau(Y_+²).
```
Indeed each negative prime contributes the alternating sum 1. The phase of a divisor d is b=-md modulo s, so chi(-b/m)=chi(d). Two witnesses in the same phase that reduce to the same class modulo q collide exactly modulo D. By the two injective divisor halves, at most two witnesses give a class. Thus the signed number of distinct classes is exactly the above sum minus one chi(d) per collision.

By the [complete raw collision classification](https://github.com/eliottcassidy2000/math/blob/4f1b7a0b1f10f56a889b238fda0afef2a331f3d4/research/erdos_straus_all_raw_divisor_collisions_vieta_classification_20261214.md), the nonshortcut pairs across Y<=X are O_m(X^(1/3) log X), so even without applying the prime filter their sum weighted by 1/(q-1) converges. All shortcut pairs have the form (d,mYd) with d|Y/m, when m|Y. Their common character is chi(d) because mY≡1 modulo s. Therefore their signed sum at a row is either zero (if any negative prime has odd valuation in Y/m), or tau((Y/m)_+)<=tau(Y_+). In particular one cannot bound the signed collision correction by its unsigned size and expect to see the lower-order phase bias; the exact alternating cancellation is needed.

## Dyadic bounds

For fixed m,s, over Z<q<=2Z in the progression sq≡−1 modulo m,
```
sum_q tau(Y_+²) ≍ Z,              sum_q tau(Y_+) ≪ Z / sqrt(log Z).
```
For the second bound, split divisors at sqrt(Y_+) and count q with a small positive-prime divisor d of Y. Brun–Titchmarsh applies in the reduced progression sq≡−1 modulo md. The reciprocal-totient sum for d supported on positive primes up to sqrt(O(Z)) is O(sqrt(log Z)), by the half-density Euler product. For the first upper bound use tau(Y_+²)<=tau_3(Y_+), sort the three factors, and apply the same estimate to the product of the two smallest, at most O(Z^(2/3)). Counting their individual reciprocal-totient sums gives O(log Z) and cancels the denominator in Brun–Titchmarsh.

For the lower bound use
```
tau(Y_+²) >= sum_(d<=Z^(1/3), d|Y_+, squarefree) 2^omega(d).
```
Discard primes dividing ms if needed. By Bombieri–Vinogradov, counting q in the reduced progression for each d gives a main term ≍(Z/log Z) sum_d 2^omega(d)/phi(d), with weighted error o(Z). For clarity, Cauchy–Schwarz combines the unweighted absolute error sum O_A(Z/log^A Z) with sum of 4^omega(d) times the absolute errors, bounded using Brun–Titchmarsh by O(Z log^O(1) Z). The main sum is ≫log Z: the product of 1+2/(l-1) over positive primes l<=Z^eta has order log Z. Under its product weights E(log d)=O(eta log Z), so a fixed sufficiently small eta leaves at least half its weight below Z^(1/3). These are the same divisor/progression estimates as for the unsigned bank, but with the half-density Euler product in both stages.

Thus each large dyadic interval contributes a positive quantity bounded above and below by constants to the harmonic signed hit sum, while the shortcut correction is smaller by a factor O(1/sqrt(log Z)) and the nonshortcut correction is summable. To pass to negative logs, the quadratic error in -log(1-C_b/(q-1)) is summable because C_b<=tau(Y²)=O_epsilon(q^epsilon). Summing dyadic bands gives the claimed positive Theta(log K). For s=3 the character is chi(-b/m), so the favorable numerator-four phase really is b=2, not just in the finite replay.
