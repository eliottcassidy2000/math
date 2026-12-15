# The exact double-exponential lower tail of the three-flip fraction

Combine the [sharp deterministic liminf](https://github.com/eliottcassidy2000/math/blob/374efe60e27116e6006dc44d7b359310f2e37ab9/research/gilbreath-wheel-extremal-constant-and-average-three-flip-density.md) with the [independent-valuation limit law](https://github.com/eliottcassidy2000/math/blob/0745943182427e2cd807a3f929951a99707246f1/research/gilbreath-three-flip-density-discrete-limit-law.md). Let Z be that limiting random fraction and C≈1.06067769 the deterministic liminf constant. Then
```
lim_{t↓0} t² log log (1 / Pr(Z≤t)) = C².
```
So the left tail is doubly exponential, with explicit inner constant C²≈1.12503716. Moreover a conditioned hard wheel is asymptotically extremal *for its own active modulus*, rather than merely an unusually large wheel.

## Use the active modulus, not the original wheel size

With the independent geometric valuations V_p, retain
```
N = 3^V_3 · ∏_{p≥5 inert, V_p≥2} p^V_p.
```
It is finite almost surely because Σp^−2 converges. All discarded factors contribute 1 to Z, so exactly Z=U(N), with U the ordered-triple fraction. At small N one may define U by the local count, since no small N affects the tail. For 0<δ<1/2, E N^δ is finite: the factor at 3 is geometric and the inert factor minus one is O_δ(p^−2(1−δ)), summable. Conversely, for any fixed prescribed exponents on a set of these primes, the probability of meeting them all is exactly the reciprocal of their product M. On that event U(N)≤U(M), since the local fractions do not increase with exponent.

The prior deterministic result applies to U as well as R because their difference is O(1/N). Hence for any η>0 and all sufficiently small t, Z≤t forces
```
N ≥ exp exp((C−η)²/t²).
```
Markov on N^δ gives the lower bound on the double logarithm of 1/Pr(Z≤t). For the opposite bound set y=exp((C+η)²/t²) and use the explicit extremizer M=3^a∏_{5≤p≤y,inert}p^a with a=ceil(log y). It satisfies U(M)∼C/sqrt(log y)<t, and log log M=log y+o(log y). The event of probability 1/M constructed above proves the other direction on taking η→0.

This proof also shows that, under Z≤t, t² log log N converges in probability to C². The lower bound is deterministic. For the upper bound, `Pr(N≥exp exp((C+2η)²/t²))` is at most a constant times `exp(−δ exp((C+2η)²/t²))`, negligible against the constructed lower bound on `Pr(Z≤t)`. It follows by sandwiching that Z sqrt(log log N)→C in this conditioning. The deterministic extremizer characterization now says that the valuation at 3 and every fixed inert valuation tend to infinity in conditional probability, and the sum of 1/p over unactivated inert p up to log N tends to zero.

## A moving rare band on actual integer moduli

Let R(D) be the actual at-most-three-flip fraction. Sample D uniformly among odd integers 11≤D≤X. For any fixed ε>0 the same tail limit holds along all t=t(X) tending to zero with
```
C²/t² ≤ (1−ε) log log X.
```
For the upper bound, the active modulus N(D) has uniformly bounded δ-moment, without assuming independence at finite X. Expand each local power as 1 plus positive increments times divisibility indicators (start at exponent two for inert primes and exponent one for 3). Averaging each product of indicators costs O(1/d) for its odd modulus d. This gives the same convergent majorant as in the independent product. On R(D)≤t the deterministic liminf for R forces D doubly exponentially large in 1/t²; hence U(D)=R(D)+O(1/D)≤t+o(t), uniformly over that band. Now U(D)=U(N(D)) and the argument with N applies.

For the lower bound choose η small enough that (C+η)²(1−ε)<C². Then the same explicit extremizer has M=exp(exp((C+η)²/t²+o(t^−2)))=X^o(1). Its odd multiples occur with fraction (1+o(1))/M, and for each of them R(D)≤U(D)≤U(M)≤t. Letting η decrease proves the claimed limit. This is an order-dependent statement, not a claim that the limiting law approximates the very last extremal wheel at X.

Archive moves: the [Pollock slice envelope](https://github.com/eliottcassidy2000/math/commit/945edceb0242d9b363fe5ba27d2b7a56fea62cf6) maximizes only after fixing the shared height parameter (here N); the [conditioned arithmetic void](https://github.com/eliottcassidy2000/math/commit/bfd339273ef465a3dd091c9ceab601c17bc46a86) motivates reading the environment under a rare event; the [reference-flag tournament dictionary](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) distinguishes structural marks from information removable without changing the observable. These rarity laws concern modular sign edits, not prime occurrences or the Gilbreath wall.
