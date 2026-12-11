# A short-chart height bound from one default class and a random reserve

**PROVED using Radomskii's Lemma 3.1 (v3).** Fix k. For any admissible set of k marked offsets A⊂[0,X], uniformly as X→∞, there is a positive starting point

    n ≤ exp(O_k(H)),       H = X (log₂ X)² / ((log X)² log₃ X),

such that every unmarked n+h, h∈[0,X], is composite. The marks avoid all primes through C H (for a suitable fixed C) and avoid every additional prime used to certify a composite; the additional primes need not be below C H. This applies to eleven equispaced marks when 2310|d, as well as admissible nonprogression triples and quadruples. No claim of actual primality, no new finite-wheel bracket.

The contemporary two-anchor Rankin/large-shift argument reaches the same height order using a two-root upper-bound sieve. This is an alternative one-anchor argument, requiring only the ordinary PNT, Mertens, smooth-number upper bound, and the cited large-shift lemma. The extra information here is the explicit reserve load coefficient 1+log 2.

## 1. A thin complete wheel through Y = C H

Use [the short CRT shift and default construction](ramanujan_protected_prime_wheel_sublinear_rankin_cutoff_20261211.md), with L=log X, L₂=log L, L₃=log L₂, t=L/√L₂, w=L L₂, log z=L L₃/((1+δ)L₂) for any fixed small δ>0. Choose 1≤c≤∏_(p≤t)p=X^o(1), making every c+a a unit at p≤t. Write m=c+h, M=∏_(a∈ A)(c+a). Use the default h≡−c at each prime through Y outside the reserve (w,z], unless it hits a mark; at such a bad prime use an arbitrary allowed class. The chart is not shortened by omitting any prime: the reserve classes will also be fixed.

The z-smooth m and the m divisible by a bad prime in (z,Y] total o(X/L), as before. Every other survivor has m=bq with q>Y prime and b≤R=(X+c)/Y. The old argument that b=1 no longer works: R has logarithmic order L². The restriction that actually survives is:

* every prime factor of b lies above t;
* every such factor either divides M or is a reserve prime >w, since b≤R<z;
* b has at most one reserve prime factor, counting multiplicity, since R<w².

The first two conditions are by the default sieve. For the third, R≍L² L₃/L₂², whereas w²=L²L₂². The reciprocal mass of possible cofactors therefore satisfies

    ∑_(b possible) 1/b
      ≤ ∏_(p|M, p>t)(1−1/p)^−1 · (1 + ∑_(w<p≤R) 1/p)
      ≤ 1 + log 2 + o(1).

Indeed ∑_(p|M,p>t)1/p≤log M/(t log t)=o(1), while log R/log w→2 and the prime reciprocal estimate gives the second factor. Overcounting a prime that both divides M and is in the reserve only increases the bound. Since b≤R=X^o(1), PNT gives π((X+c)/b)≤(1+o(1))X/(bL) uniformly. Including both negligible pools, the total pre-reserve pool has size at most (1+log 2+o(1))X/L. This harmonic budget is on actual possible multiplier values, not on all integers b≤R.

The previous reserve calculation applies separately to every unmarked h (including either negligible pool): survival probability is at most (1+δ+o(1))L₂²/(L L₃). Consequently there is one chart through Y with at most

    ((1+δ)(1+log 2)+o(1)) H

leftover offsets. For each fixed C, δ can be taken arbitrarily small. In particular C>(1+log 2)/η, where η is the absolute constant in the cited lemma, suffices to get at most ηY leftovers by choosing δ small. No two-root sieve or averaging over the marked pattern is necessary.

## 2. Use height rather than a fresh small-prime matching

Set Q=∏_(p≤Y)p and choose a representative b₀ in [Q,2Q) of the selected complete chart. If there are no leftovers take n=b₀. Otherwise apply [Radomskii, Lemma 3.1](https://arxiv.org/html/2610.14127v3#S3.Thmlemma1) with x=Y and with the distinct leftover offsets as the shift set. They have magnitude at most X<e^(3Y) and there are at most ηY of them. The lemma gives 1≤u≤e^Y so every n+h=b₀+Qu+h for a leftover has a divisor prime between Y⁶ and exp(Y/(log Y)^5). Since Y⁶>X, those primes cannot divide any marked value: the difference would be a nonzero integer of magnitude at most X. Since b₀≥Q and log Q∼Y, the divisors are proper. Small-prime witnesses are proper as well. Finally log n≤(2+o(1))Y by the same primorial estimate. Thus one may take any fixed C>(1+log 2)/η with this construction.

## Boundaries and lineage

[The July coprime interval archive](https://github.com/eliottcassidy2000/math/commit/83db1bdac3f414d5e2ee2f1ddacc7ed523438c11) retains the progression coordinate after a quotient. The analogous coordinate here is the cofactor b: treating all b≤R alike unnecessarily costs log R. In [Radomskii §3.1](https://arxiv.org/html/2610.14127v3#S3.SS1), coincident roots are isolated by prime divisors of a difference product before the weight is constructed. Here the distinct role of M is to isolate failures of the default *marked* class, before the weight lemma is invoked. The former argument does not replace the latter. [The primary Rankin reduction](https://arxiv.org/pdf/1412.5029#page=9) supplies the smooth-number scale. A [separate finite bound](https://github.com/eliottcassidy2000/math/commit/9a647ad975c0873ce7e33345c029310d4ec6164a) is about maximum wheel prime at d=9240, not witness height. A next test would be a reserve whose lower edge falls below L without losing the uniform marked-exception product estimate.
