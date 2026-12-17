# The asymptotic price of every fixed periodic parity tape on a prime wheel

Let rho(Y)=prod_{p<=Y}(1-1/p), the density of survivors in the Y-primorial wheel. For any fixed periodic tape of mod-4 classes 1 and 3, a greedy scan accepts asymptotically one half of the wheel survivors as Y goes to infinity. Thus the steady-state span per accepted gap is asymptotic to 2/rho(Y), and the span per alternating pair is
```
4/rho(Y) ~ 4 exp(gamma) log Y.
```
This identifies the asymptotic growth and leading constant behind the [prime-19 sharp slope](https://github.com/eliottcassidy2000/math/blob/1a4aa441968630e195d5992729a6fff09c4a849b/research/gilbreath-alternating-gap-bits-synchronizing-wheel-through-19.md) and [prime-23 calculation](https://github.com/eliottcassidy2000/math/blob/a7cd04c6ea0e5e9df79cbb755cae60e1b5a72306/research/hardy-gilbreath-alternating-half-gap-wheel-through-23-streaming.md). It is a statement about the wheel slopes (first take long runs for fixed Y, then let Y grow). No bound on the finite intercept uniform in Y, and no asymptotic for actual prime runs, follows.

## The marked local wheel law

Write x=2u+1. At each odd p<=Y, survival excludes one class of u; put delta=2rho(Y). Mark each surviving u by u mod 2. Choose a uniform surviving origin u in a period that records both survival and parity. In coordinates h*delta around this origin, the other survivors converge locally to a rate-one Poisson process with independent fair marks, also independent of the parity of the origin. Here is a direct factorial-moment proof of the marked, survivor-conditioned version, using the general correlation approach of [Granville–Kurlberg](https://arxiv.org/abs/math/0412135).

For fixed distinct offsets 0=h_0,h_1,...,h_r, conditioned on survival at the origin and either specified parity there, the CRT gives survival probability delta^r times
```
prod_{3<=p<=Y} (1 - nu_p/p)/(1-1/p)^(r+1),
nu_p = number of distinct h_j mod p.
```
To take a joint factorial moment on fixed bounded rescaled intervals and specified marks, sum over offsets of the required parity, with distinct offsets and the origin excluded. All |h_j| are O(H), where H=1/delta tends to infinity by [Mertens' product formula](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.687.pdf). Split the product at z=c log H with c a sufficiently small absolute constant. The product of the odd primes up to z is O(H^(1/2)) by Chebyshev's bound.

For distinct offsets the product above z is 1+o(1) uniformly. At noncolliding primes the log factor is O_r(1/p²). A colliding prime divides a nonzero difference O(H). Each difference has at most O(log H/log z) prime divisors larger than z, so their total log error is O_r(log H/(z log z))=o(1). There is no division by a vanishing local factor above z for sufficiently large H.

For the small-prime part, take the offsets independent uniform modulo the small odd primorial. Its average is exactly one: for every fixed surviving origin class at p, each independent offset avoids the forbidden class with probability 1-1/p, and CRT multiplies the averages. The actual parity-restricted interval sampling has total variation O_r(H^(-1/2)) from these uniform classes, since the modulus is odd. The product is nonnegative and bounded by O_r((log z)^(r+1)), so this discrepancy is o(1) after weighting. Removing repeated offsets or offset zero contributes O_r(H^(-1)(log z)^(r+1)). Thus each factorial moment tends to that of independent Poisson counts in disjoint marked intervals, each mark carrying half the intensity. These moments determine the Poisson laws. Ordered marks of the last K survivors before the origin therefore converge to independent fair bits for every fixed K: first take a fixed sufficiently wide rescaled window, use disjoint interval counts to recover order by a finer grid, then let the window width increase. All limits hold separately for either origin parity, which occurs equally often in the doubled period.

## From finite marked windows to an infinite scan

The [periodic matcher reset theorem](https://github.com/eliottcassidy2000/math/blob/540b824f76fd313cf12a3cb968ec576563327db6/research/gilbreath-every-periodic-parity-tape-has-a-wheel-reset.md) supplies a finite synchronizing block R for any primitive tape and a unique steady scan on all sufficiently deep wheels. If R occurs in the last K survivor marks, the next requested bit is completely determined by these K marks, regardless of the incoming phase. In independent fair bits the probability that R does not occur is at most (1-2^(-|R|))^floor(K/|R|), by independent disjoint trials. For fixed K the marked wheel law gives the same asymptotic bound. The center mark is fair independent of that limiting previous window, so the probability that it matches the requested bit is 1/2 up to the exceptional reset probability. Let K tend to infinity after Y. This proves the accepted fraction tends to 1/2. Multiplying by rho(Y) and inverting gives span per accepted gap; two such gaps make one alternating pair.

The distinction between the marked and unmarked laws matters: exponential unmarked spacings alone do not imply that the next requested parity succeeds half the time. Likewise the finite reset turns local marked convergence into a steady-state rate, but does not reconstruct the integer carry or prove actual-prime cancellation.
