# Exact box dimension and dense Assouad windows for the full late-prime prefix class

2026-12-11. [Gauss's banded spectrum](gauss_late_prime_banded_assouad_spectrum_20261211.md) resolves a fixed geometric schedule. Here the set F is the **full** class after any given finite prime prefix: all infinite subsequent increasing prime addresses with each next prime at least B^τ, where B is the product of p−1 over the current prefix and τ>1. Both lower and upper box dimension of F are

    (τ+1)/(2τ).

Moreover for any integer J≥1 with τ≤2^(J−1)/(2^(J−1)−1) (the condition is empty at J=1), the full class has Assouad spectrum **one for every θ≥2^(−J)**. In particular it is one already for θ≥1/4 when 1<τ≤2, and for θ≥1/8 when 1<τ≤4/3. This uses a freely restarted finite band schedule and is not true of just one fixed schedule from the earlier theorem. The exact full spectrum below these windows is not claimed, nor is Erdős #50 resolved.

## Upper box bound: two stopping alternatives

Let the covering scale be r=exp(−T). A prefix of denominator B determines one center and all subsequent continuations lie in an interval of length O(B^(−τ)): the first next prime is at least B^τ, and later primes grow superlinearly. Uniformly, the number of finite prime prefixes with log B≤L is at most exp[(1+o(1))L] as L→∞. Indeed their squarefree product Q determines the prefix, and Q/B=prod(1−1/p)^(-1)≤O(log Q) by the Mertens product on primes at most Q. Thus Q≤B^(1+o(1)). It suffices to count integer Q.

Follow each address until either its denominator first has log B≥T/(2τ) while its newest log p≤T/2, or its next prime has log p>T/2 before this first threshold is reached. In the latter case all such far continuations from the parent lie within O(exp(−T/2)) of its center, and use at most O(exp(T/2)) r-intervals. The number of such parents is at most exp[T/(2τ)+o(T)], giving the desired exponent.

In the former case the new prefix has log B=L in [T/(2τ), T/(2τ)+T/2]. Divide this range into integer bins. The r-cost of all continuations from the prefixes in a bin is at most

    exp[L + max(0,T−τL) + o(T)].

For L≤T/τ the exponent T−(τ−1)L is maximized at the lower endpoint; for L≥T/τ the exponent L is maximized at the upper endpoint. Both equal T(τ+1)/(2τ). There are only O(T) bins. Constants and integer rounding do not change the exponent.

## Lower bound at every small scale

Fix α>τ+1 and a positive integer J. For each large T use J bands with logarithmic sizes y_i= (T/2) α^(i−J) for i=1,...,J; take one prime from [exp(y_i),2 exp(y_i)]. The fixed incoming prefix is negligible, and y_(i+1)≥τ sum_(j≤i)y_j with a strict uniform slack at scale T by α>τ+1. Complete each finite path with an arbitrarily remote admissible tail. Two branches first differing in band i are separated on the order of at least exp(−2y_i), since α>2 and the later tail is negligible. In the last band this is at least a constant times r, so the cover count is at least a constant times the product of prime counts, of logarithm sum y_i−O_J(log T). The prime number theorem on dyadic bands suffices. This holds at every large T. Sending J to infinity and α down to τ+1 proves the lower box bound.

## Densely active finite windows of the spectrum

For the Assouad spectrum fix q=1/θ and let successive logarithmic band sizes be L, (2+ε)L,...,(2+ε)^(J−1)L, for any ε>0. Start arbitrarily far from the original fixed prefix so the incoming log denominator is negligible. These bands are admissible with strict slack for large L: the smallest ratio of a band size to the sum of earlier sizes is at the final band, and at ε=0 it equals 2^(J−1)/(2^(J−1)−1). With ε>0 the ratio increases. Since the ratio between bands exceeds two, distinct branches again separate.

Put R comparable to exp(−L) and r=R^q; the entire finite-band set fits in one such ball around one of its continuations. Every complete active band contributes its entire logarithmic length to the local cover count. If the final visible band is partial, at most O(1+exp(2 y_i−qL)) of its child positions fit in an r-interval by the same spacing argument, so it contributes the portion of [y_i,2 y_i] lying below qL. The intervening gaps have total normalized length tending to zero as ε↓0. Thus if q≤2^J the cover exponent divided by (q−1)L tends to one. An interval cannot exceed ambient dimension one, proving the assertion.

In particular the spectrum of the full class tends to (τ+1)/(2τ) as θ↓0: the exact box dimensions imply that lower bound via the global cover ratio, and the elementary upper bound is upper box dimension divided by 1−θ. The full class has no need to inherit the exact locations of the dips of any one band schedule.
