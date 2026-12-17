# The palette density has an explicit second exponential term

[Euler's exact CRT product](https://github.com/eliottcassidy2000/abstract-structures/blob/790ac1c22d20e17d61a8fdae40d001bba6197bd2/abstract-concepts/gilbreath-two-gap-palette-cutoff-density.md) gives the leading exponent of the natural density δ_n of odd multiples of three b whose {1,b} palette admits an n-gap prime tuple. The primes above the forced primorial have a visible second-order effect:
```
log δ_n = −n/2 − ((log 2)/2) n/log n + O(n/log² n).
```
More precisely for some absolute c>0,
```
log δ_n = −n/2 + n∫_(1/2)^1 log(2−1/x)/(log n+log x) dx
           + O(n exp(−c sqrt(log n))).
```
In particular this yields an asymptotic expansion to every fixed order in 1/log n. None of this counts actual consecutive-prime occurrences.

## Isolate the logarithmic singularity rather than ignoring it

Write f(x)=log(2−1/x). The forced primes p≤floor((n+2)/2) give −θ(floor((n+2)/2)), including the factor 1/2 for oddness. For the remaining primes through n+1 the factor is (2p−n−1)/p. Replacing its logarithm by f(p/n) costs O(log n) in total: at each such p the difference is O(1/(2p−n−1)), and the sum over integers is harmonic. Moving the upper cutoff from n+1 to n is negligible; the at most two primes between n/2 and the forced cutoff give O(log n). The singular endpoint f(1/2) is never included.

Use the [classical quantitative prime number theorem](https://arxiv.org/abs/2204.02516) in its form π(y)=Li(y)+O(y exp(−c₀ sqrt(log y))) and θ(y)=y with the same type of error; for a direct classical derivation see [the quantitative PNT corollary](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/). Subtract from the prime sum the initial interval of length nε, where ε=exp(−c₁ sqrt(log n)) and c₁ is sufficiently small. Trivially this deletion costs O(nε log n), since for a prime p just above n/2 the integer numerator 2p−n is at least one. The corresponding integral is also negligible, of order O(nε(1+|log ε|)/log n). On [1/2+ε,1], f is increasing and its total variation and boundary values are O(1+|log ε|). Partial summation against π−Li therefore costs O(n exp(−c₂ sqrt(log n))) for some c₂>0. Restore the short interval and apply the θ error to the forced contribution. This proves the integral formula.

Uniformly on x∈[1/2,1], expand 1/(log n+log x) as a geometric series; f is integrable. Thus for any fixed K≥1,
```
log δ_n = −n/2
       + n Σ_(j=0)^(K−1) [ (−1)^j/(log n)^(j+1) ] ∫_(1/2)^1 f(x)(log x)^j dx
       + O_K(n/(log n)^(K+1)).
```
For the first coefficient, ∫ log(2x−1) dx=−1/2 on this interval, while ∫ log x dx=−1/2+(log 2)/2, giving −(log 2)/2. The second exponential loss therefore comes entirely from primes in the upper, partially unrestricted half of the wheel, rather than from rounding the forced primorial.

The [global tuple cutoff and actual witnesses](https://github.com/eliottcassidy2000/math/blob/aaa8212290acd2a67c20e109059faae0dfab8c39/research/gilbreath-two-gap-palette-exact-global-admissibility-and-actual-witnesses.md) supply the finite product interpretation. The [paired inverse Mellin wedges](https://github.com/eliottcassidy2000/math/blob/554af7ca88a343aa1b0a099438553c9d9e0afefb/research/hardy-littlewood-inverse-paired-endpoint-frequency-gain.md) are another case where an endpoint must be isolated before replacing prime sums by a smooth calculation. The [first-42 arithmetic atlas](https://github.com/eliottcassidy2000/numerology/blob/93459e994f53118c239bdb30b0af70b6f9e309f7/first-42/README.md) distinguishes sharp smallest candidates from densities: the latter need not identify the least b in an admissible CRT class.
