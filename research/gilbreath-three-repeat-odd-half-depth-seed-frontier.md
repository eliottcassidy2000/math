# Three repeats give a different seed frontier at half-depths 27 and 127

Extend the [dyadic-repeat half-gap versus endpoint frontier](https://github.com/eliottcassidy2000/math/blob/3fa1704fbf98fd33f32cae92fec5e8318761c6ed/research/gilbreath-odd-half-depth-seed-and-prime-endpoint-pareto.md) to three repeats (modulo 16). This concerns the same repeated **linear** time-block family and assumes the late-slab correction is supplied. It does not optimize the number of actual time observations or bound the prime wall.

If (G=H^3(1+E)^h) is the divided half-gap seed mask over F2, the prime-label mask is ((1+E)G), because half-gap parity is the difference of successive prime endings modulo four. The exact undominated pairs (gap count, prime label count) are
```
h=27:   (4,4), (64,2)
h=127:  (2,4), (128,2).
```
In particular, at 27 the cheapest four-gap mask is supported on 0,1,32,33, whereas the two-prime read spans 64 consecutive half-gaps. At 127 the cheapest two-gap mask has the two addresses 0 and 256, but the two-prime read spans only 128 consecutive gaps.

## Binomial lemma for nondyadic repeats

For any positive repeat order r having an odd factor greater than one, a two-coordinate half-gap mask (or two-coordinate prime-label mask) is possible only at a separation (2^a). Its necessary and sufficient condition, writing (b=h) (or (b=h+1)) for the corresponding exponent, is (2^a=b+rk) for an integer (k≥0). For the construction take (H=(1+E)^k); with the usual degree restriction on (S=(E−1)^h+2H), require (k≤h). This degree condition is also necessary at the specified separation, since the degree difference of the two-coordinate mask is (b+r\operatorname{span}(H)).

To prove the separation restriction, strip off a monomial from a nonzero binomial, and write it as ((1+E^d)=(1+E^u)^{2^{v_2(d)}}) with u odd. For u>1, (1+E^u) is squarefree and has a factor other than (1+E). Its multiplicity in (H^r(1+E)^b) must be divisible by r, but the displayed multiplicity is a power of two. This is impossible. The remaining root at one yields the stated congruence and lower bound.

## The two cases

For (h=27) no power of two is divisible by three, so a nonzero two-gap mask is impossible. It has even weight because it vanishes at one. Taking (H=(1+E)^2) gives (G=(1+E)^{33}) and prime mask ((1+E)^{34}), both of weight four. Any gap mask with span below 33 would, after stripping an overall shift, be the cube of (A=H(1+E)^9) with degree at most ten. Up to shift the only possible H then are 1 and (1+E); their cubes produce exponents 27 and 30, neither of weight four. This proves the minimum span 33 for the four-gap point. For two prime labels, the least power of two congruent to 28 mod 3 and at least 28 is 64. The mask (H=(1+E)^{12}) attains it; the gap read is a full interval.

For (h=127), the first power of two at least 127 and congruent to 127 mod 3 is 256. Take (H=(1+E)^{43}); the two-gap binomial gives four prime labels. For the prime-label target (h+1=128) is already a power of two and (H=1) works; the gap mask is the full length-128 interval. Other masks have even prime-label weight, so any option with more than two prime labels is dominated by the minimum-gap point. This also proves completeness of the two frontiers.

All constructions use degree at most h. They give exact seed reads after late-slab subtraction, not a constraint on the late comparisons of consecutive primes.
