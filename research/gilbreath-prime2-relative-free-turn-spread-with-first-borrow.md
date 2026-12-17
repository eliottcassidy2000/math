# The first free turn sets a relative 84-million-age clock

The [live-borrow bound](https://github.com/eliottcassidy2000/math/blob/5db185b5475acf303e13d673e0d98ad94822db51/research/gilbreath-prime2-deficit-shells-no-wrap-borrow-six-rank.md) prices a chronological segment by its degree span and its first borrow. The [revised three-view tariff](https://github.com/eliottcassidy2000/math/blob/6f2ccd0b00d684b9f41117a57ace82bb44f87108/research/gilbreath-prime2-one-ordinary-atom-per-even-toll.md) permits a relative test measured from the first surviving free turn, rather than from the high cut alone.

Under the same actual prime anchor and finite half-gap cap, after the standard cut at 33,554,431, let m0 and m1 be the first and last free turn ages whose residual ordinary degrees E=m−1−33,554,432 are nonnegative. Put Q=16384, d0=floor(E0/Q), D=floor(E1/Q), and let β0 be 1 if the first origin c0 has low remainder greater than E0 mod Q, and 0 otherwise. Then
```
D−d0 ≥ 5159−β0,
m1−m0 ≥ (5158−β0)·16384+1.
```
Thus the first and last free turns are at least **84,492,289** ages apart; if the first does not borrow, at least **84,508,673**. A delayed first legal turn therefore moves the deadline for the last one, not merely the count of turns in the original collar. The inequality counts elapsed age, not occupied blocks.

For completeness, write s=floor(c/Q) and W=floor((E−c)/Q) for any retained ordinary atom. Both clocks are nondecreasing along the physical route. For a live coefficient, Lucas gives the high vector represented formally by x^(j−s)(1+x)^s, with j≤D and j−s≥W≥W0. All live high vectors after the first free turn therefore have the same factor x^W0(1+x)^s0, even if its integer exponents are negative. After removing it the rest is a polynomial of degree at most D−d0+β0, since W0+s0=d0−β0. Restoring the common factor and then taking physical coefficient reads cannot increase this dimension. The result applies separately to all three views even after the common low filter. Their rank sum needs at least 15,480, hence 3(D−d0+1+β0)≥15,480. Finally the largest difference of the two *low* remainders in the unfavorable direction is Q−1. This proves the raw-age bound.

The same reasoning works at any valid high cut K: the rank demand is max(0, 3(P−K)−2952), so if it is positive the first-borrow test is D−d0+1+β0≥P−K−984. This compares two actual named turns and does not assume physical cropping preserves Laurent rank. It remains a necessary condition, not an exclusion on the primes.
