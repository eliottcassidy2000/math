# Joint starting-phase moments for alternating Gilbreath wheel bands

For the [alternating two-lane branch](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md), extend the [projected gap density](https://github.com/eliottcassidy2000/math/blob/33f1e956195884a7000cc35ef7617d2f3465bb7f/research/gilbreath-alternating-band-exact-wheel-density-and-start-phases.md) to several starts that must share one first half-gap g.

Let W(g) count allowable starting-point residues over the odd primorial P through 2m. Its local factor W_p(g) counts uncovered residues in the two length-m lanes. For p≤m, the only nonzero weight is p−2, at the gap with zero step. For m<p≤2m, write j=p−m. The positive weight multiset is: two copies of each 1 through j−1, one copy of j, and one copy of p−2. To see this, in the unit-step chart start the two circular intervals at 0 and h; the uncovered length is max(0,h−m)+max(0,p−h−m). The missing h=(p+1)/2 already covers the wheel and contributes zero. Add the singular zero-step gap, contributing p−2. All other weights vanish.

Thus the number of ordered r-tuples of starts sharing one gap is
```
sum_{g mod P} W(g)^r =
product_{3≤p≤m} (p−2)^r
× product_{m<p≤2m, p odd} [(p−2)^r+j^r+2 sum_{d=1}^{j−1}d^r].
```
This is CRT without making the r choices of gap independent. The middle-prime factors are j²+p−2 for r=1 and (2j³+j)/3+(p−2)² for r=2. For eight candidate entries the wheel has 12 admissible gaps, 56 joints and 440 ordered pairs sharing their gap. Two independent uniform joints agree on the gap with probability 55/392, rather than 1/12 for independent uniform admissible gaps. Direct checks of first moments and projection cardinality: 1,883 pairs (m,p), m≤100, p≤min(97,2m). These are wheel-phase statistics, not counts of actual consecutive-prime occurrences.
