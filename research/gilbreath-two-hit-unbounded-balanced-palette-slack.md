# Balanced six-prime palettes can require arbitrarily much geometric slack

The [sharp six-prime example](https://github.com/eliottcassidy2000/math/blob/dd295fedad1c0522634e613df8ff7099458eca16/research/gilbreath-two-hit-balanced-palette-geometric-slack.md) is not an isolated small defect. For any finite fixed odd-prime wheel W containing 3, and every slack threshold B, there is a six-prime palette passing the equal-sum test at its largest length M but for which the least usable odd-slot span is exactly M+d, with d>B. Both spans obey the half-span size constraint on every prime length. This is a theorem about guard labels and modular geometric admissibility, not an occurrence of actual consecutive primes.

## Scale the defect, then populate it with primes

Take an arithmetic progression of at least 24 positive primes with common difference d, and let M be its final term. Require d>B and divisibility of d by 6 and all primes in W. These requirements follow from [Green and Tao’s theorem](https://annals.math.princeton.edu/2008/167-2/p03) by asking for a sufficiently long prime progression. For each specified prime q, length at least 2q forces q|d: otherwise two different terms would be multiples of q, and at most one of them could itself be prime. Include an additional prime larger than B in the specified list.

Select the six primes of the form M−ad for a in {0,1,2,4,6,11}. The only equal-sum alternating split up to interchange has {0,1,11} on the side with 0 and {2,4,6} opposite: the two remaining entries on the first side must sum to 12, so they are 1 and 11. In a cycle, the edge of deficit 11 has two distinct neighbors from the other side, whose deficits sum to at most 10. In the [normalized endpoint chart](https://github.com/eliottcassidy2000/math/blob/dd295fedad1c0522634e613df8ff7099458eca16/research/gilbreath-two-hit-balanced-palette-geometric-slack.md), now in units of d on the chosen palette, this costs at least d in span. This rescaling is exact: relative to an endpoint of the largest edge, all partial sums along its own shore are multiples of d, since successive changes are differences of two palette lengths.

The cyclic vertex word
```
0, M, 2d, M+d, 5d, M−6d
```
realizes exactly the six labels, with span M+d. The progression length gives M>23d, so the smallest label M−11d exceeds half the resulting span. At every odd wheel prime the six vertices occupy at most two classes, one for each shore, because d is divisible by that wheel prime; hence every wheel admits the word. The selected guard primes do not lie in the wheel, since a positive prime progression of more than one term whose common difference is divisible by q cannot have a term divisible by q.

This uses the [overlap/position distinction in the gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) literally: equal alternating charge persists under scaling, but the cost of fitting the two endpoints grows linearly with that scale. In particular no universal additive allowance can turn the balanced-palette test into an embedding theorem, even at fixed cycle length six and with any fixed small wheel.
