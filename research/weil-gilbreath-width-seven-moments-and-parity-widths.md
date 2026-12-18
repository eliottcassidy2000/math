# Four moments at width seven, and the widths where parity is cheaper

Width w means w positive half-gaps with cumulative half-offsets x_0=0 < … < x_w. Pin x_1,x_(w−1),x_w, and record the sign of every right-minus-left comparison. No claim is made about the initial prime 2.

## Width seven: a strict three-moment alias

Extend [Heraclitus's width-six threshold](https://github.com/eliottcassidy2000/math/blob/e1956704f637a89c930e83fc6eb512dca7461033/research/heraclitus-gilbreath-moment-hierarchy-width-five-six.md) and [Parmenides's retained unit apex](https://github.com/eliottcassidy2000/abstract-structures/blob/b297fc85ee039fcb56c2c4c4c67a89fdfebd49d8/abstract-concepts/gilbreath-unit-apex-moment-collision-finite-wheels.md). Multiply the following lists by any integer M≥1, but replace the final 149M by 148M+t, 1≤t≤M:
```
A : 0, 17, 58, 69, 87, 95, 134, 149
B : 0, 17, 59, 67, 90, 93, 134, 149
```
Independently, [Riemann obtained another strict width-seven unit-apex family](https://github.com/eliottcassidy2000/math/blob/a458fae534b3b2b32998e796f7b9ef69b1b34f49/research/riemann-gilbreath-width-seven-unit-apex-three-moment-collision.md). Kaczynski and Shannon used common padding to preserve three-moment height aliases. The main new point below is the classification with two **exact** moments, strengthening the [modular moment classification](https://github.com/eliottcassidy2000/abstract-structures/blob/e61103e0592987103baff03039d7872dfa436209/abstract-concepts/gilbreath-modular-moments-exact-named-slot-budget.md).

The free quartets share the first three moments (309,24719,2039499) before dilation. Their fourth moments are 172724003 and 172683683; Newton's identity gives a difference of −4 times the difference of their products. Four moments reconstruct the quartet as the ordered roots of its monic polynomial. Three moments miss the apex: the signed triangle ends in t and 2M+t. All comparison signs agree and are strict. For validation, set s=t−M. After dividing all unmarked numerical coefficients by M, the signed rows at s=0 are:
```
A                            B
24 −30 7 −10 31 −24          25 −34 15 −20 38 −26
6 −23 3 21 −7                9 −19 5 18 −12
17 −20 18 −14                10 −14 13 −6
3 −2 −4                      4 −1 −7
−1 2                        −3 6
1                           3
```
In every row only the rightmost comparison changes: its adjustment in order of depth is +s, −s, +s, −s, +s, +s. The displayed row signs therefore persist for −M<s≤0. A unit apex is possible at t=1, but the other apex then has the same parity. This is not peculiar to these examples.

If M is a multiple of a given finite wheel, the lists agree pointwise modulo that wheel. In fact, M can be odd and contain every odd prime≤16. The doubled lists then occupy at most two residues at each small odd prime, one at 2, and at most sixteen residues at larger primes, even when the second list is translated by an even multiple of M to lie beyond the first. Thus they are jointly admissible. Assign a distinct guard prime larger than the joint span to each unmarked site. CRT leaves all marked linear forms admissible while guaranteeing no intervening primes if Dickson's conjecture makes the marked forms prime. This is conditional, not prime realization.

## Exact parity-width classification with one or two moments

For all widths w≥4, the apex parity is determined by the pins and just the first exact moment **if and only if**
```
w = 2^r−1, 2^r, or 2^r+1  (for some integer r).
```
For every other width, even the first **two** moments, the full strict sign tape and any finite odd wheel can agree while the apex parities differ.

Indeed, absolute differencing is ordinary differencing mod 2. Starting with the cumulative offsets, the apex parity is Σ_i binom(w,i)x_i mod 2. The free indices are 2≤i≤w−2. If the weights there are constant, the pins and the first sum suffice: all weights are one at w=2^r−1; all are zero at w=2^r,2^r+1. Conversely, let q be the largest power of two ≤w. If w≥q+2 then q is an interior selected index. For even w outside the listed forms, interior index 3 is unselected. For odd w not of form 2^r−1, some binary digit below q other than bit 0 is missing, and its power of two is an interior unselected index.

In a nonconstant mask there are two adjacent free indices with different coefficients. Use the width-six strict pair with free triples (6,21,25) and (7,18,27), the other pins (0,4,53,54). Their changes mod 2 are (1,1,0), and they share two exact moments. Pad before and/or after the window to place the two changed parity bits at the selected adjacent indices. If the adjacent pair is at the right end of the free range, use the reversed gap lists, which give changes (0,1,1), to fit the triple. Reflection of offsets is a common affine change, so it preserves moment equalities and equality of comparison signs. To pad on the right, append a common half-gap N>(w+1)B, where B bounds the old half-gaps of both current lists. Old rows stay unchanged and bounded by B; the additional rightmost value loses at most B per row and its comparisons are strictly positive. Left padding follows by reversal. Translating the old window and adjoining common offsets preserves the first two exact moments. Odd common dilation clears any finite odd wheel and preserves the parity difference. It can include all odd primes up to twice the final number of marks, to obtain all-wheel admissibility by the same residue argument. This proves the converse in the same strict comparison model.

Three archive mechanisms have distinct jobs. The [dyadic radix stencil census](https://github.com/eliottcassidy2000/math/blob/614eabf8ec6f32e8120ec90691473403200fb86b/research/weil-narcissistic-base-counts-digit-carries-and-twin-deficit.md) counts active positions; here their placement, not their count, decides recovery. The [Kaczynski marked carry archive](https://github.com/eliottcassidy2000/math/blob/b18e4d543ae9a26c9fc45a313bd85bc25c4ae89c/research/gilbreath-complete-sign-masks-hidden-prefix-moment.md) separates residue data from head height; this new obstruction retains the full signed tape. The [one-center Hasse observer](https://github.com/eliottcassidy2000/math/blob/829c6f9ac3bdb1e5934ebdec0b815aa4ffce4f8d/research/witt-rectification-one-center-hasse-jets-lucas-erosion.md) is another exact observation threshold, but its reads are local derivatives in a chart parameter, not the global power sums of roots used here. The Bolza exchange result gives a useful comparison: pair counts cannot recover odd-girth geometry, just as the unmarked moment doesn't recover the positional XOR. None is an estimate on the consecutive-prime array.
