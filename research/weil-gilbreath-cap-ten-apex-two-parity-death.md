# Apex two at cap ten: an exact split at parity death

**Proved for actual consecutive-prime windows under ordinary gap cap ten, starting above 17.** The complete decision rule for height 2 is not a uniform width cutoff for all cap-ten warm windows. Use [Riemann's first and second row caps and localized height-three rule](https://github.com/eliottcassidy2000/math/blob/f4cc266b7ad736bcb7c7203b8e8c2035bca4d237/research/riemann-gilbreath-real-prime-caps-eight-ten.md), [Littlewood's cap-three carry formula](https://github.com/eliottcassidy2000/math/blob/5cff71836d26a66dc656e65fb93bf61388ea1f9a/research/littlewood-gilbreath-cap-three-pascal-carry-and-prime-gate.md), and the [cap-six hot-island count](https://github.com/eliottcassidy2000/math/blob/5c996c029837b289e975eec67ffa45e2b7c58a8a/research/weil-gilbreath-cap-six-exact-hot-cell-islands.md). Unlike its cap-six predecessor, a width-four limit no longer holds.

Let a be a word of n≥3 half-gaps in {1,2,3,4,5}, b=D²a, and let s be the first depth (measured from b) at which the entire remaining parity row is zero, if there is one. The first row Da lies in {0,1,2,4}, and b≤3 by the cited mod-3 argument.

## Immediate parity death (s=0)

Modulo two, D²=1+shift², hence the parity of a is two-periodic. If it alternates, all first differences are odd, thus 1 (difference 3 is forbidden). If it is constantly even, all gaps alternate 2,4 (neither repeats by mod 3), and the first difference is constantly 2. In both cases b=0. The only hot case is constantly odd, a∈{1,3,5}. Set u=(a−1)/2; then b=2D²u with D²u binary, so the normalized apex is exactly the Pascal bit of u. Thus the integer apex is 2 iff the XOR of the positions carrying ordinary gap 6 over the binary submasks of n−1 is 1. The normalized support carries integer information lost by the original parity (which is constant).

On the wheels with primes through 11, 13, 17 respectively, the exact maximum length of an all-odd half-gap path is 29,29,28, and that height-two Pascal bit can be attained at the maximum in all three. Thus the s=0 branch cannot give width >28 for actual starts above 17. Check: on units mod M consider positive shifts 1,3,5 in the p/2 coordinate. Longest path by acyclic DFS gives the three lengths (there is no cycle, also because each wheel contains a barrier of width >5). At any candidate length n, propagate the two possible parity bits at every live residue for each step j; flip the bit iff the step is 3 and j is a submask of n−1. Both the length and terminal odd parity tests are exact on the wheel, not a claim that the maximum is realized by primes.

## Delayed parity death (s≥1)

If the apex is even, a first zero parity row exists. Just before it the entire parity row is 1, since its binary differences vanish and it was not already zero. For each position j in that row, let k_j=1 exactly if the actual integer bit there is a 3 instead of a 1. Then the final height is 2 times the XOR of k_j over submasks j of n−2−s. Such a k_j is exactly Riemann's height-three gate on the corresponding original window of **s+2** half-gaps: its first differences must all be 1 or 4 and the submask XOR of the 4 marks must be odd. Each such marked source has width at most 32 by the joint wheel through 17. In particular s≥31 precludes height 2. The remaining open mechanism for longer cap-ten windows is a low-s parity death with the marked sources surviving in odd number. If parity never dies, an odd apex cannot be height 2.

## Exact actual-prime check

Through 10,000,000 with first prime above 17, the complete scan at n≥3 found 111,595 windows at cap ten:
```
apex           0       1       2      3
count      46952   40576   15073   8994
```
The longest observed height-two word has width 14 and starts at 4201 (ends 4289), with half-gaps (5,3,1,5,1,5,1,5,3,1,5,1,5,3). This is the immediate-death branch. The maximum observed s for a height-two window is 6, at the nine half-gaps (5,4,5,4,5,1,2,3,1), from 39181 to 39241. Height three attained width 11, as in the smaller previous scan. No finite observed maximum is assumed universal.

The source mark in the delayed branch plays the same role as a localized [unequal-gap dyadic seam](https://github.com/eliottcassidy2000/math/blob/9f7fec037a14581ae5badf364b91c1fab82ee965/research/weil-gilbreath-dyadic-pair-repair-and-bounded-lift.md); the [width-three wheel gate](https://github.com/eliottcassidy2000/math/blob/215bf54e0e61f754c4a98819568cc8d9ee833de4/research/cauchy-gilbreath-cap-eight-hot-words-and-width-three-wheel.md) explains why the cap-eight exceptions have a different form; and the [true overlap test](https://github.com/eliottcassidy2000/math/blob/84bf91a349c27249b3794709b8230759e1644ade/research/weil-gilbreath-overlapping-prime-shapes-cyclic-clump-law.md) distinguishes arithmetic wheel witnesses from consecutive-prime windows.
