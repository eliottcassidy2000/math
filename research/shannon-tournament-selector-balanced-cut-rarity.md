# The mod-four versus mod-eight tournament gap is exponentially selective

For a uniformly random labeled n-vertex tournament let a=floor(n/2), b=ceil(n/2), and let B_n be the number of unordered balanced cuts: binom(n,a), divided by 2 when a=b. Every arc has gain +1. Write E_4 for attaining the triangle-free ceiling ab modulo 4 and E_8 for attaining it modulo 8. The [balanced selector classification](https://github.com/eliottcassidy2000/abstract-structures/blob/652ce09c17dbec86475a9ce98fefc39402ab68b5/abstract-concepts/tournament-selector-balanced-sandwich-mod-four-eight.md) implies, as n grows,
```
 P(E_4) = (1+o(1)) B_n 2^(n−1−ab),
 P(E_8) = (1+o(1)) B_n (2^a+2^b−2) 2^(−ab),
 P(E_8 | E_4) = (1+o(1)) (2^a+2^b−2)/2^(n−1).
```
Thus the absolute event E_4 is itself rare, and conditional on attaining the mod-four ceiling the probability of retaining it at mod eight is of order 2^(−n/2). The ceiling typically has a unique witnessing cut, conditional on either event. “Typical” here is conditional; this does not estimate the usual maximum below the ceiling.

## First moment and overlap

A fixed a-by-b binary crossing matrix has 2^(a+b−1) XOR layouts modulo 4. Modulo 8, the matched cut must be constant along each row or along each column: there are 2^a+2^b−2 possibilities, with the two globally constant matrices counted only once.

Fix one balanced cut A|B and prescribe all its crossing orientations. For the second, choose its shore C of size a, and put k=|A\C|, so it exchanges k vertices each way. If the two unordered cuts differ, the arcs crossing both cuts form exactly two connected complete bipartite pieces on the second cut, counting an isolated vertex as a piece when one corner has size zero. A successful XOR labeling on the second cut is determined on each piece up to a common bit. Only one relative bit affects the unseen arcs. Therefore at most two assignments on the newly exposed arcs can complete an XOR layout, even conditioning on all the first cut's crossing orientations. There are k(n−2k) newly exposed arcs. They are still independent fair bits, so the conditional probability is at most 2^(1−k(n−2k)). This also upper bounds the probability of a second mod-eight cut, since its layouts are XOR layouts.

There are binom(a,k)binom(b,k) choices at parameter k before identifying orientation. Their weighted sum above is o(1), uniformly in the first cut. For even n=2a orient the second cut so k≤a/2, then k(n−2k)≥ka, and bound the binomial product by n^(2k). For odd n=2a+1 use the same bound for k≤a/2; for the other half put j=a−k, so the binomial product is at most n^(2j+1) while the exponent (a−j)(2j+1) is at least (a/2)(2j+1). Both geometric sums tend to zero. Hence the second factorial moment of the number of witnesses is o(1) times its first moment, both at modulus 4 and modulus 8. The first two union bounds give the displayed asymptotics, and the expected number of pairs also gives conditional uniqueness.

This counts random tournament gain-graph equality cases. It is not a bound for the Chan–Pak path-count spectrum or a descent result.
