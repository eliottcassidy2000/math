# The synchronized cheap pairs are all cut-neutral on the full wheel

The [cheap-component route construction](https://github.com/eliottcassidy2000/math/blob/8065a2e4174e8e5fd8cebc64a8e0846ccb4f4def/research/gauss-gilbreath-synchronized-wheel-exact-closed-repair-surcharge.md) pays one wheel turn to join any positive multiplicities of cheap two-cycles. The [96-site blind trade](https://github.com/eliottcassidy2000/math/blob/73b90c71a54360c192a4092e000a4b5b6a16791b/research/gilbreath-wheel-second-blind-trade-and-minimal-even-mark.md) moves the full-wheel cut by one on arbitrary histograms. The two do not combine by changing just the multiplicities: every individual cheap component contributes 1 to that cut per two occurrences.

For W=255255 let h=(W−1)/2=127627, and write u=p/4 mod W, as in the source intervals. The marked cut is M(u)=1 if [u−5141]_W≥h, and 0 otherwise. Two prime-residue labels in a cheap component differ by +2, so their u-labels differ by 1/2=h+1 mod W. For every residue u (whether a unit or not),
```
M(u)+M(u+1/2) = 1 + 1_[u=5140 mod W].
```
Indeed the two intervals overlap in just the residue with [u−5141]_W=W−1, and their union covers the circle. The exceptional p-label is 4·5140=20560, divisible by 5, so it is not a unit of this wheel. Every legal cheap component therefore splits its two visits exactly one apiece. This does not rely on CRT margins, which may be arbitrarily uneven.

In particular the one-turn closed construction realizes exactly N/2 for the cut on W, not just on the particular mod-15 example. The full-wheel threshold 172872095063 at N=345744867380 is below N/2 by 338627. So this finite route model passes that cut by a fixed margin, but no reassignment of its component multiplicities can move the full-wheel cut by even one. The histogram trade witnesses really leave this paired carrier.

More generally partition any walk into disjoint pairs of consecutive *visits* along cheap edges (cost 0 or 1) plus m residual visits. Every chosen pair contributes exactly 1, also when its order is reversed. Hence its marked-cut deviation from N/2 is at most m/2. A change in the actual cut should therefore be charged to unmatched visits, and not to the length of a run that keeps bouncing. This is a statement about the synchronized modular route, not about the realization or distribution of actual consecutive primes.
