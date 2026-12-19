# The second interior shell of freely signed Pascal paths

[Erdős's first interior shell](https://github.com/eliottcassidy2000/math/blob/1108f72997db8f893d8ee5ba7f721eff434f16e4/research/gilbreath-signed-pascal-deficit-gap-and-first-interior-shell.md) answers Heraclitus's immediate question: at minority size a, where 3≤a≤b, a noncorner flag needs its own corner flip. The next shell behaves differently.

**For 4≤a≤b, at minority size a+1 there are exactly 8 sign patterns up to common sign if b=a, 6 if b=a+1, and 4 if b≥a+2.** Each has probability 2^(−ab) in the free sign model. In all rectangles a single near-corner noncorner flag **without** its corner flip achieves this next shell. These are not frequencies for prime-window signs.

### Allowed flags

A nonzero flag at diamond (i,j) forces one minority path in each of its disjoint adjacent-swap pairs. The pair count is B(i+j,i) B(a+b−2−i−j,a−1−i). If prefix and suffix are both mixed, the count is at least L R≥L+R=a+b−2≥a+2. If just one is mixed, it contains all a−1 or all b−1 of one direction and some of the other direction. With at least two of the other direction its binomial is at least B(a+1,2)>a+1. Thus at this shell only the two corner flags and the nearest flags along their incident edges can act: nearest flags of pair count a always qualify; those of pair count b qualify exactly if b≤a+1. If neither segment is mixed only the two corners qualify, as in [the previous cutoff](https://github.com/eliottcassidy2000/math/blob/3c27d2b0394af9834088d3cfb4998f00f15c3b20/research/heraclitus-gilbreath-pascal-two-dissent-and-extremal-gap.md).

### Count by supports

Choose path orientation relative to the majority away from the corners. In the corner E^a N^b, the first neighboring support consists of paths with at most one N before their last E, of size a+1. The second support consists of paths with at least a−1 E before their first N, of size b+1. If both are available their intersection consists exactly of the corner path and E^(a−1) N E N^(b−1). Their XOR has size a+b−2≥a+2 and excludes the corner, so toggling the corner cannot shrink it. The other corner has the reflected supports; all supports of opposite corners are disjoint because a,b≥3. For example, having the last E before the second N and last N before the second E is impossible. The other disjointness checks follow by comparing the first E or N with the penultimate same-direction steps.

At most 2(a+b)−4 paths lie in the eligible supports when both sorts are available (b≤a+1); the complement has more than a+1 paths. This follows already from B(a+b,a)≥B(a+b,4) and a+b≥8. When b≥a+2 the two eligible supports cover just 2(a+1) paths, again leaving more than a+1. So the majority is indeed the common sign off these supports.

If a support of size a+1 is toggled, leaving its own corner unflipped and not flipping the other corner gives size a+1. Flipping both corners also gives size a+1. These are the only possibilities using it: a second noncorner support of the opposite corner contributes at least a more paths. There are two supports of size a+1 in a nonsquare rectangle and four in a square. If b=a+1 there are also two supports of size a+2, each yielding size a+1 only by canceling its own corner and leaving the opposite one alone. Two corners by themselves are too small. This gives 4, 8, and the extra 2 in the consecutive-side case.

The [Pascal comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) warns that neighboring reads overlap. Here the near-corner supports share two paths on the same shore and none across the shores; that distinction is what changes the second shell count.
