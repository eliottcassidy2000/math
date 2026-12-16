# One pooled window short: a gap in the binary scale can cost one direct read

In the [mixed two-value Rule 90 model](https://github.com/eliottcassidy2000/each-problem/blob/f26aa8ca877fdfd5de51b89f7180dee91f683f3e/gilbreath/optimal-placement-of-shifted-rule90-marks.md), the apex support B consists of the submasks of 3s. A depth-s read at shift x takes the parity on x+P, where P consists of the submasks of s. The endpoint bits 0 and 3s are already known. If the binary ones of s are isolated and b=2^popcount(s), the canonical partition has b windows, and for r≤b−2 windows the direct-read remainder is exactly b²−2−rb. We settle the missing case r=b−1 for two families. Both allow arbitrary shifts, not only the canonical ones:

- If s=2^a(4^t−1)/3, t≥2, b−1 windows leave exactly **b−2** direct reads.
- If s=2^a((4^t−1)/3+2^h), t≥1 and h≥2t+1, b−1 windows leave exactly **b−1** direct reads.

Thus with seven windows, scale 21 leaves six direct reads; scale 37 leaves seven. They have the same popcount and the same total apex-support size. With b windows both have zero direct cost. This is a mixed-query difference in the binary model, not a bound on actual prime differences.

### Equality in the counting bound

The apex parity is recoverable from chosen windows and individual addresses if and only if its row lies in their span together with the two endpoints. Equivalently, optimize the support of the symmetric difference of B and a subset of the windows after discarding endpoints. This remains a lower bound for feedback: follow the transcript of the constant-zero tape; if the remaining target is not spanned at its leaf, a second tape gives exactly those replies and the other apex bit. Each of r windows contributes at most b to the saving. Equality requires r disjoint translates contained wholly in the apex interior. Zero support outside B alone would not suffice: canceling overlaps would already waste some of the support budget. The canonical partition, omitting one of its endpoint windows, always leaves b−1 direct reads with b−1 windows. Hence to settle the penultimate case it is enough to decide whether the counting equality is achievable.

### A single contiguous run of pairs

Normalize a=0 (otherwise dilate all chosen shifts by 2^a). Write N=4^t; B=[0,N−1]. Remove the canonical translate containing N−1. It contains N−2 as well since the lowest bit of s is one, so all retained windows lie in [0,N−3]. Shift every retained window right by one. Now b−1 disjoint windows are wholly interior. This attains the lower bound.

### Add a single isolated high pair, separated by a gap

Again normalize a=0 and put N=4^t, Q=2^h≥2N and b₀=2^t, so b=2b₀. Here B is the union of four bands jQ+[0,N−1] for j=0,1,2,3, and P=P₀+{0,Q} with P₀ the submasks of (N−1)/3. Any translate wholly in B copies one low footprint x+P₀ into two successive bands. Indeed its lowest site is in a band, and adding the low span (N−1)/3 cannot wrap to the next band across the gap of at least N. So containment forces the low footprint to stay in that band; the high bit gives the second copy.

Suppose b−1 interior windows were disjoint. Exactly b sites of B would be uncovered. Every band's uncovered count is a multiple of b₀. Both extreme bands miss a known endpoint, so the two extremes each miss exactly b₀, and both middle bands are completely covered. The extreme bands each then have b₀−1 windows to the adjacent middle band, and a unique window bridges the two middle bands. Its low footprint is the exact missing set in band 0, because the first-pair windows occupy the same low sites in bands 0 and 1. For the same reason it is the exact missing set in band 3. It must therefore contain both 0 and N−1, impossible for a footprint of span (N−1)/3. For a>0, equality forces every chosen shift to be divisible by 2^a (all sites of B are), reducing to the normalized impossibility. The canonical partition then attains the next integer budget.

The all-or-nothing crucial step is keeping **both endpoint locations**, rather than merely counting two free reads. This is the same marked distinction as the [three-mark height obstruction](https://github.com/eliottcassidy2000/math/blob/6005a7c5f7554593817ed5b000a420287e3343b8/research/gilbreath-atomic-height-unbounded-at-all-higher-dyadic-scales.md), but the present theorem is an exact query optimum in a two-value alphabet.
