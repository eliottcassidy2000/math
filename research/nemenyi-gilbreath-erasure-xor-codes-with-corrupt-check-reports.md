# Exact XOR protection after trusted frontier erasures

Combine the [three-report erasure bank](https://github.com/eliottcassidy2000/math/blob/dd03f56257b9777e3e43ebdfc4c2584d6b1e5bf4/research/nemenyi-gilbreath-frontier-seven-erasure-linear-checksum-budgets.md) with the [OR versus XOR error test](https://github.com/eliottcassidy2000/math/blob/f900a9de4135e190b1bb68749f87cf83435e47eb/research/erdos-gilbreath-two-errors-or-beats-xor-pooling.md). Here **only the extra pooled reports can be wrong**: the span is trusted at 292, and any unerased third-row entries are trustworthy. There are at most k≤7 flagged erasures and at most t wrong extra reports. This is not the different model in which t errors can be spent on the original third-row tape. Use fixed XORs of raw Boolean offset tests. Let d=2t+1. The exact report counts are

| Max erasures k | Extra fixed XOR reports |
|---|---:|
|0 or 1|0|
|2|d|
|3 or 4|d+ceil(d/2)|
|5, 6 or 7|d+ceil(d/2)+ceil(d/4)|

The same bounds hold for fixed reporting after being told the erasure pattern. For seven erasures, one wrong extra report needs six bits; two wrong ones need ten. All these reports can use the same six physical positions as the noiseless three-XOR bank; the guarantee counts corrupt reports, not shared upstream errors on physical inputs.

## Why the cube is an actual binary linear-code lower bound

Fix one reference tape and erased positions {8,12,16,41,42}. Three edits have pairwise disjoint address sets:

- position 12: 60→58;
- positions 16,17,18: (88,96,100)→(82,88,96);
- position 45: 282→288.

The reference at offset 78 and all seven combined states are on the full wheel, have span 292, and give the identical retained third-row transcript. This is the eight-state subcube of the [77-tape replay](https://github.com/eliottcassidy2000/math/blob/d97b0d5194cbcc6db090e7412e99c22fe0123ddd/research/erdos-gilbreath-seven-erasure-prefix-repair-budgets.md), not just an abstract set of equal mismatch supports. Each raw offset test on this subcube depends on at most one of the three edit bits and so is affine in them. The same is true for a gap or an absolute-difference read below row three: the corresponding offset stencil spans at most three steps, too short to touch two edit address sets. Thus even allowing those extra addresses, subtracting the reference report yields a binary linear map of this cube. To separate the t-error balls around the reference and rivals, its seven nonzero outputs must have weight ≥d. The first two edits alone give the corresponding dimension-two lower bound at erasures {8,12,16}; the first edit gives dimension one already at {8,12}.

A nonzero column of a dimension-r linear code has a one in exactly 2^(r−1) of its words. Therefore for r=2 the length is at least ceil(3d/2), and for r=3 at least ceil(7d/4). For r=3 and d=4a+1 this last bound would allow length 7a+2. But the total nonzero weight is a multiple of four (discard any zero columns), hence at that length it would be 4(7a+2)=7d+1. Exactly six nonzero words would have odd weight, and one even weight. Weight parity is itself linear, so it has either zero or four odd words, not six. This gives the extra bit in precisely that residue class and proves the stated formula for all odd d.

## Matching constructions

Start from the exact one-, two-, or three-report noiseless bank at the corresponding k, tagging a rival by its nonzero syndrome. For r=1 repeat the bit d times. For r=2 use (d−1)/2 copies of the three nonzero linear forms in two bits (every nonzero word has weight two), then append the two original coordinates. For r=3 and d=4a+1 use a copies of all seven nonzero forms in three bits, then the three original coordinates. For d=4a+3 use a full copies and one copy with any one nonzero form removed. Every nonzero word of a full copy has weight four, so the shortened last block has weight at least three. Compose those linear forms with the original pooled checks. The resulting distances are enough for t corrupt extra reports regardless of which of the main row entries were erased. No new physical measurement is entailed by composition. Independent error locations on extra reported bits are the stated model; if a physical input feeds several reports and fails upstream then its effect is not bounded by this result.

This explains two separate roles of the same edit geometry: an OR test can recognize any deviation without caring about its vector sum, whereas XOR protection on a complete edit subcube is an exact small error-correcting code problem. No prime-adjacency or conjecture conclusion follows.
