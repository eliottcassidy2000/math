# Three total phase faults: exactly 37/8 average prefix bits

For the [24-symbol budget-three checksum](https://github.com/eliottcassidy2000/math/blob/7dcbd3c32121eee0e9ba50848897246e2d131f00/research/gilbreath-1440-exact-24-symbols-one-error-one-erasure.md), give the 128 switch words equal weight and encode the trusted symbol with a binary prefix code. The exact minimum expected length is **37/8 = 4.625 bits**, even allowing more than 24 symbols. This is for one wrong phase plus one announced erasure, or three erasures, for the fixed cap-43 witness.

## The marked subset gives optimality for every prefix code

The linked compatibility graph has a marked subset of 96 words on which a clique can use at most four vertices. Its full clique number is six: the linked construction supplies six-cliques, and the same clique generator from that note verifies `assert next(cliques(set(range(128)),7),None) is None`. Thus the sum of the largest k class sizes in any checksum partition is at most min(6k,4k+32,128). The displayed partition of 16 sixes and eight fours attains that for every k. Consequently it majorizes every rival profile, including one with more classes. Sort the rival's lengths from shortest to longest and assign its shortest 24 codewords to this extremal profile in decreasing class-size order. Summation by parts shows the mean cannot increase, and taking a subset of codewords preserves the prefix condition.

## Exact Kraft certificate

For integer code lengths l≥0, the minimum of 6l+192·2^(−l) is 36, attained at 4 and 5; the minimum of 4l+192·2^(−l) is 26, attained at 5. The consecutive difference of a l+192·2^(−l) is a−192·2^(−l−1), which proves these statements immediately. Summing the inequalities and applying Kraft gives weighted length at least 16·36+8·26−192=592. Assign four bits to eight six-word classes, and five bits to the other 16 classes. This gives Kraft sum one and total weighted length 592, hence 592/128=37/8. The best XOR-linear checksum has 32 equal classes and costs five bits under the same prior, so the mean saving is exactly 3/8 bit.

This extends the [budget-four prefix result](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/research/gilbreath-1440-two-error-optimal-prefix-storage.md). Uniformity is over the words, not the 152 phase vectors. There is no prime-occurrence claim.
