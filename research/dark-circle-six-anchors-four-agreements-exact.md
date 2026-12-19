# Six calibrated references, four required agreements

The first same-parity exception not covered by the divisibility cases in the [surplus-reference theorem](https://github.com/eliottcassidy2000/math/blob/527bca2550e9a3d14da04b7e0b2950d85a59da38/research/tournament-clock-calibrated-noise-extra-references.md) is N=6,k=4. The exact optimum is g=3a/7 on circumference 2a. Thus the optimal small-rounding error is ε/sinh(3a/7)+o(ε), including six reads with one lie or with two erasures.

The lower construction is a regular heptagon with one vertex removed. Any four anchors span at least three heptagon gaps and, around the antipode of any retained anchor, there are at most two other anchors at distance strictly less than 3a/7.

For the upper bound rescale to a=1. Let x_i be cyclic gaps, H_i=x_i+x_(i+1), and suppose g>3/7 is attained. All three-gap spans are at least 2g, hence are at most 2−2g by taking complements. From anchor i the opposite-index anchor i+3 is therefore strictly inside the antipodal radius g (since g>1/3). Each of i+2 and i−2 is at antipodal distance |1−H| with H=H_i or H_(i−2), respectively. Each H≤2−2g<1+g, by taking a complementary span of four gaps. Thus if both H_i and H_(i−2) exceed 1−g, those two anchors plus i+3 lie strictly inside the antipodal radius. This contradicts the three-other-anchor condition. Consequently the set of short H_i≤1−g covers both step-two triangles, and includes at least two indices of each parity.

Keep exactly two short indices of each parity, dropping any extras. The two discarded indices (one each parity) are, up to cyclic permutation and reversal, either 0 and 1 or 0 and 3. In the first case use i=3, in the second i=1: H_i is short and so is H_(i+1). A short H_j forces *each* adjoining gap x_(j−1),x_(j+2) to be at least 3g−1, since adjoining it creates a three-gap span. Thus x_i≥3g−1 from H_(i+1). The other gap x_(i+1) is also ≥3g−1, from H_2 in the first case and H_4 in the second. So 2(3g−1)≤H_i≤1−g, a contradiction to 7g>3.

This prices the simultaneous short-span and antipodal conditions, not the smooth short-span condition alone (which would only give g≤a/2). No claim about higher same-parity banks.
