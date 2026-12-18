# Two first-shell cells give consecutive odd Hamilton-path totals

[Euler's sharp nested bound](./chord-arc-chan-pak-first-cell-exponential-gap.md) shows that adding even one cap cell to the chord staircase costs order √H. The proposed remedy was to exchange marked cells instead of nesting. It works: **for every even radius R≥6 there are two cap diagrams of the same area whose Hamilton-path counts differ by exactly 2**. For R=2k≥24, there are at least 2^(floor(k/2)−1) disjoint such pairs at the same radius. All comparisons use the same-length transitive spine in the [single-apex hook compiler](./chord-gauss-young-chan-pak-hook-nine-fourths.md).

## Exact first-shell interaction

Start with the Young staircase i+j≤R and add any set S of the cells (i,R+1−i) that lie inside the disk. They are mutually incomparable and are individually addable. For R≥3 precisely i=2,...,R−1 are available: the end cells i=1,R lie outside and the convex quadratic is maximized on the smaller interval at i=2,R−1, where it is at most R². Each old hook can gain at most one cell in its row and one in its column. A newly added hook remains of length one.

Write H_ch=(4^R+6R−1)/9. The exact formula is

    H(S)−H_ch = Σ_(i∈S) (4^(i−1)+4^(R−i)−2)/3
                + Σ_(i<j in S) W(j−i),
    W(1)=2;  W(e)=4^(e−1) for e≥2.

The first sum is the known one-cell increment. For i<j the one common old hook modified by both additions is at (i,R+1−j), with old length h=2(j−i)−1. For hook weight f(h)=2^(h−1)+[h=1], its excess after both additions is f(h+2)−2f(h+1)+f(h). This is 2 at h=1 and 4^(j−i−1) otherwise. There is no three-cell term since an old hook can never see more than these two additions.

## One-cell exchange at even radius

Let R=2k. Use S_-={k−1,k}, S_+={k−1,k+1}. Both use two cells and both lie in the circle for k≥3. The single-cell costs cancel exactly when k is exchanged for k+1 because reflection is i↦2k+1−i. The remaining pair has length 1 or 2, costing 2 or 4. Thus

    H(S_-)= (16^k+12k−1)/9 + (85·4^(k−2)+2)/3,
    H(S_+)= H(S_-)+2.

The first pair is 573,575 at R=6. This cancellation is not a way to insert one cheap cell into the chord: both diagrams have already paid the first-shell cost. It rules out transferring the sharp nested spacing bound to all pairs of equal-area cap diagrams.

The exact difference stays 2 after adding the same arbitrary reflection-invariant set of other first-shell cells to both diagrams, disjoint from the four central positions k−1,k,k+1,k+2. Interaction with any added mirror pair is unchanged under the k↔k+1 exchange, since reflection permutes the two new distances. The named asymmetry against the common cell k−1 is the only unpaired term.

## Exponentially many distinct baselines in one circle

For k≥12, put M=floor(k/2), and independently choose the mirror pairs P_j={k−j,k+1+j} for j=2,...,M. All their indices are allowed, and all are disjoint from the core. This gives 2^(M−1) candidate consecutive pairs. They are distinct, as follows.

The single-cell terms for a whole P_j total A_j=(2/3)(4^(k+j)+4^(k−1−j)−2). The full positive increment of adding that pair to any selected subset, with either core, is greater than (1/2)4^(k+j) and less than 4^(k+j). For the upper bound every new interaction has distance at most j+M+1, and there are at most 4M+5 such interactions including the internal one. Thus their total is at most (4M+5)4^(j+M+1); combining this with A_j gives the claimed bound since (4M+5)4^(M+1−k)≤29/4^5 for k≥12. For two different selections, fix their common mirror pairs and let J be their largest differing index. The selection containing J gains more than (1/2)4^(k+J); the other can gain at most Σ_(j<J)4^(k+j) < (1/3)4^(k+J). So their baselines differ by more than 2 and the consecutive pairs are disjoint.

This is a construction of clustered attained counts in the fixed-radius Chan–Pak subfamily, not coverage of all odd integers. It does not alter the Gauss discrepancy: the counts of cells in each pair agree. The [literal chord's two-slice exchange](./literal-radius-chord-two-slice-square-sum-stitch-floor.md) retains physical endpoints, the [three-factor circle collision](./gauss-circle-shared-radius-three-factor-dyadic-collision.md) retains determinant signs, and the [shared-query majority threshold](./gilbreath-tight-reserve-simple-query-majority-threshold.md) retains interactions between two reports. Here the information the area forgets is exactly the quadratic hook overlap, with no higher-order correction on this shell.
