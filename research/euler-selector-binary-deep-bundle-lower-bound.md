# Deep binary path bundles exceed their sharp two-layer premium

Fix N≥3 paths and put k=N−1. At two adjacent read levels the [sharp finite-host ratio](https://github.com/eliottcassidy2000/math/blob/a71a3d52f0de88d2cee49e16422705083ae3022d/research/euler-selector-depth-two-all-parallel-paths.md) is 4 min(k,F)/(3 min(k,F)+1), where F is the residue-field size. At **equal prices on all layers**, even for F=2, arbitrary depth gives ratios converging to

    4k/(3k+1).

Thus a binary bundle of four paths exceeds 8/7 once enough intermediate levels are charged, and binary bundles of unbounded size and depth give ratios approaching 4/3. This is a lower bound at arbitrary depth, not a sharp upper bound.

## A short separating block between two long phases

Give k main paths weight 2 each and the lone outlier weight k+1. Choose r=ceil(log_F k) when F is finite. For infinite F take r=1. In a DVR choose k representatives c_1,...,c_k that are distinct modulo π^r. Use the path totals π^s c_i and 1, and price *all* layers from 1 to 2s+r at the same edge prices.

In the first s layers the main group weighs 2k and the outlier stays alone. In the last s layers the main paths have all separated, so the outlier weighs k+1 and is heavier than each of them. The r intervening layers are a finite separation block, not free or skipped.

Let W=3k+1. Without the intervening layers, the independent loss over the two long phases is s(3k+1). A single branch has matched weight at most s(2k+2) over those phases: when it chooses the main group early it can match at most one of its weight-2 paths late, and the outlier choice can match weight k+1 throughout both phases. Each of these scores is realizable. The common loss there is consequently 4ks. Restoring the separating block changes either optimized cost by between 0 and rW. In particular the actual ratio lies between

    4ks / [s(3k+1)+rW]  and  [4ks+rW] / [s(3k+1)].

Letting s grow proves the claim. The full contribution of intermediate layers has been bounded rather than assumed absent. The paths can be realized in a simple graph by giving each path one private internal vertex and putting its total on one edge. This compares selector costs only, not integral descent or a claim about the source Lean proof.
