# Linear top-height dropout and a cap-eight to cap-six wall handoff

Combine [the exact top-height binary-hull law](https://github.com/eliottcassidy2000/math/blob/0cbbfd978cc4e2b30acbd5da92372b6073ccdef7/research/gilbreath_top_height_binary_hull_exact_cooling_law.md) with [Littlewood's cap-six block clock](https://github.com/eliottcassidy2000/math/blob/137b4337052c2529b90f9eba5bb7642e342ab412/research/gilbreath_anchored_cap_six_pascal_block_clock_20261215.md).

**Results.** For an arbitrary finite row capped by H, the first row with no H (or the empty-row sentinel) can be found in **O(n)** operations. The actual lower-cap row and its checked left trace until that row can then be extracted in O(n+B log(d+1)+M), where d is the dropout depth, B is the total length of the truncated binary run arms, and M is the number of mixed-hull cells through depth d. For a verified row (1,2x_0,…,2x_(n−1)) capped by eight, this supplies an exact handoff to the cap-six wall clock. The bound is output-sensitive in M; it does not claim O(n log n) for arbitrary supplied cap-eight rows.

## Select the last Pascal coefficient without computing the transform

Split the seed into maximal consecutive runs consisting only of 0 and H, encoding each in units of H. An H at any later depth must lie entirely within one such run. For a length-L run with binary word b, let q be its left Pascal diagonal. The last nonzero cell in the run triangle occurs exactly at the last nonzero entry of q: the entry at row j and column i is the XOR of q_(j+v) over submasks v of i. This uses only indices below L. The witness itself is at the left boundary of that run. Once H is absent it cannot reappear, so one plus the maximum last index over the runs is exactly d.

To find a run's last nonzero entry, split at the largest power of two k<L. The part of q at indices k through L−1 is the subset transform of b[k:L] XOR b[0:L−k]. That triangular transform is invertible. If the XOR word is nonzero, recurse into it and add k to the answer; if zero, discard the entire upper block and recurse into b[0:k]. The comparison or XOR takes L−k operations. Recursing into the lower block discards L−k positions, and recursing into the upper block discards k≥L−k positions. Charge the work to discarded positions, so the total for the run is linear. All runs together cost O(n). This replaces binary search on depth and repeated full-row XOR sweeps.

## Only the mixed hulls need integer folds

At depth t, a pure run [a,b) contributes pure-hull cells at starts in [a,b−t). Their actual values are H times the binary Pascal values. When a mixed cell uses a pure parent, the parent's hull must touch one of the two ends of its maximal run: sliding it by one becomes mixed. Thus the only pure reads needed to update mixed cells are *left and right boundary diagonals*. Precompute them by a subset transform on each forward and reverse run, retaining only its first/last min(d,run length) seed letters; queries before dropout never use more. Let B be the sum of those truncated lengths with one end counted, B≤n. Two arms change only the constant factor.

For each depth, scan the complement of still-live pure starts and update just those mixed cells with ordinary absolute subtraction. A mixed parent is already stored; a pure parent is fetched from its run arm. Remove exhausted pure runs as the depth grows. In any row there are at most the number of mixed cells plus one live pure intervals; each retired interval is removed only once. Thus listing the mixed cells adds O(n+M) work. At depth d, every still-pure cell is zero by the dropout theorem, so the full row is obtained without computing any interior pure cell. The left entry at each earlier depth is either a stored mixed value or the left arm of its run. Storage is O(n); cap H only affects the per-word integer arithmetic.

## Exact wall handoff and finite fixture

For a leading 1 still valid at time t, an off-wall normalized height x at the left edge causes a new wall failure iff x≥2. So check the extracted off-wall trace up to d, then apply the existing cap-six clock to the row at d. No interval is untested, including when the off-wall row becomes empty. On the first N primes, obtain the first cap-eight row by ordinary folds only until the starting cap is certified:

| N | First cap-eight depth | First cap-six depth | Mixed cells evaluated in transition | Pure cells skipped |
|---:|---:|---:|---:|---:|
|100|4|9|439|21|
|1,000|23|27|3,450|444|
|10,000|54|56|16,190|3,697|
|100,000|86|92|550,043|49,414|

The earlier checked leading entries and the subsequent cap-six clock show no failure in any of these finite fixtures. [Standalone replay](https://github.com/eliottcassidy2000/math/blob/32c878e0243b4a9ca76ecb221961e0588b2be547/04-computation/gilbreath-linear-top-drop-and-cap-eight-wall.js) checks the extractor, row and preliminary trace on all 97,656 words in {0,1,2,3,4} of length at most seven. This improves the deterministic reduction from a supplied row and does not bound when the cap first occurs on the infinite prime wall.
