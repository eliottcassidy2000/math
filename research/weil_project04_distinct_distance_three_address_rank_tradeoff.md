# Project 04: exact distinct rank/address tradeoff at distance three

The [minimum distinct frontier](https://github.com/eliottcassidy2000/math/blob/51bf4363a4471880eaa473d51776ae4b41f860ee/research/project04-native-distinct-reports-complete-frontier.md) gives all first feasible address counts, and the [rank/address theorem above saturation](https://github.com/eliottcassidy2000/math/blob/dbb37b60f17aee8384fcac3a90469ef8643844bf/research/project04-distinct-newton-budget-above-saturation.md) treats h≥4. The missing distance-three case satisfies the same exact rank law:
```
    rank/d = max(3g, 2R−g)
```
for every feasible number R of distinct singleton or unordered-pair reports on g equal rank-d factors. For g≥4 the feasible interval starts at ceil(3g/2), plus one for g=4,5,6,8, and ends at binom(g,2)+g. At g=3 there is just the forced complete bank. Below three names the target distance is impossible.

A signed difference z in {−1,0,+1}^g changes a singleton i iff z_i≠0 and a pair ij iff z_i+z_j≠0. Every pair leaving the support counts, as do monochromatic edges of a signing inside it. The lower bound follows from at least three incidences per name and at most g singleton slots. The usual operation of replacing a pair with its two endpoint singletons never decreases signed distance, increases R by one, and leaves native rank unchanged. We only need a minimum bank with a matching covering the vertices lacking singletons, so that this operation can be repeated without spending a singleton twice.

## An explicit odd-order bank with the matching built in

For g=2m+1≥9, take the cycle labelled 0,…,2m, the singleton at 0, and a matching from i to i+m for i=1,…,m **except swap the far endpoints of the pairs at i=2,3**. All pairs are distinct and nonadjacent to the cycle edges. The path [1,2m] still has its consecutive perfect matching, which is disjoint from the used singleton.

A proper support has at least four cycle exits unless it is a contiguous cyclic interval. In the interval case its two exits suffice with the singleton if it contains 0. Otherwise all nonempty proper intervals inside [1,2m] have a crossing chord: an interval with no crossing is a union of matching pairs, hence meets both halves and contains m,m+1. The unchanged endpoint pairs m→2m and 1→m+1 then force the full [1,2m]. That last interval contains an odd cycle, using an even-length chord and the internal path; an even-length chord exists whether m is odd or even.

For full support, the odd cycle has an odd number of same-sign edges. If there is only one, call it the break. A chord along an even-length forward path has opposite signs iff the break lies on its path; an odd-length chord has opposite signs iff the break lies outside. When m is even, the two unchanged outer chords force the break to the unique edge m→m+1, which each swapped odd chord contains. When m is odd, the unchanged outer odd chords forbid every break inside [1,2m], while the swapped even chords require one there. In both cases at least one chord contributes besides the cycle break and singleton.

For g=7 use the same cycle and singleton with chords (1,3),(2,5),(4,6). No proper subinterval of [1,6] is a union of those pairs, and [1,6] contains a triangle. The two even chords have disjoint internal paths, so cannot both avoid detection with just one cycle break. Again consecutive pairs on [1,6] cover all missing singleton vertices.

## Even orders and the small exceptions

For even g≥10 start with K4 if g=10, otherwise the circular prism of order g−6. These are connected cubic three-edge-connected graphs with a perfect matching. Replace any three distinct vertices by triangles, using each of the three old incident edges on a different new vertex. This preserves cubic degrees and three-edge-connectivity. Indeed a cut of at most two cannot split any triangle unless it splits just one and spends both cut edges inside it; contracting that triangle to its majority shore would then give a nontrivial old cut of size at most one. A cut splitting no triangle already contradicts old connectivity. The old perfect matching lifts by matching the two unused vertices of every new triangle. Three disjoint triangles now supply three detections at full support. Proper support is detected by edge connectivity.

At g=4,6,8 use the pinned small banks from the minimum-frontier proof. Match the missing singleton names by, respectively, {01}, {02,13}, {27,36,45}. At g=5 the nine-address minimum uses K_(3,2) and a singleton on each size-three-side label. For ten addresses independently use a 5-cycle with all five singletons: one-name differences meet three reads; any proper larger support pays its singletons and at least two exits; full support pays all singletons. This attains the same rank without requiring a matching among the two unused singleton names of the nine-address bank.

These constructions reach all singleton slots with unchanged rank 3gd. Add unused distinct pairs thereafter, giving rank d(2R−g) through saturation. The result is about faults in returned native histogram reports, not a scalar-descent or prime-gap theorem.
