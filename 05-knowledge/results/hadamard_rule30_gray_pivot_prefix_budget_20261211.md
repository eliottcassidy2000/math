# Exact pivot lookahead budget for a Gray cycle

Euclid's pivot-flip lower bound distinguishes the ordinary dyadic clock from a Gray walk. The stronger question is how to recode the pivot views with the least violation of the prefix hierarchy. This answers it for any clock whose first j pivots are a bijective time address modulo 2^j, including the Rule 30 pivot clocks when observed on the certified period.

Fix k≥2. Observe k binary outputs along times modulo 2^k. Output coordinate j may read at most the first p_j physical pivots, or equivalently has temporal period dividing 2^p_j. The two descriptions agree because the named earlier pivots bijectively determine the clock address at that precision. We ask to visit every binary word exactly once with a single output flip at each tick, including the return edge. Let p_(i) be the budgets sorted increasingly (cap them at k).

**Exact criterion:** p_(i)≥i+1 for 1≤i<k, and p_(k)=k. In particular the unique minimal sorted budget vector is (2,3,...,k,k).

Necessity: if i<k outputs share period at most 2^i, their projection must take all 2^i words since the full cycle visits every vertex. The projection must therefore be bijective over its single period. It cannot have a repeated consecutive value, but the full Gray cycle must flip some coordinate outside these i, producing exactly such a repeat. This proves the strict increase over i, and the last budget follows by injectivity. Sufficiency: invert the pivot address to the ordinary low-first time bits b_1,...,b_k. The usual reflected Gray bits b_i XOR b_(i+1) for i<k, and b_k, are a Gray cycle with the claimed individual periods; assign these outputs in order of their budgets.

## Exact lookahead tradeoff

Start from the fixed original hierarchy p_j=j. Allow at most s coordinates to be raised above their own level, by at most h≥1 levels each (always keeping p_j≤k). The necessary and sufficient condition is

    s h ≥ k−1.

Necessity is the sum bound from the minimal sorted budget vector. For sufficiency, cut 1,...,k−1 into successive blocks of length at most h, using at most s blocks. In each block [a,b] raise just its first coordinate a to budget b+1. All other coordinates retain their budgets. The resulting multiset is exactly (2,3,...,k,k), so it is achievable. In particular one coordinate can absorb the entire repair: put b_k in slot 1, and b_(j−1) XOR b_j in slot j≥2. The latter reads only the physical prefix already available to slot j. If every raised coordinate is allowed only one extra level, all first k−1 coordinates must be raised.

## Rigidity and count at the minimum

Any Gray cycle with this minimum period multiset is a reflected Gray cycle after permuting output labels, rotating time, and complementing specified bits. A bit of period 2^p must flip at least twice per period. For the minimum periods the sum of these obligatory flips is exactly 2^k, exhausting the cycle. Each bit therefore flips precisely twice per period, and its two runs have equal length, since it reads 1 exactly half the full cycle. Its flip times form a single residue class modulo 2^(p−1). Beginning with the shortest-period bit, those classes occupy one half of the remaining time slots at each stage, until the final two bits occupy the two remaining sibling classes. This is precisely the reflected Gray schedule in a rotated time frame. The initial word fixes the complements.

Rooting at the all-zero output and retaining orientation of time gives 2^(k−2)·k! minimal cycles on labeled axes: assign the k−2 shorter levels and leave an unordered pair of longest levels, then choose the 2^(k−2) possible remaining coarse classes, and split its two final children between the two long bits. With only slot 1 raised above its original hierarchy, the level assignment is fixed and the count is 2^(k−1).

This is a recoding theorem, not a claim that the original pivots flip one at a time or that the two physical wings can always synchronize. It identifies the exact information borrowed from later views. [Replay](https://github.com/eliottcassidy2000/math/blob/c4b36c00fb8f13bf28ac8d7b449ec54f29a00794/03-artifacts/scripts/hadamard_rule30_gray_prefix_budget_replay_20261211.cjs): all rooted oriented cube cycles through k=4 (2,688 at k=4), including the 96 minimal-spectrum cycles and eight with exactly one raised slot; direct constructions through k=16.
