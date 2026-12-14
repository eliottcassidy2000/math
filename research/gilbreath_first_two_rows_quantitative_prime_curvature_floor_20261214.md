# The first two prime comparison rows force frequent spatial curvature

The [four-prefix resonance obstruction](https://github.com/eliottcassidy2000/math/blob/ad810fdf0332cfbb2f2a25b49b0def2d249048cc/research/gilbreath_four_rows_force_spatial_curvature_20261214.md) can be made both shallower and quantitative without a parity theorem. The [stride-two alternating stencil](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/research/gilbreath_odd_prime_row_curvature_period_veto_20261214.md) gives the local mechanism, and the [actual periodic gap wheel](https://github.com/eliottcassidy2000/math/blob/ef03868fe743190a1bef092d6906d355269f5065/research/gilbreath_actual_gap_wheel_period_obstruction_and_quadratic_barrier_20261214.md) bounds the resulting constant cards. This proves an integer obstruction for top-row curvature without prescribing any height or output residue.

**Theorem.** In any finite block of L actual consecutive odd-prime half-gaps of mean μ, assign either sign at every comparison tie. Write s_i for the signs of the first comparison row and t_i for the signs of the second. Count any column at which either adjacent-product sequence s_i s_(i+1) or t_i t_(i+1) changes, counting a column just once. The number K obeys

    K+1 ≫ L / [μ log(2+μ)].

In particular on any fixed power rank band [N^u,N^v], u<v, the first two comparison rows have together ≫N^v/(log N log log N) such columns. There is no maximum-gap assumption.

## A pure patch is made of period-two cards

On a pure patch each sign sequence is constant or alternating. If the first sequence is constant the top gaps themselves are monotone, so each parity subsequence is monotone as well. If s alternates, put y_i=|g_(i+1)-g_i|. Then

    y_(i+1)-y_i = -s_i (g_(i+2)-g_i).

Since t is constant or alternating, the sign chosen for g_(i+2)-g_i is constant on each parity class. Thus in every case the two parity subsequences of top gaps are monotone, not necessarily in the same direction. The signed identity holds also at ties.

On the middle half of a pure patch every entry of each monotone parity subsequence is at most C times the patch mean μ_patch: in the direction of increase there are ≫L entries at least that large, and the total top mass is L μ_patch. The two monotone integer lists in this central region therefore have only O(μ_patch) changes in total. Cut before the later endpoint of each changing stride-two comparison. Within each resulting subpatch, the top gaps are exactly period two, with period sum A positive and O(μ_patch).

Choose one odd prime p not dividing A, with p=O(log(2+μ_patch)). Such a p exists by the elementary lower bound on the log of a primorial. At a fixed phase of a period-two subpatch the actual prime labels increase by 2A per turn. Over 2p phase positions there would be two distinct prime labels divisible by p, impossible even if one of them equals p. Hence each period-two subpatch has length O(log(2+μ_patch)), and the whole pure patch has length O(μ_patch log(2+μ_patch)). Patches too short to contain two full periods are absorbed by the same bound.

## Sum the local bounds without assuming a local gap maximum

Cut the top gap word at each marked column so every inherited patch has pure comparison signs through depth two. For indexing, a change between adjacent products at i and i+1 uses the three signs at i,i+1,i+2, so a cut between top indices i and i+1 removes that change from any single inherited patch. The same cut works for a second-row change at that index. There are at most K+1 patches. Those with mean exceeding 2μ account for fewer than half the L gap positions by the total mass bound. Every remaining patch has length O(μ log(2+μ)), yielding the theorem. On the prime-rank band μ=O(log N) by the prime number theorem and L is of order N^v.

This establishes that genuine curvature is already abundant in two rows of the actual tape. It does not propagate those defects to a prescribed wall apex or show that their effects survive signed cancellation.
