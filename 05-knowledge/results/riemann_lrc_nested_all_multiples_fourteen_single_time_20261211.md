# A nested Lonely Runner alias tower at every multiple of fourteen

2026-12-11. The [all-multiples construction](riemann_lrc_all_multiples_fourteen_single_time_separated_copy_alias_20261211.md) gave one irrational witness at every size 14r, but picked a fresh scale for each r. The two families can in fact be **nested**, adding just fourteen speeds at each step. At every depth their complete unmarked collision profiles are identical at every time. The same fixed time t*=1/22+√2/100000 keeps one observer safe and the other unsafe at that depth. The unsafe runner is allowed to move to the new block. This combines arbitrary increments with the nesting of the [doubling tower](hadamard_lrc_one_fixed_irrational_witness_all_doublings_20261211.md).

## Recursive alignment replaces the separated-power construction

Let A,B be the original [diameter-19 pair](riemann_lrc14_identical_collision_block_profiles_distinct_safety_20261211.md), denote their diameter by D, and start with copy shift s₀=0. Given s₀<…<s_(j−1), choose any
s_j > s_(j−1)+D, divisible by every integer from 1 through s_(j−1)+D.
Set A_j=⋃_(i≤j)(A+s_i) and B_j=⋃_(i≤j)(B+s_i). They have 14(j+1) speeds each. All prior copies are unchanged.

For q≤D every copy shift is zero mod q, so the base residue multiplicities simply multiply by j+1. For q>D group copy shifts by their residues mod q, weighting a group by its number of copies. A particular residue of the runners is hit by at most **two distinct copy groups**. This follows inductively:
- If q≤s_(j−1)+D, the new copy is congruent to the original copy at shift zero. It raises that group's weight but cannot create an additional distinct group at any runner residue.
- If q>s_(j−1)+D, all old speeds lie in an interval of length less than q, so the old clock has no collisions at all. Adding one copy can therefore give at most two groups per residue.

For q>D each group contributes at most one base speed to a given residue. For two distinct groups, the number of residues in their intersection is an ordered difference count of the base speed set modulo q. It is identical for A and B by their signed homometry. Because no triple group intersections occur, those pair counts and the group weights determine all block sizes: an overlap has the sum of its two weights, and the remaining occupied residues retain their single weight. Thus the full partitions agree mod q for every q, which is exactly the unmarked wall datum at t with 2t of reduced denominator q. Irrational t has no collision. The constructive invariant is stronger than equal block histories: it is enforced even for only one input speed set.

## Keep the witness fixed while nesting

At t* all nonzero original B speeds have distance >1/14, and all ||(v−13)t*|| for v∈B have minimum b*>1/28; both bounds follow by comparison with 1/22. Speed 13 is in A but not B. At depth j≥1 set δ_j=1/[14(j+1)] and take the additional requirement
|| (s_j+13)t* || < min(δ_j/2,(b*−1/28)/2).
It can always be met by a sufficiently large multiple of the required lcm: the rotation by that lcm times t* is irrational and its positive multiples have dense phases. Thus at depth j the new A speed s_j+13 is unsafe. Every shifted B runner v+s_i, including a translated zero, has distance at least b*−(b*−1/28)/2>1/28, so previously added copies stay safe for all future thresholds. The unshifted B speeds are safe already at depth zero. The original A speed 1 gives the depth-zero unsafe witness.

The lcm bound is a sufficient scale choice, not an efficient one. The proof does not require tracking a moving optimum or creating identical sets by switching labels. In particular the observer's actual safe target is still not recoverable from any amount of the unmarked collision record, even under a consistent inclusion history. As in the [intrinsic Rule 30 tournament cone](rule30_intrinsic_odd_tournament_tower_eight_tiles_20261211.md), nesting can keep old marks and data fixed. Here it preserves the *loss* of an unmarked observer as well.
