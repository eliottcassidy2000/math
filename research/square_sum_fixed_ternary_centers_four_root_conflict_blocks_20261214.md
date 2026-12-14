# Four-root conflict blocks at odd centers divisible by three

Let C=2s² with s odd and 3|s. The previously used switch assigns each excluded root b≡2 mod 4 an odd conflicting partner; its two families now collide. Grouping those collisions into four marked roots gives disjoint matches covering more than the immediate three-for-four bound:
```
H_C(r) ≥ (25/16)r² − O_s(r)                 for every odd s with 3|s;
H_C(r) ≥ (576/361)r² − O_s(r)               when 3|s and 9∤s.
```
The upper bound remains (16/9+o(1))r² by the [odd-root/0-mod-4 palette](https://github.com/eliottcassidy2000/math/blob/84c6a838703bb2130d266796ec41c7d02397eaca/research/square_sum_sharp_fixed_centers_twice_odd_square_20261214.md). The lower bounds below are for the actual port graph, so they apply a fortiori to induced stars. They do not assert that either lower constant is sharp.

## The four-root block with a movable unmatched port

Put d=5s/3, an odd integer, and b(k)=4k−2s. The two available conflicting roots to b(k) are a₁(k)=3k+s and a₂(k)=3k−4s, by the [offset identities](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md). An even index e and the odd index e+d have the same odd partner a₁(e)=a₂(e+d). Pair the two collisions with e=4j and e=4j−2d. The resulting four excluded roots are indexed by
```
4j,    4j+d,    4j−2d,    4j−d.
```
These are four different residues mod 4, and the blocks partition the excluded root indices. The two distinct shared odd targets in block j are 12j+s and 12j−9s. There is also a common 0-mod-4 target 12j−4s: it is a₂(4j) and a₁(4j−d). It touches one source in each of the two pairs. All three targets lie outside the excluded roots. Across all blocks the odd targets are distinct, since each is a₁(e) for a different even e; the 0-mod-4 targets are distinct as well and cannot coincide with odd targets.

Choose any one of the four excluded roots to leave unmatched. Use the common even target on the *other* pair, whose remaining root uses its odd target. In the pair containing the unmatched root, use its odd target on the other root. Thus each block gives three disjoint conflicts while keeping a selectable port among all four roots.

## A forest glues the selectable ports

At k=4j+d, the unused partner is a₁(k)=12j+6s. It too is an excluded root b(k′) with k′=3j+2s. This gives a directed edge from block j to the block containing the index k′. Take all complete physical blocks with their source and target labels in the root range at most M, excluding the fixed center and nonpositive labels. There are N=M/16+O_s(1) such blocks. The target block index is 3j/4+O_s(1), so all but O_s(1) edges stay in range and decrease the block index. After discarding O_s(1) exceptions the ordered graph has outdegree at most one, with no directed cycle, hence its underlying graph is a forest. Distinct block edges represent distinct actual conflict edges.

The indegree is at most four because j→3j+2s is injective and a target block has four indices. If 9∤s then 3∤d; the offsets 0,d,−2d,−d have multiplicities 1,2,1 mod 3. Since all target indices k′ are 0 mod 3, at most two lie in any target block. Therefore the forest has maximum degree at most Δ=5 in general, or Δ=3 when 9∤s. Greedy leaf deletion edge-colors any forest with Δ colors. With N−O_s(1) edges, a single color gives at least N/Δ−O_s(1) disjoint block edges.

For each matched pair of blocks, choose their unmatched roots to be the two marked endpoints of their linking conflict; then add that conflict to the three-per-block matching. Globally the three internal conflicts hit only excluded-to-retained pairs, while these added conflicts consume only the previously unmatched excluded roots. This gives (3+1/Δ)M/16−O_s(1) disjoint edges of the port graph. Consequently an independent port bank has density at most 13/16−1/(16Δ), i.e. at most 4/5 or 19/24, respectively. Since the root cutoff is floor(sqrt(H+C)), squaring the inverted densities proves the claimed constants.

The pertinent analogue is a metagraph with a marked exit rather than a tile count: each four-root block has the same three internal conflicts, but can leave *any specified* root available to a neighboring block. This is why the smaller-scale forest edges can be realized simultaneously in the actual arithmetic graph.
