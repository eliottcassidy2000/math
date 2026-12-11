# Odd cut targets on four contiguous child blocks force a two-block bridge

2026-12-11. Extends Euler's comparison between even targets on branching laminar layers and the three-child odd example. There is a sharp obstruction at four children: the optimal report count for odd D needs a jump over **both** interior blocks, not just over the widest one.

Let a parent have four contiguous child blocks, of sizes b₁,b₂,b₃,b₄ each at least D+1, each already protected internally. The cut target is odd D=2k+1≥3, comparisons are simple physical edges, and only additional parent reports are charged. The minimum count with unlimited reach is 2D. The exact least rank reach attaining that count is

    b₂ + b₃ + 1.

## Necessity from the quotient

Contract each child block. Every quotient cut must pay D, so a solution with 2D reports is D-regular on four vertices. If a_ij counts reports between i,j, the four degree equalities force opposite weights equal:

    a₁₂=a₃₄=x,    a₁₃=a₂₄=y,    a₁₄=a₂₃=z,    x+y+z=D.

Every two-vertex cut is one of 2(D−x), 2(D−y), 2(D−z), so x,y,z≤k. Because their sum is 2k+1, all three weights are positive. In particular there must be a report from block 1 to block 4. Its minimum rank reach is b₂+b₃+1. This also describes all optimum multigraphs on the four quotient vertices.

## Attainment with simple local reports

At that reach use (x,y,z)=(k,k,1). The two-block jumps 1–3 and 2–4 have at least k allowed distinct pairs: beyond the skipped block their reach slack is at least the size of the other interior block plus one, which is ≥D+2. One can already use k sites adjacent to one block boundary and the closest site of the other. Adjacent blocks also have k available distinct pairs by the same boundary choice. The 1–4 report uses the closest endpoints and 2–3 uses any closest pair. All these types have disjoint pair sets, and no duplicated report is needed. The quotient is D-edge-connected by the displayed constraints; cuts that split a child already pay D internally. This realizes the claimed least reach.

More generally, for an **even number r≥4** of contiguous protected children at odd D, a minimum-count D-regular quotient can never use only jumps of at most two blocks. If r=4 this is the preceding necessity. For r≥6, write C_i for the size of the prefix cut after block i. Regularity forces C_i≡i mod 2, so adjacent prefix cuts include one of size at least D+1 and the other at least D. If no report jumps over two blocks, the only reports skipping interior block i are the pair type (i−1,i+1), and their number is (C_(i−1)+C_i−D)/2≥k+1. Block 3 must then be incident to at least k+1 reports skipping block 2 and another k+1 skipping block 4. Its degree would exceed D. This proves the qualitative odd-distance obstruction at all even arities, but the optimal rank reach beyond four blocks is not computed here.
