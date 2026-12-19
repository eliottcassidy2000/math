# Gilbreath cap-three extremes on a comparison graph

This takes the extreme/interior split of the [existing all-depth path result](https://github.com/eliottcassidy2000/math/blob/1364ad21707b2db782c130adb4399a65ad9b0f9d/research/gilbreath-cap-three-alternating-layers-fibonacci-to-ten-step.md) to arbitrary one-layer comparison graphs. It is a theorem about absolute integer differences, not about predicting a cellular-automaton trace.

Let G be any simple graph, with a prescribed vertex parity p and heights in {0,1,2,3}. Compare neighboring heights by absolute difference. Let H retain only edges across the parity cut, and mark each vertex carrying an extreme height (0 or 3). An edge has difference 3 precisely when it belongs to H and both endpoints are marked. Thus equal-parity edges may be removed for this question. In particular the lifts with no 3 are exactly the independent sets of H, with each unmarked vertex assigned its unique interior value of its parity.

More generally, prescribe the exact set F of edges with difference 3. It must lie in H. Put P=V(F). The lift exists iff H[P] has edge set F; if it does, the number of lifts is
```
I(H − N_H[P]; 1),
```
where N_H[P] is the closed neighborhood and I is the independence polynomial. Proof: vertices of P must be marked, their outside neighbors must be unmarked, and the remaining marks may be any independent set. With independent fixed mark probabilities θ_v, replace the count by the same weighted independence polynomial with activities θ_v/(1−θ_v), times ∏(1−θ_v) and ∏ over P of the activities (read θ=0 or 1 by continuity).

For an ordinary path, the empty-F count is the product of F_(s+2) over the maximal alternating parity blocks of sizes s, including isolated sites. When the entire path alternates this is the existing Fibonacci count without a left-height condition. The possible nonempty marked edge sets on such a block are exactly the bit patterns that avoid 101: a one-edge gap with marked edges on both sides pins both its endpoints. The polynomial counts all lifts including blocks with prescribed defects, not just the safe class. If the first vertex's height is known, fixing its extreme bit just pins it in the same independent-set computation.

On a tournament, orient edges however desired and forget directions for the absolute-difference comparison. With parity shore sizes a,b, H=K_(a,b). There are 2^a+2^b−1 lifts with no 3 (one entire shore must be interior), while every nonempty 3-mask must be a rectangular edge set U×V and has exactly one lift. This is a literal distinction between the path and tournament comparison banks. For arbitrary sparse parity-cut graphs the no-3 count is exactly bipartite independent-set counting, so the path transfer does not automatically produce a Fibonacci quotient on arbitrary graphs. Exact enumeration checked all parity cuts of graphs on at most five vertices (same-parity edges are irrelevant) and every possible edge mask: 16,162 cases.

No statement about actual prime gaps or the three Rule 30 prizes follows. The bridge is the marked information omitted by the binary XOR row: on the parity cut the 3s are an induced-edge readout of the extreme register.
