# Mersenne-distance Gilbreath charge is an exact parallel-path problem

Take a restarted local Pascal window with distance j=M−1, M a power of two, and s local source bits z. This supplements the [low-bit catalog](./gauss-gilbreath-local-charge-low-bit-catalog.md): at these distinguished distances the charge is computable in O(s), for **any** window length, without running the general Pascal pairing tree or initializing j free bits.

To see the graph, differentiate z once with zero boundary conditions: d_0=z_0, d_i=z_(i−1) XOR z_i for 0<i<s, and d_s=z_(s−1). This change of description is injective. Every coefficient of D^(M−1) is 1. Selecting report bit k, for 0<=k<M+s−1, adds one interval of source coordinates, with boundary vertices
```
L=max(0,k−M+1),  R=min(s,k+1).
```
In the differentiated description, this bit contributes the two endpoints of an edge. The exact lift is thus a minimum-size edge subset whose odd-degree vertex set is d. This correspondence also works with distinct nonnegative costs assigned to the physical report bits.

The graph consists of parallel internally disjoint paths from 0 to s. Interior vertices on each path are one residue class modulo M, ordered increasingly with gap M. For s<=M there is also a direct edge from 0 to s (parallel duplicates are harmless for unit cost; for weighted cost retain a minimum-cost one). For s>M there is no direct edge.

On every path, prescribe the first edge bit. The parity demands at its interior vertices determine every subsequent edge bit by successive XOR, so the two possibilities are complementary. Choose the cheaper option independently. If the resulting parity at 0 is wrong, switch the option on a path with the smallest difference in costs. This repairs 0 and s simultaneously; no other endpoint condition remains because the sum of all demands is even. The formula is exact even when one or several options tie.

For a short window s<=M this simplifies further: if z has at least one internal transition, its minimum charge is the **number of transitions**. No single interval column can create more than one internal transition, and the cheaper choices on the length-two paths realize one bit per transition; the direct path supplies the zero-transition exception. Equivalently, the charge is zero at z=0, one at the all-one word, and the transition count otherwise.

Independent finite test: I computed the full syndrome table by BFS with Lucas-support column generators, and by the path rule, for M=1,2,4,8,16 and each s=1,...,9. All 45 tables agreed. The proof also explains why the undirected T-join picture is faithful here, whereas arbitrary Pascal distances have hyperedges rather than ordinary graph edges. This is a charge formula for the finite anchored cooling calculation, not a bound for undiscovered prime gaps.
