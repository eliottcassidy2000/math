# The one-, two-, and three-node motifs inside the metagraph

> **Follow-up:** the anchored blue cycle is now [proved at every even order at least six](ALL_EVEN.md), not just through order 26. The follow-up also verifies inducedness through order 16 and a paired black triangle that lifts to a six-cycle.

**Finite-exact and all-order rules.** At order six there is an induced directed triangle of three mixed classes with only blue lines inside it. Forgetting the surrounding graph, it has a three-fold rotational symmetry; the exterior distinguishes all three vertices, including the pair of height 29. An independent search gives actual blue triangles around the same one-back-arc family at every even order from 6 through 26. At all odd orders the known blue triangle parity forbids this, but there are literal black triangles by order seven.

## Give a line an orientation, not just a color

Use the [reflection-paired black quotient](../merged_metagraph_black_quotient_bridges_20261020/README.md) and [its signed extension](../chanpak_reflected_square_metagraph_20261129/README.md). A marked path is open if its first site beats its last; otherwise it is closed by the arc from last to first. Complementing all nonpath tiles flips the longest chord, so every line goes from one open flag to one closed flag. **Orient the line open to closed**. Reflection preserves this status, so a black line and its reflection give one well-defined arrow in the quotient. This extends the [older closed/open distinction](../chanpak_birth_atlas_metagraph_20261117/root/PROOF.md). An arrow is not a physical one-arc edit, nor is it an arrow between vertices of the original tournaments.

Write a class's mass for its tiling count and height for its Hamiltonian path count. A mixed node means a self-converse class with both blue and black incidences. A literal induced directed triangle of mixed nodes means exactly the three arrows of a directed cycle, with no extra arrows, parallel arrows, or loops inside the chosen triple. "Triangle support" below ignores loops and directions, and collapses parallel lines; "with a directed cycle" allows extra internal lines.

### Four, five, and six sites

* **Four:** the only mixed class is mass 5, height 5. Its induced component on just that vertex consists of a blue loop. Outside it, the transitive node feeds it one blue arrow and the mass-2 paired node feeds it one black arrow. These are both incoming. The loop uses one closed and one open blue tiling and the blue arrival uses the remaining closed blue tiling. The black arrival represents two closed black tilings. Hence there is just one outgoing flag in its entire fibre and it points back to itself. This is the one-vertex pivot between the two kinds of attachment.
* **Five:** the black subgraph on masses 11 and 13 is a loop on each plus one arrow \(11\to13\). Ignoring direction and masses, the pair has the swap symmetry. Direction breaks it internally, and its neighbors break it differently: both receive black from paired mass 10 and both send blue to the cyclic-five class, but \(11\to9_a\) is blue whereas \(9_a\to13\) is black. Here \(9_a\) has one blue tiling and \(9_b\) has three. There is already a larger induced simple support: \(9_a,9_b,11\) form the unique directed triangle, with \(9_a\xrightarrow{\rm black}9_b\xrightarrow{\rm blue}11\xrightarrow{\rm blue}9_a\); all three send an arrow to 13. After removing loops and colors this four-node induced subgraph is exactly a directed triangle plus its common sink.
* **Six:** of the 20 triangle supports on mixed nodes, six contain directed cycles. None uses only black, but there is a literal all-blue directed triangle
  \[
                     17\longrightarrow29_b\longrightarrow29_a\longrightarrow17.
  \]
  The subscripts here distinguish minimal tiling masks \(90\) and \(45\), respectively; 17 has mask 8. These three masses also equal their heights. The open flags on the three arrows are masks 434, 771, 1015 in lexicographic free-arc coordinates (least significant bit first). Inside this trio, ignoring mass annotations, the colored directed graph has group \(C_3\). Outside it, the counts \((\text{blue out},\text{blue in},\text{black out},\text{black in})\) are respectively \((2,1,4,2), (4,1,3,8), (2,3,7,4)\). Even the two mass-29 nodes cannot be folded together without losing direction or attachment data.

### Beyond six

| Order | Mixed nodes | Triangle supports (both colors) | With directed cycle | Literal all-blue | Literal all-black |
|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 0 | 0 | 0 | 0 |
| 5 | 5 | 4 | 1 | 0 | 0 |
| 6 | 10 | 20 | 6 | 1 | 0 |
| 7 | 84 | 870 | 318 | 0 | 7 |
| 8 | 173 | 3910 | 797 | 191 | 1 |

At order seven a literal black example has masses \(71\to95\to41\to71\); the last height is 123, not 41. At eight the literal black example has masses and heights \(565\to549\to573\to565\). Its three classes all have 18 directed triangles: a cyclic triad need not move up or down in triangle count.

At order ten there is also a literal induced all-blue triangle in the **full** colored graph, with masses and heights \(257\to941\to1021\to257\). The [three targeted fibres](target.py) independently enumerate all their Hamiltonian frames and rule out black, reverse, parallel, and loop extras. Separately the [full blue sweep](blue_large.cpp), restricted to strongly connected classes, finds 108,218 supports with a directed cycle at order ten, and 90,601 that are literal in the blue layer alone. The larger count is not a census of all colors. This sweep labels self-converse classes by the orbits of the centralizer of a prescribed anti-involution, using [the earlier double-digit method](../tournament_weak_cut_symmetry_20261129/README.md). Through order eight the small program enumerates actual class fibres and retains every line, not just a yes/no adjacency matrix.

## Why odd order differs, and why even cycles need to reframe

Let \(a,b\) be the first and last outdegrees of the open marked tournament \(T\). If \(T'\) is its tile complement, all middle scores are those of the converse. At the first site add 1 to the converse score, since the first path arc was not reversed; at the last subtract 1. Counting transitive triples by their source yields the exact change
\[
                           c_3(T')-c_3(T)=a-b-1.
\]
On a blue arrow reflection gives \(a+b=n-1\), hence the change is \(2a-n\). This recovers the [older triangle-current and odd-order bipartiteness law](../merged_metagraph_black_quotient_bridges_20261020/README.md): any odd-order all-blue line crosses triangle parity, so the entire odd-order blue layer has no odd cycle. There is also a direct middle-triangle reason. The reflection involution fixes one central vertex; all directed triangles except those fixed by the involution pair off. Each fixed directed triangle consists of the center and a reflected pair. Only the nearest pair at the center changes its cyclic status under complement, because only there are two of its arcs protected by the marked path.

For a directed cycle of \(k\) arrows, the score drift sums to zero. In particular on an all-blue cycle
\[
                    \sum_{i=1}^k a_i=kn/2.
\]
The order-six clean example has first degrees \(4,3,2\), and triangle counts \(4,6,6\), in its cyclic order. These data tell which comparisons balance, but a directed cycle is not an iteration on one frozen frame. Each arrival is closed and each departure open, so it has to change the frame. Suppose a reframe at an intervening class uses the same unordered endpoint pair (after transporting labels by an isomorphism). Then it must exchange the two endpoints. The new first degree is the old last degree after complement, \(a_i-1\). Thus with \(J_i=a_{i+1}-(a_i-1)\),
\[
                             \sum_i J_i=k,
\]
and a nonzero \(J_i\) certifies a different endpoint pair. The order-six cycle has jumps \(0,0,3\); zero does not force the pair to be the same. In particular **no directed all-blue cycle can be built by preserving the unordered endpoint pair at every reframe**. Adding a new fixed pair of extremes and requiring every inter-arrow isomorphism to preserve it cannot lift such a cycle. This distinguishes a repeatable cycle pattern from simple padding.

## A repeatable anchor for the even-order phenomenon

Use the old [one-back-arc birth family](../chanpak_birth_atlas_metagraph_20261117/root/PROOF.md): \(E_n\) is the transitive order except for the reversed longest arc, of height \(2^{n-2}+1\). The ordinary increasing frame is closed. Its blue neighbor \(Q_n\) in that frame has every free arc backward except the longest one, and the directed line is \(Q_n\to E_n\).

The [anchored search](anchored_cycles.py) asks for an open blue frame of \(E_n\) and a closed blue frame of \(Q_n\) whose complements give the same class \(B_n\). This is a search on two small path fibres rather than a full atlas. It first filters by scores and the multiset of out-neighbor scores, then checks a full orientation-preserving bijection. It enforces that all three classes are distinct and strong. It finds two distinct frame matches at order six and exactly one at every tested even order 8 through **26**. Each certifies a directed all-blue \(E_n\to B_n\to Q_n\to E_n\). The frames are printed rather than inferred from the heights. This does not prove the anchored cycle exists at all even orders. It does identify the frame matching problem a uniform construction would have to solve.

## Replay

    python3 -B small_census.py 8
    g++ -std=c++17 -O3 blue_large.cpp -o /tmp/blue-large
    /tmp/blue-large 10
    python3 -B target.py
    python3 -B anchored_cycles.py 26
