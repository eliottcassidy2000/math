# Reciprocal strip trades at the marked Moore bound

November 29, 2026. The matching board models disjointness of marked cycles, not the full cycle catalogue of its host tournament. This continues the [reciprocal Latin charts](../moore_latin_chart_seams_and_repair_distance_20261128/README.md) and the [marked Moore–Chan–Pak comparison](../moore_chanpak_gap63_core_exit_20261129/README.md).

**Result.** On a full board with 3,250 marks and exactly 92,625 disjoint pairs, a seeded sequence of reciprocal trades reduces the square count while keeping the board triangle-free at every step. An eight-trade pentagon-seeded replay reduces \(2,237,712\) squares to \(2,236,079\). However, **no last move changing only one strip can reach a Moore graph** from a different triangle-free board. If the penultimate board has fewer than **216 squares**, even a last move on two strips cannot finish. These obstructions are conditional statements about the possible final repair, not a proof that degree 57 is impossible.

The [full reciprocal-trade follow-up](../moore_square_trades_20261129/README.md) reaches 778,680 squares and identifies the exact Petersen configuration at the 216-square boundary.

## 1. The bound and the host tournament

Let \(G\) be the disjointness graph, \(e\) its edge count, and \(d_v\) its degrees. If triangles and squares are absent then
\[
n\binom{2e/n}{2}\le\sum_v\binom{d_v}{2}\le\binom n2-e .
\]
The right inequality says that each nonadjacent pair is the end of at most one wedge, and an adjacent pair is the end of none. This gives \(2e/n\le\sqrt{n-1}\). Under triangle-freeness the marked sum is just \(1+2n+4e\). Equality forces regularity and exactly one two-step route for each pair of nonneighbors, hence a diameter-two Moore graph at \(n=d^2+1\).

Conversely any graph can be encoded as the disjointness graph of distinct directed odd cycles. Give each pair of nonneighbors one shared vertex, only on their two cycles, and pad each support by private vertices to odd size at least three. Distinct supports share at most one vertex, so the directions along the selected cycles never contradict each other in the tournament. This works also at the even degree 2. The [Hoffman–Singleton degree alternatives](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf) give marked equality values \(31,81,801\) at degrees 2, 3, 7, and \(377001\) at 57 if and only if the missing graph exists.

There is even a fixed-host realization for the entire trade sequence. On cycle \(i\), reserve one slot for each \(j\ne i\). That slot is the shared vertex for \(\{i,j\}\) if they intersect, or a private placeholder if they are disjoint. Insert a private separator between successive slots and one extra private vertex to make the length odd. Every possible slot value is assigned arcs to the same neighboring separators, so all cycle variants fit in one fixed tournament. A two-edge switch of the disjointness graph is then eight slot replacements on four marked directed cycles; it need not be an arc reversal in the host. The replay treats the disjointness graph and this encoding supplies the marked cycles constructively.

This is an equivalence for a **marked extremum**, not an absent unmarked Hamilton-path count. In fact the replay gives an ordinary 10-vertex tournament with 13,963 Hamiltonian paths: its out-neighbor bit rows are \(42,108,113,724,899,472,913,775,527,39\). An ordered join with three directed triangles multiplies its count by 27 and realizes \(377001\) unconditionally. Similarly \(801=9\cdot89\) uses the verified 89 witness and two triangles, and \(81=3^4\). For the full packing specialization see [Grinberg–Stanley](https://arxiv.org/abs/2307.05569); unmarked odd cycles can contribute to it even if the marked support is held fixed.

## 2. An entire strip is a triangle-safe assignment problem

Keep the root and its \(d\) hubs, with \(q=d-1\) leaves per hub. Each pair of branches has a perfect matching (a strip), with reciprocal permutations. This keeps all degrees \(d\) and the number of edges \(nd/2\).

Temporarily delete one whole strip \(ij\) to get \(G^-\). For each leaf \(x\) of branch \(i\) and leaf \(y\) of \(j\):
- The pair is **allowed** if and only if it has no common neighbor in \(G^-\). Adding it would otherwise make a triangle. No triangle can use two edges of a strip.
- The **cost** of an allowed pair is the number of length-three paths from \(x\) to \(y\) in \(G^-\). Adding that pair closes exactly those squares. No square can use two edges of the same strip: such edges would have to be opposite, with the other two edges either inside a branch or additional conflicting edges in the same matching.

Thus a minimum-cost perfect matching solves the single-strip problem exactly; no heuristic triangle or square score is needed. The current matching supplies a feasible starting assignment. Normalize it to the identity. Every off-diagonal allowed pair is a hole (no short connection in the current graph), so a nontrivial reassignment is possible precisely when the digraph of off-diagonal allowed cells contains a directed cycle.

For a regular triangle-free board at the Moore order, each vertex has exactly \(d(d-1)\) nonneighbors and exactly that many length-two walks to other vertices. Across all unordered nonedges the number of holes therefore equals the sum of \((c-1)_+\), where \(c\) is codegree. Twice the number of squares is \(\sum\binom c2\). Zero holes or zero squares is the same target, but in defective boards high codegrees make their counts different.

## 3. The last edit cannot be local to one strip, and two strips have a gap

At an actual Moore graph every nonchosen pair in a strip has its unique two-step route outside that strip. Thus no other strip matching can keep triangles absent. Since trades are reversible, **no single-strip sequence entirely inside the triangle-free family can enter a Moore graph starting from a defective board**. This applies even if each move optimizes over all perfect matchings rather than only two-row switches.

Suppose instead that a triangle-free board differs from a Moore graph in exactly two strips. Those strips cannot have disjoint branch ends: each new pair inserts a former nonedge, and its original two-step path must be destroyed. A second strip must share a branch with the first to remove an edge of that path.

Write the two strips as \(ij,ik\), with original permutations \(A:i\to j,\ B:i\to k,\ C:j\to k\). For a changed row \(x\) at \(i\), every newly inserted \(ij\) edge must formerly have returned via \(k\), with the edge at \(x\) destroyed. Thus the \(ik\) row must change as well, and symmetry gives the two new images
\[
A'(x)=C^{-1}B(x),\qquad B'(x)=CA(x).
\]
The changed set \(S\) consists of a nonempty union of cycles of the permutation \(A^{-1}C^{-1}B\), because preserving bijectivity requires that its images stay in \(S\). There are no fixed points by triangle-freeness of the Moore graph. Conversely this substitution on any union of its cycles is triangle-free: new single edges have lost their old return, while the two new edges from the same \(x\) cannot close with \(C\) since \(B(x)\ne CA(x)\).

Now choose a fourth branch \(\ell\). For each \(x\in S\), consider routes from \(x\) to \(\ell\) through \(j,k\). Neither new route ends at either old endpoint. Equality with its own old endpoint is ruled out by injectivity. Equality with the other old endpoint would make a triangle on the untouched strips among \(j,k,\ell\), since \(A'(x)\) and \(B(x)\) are matched to one another, as are \(A(x)\) and \(B'(x)\). Thus each new route hits a target whose old length-two route still exists (a direct arc would create a triangle in the edited graph). This contributes at least two squares: if the new targets coincide, three distinct paths give three squares. These squares are not counted again at another moved vertex or fourth branch; a square cannot contain two leaves in branch \(i\), and the counted opposite pair identifies its sole fourth-branch endpoint. Hence at least
\[
2(d-3)|S|
\]
squares appear. For \(d=57\), \(|S|\ge2\), giving 216. In the Hoffman–Singleton replay the full six-row detour produces exactly 48, attaining this particular lower bound. So very near the desired board, a legitimate final repair must act on **at least three strips**. The same argument supplies a lower barrier for any algorithm restricted to two strips per step.

## 4. Verified trades at degree 57

For the pentagon seed, assign the 56 leaves of each branch cyclic type sizes \(11,11,11,11,12\). Across each strip, assign \(5,6,5,6,6\) matches at the successive pentagon adjacencies in **each direction between types**, with seeded shuffles of the leaves. All leaf edges go between adjacent types, so they cannot make a triangle. The root and hubs cannot create one. The replay scans placements for two-row exchanges on successive strips of the first branch. Every accepted switch checks both new contacts for triangle-freeness and uses the exact square-cost difference. An independent global codegree census follows every switch. The first three square counts are \(2,237,507;\ 2,237,307;\ 2,237,104\); eight switches reach \(2,236,079\). Each stage still has 3,250 vertices, 92,625 edges, and zero triangles. Thus \(Z(2)=377001\) already throughout; what improves is the square constraint, which \(Z(2)\) cannot see.

The alternative bipartite leaf seed gives 2,372,424 squares; a 111-switch sweep gives 2,347,026. If one insists on retaining fixed equal halves of every branch and only allows edges swapping halves, even a perfect optimization inside that restriction leaves at least
\[
\binom{57}{2}\,56\,(28-1)/2=1,206,576
\]
squares: for each leaf and each other branch, all 55 two-step paths land in just its same-half 28 targets, giving at least 27 collisions counted with multiplicity. Sum over unordered branch pairs, then divide by two for the two diagonals of a square. The replays allow exchanges outside their starting type template whenever the triangle test succeeds.

**Replay:** node replay.js --pentagon runs the eight pentagon-seeded trades; omit the flag for the bipartite seed, or use --full to sweep two branch stars. It also verifies the two-strip lower-bound example and the ordinary tournament scalar witnesses. The computational result removes squares, not all squares; no degree-57 Moore graph is obtained.
