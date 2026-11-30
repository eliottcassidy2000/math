# Square switches: independent contacts at a fixed tetrahedral triangle count

November 30, 2026. All statements below have proofs or exact finite certificates. A closing bit refers to a named Hamilton word. No claim about Hadwiger–Nelson, Pollock, or the complete Hamilton-path spectrum follows just from storing a contact graph.

## 1. Exactly what it costs to free a closing arrow

In a tournament keep a set F of arrows protected (including the edges of any Hamilton frame). A change preserving every **labelled** outdegree reverses a set of arcs that, with their old orientations, is balanced at every vertex. Such a set decomposes into directed cycles. Thus an unprotected target arrow u→v can be flipped while preserving scores iff there is an unprotected directed path from v back to u. The fewest possible reversals are one plus the length of a shortest such path. One direction follows by decomposing a balanced reversal set and picking the cycle containing u→v. The other follows by reversing that cycle. In particular a square is optimal when the shortest admissible return has length three; a triangle is cheaper when available. The updates are simultaneous; individual intermediate flips need not preserve scores.

Every score-preserving move preserves the number of directed triangles:

    C3(T) = binomial(N,3) − Σ_v binomial(d⁺(v),2),

since a transitive triangle is counted once at its unique source. The preservation of the score vector and of this count is classical; see [Moon, Topics on Tournaments, §25](https://www.gutenberg.org/files/42833/42833-pdf.pdf). The point here is to protect the Hamilton frames and compose many independently readable reversals.

## 2. Quadratically many switches, with an exact tetrahedral calibration

Use m pairs (a_i,b_i), with a_i→b_i. On every two pairs put a cyclic checkerboard: either of the two orientations of the four-edge cycle in K_(2,2). Every vertex gets exactly one win against every other pair in either state. Put the pairs consecutively in a Hamilton spine, preceded by a singleton source and followed by a singleton sink. Freeze the checkerboards between consecutive pairs in the state giving b_i→a_(i+1). All other squares become independent bits. Add the [two-portal reset](../closing_arc_order_two_portal_reset_20261130/README.md). Each variable square contains only nonconsecutive spine pairs; take any one of them as its marked closure. Every witness uses only fixed spine and portal arcs. In particular all chosen closing values are freely assignable and readable in any order. Reversing one square preserves every labelled score and does not touch any other square. There are binomial(m−1,2) bits on 2m+4 vertices before calibration.

This has the optimal leading capacity for independent gates with fixed four-edge supports: two distinct directed squares that share some but not all of their edges cannot both remain available after either is flipped (partially reversing a directed cycle destroys its cyclic orientation on that support). Thus independently available distinct square supports are edge-disjoint, and there can be at most binomial(N,2)/4. This bound is for that gate model, not an impossibility for adaptive overlapping moves or for triangular supports.

The paired core has d⁺(a_i)=m and d⁺(b_i)=m−1, so its triangle count is 2·binomial(m+1,3). More generally adding the two portals to any spine T adds exactly d⁺_T(first)+d⁻_T(last) triangles: triangles using just one portal have those counts, and no triangle uses both. Insert a fixed filler C just before the final sink, with all arcs between filler and preceding/following spine blocks forward. Use an ordinal chain of filler blocks, each with a fixed Hamilton word. The total triangle count is then

    2·binomial(m+1,3) + 4m + 2  +  ( C3(C)+2|C| ).

So any target at least seven above the uncalibrated count can be hit exactly. To see this, a one-vertex block has weight 2 in parentheses, and a cyclic blow-up of a triangle by three transitive b-sets has weight b³+6b on 3b vertices: its only triangles use all three parts. Weights 2 and 7 give every integer R≥7. For a short filler greedily take the largest b with b³+6b≤R−7, leaving ≥7 and O(b²), then repeat. For bounded R finish with 2s and 7s; for large R the residue is ≤R/8 after one subtraction, so induction bounds the total vertices by O(R^(1/3)). Choosing the first tetrahedral target binomial(t,3) at least seven above the baseline leaves R=O(m²) and costs O(m^(2/3)) vertices. A prescribed L therefore fits in sqrt(8L)+O(L^(1/3)) vertices at an **exact tetrahedral count** while attaining the square-capacity leading term.

To store *every pair* of an arbitrary labelled contact graph on m points, put one fixed spacer between successive data pairs. Orient each spacer's arcs to data pairs according to spine order, never prescribing an individual arrow of a data square. Then all binomial(m,2) squares are free and store the graph's full labelled adjacency, or independent biased coin outcomes. The same calibration lemma works with the new baseline; the triangle count remains bit-independent. This works in particular for an already given planar unit-distance configuration (use its actual contact bits); it neither realizes arbitrary graphs geometrically nor proves their colorability. Pollock's tetrahedral readout and this stored contact graph are genuinely independent.

## 3. A separate tape invisible to all unlabelled invariants

A five-vertex module has square 0→1→2→3→0, fixed diagonals 0→2 and 1→3, and a fifth vertex z with {2,3}→z→{0,1}. It is regular and has five triangles. Reverse the square. The involution (01)(23) fixing z identifies the two states, and the fixed word 0,2,z,1,3 works in both. Ordinally join L modules to form T; put T in the three-block gate x→y→T→x. For module i the Hamilton word starts 0,2,z there, follows all later modules, goes through x,y, traverses all earlier modules, then ends 1,3 in module i. All modules other than i use their fixed words. The closure is 3→0 in module i and reverses with its square. This gives L independent bits on 5L+2 vertices and all 2^L boards are isomorphic by products of the local involutions. Thus they have the same ordinary Hamilton-path count, cycle zeta, and counts of every unlabelled subtournament, despite all the designated closure switches.

The gate adds exactly |T| triangles: each uses x,y and one vertex of T. The result before calibration has 10L triangles. A filler in the ordinal chain now has weight C3(C)+|C| (singleton 1, cyclic tripartite gadget b³+3b). Greedy cube subtraction gives every nonnegative correction R in O(1+R^(1/3)) extra vertices, so calibration to the next tetrahedral value is also possible here, without destroying isomorphism. This is a complement to the dense construction, not a quadratic-capacity claim for full isomorphism hiding.

## 4. What remains visible on the dense board, and an ordinary +2 witness

For paired core adjacency A use the normalized sum and difference coordinates of each pair. In that basis, with B having skew signs ±1 from the checkerboards,

    A = [ J−I/2    −I/2  ]
        [   I/2    B−I/2 ].

The outer singleton/spacer/filler and portal vertices see the two members of a data pair identically (the spine endpoints are the source and sink, not data vertices), so extending the board couples those vertices only to the sum channel. The trace-four difference between two choices is exactly tr(B^4)−tr(B'^4). Indeed a mixed block word using the difference channel must enter and leave, consuming at least two of its four steps. The two couplings are scalar multiples of I for the paired sum channel, so the only possible variable traces of such mixed words are tr B and tr B², both constant. In the pure difference block tr B³ vanishes and tr B² is constant as well. Since directed closed walks of length 4 in a tournament have distinct vertices, the difference in the number of directed four-cycles is one quarter of this trace difference. For m=4 with all upper signs −1, changing just B_(1,3) and its negative counterpart gives tr B^4=68 versus 36, a difference of eight four-cycles, retaining the tetrahedral calibration. Thus score and triangle are not a substitute for the full route data; the denser code makes information visible already at length four.

On the other hand there is a small closure move that retains even the literal number of four-cycles and changes the ordinary Hamilton count by two. Use directed outgoing masks on vertices 0,…,4:

    (14,20,24,18,1)   →   (22,12,24,17,2).

Reverse 0→3→1→4→0, off the frame 0→1→2→3→4. The closing bit goes from present to absent. The two boards have the same labelled outdegrees (3,2,2,2,1), four triangles (a tetrahedral value), and three directed 4-cycles. They have 3 versus 2 directed Hamilton cycles, and **15 versus 13 ordinary Hamilton paths**. This is a literal score-neutral +2 move in the reverse direction.

There is an unbounded extension. Replace vertex 2 by a transitive chain of k≥1 clones. Clone arcs to each other outside vertex are uniform and unchanged by the switch. The same four physical arcs still reverse, the same frame (with the chain replacing 2) remains a path, and both triangle counts are 2+2k: the four nonclones have two directed triangles and a directed triangle can use at most one clone. Hence k=binomial(4r,3)/2−1 gives tetrahedral counts for infinitely many r≥1. The ordinary path counts are

    2·3^k + 5·2^k − 1       and       2·3^k + 4·2^k − 1.

For any path, clone runs are transitive and each pair of consecutive runs needs at least two distinct nonclones between them, from a clone out-neighbor to a clone in-neighbor. Thus there are at most three runs. For a fixed outside skeleton with j runs there are j!S(k,j) ordered nonempty allocations of the k clone labels, each uniquely sorted within a run. Each count on k≥1 is therefore in the span of 1,2^k,3^k. The certificate at k=1,2,3 is (15,37,93) versus (13,33,85); interpolation gives the formulas. The difference is 2^k, not a uniform +2. This distinguishes hiding a closure bit entirely, varying a cyclic count, and forcing an exact ordinary path response.

Run node replay.js for the literal +2 witness, the clone calculation, score and path preservation, the trace-four difference, and two calibrated tapes.
