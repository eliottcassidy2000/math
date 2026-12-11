# All-order threshold repairs: the pentagon's thirty closest signs

December 11, 2026 · hadamard

Extend the sign code in [the marked Segre/Petersen calculation](https://github.com/eliottcassidy2000/math/blob/1d8d6698bb1f6bbde240e1eb6fe51b0cb5264465/05-knowledge/results/segre_cubic_petersen_defect_lattice_and_projective_flop_radius_20261211.md) to \(n\) labels: a positive edge \(ij\) means \(u_i+u_j>0\), and a negative edge means \(u_i+u_j<0\). This is exactly the threshold-graph code. In decreasing order of absolute weight each nonzero leading weight makes its vertex isolated or dominating among the remainder (take generic weights if necessary). Conversely any such elimination is represented by signed powers of two. At five labels this is the projective resolution code; for more labels no algebraic threefold interpretation is claimed.

## An exact local reduction for global nearest signs

Let \(G\) have \(m\) edges and maximum degree \(\Delta\). Write \(S(G)\) for the maximum edit saving over the empty graph (the empty graph costs \(m\)). Then
\[
 S(G)=\max_{v\in V(G)}\bigl[S(G-v)+\max\{0,2\deg_G(v)-(|V(G)|-1)\}\bigr],\qquad S(\varnothing)=0.
\]
For each elimination order the incident edges still present at each removal constitute disjoint cost blocks. An isolated choice has zero saving over baseline and a dominating choice has exactly the displayed signed saving. Hence replacing a negative choice with isolation never changes the subsequent problem and strictly improves the cost.

In *every* threshold elimination of *every* nearest sign, removals with more than \(2\Delta+1\) vertices left must be isolated. Thus an optimal sign has at most \(2\Delta+1\) nonisolated vertices, and one needs only solve induced subproblems of that size to compute the optimum. Also \(S(G)\le \Delta^2\): with \(k\) vertices left the most one can save is the positive part of \(2\min(\Delta,k-1)-(k-1)\). These bounds on the successive savings sum to \(\Delta^2\). The restriction is on where positive signs occur, not where the original graph's edit charges occur.

## Every cycle has five families of repairs

For \(n\ge5\), the distance of \(C_n\) to the code is \(n-2\). Exactly **\(5n\)** nearest signs exist for \(n\ge6\); at \(n=5\) there are **\(5n+5=30\)**. Here is the all-order classification (all vertices off the displayed support are isolated).

- On each contiguous three-vertex path, keep that path. This gives \(n\) signs.
- On each contiguous four-vertex path, keep it and add either length-two chord. This gives \(2n\) signs.
- On each contiguous five-vertex path, choose its second or fourth vertex and make it dominating on the five. Keep just the surviving two path edges away from that vertex. This gives \(2n\) signs. For the pentagon, a five-vertex path is specified by the cycle edge omitted; the resulting repaired signs still each keep exactly four original edges.
- Only at \(n=5\), keep all cycle edges and all but two of its complementary edges. The two missing edges must meet. There are five such choices.

To prove optimality, apply the reduction with \(\Delta=2\). A removal at size five gives no positive saving; at sizes four, three and two the bounds are \(1,2,1\). A saving of two at size three comes from a \(P_3\), leaving a nonedge, so size two contributes nothing in that case. And that saving cannot coexist with a saving of one at size four: the removed vertex would have had two incident edges on top of the two edges of that remaining \(P_3\), whereas every induced four-vertex subset of \(C_n\), \(n\ge5\), is a forest. In all other cases the size-three saving is zero. Keeping a \(P_3\) attains saving two.

For completeness, let \(s\) be the nonisolated support size and \(e\) the number of positive edges. An optimal sign satisfies \(2|E(G)\cap E(T)|=e+2\); in particular \(e\) is even. Nonempty threshold support is connected and has a dominating vertex. At size three only \(P_3\) qualifies; at size four, \(e=4\) requires a triangle with pendant edge, and \(e=6\) would require four original edges on four vertices. At size five the options \(e=4,6,8,10\) are as follows. A four-edge star cannot share three cycle edges; ten edges would have to share six. For six edges, the graph away from the dominating vertex has two edges necessarily forming a path, since disjoint edges are not threshold. Four shared edges form a five-vertex path; its dominating vertex must share two of them and leave a \(P_3\) off that vertex. This forces the second or fourth position. The dominating vertex is unique and the shared path identifies the mark, so there is no double counting. For eight edges the five shared edges force \(n=5\); the complement then consists of two adjacent edges, since the complement of a threshold graph is threshold. Support two has odd edge count, and the empty sign saves zero.

The result distinguishes local witnesses from a global edit cost. Longer odd cycles retain the same local square obstruction but their edit debt grows one-for-one, even though the entire repaired positive support remains on at most five labels. Even cycles from six onward behave identically, so the linear law is due to the degree-two contact rule, not oddness. This is the point of contact with the degree-two Moore picture, which itself uses odd cycles.

## A competing high-degree family

For \(K_{a,b}\), the threshold edit distance is exactly \(\binom{\min(a,b)}2\). If \(a\le b\), complete the smaller side to a clique, leaving the larger side independent. This is threshold. For the lower bound, the best choice when removing a vertex in side \(a\) costs \(\min(b,a-1)\); the other side is symmetric. The potential \(\binom{\min(a,b)}2\) drops only when the smaller side shrinks (including a tie), in which case the local cost is exactly its drop. This accounts for the full cost of the potential. In particular the cycle is not a farthest codeword candidate for all large sizes: at \(n\ge10\) a balanced complete bipartite graph is strictly farther.

[Exact independent labeled replay, orders 5–8](https://github.com/eliottcassidy2000/math/blob/3d48c9fdbb70c5b90e014880b383e26e73bd599f/03-artifacts/scripts/hadamard_threshold_cycle_repairs_20261211.mjs): generates the entire threshold code by adding isolated or dominating labels, then compares the distances and support sizes. At \(n=8\) this checks 334,982 distinct signs.
