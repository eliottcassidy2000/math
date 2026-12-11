# Complete multipartite last-read budgets with at least two lies and no erasures

2026-12-11 · Kaczynski. Completes the [even multipartite ladder](kaczynski_zero_erasure_even_multipartite_ladder_20261211.md), [bipartite exceptions](kaczynski_zero_erasure_bipartite_pair_budget_20261211.md), and [2-cut / 3-cut criterion](kaczynski_one_final_read_group_min2_min3_cut_20261211.md).

For a connected complete multipartite physical board on \(n\ge2\) vertices with largest part \(b\) and \(t\ge2\), the exact budget for a fixed prefix and one adaptive last pair query, with no erasures, is
\[
                \max(2tb,tn)+1+\Delta.
\]
The following are all the positive values of \(\Delta\), describing the part sizes when needed. All unspecified cases have \(\Delta=0\).

| Board | Condition | \(\Delta\) |
|---|---|---:|
| \(K_3\) | all \(t\ge2\) | 1 |
| \(K_4\) | \(t=2\) | 1 |
| diamond \((2,1,1)\) | all \(t\ge2\) | 1 |
| square \((2,2)\) | all \(t\ge2\) | 2 |
| \(n=5,\ b=2\) | \(t=2\) | 1 |
| \((2,2,1)\) | \(t=3\) | 1 |
| \(n=6,\ b=3\) | \(t=2\) | 1 |
| \((3,3,1)\) | \(t=2\) | 1 |

The result holds over any nontrivial group. Unbalanced boards already follow from the spanning bipartite construction. The singleton cut lower bound is \(tn\) in the balanced cases.

## Extending a 4-regular bank through one new vertex

Call a simple physical 4-regular bank clean if all 4-cuts are singletons, allowing complements. For the two small intermediate orders also allow at most one additional unordered tight split, with both sides of size at least four. Either type obeys the required 3-cut bound seven at every order at least eight: a tight 3-part partition would require three tight part boundaries, and with at most one nontrivial split and sides of that split at least four, no such partition exists.

Suppose the old bank has \(N\) vertices. Let \(S\) be the old vertices in colors different from a new vertex \(v\), and suppose \(|S|-|S^c|\ge4\). There are at least eight internal edges of \(S\): subtracting the degree sums over \(S\) and \(S^c\) gives \(2(e(S)-e(S^c))\ge16\). Select two disjoint such edges and replace each by a two-edge path through \(v\). If there is one old exceptional tight split, require one selected edge not to cross it: at most four edges of \(S\) could cross it, so a noncrossing edge exists. Given any first edge in \(S\), at most seven old edges meet its two endpoints, hence a disjoint second edge exists. The new graph is simple, legal and 4-regular. Any cut splitting the old vertices is no lighter than its old cut. An old singleton can only remain a tight singleton: putting the new vertex on its singleton side makes a two-vertex cut of size at least six by simplicity. The old exceptional split, if any, can lift to at most one new tight split, since the new vertex cannot move to the opposite side of a replaced edge with both endpoints on one side while keeping cut weight four. A clean bank thus stays clean; the relaxed case stays of the same prescribed form.

For an odd balanced target \(n=2m+1\ge13\) remove one vertex in a smallest part, whose size is at most \(m-1\) since there are at least three parts. The even \(2m\)-vertex residual board has the clean bank from the ladder theorem. The unlike set satisfies the insertion hypothesis. For \(t>2\), add \(t-2\) copies of a physical Hamilton cycle; the existing shorter cycle for the residual board can acquire the new vertex by inserting it along an edge in the unlike set (that set has size exceeding half the cycle). Each extra cycle crosses each 2-cut at least twice and each 3-part partition at least three times.

At \(n=8\), use the even ladder with four rungs and match opposite columns. The only possible additional tight split in the proof is the partition into the two straight rails (it splits four rungs and crosses no rail edge); both sides have size four. At \(n=9,10,11\) repeatedly use the smallest-part insertion with \(|S|-|S^c|\ge4\). At order ten when a part of size five exists, use the clean \(K_{5,5}\) bank instead. Otherwise the removal from a smallest part leaves a balanced preceding board, and the same is true for nine and eleven. The unlike bound follows from smallest part size at most \(\lfloor n/3\rfloor\). Thus all orders at least eight achieve the degree bound.

## Below order eight

Orders two through four follow from the bipartite and unrestricted small-board calculations, except that the diamond can put weight \(t\) on the four cycle edges and add one copy of its diagonal. This gives \(4t+1\) prefix reports and every 3-cut weighs at least \(3t+1\), because it omits at most one physical edge of weight at most \(t\). A prefix of weight \(4t\) would require degree \(2t\) at every vertex, forcing the diagonal to carry zero weight (the two nonadjacent vertices already account for all reports); then the alternating cycle weights are forced to be \(t,t\), and a 3-cut is tight.

At order five the complete board is already handled. If a part has size two, a 4-regular prefix at \(t=2\) would have to be simple (a doubled edge between degree-four vertices makes the 3-part cut separating those two vertices tight). But a vertex in that part has only three possible neighbors. The wheel \(K_{2,2,1}\) with three consecutive rim edges doubled gives eleven prefix edges, meeting the bound with one excess. Its apex has degree four, all rim vertices degree at least four, and every doubled edge meets one of the two middle rim vertices of degree five, so no two-vertex cut weighs four. This achieves all refinements. At \(t=3\) the wheel cannot have degree six everywhere with max edge weight two: it would force all edges incident with rim vertices to have weight two, giving the apex degree eight. Adding a Hamilton cycle to the eleven-edge bank attains sixteen, hence that single excess. For refinement \((2,1,1,1)\), give all contacts incident with the pair weight two, and the remaining triangle weight one; degrees are six and all edge weights at most two, meeting the criterion. For \(t=4\) the wheel with spoke weights two and rim weights three achieves degree eight with all edges at most three, so every two-vertex cut is larger than eight. Add cycles for higher \(t\).

At order six, a largest part of size three gives a spanning \(K_{3,3}\). Its exceptional excess at \(t=2\) is necessary in all refinements, because each vertex of that part has only three neighbors and a minimal degree-four bank would have to be simple. For \(b\le2\) use the spanning \(K_{2,2,2}\), the square of a six-cycle.

At order seven, \((3,3,1)\) needs one excess at \(t=2\): in a degree-four simple bank, all six vertices in the two three-parts would be forced to use all their contacts, giving the apex degree six. Use the full simple board with fifteen edges; each boundary on a side of size two or three costs at least six. For \(t=3\) use spoke weights one and the three \(K_{3,3}\) matching weights \(2,2,1\), giving degree six and nonsingleton cuts greater than six. For example a mixed triple contains at most four total internal edge weight, so its boundary is at least ten. Add cycles for higher \(t\). Every other balanced seven-vertex board refines \((3,2,2)\): a three-part can be left intact with the other four vertices grouped into two pairs; when all parts have size at most two, group a pair and one singleton (or three singletons) to make the three-part, leaving pairable parts. In \((3,2,2)\) use all edges from the three-part to the two pairs, and one matching between the pairs, giving a simple degree-four graph, whose cuts on two or three vertices are at least six. Adding cycles completes these cases.
