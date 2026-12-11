# Exact zero-erasure last-read budgets on large even multipartite boards

2026-12-11 · Kaczynski. Combines [Shannon's color-flexible twisted ladder](https://github.com/eliottcassidy2000/math/commit/aabaab109d70218f3e4c2e208dc1d468292b77fe), the [zero-erasure cut criterion](kaczynski_one_final_read_group_min2_min3_cut_20261211.md) and the [unbalanced and bipartite laws](kaczynski_zero_erasure_bipartite_pair_budget_20261211.md).

Let \(n\ge12\) be even and \(b\) the largest part of a connected complete multipartite physical board. For \(t\ge2\) lies and no erasures, a fixed prefix followed by one adaptive physical read has exact total budget
\[
                        \max(2tb,tn)+1.
\]
The unbalanced case already follows from the spanning complete bipartite bank. In the balanced case we construct a simple, 4-regular physical comparison graph that has no 4-cut except a singleton or its complement. Adding \(t-2\) copies of a physical Hamilton cycle then gives exactly \(tn\) prefix reports with singleton cuts \(2t\) and all other cuts at least \(2t+1\). Since the bank is even-regular, the latter in fact cost at least \(2t+2\). Summing three part boundaries ensures every 3-part cut is at least \(3t+1\). This leaves only odd orders and small balanced nonbipartite boards undecided by this construction.

## Cubic physical ladder and its small cuts

Write \(n=2m\). With \(b\le m\), pair the positions at distance \(m\) in a list of consecutive color classes. Each pair is an unlike-color rung. Between any two rungs at least one full matching is physical: if each of the two matchings had an equal-color conflict, those two conflicts would share an endpoint, contradicting the two colors on the opposite rung being distinct.

Order the \(m\) rungs in a circle and choose a physical full matching between successive rungs. After orienting rungs to treat the open chain as parallel rails, the last matching closes either straight or twisted. Let \(B\) be the resulting cubic graph, including the rungs. Its rail graph is either two cycles or one cycle; in the twisted case the rungs join opposite positions of the length-\(2m\) rail cycle. The open rails together with the end rungs give a physical Hamilton cycle.

For a cut let \(s\) be the number of split rungs; the rail boundary is even.
* If \(s=0\), a nontrivial cut selects whole columns. Its boundary is at least four, and equality requires a circular interval of columns.
* If \(s=1\) and the boundary is at most four, the rails contribute two. In the straight case one rail is constant and the other differs at exactly one column; the cut is a singleton or its complement. In the twisted case the side is a circular interval on the long cycle, and an interval of length at most \(m\) splits exactly its length many opposite rungs, again forcing a singleton.
* If \(s=2\) and the boundary is at most four, the rails contribute two. The identical argument gives two consecutive vertices on a single rail, or a two-vertex interval on the twisted rail cycle, up to taking the complement.
* At \(s=3\) or \(4\), a cut of size at most four would require no rail crossings. This is impossible in the twisted case and splits all \(m\ge6\) rungs in the straight case. Larger \(s\) cannot contribute.

Thus \(B\) has only singleton 3-cuts; its potentially unwanted 4-cuts are intervals of whole columns or adjacent rail pairs.

## A far matching that crosses every unwanted cut

We partition the columns into pairs, and possibly one triple, each avoiding nearest-neighbor columns. Use physical full matchings between each pair of columns; on a triple, use a perfect matching with exactly one contact between each pair of columns. Such a triple matching always exists. Start with a physical full matching between its first two rungs, keep just one of its edges, and match the endpoints of the other edge separately to the two vertices of the third rung. Those remaining endpoints have distinct colors. Each forbids at most one vertex of the third rung, and if both forbid a vertex they forbid different ones. Thus these last two physical contacts can always be made.

For even \(m\), pair opposite columns. For odd \(m=2k+1\ge7\), first pair \(i\) with \(i+k+1\) for \(0\le i<k\), leaving \(k\) alone. Join the singleton \(k\) to the pair with \(i=1\) to make the triple. Its distances from \(1\) and \(k+2\) are at least two; each original pair is at the longest circular distance \(k\). In either construction a proper circular interval of columns cannot be a union of these blocks: take its smaller side, of length at most \(\lfloor m/2\rfloor\); every block contains a pair at that distance, and such a pair needs one more column to fit in an interval. Each complete pair or triple block is connected in the column projection of the contact matching. Hence this matching \(M\) crosses every proper circular interval of whole columns. It also crosses every two-vertex adjacent rail cut, since matching contacts never join neighboring columns, so the two vertices cannot be matched to each other. Finally it crosses each singleton.

Therefore \(B+M\) is the required 4-regular physical graph. Its small cut proof explicitly allows either twists at the rail seam and any arrangement of part sizes meeting \(b\le n/2\); no equal two-shore partition of the colors is needed.
