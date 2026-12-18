# Planar Petersen repairs that keep every vertex and lose no bridge protection

[The planar deletion census](https://github.com/eliottcassidy2000/math/blob/b649aaa66099779a7954438293d84d63f384e8ab/research/hardy-petersen-minimal-planar-deletion-sets-and-reliability.md) proves that every four-edge deletion is planar. But a planar drawing may preserve neither connectivity nor the ability to lose one more edge without disconnecting. On the same ten marked vertices, the numbers of deletions giving a **planar, connected, bridgeless graph** are
```
number deleted  0  1   2    3   4  5 or more
good sets       0  0  60  145  60     0
```
Every positive case has a plane integral drawing: it contains one of the earlier marked pair or triple repairs as a deletion subset, so restrict that already integral plane drawing to the surviving edges. This does not require [the general Hexagon preprint theorem](https://hexagonmath.org/2612.03660v1).

Under uniform deletion of exactly three edges the probability is 29/91, versus 89/91 if planarity alone is asked. Under uniform deletion of exactly four it falls to 4/91, even though all four-edge deletions are planar. For independent deletion probability p, the joint reliability is exactly
```
60 p²(1−p)^13 + 145 p³(1−p)^12 + 60 p⁴(1−p)^11.
```
It is not a monotone property of the deletion set.

## A hand count

A connected bridgeless spanning subgraph of a cubic graph has minimum degree at least two, so every allowed deleted set must be a matching. In Petersen, a matching of at most four edges always leaves the graph connected. Indeed, any disconnected graph of minimum degree at least two and girth at least five on ten vertices must consist of two five-cycles, with no internal chord possible. With at least eleven surviving edges there must be an edge between the cycles. If a bridge survives, the two sides of that bridge must each contain a cycle (a tree component on one side would supply a non-bridge endpoint of degree one). Again the two sides must be five-cycles with no chords, so this can happen only when eleven edges remain. Thus two- or three-edge matchings preserve connectivity and leave no bridge.

For two deletions the 60 planar pairs are disjoint and so all qualify. For three deletions every matching is planar by the earlier census: pairwise-failing triples are either all three edges at a vertex (not a matching), or all three edges with the same omitted label (planar). There are 15 disjoint pairs of the same omitted label, 60 disjoint pairs of different omitted labels, and their four endpoints induce respectively two and three edges. Consequently 5 or 6 Petersen edges avoid those endpoints, and the matching count is (15·5+60·6)/3=145.

A four-edge matching leaves precisely two unmatched vertices. If they are adjacent, that edge is a bridge: extending the matching by the edge leaves the complement of a Petersen perfect matching, namely two five-cycles. Conversely the bridge characterization above implies those two unmatched vertices must be adjacent. If the unmatched vertices are nonadjacent, the repair is bridgeless and planar. There are 30 such unordered pairs. Fix 12 and 13 in the duad model: the only two matchings on the remaining eight vertices are
```
14–25, 15–34, 23–45, 24–35
14–35, 15–24, 23–45, 25–34 .
```
This is a direct partner check (23 has only 14,15,45 available; fixing its partner leaves respectively zero, zero, and two completions), and label permutations act transitively on nonadjacent pairs. Therefore 60 qualify. Five deleted edges would have to form a perfect matching, but Petersen has no Hamilton cycle, so its complement is disconnected. More deletions force a surviving vertex of degree at most one.

## The last two cores record different integer flow data

In either nonadjacent representative, suppress the eight degree-two vertices to three parallel paths of lengths 2,3,6. The two matchings are interchanged by swapping labels 4 and 5. The successful repaired graph is a theta graph with that marked length triple. Using the path of length two as common reference, its integral cycle Gram matrix has diagonal 5,8 and off-diagonal ±2. Its determinant is 36, and its Smith factors are 1 and 36. A four-edge matching with adjacent unmatched endpoints instead leaves two five-cycles joined by a bridge: flow through the bridge is zero, and the two cycle coordinates have Gram matrix diag(5,5), determinant 25, with Smith factors 5 and 5. Thus merely counting surviving edges or cycle rank (both have rank two) does not recover the integer flow geometry. These are unit-edge circulation weights in the sense of the [archived two Kuratowski exits](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md), not Euclidean segment lengths.

An exact enumeration of all 32,768 deletion subsets independently uses the prior planarity test and a reachability test before and after each surviving single-edge deletion. The planar connected counts for deletion sizes 2 through 6 are 60, 445, 1,230, 2,172, 2,000 (the last count is all spanning trees). It yields the bridgeless counts above. This is a distinction between two graph repair guarantees, not a statement about the number of Pollock summands.

## Sequential stopping rather than a batch of fixed size

If edges are exposed uniformly without replacement and we stop as soon as the surviving graph is planar, connected and bridgeless, the probability of ever stopping successfully is 57/91. A successful first pair has probability 60/105=4/7. A failed first pair that meets at a vertex makes one vertex degree at most one, which can never be repaired by more deletion. The only other failed first pairs are the 15 disjoint same-label pairs. For such a pair, exactly five of the remaining thirteen edges avoid both endpoints of both deleted edges, and all five complete a successful three-edge matching. If that third edge instead meets an already used endpoint, the degree failure is again permanent. Thus the successful stopping law is 52/91 at step two, 5/91 at step three, and zero later; the remaining 34/91 never succeeds. This is not the procedure that stops on planarity alone.
