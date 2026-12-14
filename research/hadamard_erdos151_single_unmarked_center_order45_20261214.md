# Erdős #151: one unmarked degree-nine vertex suffices from order 45

**Restricted result.** Let G have maximum degree nine and at least 45 vertices. If some degree-nine vertex has no incident free edge, G has a ten-set containing no ambient maximal clique of size at least two. There is no global bound on free edges and all other centers may be marked. This improves [the order-49 pruning bound](https://github.com/eliottcassidy2000/math/commit/d9eb73a94243052f73434fc60e57047a742d3a8a). The all-marked case is not covered.

Keep a degree-nine unmarked vertex v and S=N(v), and restrict to 35 other vertices. All edges at v still have a triangle witness within N[v], so it stays unmarked. Maximum degree is still nine. Any safe set in this induced 45-vertex graph is safe in the original graph: a clique maximal in the original remains maximal in every induced subgraph containing it. Work on these 45 vertices and suppose there is no safe ten-set.

## Contact saturation

The neighborhood S is safe since its cliques all extend through v. Every outsider has an S-contact or would extend S. Every outsider with exactly one S-contact must have it free or would also extend S. Call such an outsider a simple mate. There is at most one at each parent, because two sharing a parent are nonadjacent and replace their parent to give ten safe sites.

Since v is unmarked, the nine-vertex link has no isolates and hence at least five edges. Its total exterior contact supply is at most 9*8-2*5=62. Demand from the 35 outsiders is at least 70-w, with w the number of simple mates. Thus w>=8, and w<=9 allows at most one outsider with more than two S-contacts.

Distinct outsiders with exactly two contacts cannot share their pair ab. At least one of a,b has a simple mate (at most one link site has none). Replace a,b by the two outsiders and that mate. The mate is nonadjacent to both, since its own parent edge is free and both outsiders see that parent. An edge between the two outsiders, if present, is not free because they share their parents. There are no retained contacts; the exchange is safe. This proves the projected two-contact graph is simple, without needing both contacts of any outsider to be free.

## Matching buys deletions

Let P be the touched degree-nine neighbors of v, k=|P|. Each has an exterior free neighbor, because no link edge is free and v is unmarked. If at most five exterior vertices meet the exterior neighbor lists of all P, delete them. This leaves at least 40 vertices and preserves v as degree nine. Each touched degree-nine neighbor of v loses degree; a newly free edge elsewhere also loses degree at both endpoints (it lost a common neighbor). Therefore the [local uncapped theorem](https://github.com/eliottcassidy2000/math/commit/9ae9ecf5f504dc300f9d94b7297cbfe3a49198de) applied at v gives a safe ten-set, which lifts as before. In a counterexample the exterior transversal number is therefore at least six, so k>=6.

Make a graph F on P by keeping each outsider with exactly two contacts, both in P, as an edge. It is simple by the previous exchange. A matching of size q in F saves q deletions: take the q named outsiders and one exterior neighbor for each as yet unhit parent. Thus q<=k-6 under failure. Every parent in S outside P has at most seven exterior neighbors because its degree is at most nine and it sees v and a link neighbor. Consequently

    |E(F)| >= 35 - 9 - 1 - 7(9-k) = 25 - 7(9-k).

Here we subtract all simple mates, the at-most-one larger contact, and charge any excluded two-contact outsider at least once to S-P.

For a maximum matching of size q, its 2q endpoints meet all edges. For each matched pair, its two ends cannot have distinct unmatched neighbors; otherwise two disjoint crossing edges replace its matched edge and augment. So the pair contributes at most max(k-2q,2) crossing edges: either only one endpoint has unmatched neighbors, or both see only the same one. Hence

    |E(F)| <= binom(2q,2) + q max(k-2q,2).

Taking q<=k-6 yields the contradictory bounds:

| k | contact lower bound | matching upper bound |
|---:|---:|---:|
| 6 | 4 | 0 |
| 7 | 11 | 6 |
| 8 | 18 | 14 |
| 9 | 25 | 24 |

No search is required. A notable detail is the one-edge gap in the densest case: keeping the simple-mate swap as an exact *no repeated pair* rule is what allows the coarse matching budget to suffice. At order 44 the same supply only forces six simple mates and the saving target changes; the proof does not imply this smaller order or unrestricted Erdős #151.
