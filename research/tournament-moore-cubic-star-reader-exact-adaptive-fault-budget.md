# From the odd cycle to Petersen: an exact one-fault edge-reading law

Motivated by the [hidden merger scale bit budget](https://github.com/eliottcassidy2000/math/blob/e3346d3d4650a495406b4431989df251f8d3fea3/research/collatz-hidden-scale-adaptive-one-bit-error-exact-budget.md), ask what changes when one physical query is shared between two possible marks. This is a separate geometric model, not a claim that the existing literal Collatz cells already supply these shared queries.

Let X be a simple n-vertex graph. There is either no marked vertex or one marked vertex. Query an edge once and read 1 if it touches the mark, else 0. At most one answer can be wrong, and no edge may be read again. Detection means no mark versus some mark; location includes its vertex. A nonzero codeword is the incidence vector of its vertex's star.

**Theorem.** If X has a spanning 2-factor and minimum degree at least three, detection and location both have optimal worst-case adaptive cost **n+2**. For a cubic graph under these hypotheses the fixed cost is **3n/2**, so the saving is exact. An odd cycle alone cannot correct a single error even after reading every edge.

## Why feedback needs n+2

Follow the transcript with every answer zero. Each vertex must have at least two queried incident edges when the algorithm stops, since with only one such edge a true mark could still be hidden by one error. Thus at least n edges are queried. As soon as every vertex has two reads the all-zero branch may stop.

If this first happens at step n, the queried edges form a spanning 2-factor. Just before the last edge uv, each of u and v has exactly one queried incident edge. Change only the last answer from zero to one. Now there are three viable worlds: no mark, a mark at u, and a mark at v, and in each the error is spent. No single remaining edge covers *both* u and v, because the unique edge uv has already been used. To certify no mark requires two more queries, so n+1 cannot suffice.

If the all-zero transcript instead first stops at n+1, at least one endpoint of that last edge had exactly one prior read. Change that last answer to one again: no mark and a mark at that endpoint are both viable, and there is no remaining budget. If the all-zero branch is longer, the claimed lower bound already holds.

## How to attain it

Read the n edges of a spanning 2-factor. With zero ones there is no mark. With precisely one 1 on edge uv, only null, u or v remains possible. In each case the error is already used; test a separate nonfactor edge incident to each endpoint. These are distinct and cannot join u and v. With two ones the factor transcript equals a unique true star on that factor, since changing at most one bit cannot turn one weight-two word into a different weight-two word (the null word would require two errors). With three ones, only vertices incident to two of those three edges are candidates. There are at most three; any two of them are adjacent by a factor edge, since two disjoint two-edge stars would need four edges. Thus no nonfactor query touches two candidates. At most two such probes locate the true one. A larger number of reported ones is impossible. This gives n+2 also for location.

For a fixed bank, every vertex needs at least three queried incident edges, since its star must have Hamming distance >=3 from null. In a cubic graph this forces every edge. Distinct full stars have distance either four (adjacent vertices) or six (nonadjacent), so the same bank locates the mark as well. On a cycle a true star has distance two from null, giving an ambiguity even when all edges have been read; adaptive ordering cannot remove a full-transcript ambiguity.

## The exact geometry and the analogy's boundary

The smallest triangle-free degree-two diameter-two Moore graph is the pentagon; the analogous cubic graph is Petersen. In the second model, take the ten 2-subsets of five labels, adjacent when disjoint. Distinct nonadjacent vertices have exactly one common neighbor, the complement of their union; adjacent vertices have none. Thus the degree-two root layers have 1+2+2=5 sites, and the cubic layers have 1+3+6=10. Petersen has a spanning 2-factor consisting of the outer and inner pentagons, with one matching edge per vertex as the third incident read. So the pentagon does not solve the one-error problem, whereas Petersen costs **15 fixed versus 12 adaptive**. A triangle itself is also degree two and fails the error test; the pentagon enters from the girth-five Moore extremum, not because any arbitrary extra vertices improve a reader. Per vertex the two cycle checks and the matching check play the roles of the two preinstalled locator reads and a third conditional check in the hidden-scale model. They are now deliberately shared between adjacent candidate marks.

There is a literal Pythagorean metric in these edge masks: squared Euclidean distance is Hamming distance. For nonadjacent cubic vertices the masks are orthogonal, so their squared difference is 3+3. Adjacent masks share exactly one edge and the squared difference is 3+3−2. This is precisely the distinction between independent read supports and a shared physical query. It does not turn the primitive Pythagorean triple tree into a Moore graph.

For arbitrary invisible vertex sets rather than one mark, the same edge read becomes XOR across the endpoints. Then the support is the graph cut, and the minimum distance up to complement is the edge-connectivity: an odd cycle still gives only 2, while the Petersen graph gives 3. That is another exact dimension in which the extra branching buys one-error robustness. It is not the assertion that arbitrary cuts have the same adaptive n+2 budget.

The old 3G/2G hidden-scale budget is not contradicted: its physically available bit bands do not overlap. The model here shows exactly what new check would need to be implemented to obtain a geometric saving, and does not assert that a multiplication-table cell already implements it.
