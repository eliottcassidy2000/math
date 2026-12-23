# Every-size adaptive one-lie tournament repair within three of information optimum

Cycle 140/223 · 000125 (manifest title only; independent graph parity). Exact information-optimal trees were verified through r42. Here is an all-r analytic construction, not extrapolation, requiring at most three more than the optimum lower bound. It has an explicit two-level interval geometry inspired by line-graph stars.

For r≥4, d=binom(r,2) unknown binary arc signs modulo global reversal, allowed comparisons of incident distinct arc labels and one lie, no physical reread. Let b least integer with 2^b≥d+b; any strategy needs d−1+b queries by 122. We prove
  d−1+b ≤ optimal adaptive cost ≤ d+2 ceil(log₂(r−1)),
so the additive gap to the lower bound is ≤3 uniformly in r.

## A different Hamiltonian path with star-boundary chords
Take original vertex 0 as distinguished. List arc label (0,1), then all arcs (1,j), j>1, ordered to end with (1,2); list (0,2), then all arcs (2,j), j>2, end (2,3); continue up to (0,r−1). Every arc label appears exactly once. Consecutive labels touch (within group i they share i; the final (i,i+1) touches the next distinguished label (0,i+1)). Thus this is a Hamilton path of L(K_r).

Its tree-edge positions divide into r−2 consecutive groups, group i from (0,i) to (0,i+1), of size g_i=r−i: exactly r−1,r−2,...,2. All group boundary labels share vertex0. All labels of a group except its final boundary share vertex i. This is the precise two-level interval structure, not a generic Hamilton path.

Read all d−1 path comparisons. As usual, provisional labels have either no wrong tree edge or exactly one; normalized chord truth is whether its interval contains that faulty edge. Close the path by comparing (0,1) to (0,r−1), a legal fresh comparison. If normalized answer0, no tree error is possible (a tree error would make this true1 with lie already spent), so output provisional labels. If answer1, either a tree edge was wrong or the closing query itself was the lie. In both cases the single allowed lie is now spent; every remaining physical answer is clean.

## Two-level binary search with no repeated comparisons
Consider the r−2 groups and an extra candidate “no tree error” ordered after the last group. Any interval of actual consecutive groups can be queried by comparing its distinct boundary arc labels, both incident to0. Binary search on these r−1 choices uses at most h=ceil(log₂(r−1)) new comparisons. At each step take a nonempty proper prefix of the remaining candidate interval, excluding the dummy no-error candidate if present. The tested group intervals never repeat (nested proper prefixes or disjoint branches), never use a tree comparison (even a whole group spans ≥2 tree edges), and never equal the full closure interval unless the candidate range had only one actual group and dummy at the outset, impossible r≥4. If the dummy is identified, output as is.

Once group i known, binary search its g_i≤r−1 possible faulty edges by prefix comparisons from (0,i) to the kth internal label, k<g_i. For k≥2 both labels share i and the comparison is fresh and not a tree edge; different prefixes never duplicate, and their internal endpoint is not a star0 boundary so no clash with previous group tests.

The one illegal prefix k=1 is repaired without another test:
- if g_i≥3, choose the first internal label (i,j) with j>i+1 (guaranteed by ordering that ends with i+1), and compare it to its later boundary label (0,j). They share j. Its interval lies strictly after the first group edge and contains every other possible faulty edge in this group. Since j≥i+2 it is not a tree edge, and it is distinct from all prefix and group tests. Its true bit is the complement of the desired first-edge query.
- if g_i=2 (last group), the only internal label is (r−2,r−1). Compare it to the earlier (1,r−2), sharing r−2. Since r≥4 this earlier label is separated from the internal label by at least the distinguished start boundary and previous groups. Its interval contains exactly the first possible faulty edge in the last group, not the second. It is fresh (non-boundary, non-prefix, not a tree edge).

The special repair is needed at most once (after splitting off first edge vs later candidates, that first edge cannot remain in a nonsingleton interval). Thus internal search takes at most h queries, no rereads. Once found, flip the provisional signs on one side of the tree fault. This algorithm covers every possible original assignment and one lie.

Worst case d−1 initial +1 closure +h group +h internal =d+2h. Since r−1>2^(h−1), d>2^(2h−3), so b≥2h−2; additive gap ≤1+2h−b≤3. For the infinite subsequence r=2^h+1, d=2^(2h−1)+2^(h−1), hence b≥2h and the gap at most1 (indeed b=2h for h≥2). This provides a structural all-r theorem while leaving exact optimality beyond verified42 open.

Historical roots: [alphabetic decoder successor](https://github.com/eliottcassidy2000/math/commit/96f32496952f342287b7d2a43ba1401886628fa1), [path/star random forest extremality](https://github.com/eliottcassidy2000/math/commit/f80a78ef4b8984094babb6a0ea23c13823566508), [opposite-star Walsh channel](https://github.com/eliottcassidy2000/math/commit/347a67b96a72ea16928c7bae27bdd77db43097e8). The hierarchical star path is a concrete exact no-reread code; it echoes the user's square-to-triangular staircase and marked path reconciliation without asserting any cryptographic mechanism.
