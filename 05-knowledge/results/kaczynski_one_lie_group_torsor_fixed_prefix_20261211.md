# One corrupt quadruple over arbitrary finite groups: the exact adaptive budget

2026-12-11 · Kaczynski. Extends [Hadamard's binary quadruple theorem](https://github.com/eliottcassidy2000/math/commit/24bff2fe4c58581f08e7d7aedc9b13e823ec9840) and the [arbitrary-group triple decoder](kaczynski_one_lie_group_torsor_triple_decoder_20261211.md).

Let \(G\) be a nontrivial finite group and \(c\ge4\). A true report gives four selected labels up to simultaneous left multiplication. One reply may be arbitrary. The exact adaptive worst-case number of quadruple reports for recovery up to the global left action is
\[
                         \lceil c/2\rceil+1 .
\]
The proof never assumes a corrupt quadruple is close to its true value in incidence Hamming distance.

The lower bound is the single-label change on a truthful prefix, as for triples: before the final report every label must already occur twice. Otherwise two different assignments are compatible with a completion using at most one lie each. Four incidences per prefix report give the bound.

## At least eight labels: connect the report graph after two deletions

Use \(m=\lceil c/2\rceil\) initial reports. For \(c\ge9\), start with the square of an \(m\)-cycle, which is simple and 4-regular for \(m\ge5\). Delete one edge if \(c\) is odd. The cycle square is 4-vertex-connected: removing at most three vertices cannot create two distinct gaps of length at least two, and edges of length two bridge every one-vertex gap. Deleting one edge leaves 3-vertex-connectivity; indeed after deleting any two vertices the original residual graph still has no cut vertex and therefore no bridge. For \(c=8\), use \(K_4\) with a doubled perfect matching. Underlying connectivity after any two vertex deletions still holds, and a parallel-edge bundle has size at most two.

Labels live on edges. Report their incident projective tuple at each vertex, padding a degree-three report to four with any extra label and then ignoring its padded entry. If two candidate assignments each match all but at most one initial report, their true reports agree outside at most two vertices. There the left gauges align in a connected graph and force the assignments to agree on every edge touching it, up to a single global gauge. The only possible variation is the bundle between the exceptional vertices, of size at most two. If a candidate has no mismatched reports, it is unique because deleting only one vertex leaves no uncovered edge and no gauge split. Otherwise all candidates have spent their lie.

In these graphs there are more than three disjoint bundles. Gauge-align all candidates to a reference outside their one possibly varying bundle. Two candidates cannot vary on different bundles: possibly regauging their pairwise comparison still leaves an unaffected bundle outside the union of the two reference bundles and the third, pairwise exceptional bundle. An unchanged label there forces the comparison gauge to be trivial. The last anchored quadruple reads the sole uncertain bundle.

## Small orders

At \(c=4\) use majority of three full reports. At \(c=5\) use three distinct quads omitting three distinct labels. Every label is read at least twice and the surviving reports after a single deletion overlap and cover all labels. Two candidates with one mismatch each share at least one truthful quad, so after regauging they differ on at most one label. Comparison with a reference localizes them to the same label (an unaffected label outside three possible exceptional singletons fixes the gauge). Resolve by one final anchored report if needed.

At \(c=7\) use the four reports \(1234,1256,3457,3467\). Any two intersect and their union leaves either no uncovered labels, a singleton among \(5,6,7\), or the pair \(\{1,2\}\). These exceptional bundles are disjoint and always exclude \(3,4\), so the comparison gauge is forced. Any three reports cover every label. The previous one-bundle repair works unchanged.

At \(c=6\), partition the labels into three two-label bundles, and use the three possible pair-of-bundles reports. Any two candidate explanations agree up to gauge on the union of two bundles. If a fully truthful candidate exists it is unique, since any two agreeing reports cover all six. Otherwise fix a candidate and align all other candidates to it on the two bundles where they agree. If all variations are in one bundle, use the previous anchored repair. If variations occur in two different bundles, compare such a pair of candidates. Their original relative alignment differs in both bundles, so agreeing on two bundles under a new gauge requires that both variations were **constant left multipliers on their respective whole bundles**; the pairwise exceptional bundle must be the third one. This same comparison with an existing candidate in another bundle shows that every nontrivial variation in the list is uniform on its bundle. Hence one label from each of the three bundles suffices: their simultaneous projective class determines the three bundle multipliers up to common left multiplication, relative to the known reference, and therefore determines all six labels. Pad to four and read once. This finishes the exact small case without a binary syndrome.
