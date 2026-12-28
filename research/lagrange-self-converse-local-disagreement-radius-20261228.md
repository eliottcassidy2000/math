# A sharp local relabeling scale in planted self-converse tournaments

Let σ be a fixed involution with at most one fixed vertex on n sites. Choose a uniform tournament T for which σ is an anti-automorphism. Its independent fair bits are the orbits of unordered edges under σ. For a permutation π, Dπ has edge ij exactly when T(i,j) differs from T(π(i),π(j)). Set R=min over π≠id of the maximum degree of Dπ. Then, with probability 1−O(n⁻⁴),

    R = n/2 + O(sqrt(n log n)).

In particular the maximum per-vertex arc-edit budget for which distinct labeled edits of T always have distinct isomorphism types is n/4 + O(sqrt(n log n)), with high probability. These are statements under the planted law, not a Hamilton-count result or a claim about rare-event exponents at fixed edit radius.

## All permutations at once

For π with moved set M of size k≥2, let S be the sum of Dπ-degrees over M. For each i in M, the comparison for j≠i is fair if the edges ij and π(i)π(j) involve different orbit bits. If they depend on the same bit, the comparison is forced. The only way to be forced equal is (π(i),π(j))=(σ(j),σ(i)): the identical ordered edge is impossible since i moves, and reversing the edge, or applying σ in order, instead forces disagreement. Thus at most one comparison at i is forced equal, and E[S]≥k(n−2)/2.

Every edge used meets M, which π preserves, so there are at most kn independent bits. Each bit can change at most four unordered edge comparisons: at most two as input and two as image. Each comparison contributes at most two to S. McDiarmid's inequality therefore bounds the chance S falls k u below its mean by exp(−k u²/(32n)). With u=sqrt(96n log n), the union bound over at most n^k permutations for each k gives sum_{k≥2} n^(−2k)=O(n⁻⁴). The key is concentrating the total over moved rows, not applying a single-row tail to n! permutations.

## Sharpness and actual isomorphic edits

Transpose one σ-pair a,b. On each other σ-pair the two comparisons of rows a and b coincide, are fair, and are independent of all other such pair comparisons. At a fixed vertex (if any) they necessarily disagree. Thus the number q of exterior vertices where the rows differ is f+2Bin((n−2−f)/2,1/2), with f=n mod 2. The discrepancy has degree q+1 at a and b and at most two elsewhere. A binomial tail gives the matching upper estimate at failure O(n⁻⁴).

If two edited boards T^E and T^F are isomorphic via a nonidentity π and both edit graphs have degree ≤r, then Dπ lies in the union of the two aligned edit graphs and has degree ≤2r. Hence 2r<R guarantees injectivity. For the upper bound, for each of the q exterior discrepancies, make the two rows agree by flipping precisely one of the two incident arcs, distributing the flips as evenly as possible between a and b. Do not flip ab. The resulting board U and its transpose by (a b) are distinct (they disagree on ab) and isomorphic. U uses at most ceil(q/2) edits per vertex; its transpose uses at most ceil(q/2)+1 relative to T. This shows the radius is sharp even for a genuine collision, not just a near automorphism.

The forced-bit expectation bound was also checked exhaustively at orders 3–6 (596 planted boards, comparing every nonidentity permutation at each order).

## Relation to previous work

[Opus S183](https://github.com/eliottcassidy2000/math/commit/6b4e23170f7a6de6fe439a9da410205e91b7aeaf) distinguishes full tiling flips from single-arc moves. The two-path discrepancy bound for the native flip only needs degree four; the result above supplies the leading threshold for a larger graph-edit problem in the planted model. No transfer of Hamilton moment asymptotics is needed.

- [Fibbinary partial-cube bridge rank](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L45423-L45448): many named comparisons may share a coordinate. Counting independent orbit bits with bounded influence avoids treating comparisons as iid.
- [Labeled cut protection](https://github.com/eliottcassidy2000/math/blob/6b8dcc03a789ad44d3a268d70829347ff956ed87/05-knowledge/hypotheses/HYP-1853-lrc-labelled-cycles-are-tournament-cut-protection.md): retain the named incidence of the damage; a scalar edge count cannot supply the maximum-degree radius.
- [Clean-cut swap](https://github.com/eliottcassidy2000/each-problem/commit/1aee3db69d7d9545fd9e517c4fd898cba948c351): one local swap has a named boundary cost. Here the swap is a transposition of vertices, and its contacts admit a balanced split, not an additive window formula.
