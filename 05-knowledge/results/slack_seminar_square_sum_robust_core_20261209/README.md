# The square-sum graph has a robust core, not a hidden two-cut at 257

This follows the [15–16–17 hinge handoff](../shared_math_seed_atlas_20261209.md) and the earlier [marked square-sum boundary](https://github.com/eliottcassidy2000/math/commit/5a33d4f133900585423f65ef20b624ebd33ddefe). Work with the full graph \(S_N\) on \([1,N]\), joining distinct integers with square sum. The graph of prime vertices or a chosen Hamilton path is not the graph measured here.

**Exact control:** at \(N=257\) the vertex connectivity is 6. The same is true at orders \(253,254,255,256,258,259,260,280\). In particular a one- or two-vertex cut cannot explain the Fermat boundary at 257. The new vertex at 257 has neighbors \(32,67,104,143,184,227\), while degree 6 at vertex 200 supplies an upper-bound cut. These statements are certified by integral augmenting paths in [replay.cjs](replay.cjs): split each vertex with capacity 1, and use capacity \(\delta\) on graph edges, with \(\delta\) the minimum degree. For any candidate cut of size below \(\delta\), at least one of the chosen first \(\delta+1\) anchors survives, and some vertex in another component is nonadjacent to it. Thus saturating the flow demand \(\delta\) for all anchor/non-neighbor pairs excludes every smaller vertex cut. At 257 this uses 1,692 source-target pairs. The code also gives connectivities 1 at 15–17 and 25, and 2 at 32 and 64.

## An elementary all-order lower bound

For every \(N\ge40000\),
\[
 \kappa(S_N)\ \ge\ \lfloor \sqrt N/20\rfloor.
\]
The upper bound from the degree of \(N\) is \((\sqrt2-1)\sqrt N+O(1)\); in particular \(\kappa(S_N)\) has order \(\sqrt N\).

Let \(k=\lfloor\sqrt N/20\rfloor\), and remove a set \(Z\) of fewer than \(k\) vertices. Inside the core \([1,\lfloor N/2\rfloor]\), take two consecutive surviving vertices of the same parity, written \(x\) and \(x-2d\) with \(1\le d\le k\). For each integer \(s\) in \([18\sqrt N/25,\,9\sqrt N/10]\) use the walk
\[
 x\ \to\ s^2-x\ \to\ x+2s+1\ \to\
 (s+d+1)^2-x-2s-1\ \to\ x-2d.
\]
The adjacent sums are the squares \(s^2,(s+1)^2,(s+d+1)^2,(s+d)^2\). All three intermediate vertices lie in \([1,N]\): \(s^2>N/2\) makes the first and third positive, \(x+2s+1\le N\), and \(s+d+1<\sqrt N\). The three interior values are strictly increasing functions of \(s\), so each deleted vertex eliminates at most three choices. Each of the four possible adjacent coincidences eliminates at most one additional \(s\) by the respective quadratic equalities. The number of choices is at least \(0.18\sqrt N-1>3(k-1)+4\). At least one walk survives, which puts every surviving vertex of each core parity in one component. An odd square of order \(N/2\) bounded above by \(N/2\) supplies more than \(k-1\) disjoint core pairs of opposite parity, so some such edge connects the two parities.

Finally, for any surviving \(x>N/2\), choose a square in \([x+N/8,x+N/4]\). Its reflected neighbor \(s^2-x\) lies in the core. The interval contains at least \(\sqrt N/18-1\) squares by comparing its endpoints after taking square roots, which exceeds \(k-1\) at the stated orders. One neighbor survives, completing the connectivity proof. The upper bound counts squares between \(N+1\) and \(2N-1\) at vertex \(N\).

This provides a large family of alternatives to forced moves using only four reflections per core parity bridge. High vertex connectivity does not prove a Hamilton extension. Matching deficiency of the constrained endpoint problem, or a cut with many components relative to its size, remains a separate question.
