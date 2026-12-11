# The exact anchored Hamilton growth base under a fixed diamond budget

The [finite sparse-core theorem](./kaczynski_tournament_diamond_next_four_shells_and_finite_cores_20261211.md) and [the seminar's marked-slot transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796962924890539) turn each fixed diamond budget into a finite list of exponential growth channels. There is a closed sharp formula for the fastest channel, and its thresholds are triangular numbers.

Fix k>=1. Among n-vertex tournaments with at most k(n-3) diamonds, take the maximum H_n of the Hamilton path count in any source-normalization at any one marked vertex. Then for all sufficiently large n

    H_n = Theta_k( B_k^n ),       B_k = 1+floor((sqrt(8k+1)-1)/2).

Equivalently an anchored channel with s nonempty outside slots first becomes possible at k=binom(s,2). This is specifically the anchor-normalized reading, not a claim about arbitrary-cut path counts or the positive-density Chan-Pak conjecture.

## The seam matching charges one triangle per pair of seams

For sufficiently large n, the finite-core bound supplies a switching-equivalent representative with at most k cyclic triangles. Its strong components are ordinally ordered; all but at most 3k vertices are singleton components. Rotate that order by a prefix cut so that the marked anchor lies in the first component B. Put O and I for original out- and inneighbors of the anchor within B. On source-normalizing, every outside vertex is beaten by O and beats I. Thus between consecutive nonempty outside runs in a Hamilton path, the path enters the finite core at a vertex of I and leaves it from a vertex of O. Somewhere in this intervening string it traverses a direct I->O arc. The s-1 such seams use disjoint vertices, since the intervening strings are disjoint. Undoing the anchor cut, these seams are a matching of m=s-1 original arcs O_i->I_i. Every matched arc gives the original cyclic triangle anchor->O_i->I_i->anchor.

For each distinct pair of matched arcs i,j there is at least one more cyclic triangle in the original core, counted separately for that index pair. If either cross edge O_i->I_j or O_j->I_i exists, use it with the anchor. If neither exists, both opposing arcs I_j->O_i and I_i->O_j exist. Whichever direction the edge between O_i and O_j has, it closes a triangle through the matched I of its head. For example O_i->O_j gives O_i->O_j->I_j->O_i. These triangles are distinct across the index pairs and are not the initial matching triangles. Therefore

    k >= m+binom(m,2) = binom(s,2).

This proves the slot bound without assumptions about which orientations inside B are transitive.

For each fixed k the remaining nontrivial outside components have only bounded total size, and the number of possible finite core orders and used-gap sets is bounded in k. Each transitive singleton outside B chooses one of at most B_k slots, and its order relative to the other singletons in that slot is forced by the ordinal component order. The finitely many remaining vertices contribute a bounded multiplier depending only on k. Thus H_n=O_k(B_k^n). If the anchor itself is a singleton, source normalization simply reads the ordinal product and contributes no extra exponential channel.

## Matching lower construction

Take m=B_k-1 and let the 2m non-anchor core vertices form a transitive tournament in order

    O_1,I_1,O_2,I_2,...,O_m,I_m.

Adjoin an anchor with I_i->anchor->O_i. The core is strongly connected since each O_i,I_i lies in a cyclic triangle through the anchor. Only triangles with the anchor can be cyclic, and they occur exactly for O_i->I_j with i<=j. Hence there are m(m+1)/2<=k. Append n-(2m+1) transitive singleton components. From any such outside anchor the diamond support is the XOR of the stars on those triangles, so the diamond count is at most k(n-3).

Now instead source-normalize at the central anchor. The internal order I_1,O_1,...,I_m,O_m has valid seams I_i->O_i because the original matching arcs reverse under the anchor cut. Open an outside slot before I_1, after O_m, and between every O_i and I_(i+1). All m+1 slots are available and can be filled by any surjection of the transitive outsiders onto them; within each, sort according to their forced original order. The count is at least (m+1)! S(n-2m-1,m+1), asymptotic to (m+1)^(n-2m-1). This proves the sharp base.

In particular k=1,2 permit at most binary growth, k=3,4,5 at most ternary growth, and the first quaternary channel occurs at k=6. A finite sparse-diamond plan that needs a larger exponential alphabet has to pay the next triangular budget or use a different kind of cut.

Archive cross-checks: [prefix Hall matching for the signed GRH budget](https://github.com/eliottcassidy2000/math/commit/abc41d45876d99d6a9e5ea541207ca5bd12ebb8d) suggested treating the seams as a matching requirement; the [knight-torus Hall blocking law](https://github.com/eliottcassidy2000/math/commit/c76dac97681b4ec10300978fff056ac21f246f31) suggested counting what disjoint contacts force between them; the [QR-triangle design and packing contrast](https://github.com/eliottcassidy2000/math/commit/25499c447d4414779c8a55daf07b85430b903eae) suggested charging pairwise triangle incidences rather than only the individual seams.
