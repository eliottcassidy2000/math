# The sharp tree-first one-lie overhead is √(8n)

For an n×n zero-margin grid over any nontrivial finite abelian group, consider strategies that begin by reading precisely the complement of a spanning tree of K_(n,n). Allow arbitrary adaptive queries after this opening, including rechecking any opening cell before the first discrepancy. Then worst-case cost is at least
`(n−1)^2 + √(8n) − O(1)`.
With [Gauss's interleaved upper bound](https://github.com/eliottcassidy2000/math/blob/9c320cae7ba3709f515d2316252be2777cc628ba/05-knowledge/results/gauss_zero_margin_interleaved_repair_two_root_tree_20261212.md), the leading extra constant is exactly √8 for this full tree-first class. No lower bound is claimed for general strategies that interleave queries before forming the initial tree complement.

## Clean branch and stars

Answer every opening query by zero and follow the clean continuation, also with zeros. Write H for the strategy's worst-case number of queries after the opening. The distinct queried tree edges break the tree into s≤H+1 final components. If a non-tree edge has both endpoints in one final component then it must have been reread on the clean continuation: otherwise add any nonzero conserved flow along its fundamental cycle and lie on just the original non-tree read. That reproduces the whole clean transcript.

In a final tree component with a row vertices and b column vertices, this costs at least ab−a−b+1=(a−1)(b−1) non-tree rereads, called its missing edges. An existing star or singleton is kept as is. If a,b≥2, choose a center on the smaller side and keep it and all its incident tree neighbors in that component. To obtain the resulting star discard the other a−1 vertices on the smaller side (taking a≤b) and the majority vertices not adjacent to the chosen center. Each of those two counts is at most the missing-edge count. Thus across all components at most 2H vertices are discarded. Write l_1≥...≥l_s for the retained leaf counts, one center per component. They satisfy
`Σ_i l_i ≥ 2n−2H−s`.

## Pair of stars and cost of delayed separation

For any two retained stars of leaf counts a,b≥1, consider the first clean tree query on the path between their final components. This query occurs and separates the two stars. Let t be the number of all tree queries (including repetitions) before it and r the number of non-tree rereads before it.

If the stars have opposite leaf colors, potential original errors are the a×b edges between their leaves. The original tree contains at most one edge between the two final components, so at most one such edge fails to be an opening cell. If the stars have the same leaf color, potential errors join a leaf in one star to the center of the other, a disjoint list of a+b edges, likewise losing at most one. Each prior non-tree reread kills at most one candidate. For any remaining candidate, put a conserved flow on its fundamental cycle, choosing the nonzero amplitude and its sign to make the first separating tree-edge reply the same across candidates. Lie on its opening report, and be truthful thereafter. Every earlier read has the clean answer.

For the same-color list, a tree query during repair either gives the same reply for every candidate or distinguishes just one leaf choice: inside a retained star the only edge that can separate chosen leaves from its center is one of its spokes. Non-tree rereads also distinguish at most one candidate. Thus repair needs at least a+b−r−2 more queries after detection if the list is nonempty. If the list was already eliminated, r≥a+b−1, so the cost was already paid on the clean branch.

In the opposite-color case, if there is at least one surviving pair, protect one such pair and discard at most one unprotected endpoint per forbidden or eliminated pair. This leaves a complete candidate rectangle with side lengths a',b' satisfying a'+b'≥a+b−r−1. A tree spoke checks one possible endpoint and a non-tree reread checks one particular pair. The adversary can reject each such test by dropping at most one possible endpoint while retaining a nonempty rectangle (unless the answer is forced). This needs at least a'+b'−2 more queries. If all pairs were eliminated, r≥ab−1≥a+b−2, giving the corresponding lower bound already on the clean branch.

Allowing for the initial costs t+r and all the one-off losses, both colors give the safe inequality `H≥t+a+b−3`. In particular arbitrary rechecks on the clean branch do not improve the leading constant, since their possible exclusions cost at least as many probes as they save in the lower bound.

## Sum the leaf envelope

Before the (i−1)st tree query, for 2≤i≤s, there are at most i−1 components. Among the i largest final stars at least two therefore share a not-yet-separated component. Their eventual first splitting query has t≥i−2. The previous inequality implies `2 l_i ≤ H+5−i` (it is automatic if l_i=0). The very largest star also has l_1≤H+O(1): fix one vertex of its center's color outside the final component or outside the star, and vary a leaf. If it is inside the same final component, all but at most one of those edge candidates have to be reread on the clean branch; if it is outside the component, use their first separating query as above, with only one varying endpoint. Such a vertex exists for n≥2, and at most one of its candidate edges is in the tree.

Since s≤H+1, summing gives `Σ_i l_i ≤ H²/4+O(H)`. Combining with the lower count of retained leaves yields `2n≤H²/4+O(H)`, or H≥√(8n)−O(1). This uses an all-zero opening transcript and circulations, so it applies equally in odd characteristic and for non-field token groups.
