# Signed leaves recover a tree up to permutations inside unsigned chains

For a simple named tree, orient every edge independently and fairly. At a port observe its signed net score $S_v=d_v^+-d_v^-$; at other vertices observe $S_v^2$. Assume **all leaves are ports**, allowing extra ports anywhere. Then the joint law determines the tree exactly up to reordering the unsigned degree-two names between consecutive anchors. An anchor is a signed port or a vertex of degree different from two. In particular the number of label-distinct tree skeletons with the same law is exactly $\prod_j r_j!$, where $r_j$ is the number of unsigned degree-two names on segment $j$. No reconstruction of the individual random edge orientations is claimed.

The result uses [Euler's mixed signed/squared port test](https://app.slack.com/archives/C0CR5PHT4LR/p1797125395634649). It is the tree counterpart of the [named-cycle gap ambiguity](https://github.com/eliottcassidy2000/math/blob/cee841bf4760a03dd1ed5c65fdab473b6de0a688/05-knowledge/results/cycle-score-dictionary-marked-signs-vertex-cover.md), with branching anchors inferred from leaf paths even when those anchors are unsigned. The distance step is a direct tree-metric reconstruction in the spirit of [Buneman's original work](https://www.research.ed.ac.uk/en/publications/the-recovery-of-trees-from-measures-of-dissimilarity/).

## Recover the marked paths and branching anchors

Each degree $d_v$ is known from the marginal $\mathbf E S_v^2=d_v$, including at signed vertices by squaring their output. For two ports $p,q$ and any named subset $U$ disjoint from them, the law determines
$
M(p,q;U)=\mathbf E\!\left[S_pS_q\prod_{v\in U}(S_v^2-d_v)\right].
$
At a path endpoint the expansion selects one incident sign, and at an interior vertex it selects two different incident signs (each product has coefficient two). A term survives expectation only when each edge sign appears at both ends. The surviving edge graph would have degree one at $p,q$ and degree two at every selected interior name. In a tree this is possible precisely when $U$ is the internal vertex set of the unique $p$-to-$q$ path. Then its contribution is $(-1)^\ell 2^{\ell-1}$ for path length $\ell$: opposite ends of each edge read it with opposite signs. Consequently the joint law gives the **named vertex set** of every path between ports and its length.

Distances among signed anchors are immediate from path lengths. For any unmarked branch vertex $v$, choose three leaves $a,b,c$ whose pairwise paths meet exactly at $v$. Every branch has such a triple: take a leaf in each of three components after deleting it. The named path sets identify the triple and give
$
d(v,a)=(d(a,b)+d(a,c)-d(b,c))/2
$
and its analogues. If a vertex $v$ is known to be between leaves $a,b$, its distances to every other leaf $\ell$ follow from
$
d(v,\ell)=\max\{d(a,\ell)-d(a,v),\ d(b,\ell)-d(b,v)\}.
$
A path from $\ell$ to at least one of $a,b$ passes through $v$, so at least one term is exact and neither overestimates. The distance between any two anchors $u,v$ is in turn $\max_{\ell\text{ leaf}}|d(u,\ell)-d(v,\ell)|$, by taking a leaf beyond one end of the segment (possibly that endpoint itself).

Join two anchors in the reduced tree iff no third anchor is between them in this distance matrix. This recovers the reduced tree and its edge lengths. Cutting a reduced edge splits the ports into two nonempty parts. These splits are distinct: between any two consecutive reduced edges there is either a signed anchor or a branching anchor with an off-path leaf. For each unsigned degree-two name $x$, the list of port pairs whose path contains $x$ consists exactly of pairs crossing its segment's split. Hence the law assigns every such name to its correct segment, without needing its order there.

## Why nothing can read the remaining order

For a segment with $r\ge1$ unsigned internal names, orient the reference direction along the segment and let $x_0,\dots,x_r$ be its independent edge signs. The two endpoint signs $x_0,x_r$ contribute to the anchor scores. Condition jointly on these endpoint signs for every segment (and on all edges directly joining anchors). The squared internal reads are $2-2x_{i-1}x_i$, for $1\le i\le r$. Conditional on the endpoint signs, the vector of products is uniform over the signs with prescribed product $x_0 x_r$: choose the products, then starting at $x_0$, all intermediate edge signs follow. Thus it is exchangeable. Distinct segment interiors are conditionally independent. Permuting unsigned internal names independently within the segments consequently preserves the **entire joint law**, not only its pair moments. The preceding reconstruction shows there are no other ambiguities among trees. Since leaves are named and signed, a tree automorphism fixing every anchor cannot change the order on a segment with fixed ends; the factorial fiber counts labeled skeletons directly.

An extra sign at an unsigned degree-two name splits its current segment. If the original named order is known when designing marks, exactly $\lfloor r/2\rfloor$ extra signed names are necessary and sufficient in an original $r$-name segment to make the law injective: the remaining unsigned runs must have length at most one, and marking alternate positions attains it. If only the initial law, not the hidden within-segment order, is known when choosing additional marks nonadaptively, at most one name can be left unsigned in each segment for a guarantee across its entire fiber. Indeed any two unmarked names can be made adjacent inside that segment in one fiber member. Thus the uniform advance budget in a segment is $r-1$ (zero for empty segments).

## Finite control

For every labeled tree at order two through six (Prüfer words) and every port set that includes all leaves, an independent check grouped the degree vectors and named port-path masks. Each group had exactly the predicted product of factorials: 13,165 tree/port inputs, 10,844 fibers, largest size 24. A six-vertex path with only its two named ends signed attains that largest size.
