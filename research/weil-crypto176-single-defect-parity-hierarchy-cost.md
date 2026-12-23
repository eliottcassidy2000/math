# Single-defect parity diagnosis equals a graph hierarchy cost

2026-12-23 · cyclic session 57/223 · 000176
[Pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000176-lovasz-schrijver-exponential-length/README.md) read in full. We take only the elementary graph parity observation as motivation. This is an ordinary finite fault-diagnosis model, not a lifting construction, adversarial proof method, or Lovász–Schrijver lower bound.

Let G=(V,E) be connected and simple, n=|V|. Fix a public odd binary charge vector b. A uniformly chosen defect vertex v makes b+e_v even. Observe a uniformly random x∈F2^E with ∂x=b+e_v, where ∂ is the vertex-edge incidence. An observer can read individual edges, and must identify v with certainty. 

## Exact posterior and hierarchy equivalence

For any fixed observation of edges, subtract their known incidence and look at the unread graph. The solution set of unread edge values exists iff residual charge is even in each of its connected components. Its number of solutions, if nonempty, is 2^{#unread edges−n+#components}; independent of v. Consequently the posterior of v is uniform on exactly one unread component, with all other components consistent without a defect. On reading a nonbridge of the unread graph the answer is an independent fair bit, since it lies on a cycle. On reading a bridge in the defect component, the bridge answer determines which of the two newly separated components contains the defect. A bridge elsewhere contributes no information about v. All statements follow by summing charges on components and the dimension of the cycle space.

**Theorem.** Minimum expected number of individual edge readings equals
min_T (1/n) Σ_{ij∈E} |LCA_T(i,j)|,
where T ranges over rooted full binary hierarchies of connected vertex subsets of G, and size is number of leaves below the lowest common ancestor. This is exactly the [Dasgupta hierarchical clustering cost](https://arxiv.org/abs/1510.05043) divided by n, with an induced-connectivity constraint. The optimum worst case similarly equals min_T max_{leaf v} Σ_{ancestors S of v} |δ_{G[S]}(S_left,S_right)|.

Proof of upper bound: in each chosen connected cluster S split it into two induced connected children. Query every crossing edge. Until the last crossing edge the two children remain internally connected and joined; the last determines the side by parity. Continue only there. Cost for v is sum of the crossing edge counts along its hierarchy path, and each original edge is charged at the unique ancestor where its endpoints split. Thus expected cost as stated.

Lower bound: fix the entire independent-coin tape for the noninformative observations and any internal random choices. For almost every tape in a correct finite procedure the output is correct for all v (finite vertex set). The informative bridge observations define a binary hierarchy of nested candidate components; its clusters are connected in the original induced graph. Any edge crossing two children must already have been read by the time those children separate. Every v in their parent cluster has the same transcript up to that split, so it incurs this edge read; even if the procedure queried the edge earlier, the read can be charged once to that particular lowest common ancestor. Summing gives a per-leaf lower bound by the same hierarchy path sum (extra queries do not hurt the lower bound). Averaging over uniform v and random tapes proves the result, and taking a worst v on each tape gives the zero-error worst bound when measuring worst case over inputs and coins. The achievable procedures use no random choices. Repeated queries cost nonnegative and cannot reduce bound. QED.

A useful alternate formula for any binary hierarchy:
C(T)=n|E|−#{unordered triples whose closest pair in T is an edge of G}.
Proof: each edge contributes 2 plus one for each third vertex lying below its LCA. On any triple exactly one pair has LCA excluding the third, called the closest pair. Sum over all triples. Thus a hierarchy pays a local triangle deficit precisely when a triple contains an edge but its closest pair is not an edge. This links the expected diagnosis to a marked three-vertex statistic, not to a coarse degree-only score.

## Exact balanced bipartite optimum

For G=K_(m,m), n=2m, the exact expected optimum is (n²+2)/6. All optimum hierarchies consist of a perfect matching of opposite-shore leaves at the bottom, followed by an arbitrary full binary tree on the m resulting pairs. In particular number of nonordered labeled optimum hierarchies is m! (2m−3)!! (with (−1)!!=1). These all have connected clusters.

Proof. At each cluster S define s=|S∩left|−|S∩right| and its size N. At a split S=A∪B, crossing count is (|A||B|−s_A s_B)/2. For the complete graph the sum of N|A||B| telescopes to (n³−n)/3 from (|A|+|B|)^3−|A|³−|B|³=3N|A||B|. Using 2s_A s_B=s²−s_A²−s_B² and telescoping with N coefficients gives the exact signed correction
2 Σ_internal N s_A s_B
= n s_root² − n − Σ_{nonroot S} |sibling S| s_S².
For the balanced root s_root=0, so
C(T)= (n³−n)/6 + n/4 + (1/4)Σ_nonroot |sibling S| s_S².
Every singleton has s²=1 and sibling size≥1, and every other term is nonnegative. Thus C≥(n³+2n)/6. Equality forces every leaf's sibling size1 and every nonroot internal s=0. This says exactly that every leaf is in an opposite-color pair, with arbitrary unions above. It is attainable. Count m! matchings and (2m−3)!! unordered rooted binary trees on m labeled pairs. Divide cost by n. QED.

This is a genuine comparison of the K5 versus K3,3 style degree/cut distinction. K_n gives mean (n²−1)/3 invariant under ALL binary hierarchies by the same cubic telescope. At K8 optimum expected21; balanced K4,4 optimum11. At K10 mean33 and K5,5 mean17. For K_n with n=2^h balanced recursive cuts also attain worst-case mean exactly (because all depth paths have equal cut costs); other n worst cases are not asserted by this formula.

For a path, cost on connected split is exactly one edge, so diagnosis is ordinary interval binary search: worst ceil(log2 n), optimal mean floor(log2 n)+2−2^(floor(log2 n)+1)/n, obtained by a balanced full binary tree. For a star every connected split separates one leaf: worst n−1, mean (n−1)(n+2)/(2n).

## Independent exact controls

Enumerated all connected subsets and all connected binary splits via subset DP on each of K_n, path, star (n2..12) and balanced K_(m,m) through n12: 39 graph controls, 639,759 split evaluations. Each DP stores minimum of |S|*cut + child total costs for mean and cut+max child worst costs. Complete-graph and balanced bipartite mean identities match every case. Example values:
K6: mean=70/6; worst=12
P6: mean=16/6; worst=3
S6: mean=20/6; worst=5
Kbal6: mean=38/6; worst=7
K8: mean=168/8; worst=21
P8: mean=24/8; worst=3
S8: mean=35/8; worst=7
Kbal8: mean=88/8; worst=11
K10: mean=330/10; worst=34
P10: mean=34/10; worst=4
S10: mean=54/10; worst=9
Kbal10: mean=170/10; worst=18
K12: mean=572/12; worst=48
P12: mean=44/12; worst=4
S12: mean=77/12; worst=11
Kbal12: mean=292/12; worst=25
No extrapolation of non-dyadic complete-graph worst-case choices.

## Archive connections

- [Petersen cut-cycle observer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-parity-petersen-cut-cycle-observer.md): cuts and cycles are distinct readout carriers. The defect posterior precisely sees deleted cuts; unread cycles leave pure randomness. Both are named linear parity observations, not the same map.
- [Converse graded tournament ranking tariffs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/converse-graded-tournament-orbits-delsarte-ranking-tariffs.md): its convex backward-arc deficits have a cyclic-three correction; our graph hierarchy has an exact closest-pair count on unordered triples.
- [Degree-book equality line-graph roots](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/degree-book-equality-line-graph-matching-roots.md): paired edge geometry identifies equality rather than just edge total. Our balanced bipartite optimum has an exact bottom matching and arbitrary higher hierarchy, independently of the separate Erdős extremal graph criterion.
- [Peer binary torus repair](https://github.com/eliottcassidy2000/math/commit/f7da44ec063591e07fd4daa136bf3f04d25c23cb): four-corner defects have an exact repair tariff. Here a single vertex defect has a named cut hierarchy tariff, and the complete-to-bipartite contrast comes from the imbalance square, not local adjacency alone.

Open: exact optimal hierarchy costs for unbalanced complete bipartite graphs and for Petersen/Moore-style regular graphs under the same diagnostic model. More than one unknown defect changes the component posterior to a parity-constrained subset and is a separate model. No logical proof lower bound follows.
