# Two constant edge biases already reconstruct every tournament of order at least five

2026-12-27. The three-bias rainbow construction is optimal for fully resolving each individual triangle and for the component-merging query lower bound. But a globally resolving bank can use just **two** biases. The exact minimal fixed positive palette size for triangle-first-moment reconstruction up to converse is two for n>=5, and three for n=3,4. The two-bias construction below uses binom(n,2)-1 named mixed triples and O(log(n/delta)) noisy boards; no optimal query-count claim for two biases.

## 1. What a mixed two-color triangle reveals

Fix two distinct signed retentions 0<a<b<1, independently flipping each physical edge with probability (1-retention)/2. A named triangle with two equal retention r and minority retention s, cyclic-convention signs A,B,C (equal retentions first), has cyclicity mean
```
 (1+r^2 AB+rs(BC+CA))/4.
```
There are exactly three possible means:
```
 AB=+1, AC=+1: (1+r^2+2rs)/4;
 AB=+1, AC=-1: (1+r^2-2rs)/4;
 AB=-1:        (1-r^2)/4 (minority sign unresolved).
```
All are different because r,s>0 and r!=s. Thus **every mixed query recovers the equal-color edges' relative signs**, and when their cyclic signs agree it also ties the minority color to them. The ambiguous third case means the equal-color edges both point toward, or both point away from, their common vertex; cyclic convention is incoming on one and outgoing on the other. The entire mean depends only on these decoded data.

This changes the local decoding requirement: not every triangle has to yield both relative signs, provided some cross-color tie is forced globally.

## 2. The red cycle and blue complement

Use red retention a on consecutive edges of a cyclic order of n>=5 vertices, and blue retention b on all other edges. Define the same-color constraint graph whose vertices are edges of the chosen color, with a link for two incident same-color edges when the third side of their triangle has the other color. Each such link is measured by the unique mixed triple.

The red constraint graph is a cycle: the two red neighbors at every vertex have a blue closing edge. It is connected. The blue constraint graph is connected too. At a vertex v of the original cycle its n-3 blue neighbors form a consecutive path along the original red cycle (remove v and its two red neighbors). Consecutive leaves in this path have a red closing edge. Thus all blue edges incident with v are linked in the blue constraint graph. The blue carrier itself is connected, which follows from its degree n-3 (a disconnected component would need at least n-2 vertices, impossible for two components). Hence all blue edge sites are linked.

If *every* blue constraint query were ambiguous, all blue edges at each vertex would have equal incidence direction (all in or all out): propagate across the consecutive leaf path. This would make the blue carrier bipartite, which is impossible. For n=5 it is a five-cycle, and for n>=6 it contains the triangle with vertices 0,2,4. Therefore some blue mixed query must resolve the cross-color sign.

## 3. A sparse prescribed bank, not an adaptive search

Choose a spanning tree of each same-color constraint graph. These need (m_red-1)+(m_blue-1)=binom(n,2)-2 mixed queries. Regard the ambiguous condition of a query as a signed constraint on the two equal-color edge sites, relative to a fixed label-based orientation convention. On a tree there is always exactly one assignment of the relative signs satisfying all ambiguous conditions. For the blue graph this tree assignment must violate at least one non-tree constraint (otherwise the entire graph would admit the impossible all-source/sink orientation). Add any such single non-tree query, computable without the unknown tournament.

For any underlying edge orientations, at least one of these selected blue queries is nonambiguous: the tree-plus-one constraint system rules out simultaneous ambiguity. The two trees recover the actual relative signs within each color, and this nonambiguous query recovers the relation of the two color representatives. One global converse bit remains, and one independently known edge fixes it.

Thus binom(n,2)-1 mixed queries suffice. The construction doubles the leading query count of the three-bias full-symbol optimal bank, but saves one entire physical bias. It provides a different calibration/measurement tradeoff.

## 4. Minimum palette size

One positive bias never suffices for n>=3, even if all triangles are observed: every transitive labeled tournament has the same cyclicity mean at every triple, and there are transitive tournaments not related by converse.

For n=3 or 4 two colors never suffice, even using the entire triangle bank. For a nontrivial two-coloring, each of the two carrier graphs on at most four vertices can be oriented so that it has no directed induced P3 (i.e. every induced P3 has both arrows in or both out at its middle vertex). Here is a complete small proof. Exchange colors so one graph has at most three edges. For zero or one edge its complement is a complete graph or complete graph minus an edge, oriented by a total order of twin classes. For two edges the graph is a matching or a three-vertex path plus isolate, both bipartite; its complement is respectively a 4-cycle or a paw (triangle with pendant), oriented with the paw's degree-three vertex a source and the remaining triangle edge arbitrary. For three edges it is a star, path, or triangle plus isolate; each and its complement is bipartite or a disjoint union of cliques. For fewer than four vertices restrict these constructions or enumerate the two possibilities directly. A bipartite graph admits the orientation from one shore to the other; clique components orient transitively. Thus both colors can be independently assigned the required orientations.

In the resulting tournament every mixed query is ambiguous, so reversing just one nonempty color changes the tournament but not any mixed query mean. Monochromatic triples also preserve their means under this reversal. The two boards are not global converses since the other color is nonempty. Trivial one-color palettes already fail. Therefore the palette threshold is at n=5. Three biases suffice for n=3,4 by the [calibrated triangle first-moment bank](https://github.com/eliottcassidy2000/each-problem/commit/b80ed745d00122f387f5285930768827aadf4273) or a small rainbow query bank.

## 5. Constant noise radius

For the two mixed triangle types, the smallest separation among all distinguishable mean values is
```
 a(b-a)/2.
```
Indeed the spacing between the two AB=+ cases is ab; the spacing of the transitive AB=+ case and ambiguous case is r|r-s|/2; the cyclic versus ambiguous spacing is r(r+s)/2. The minimum over r=a,b is a(b-a)/2. Its supremum under 0<a<b<1 is 1/8 at a=1/2,b=1 as a limit; choose e.g. a=9/20,b=9/10 for separation 81/800=0.10125, both genuinely noisy. This is a larger minimal distinguishable spacing than the three-bias rainbow optimum, because we purposely leave the two ambiguous cases merged.

Hoeffding's bound for each queried triangle on independently sampled boards, then a union bound over binom(n,2)-1 queries, gives O(log(n/delta)) boards for exact global reconstruction with success >=1-delta. Query statistics on one board need not be independent.

## 6. Finite independent checks

Exact integer mean signatures at retentions 1/2 and 3/4 were enumerated for every fixed two-color palette at n=3 (8 palettes) and n=4 (64 palettes), and every tournament modulo converse (fix first edge). Zero palettes succeeded. In the red-cycle construction the selected sparse bank was built and checked for n=5,...,30; it has exactly binom(n,2)-1 queries, always two connected color constraint components and an inconsistent ambiguous cycle in at least the blue component. For n=5 all 512 orientations modulo converse were independently decoded by comparing complete bank mean signatures; for n=6 all 16,384. There were zero collisions.

## Source interfaces

- [Calibrated first moments](https://github.com/eliottcassidy2000/each-problem/commit/b80ed745d00122f387f5285930768827aadf4273): original fully resolved triangle model.
- [Exact rainbow bank and sample bound](https://github.com/eliottcassidy2000/each-problem/commit/b2b0211fd599985872c0cc8da496bdeb22f62a82): fully resolving three colors attain fewer queries; this proof preserves the minimum palette instead.
- [Uniform cubic Petersen moment observer](https://github.com/eliottcassidy2000/each-problem/commit/7994c7a44576d378a53442476bd0bdd77eca3dc6): named incidence versus actual orientation.
- [Rooted cut-code decoding](https://github.com/eliottcassidy2000/math/commit/862b839e60b1846e3aae058d7b78e77d95feae4d): global orientation ambiguity is a quotient, not an independent uncertainty at each site.
- [Guarded interval support](https://github.com/eliottcassidy2000/math/commit/621f2286dd7053217685c27fa1bce9820189fa11): local ambiguity can be forced to break by a global compatibility constraint; here it is non-bipartiteness of the opposite color.

The open optimization is the minimum *number of two-bias queries* guaranteeing reconstruction for all orientations when local ambiguity is allowed. This is a named calibration theorem, not unmarked tournament reconstruction.
