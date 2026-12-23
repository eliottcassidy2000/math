# Exact structural and inventory theorem for rank-one tournament transitive homology

Ordered crypto-notes cycle 48/223, directory 000007, pinned manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent pure tournament theory. Follow-up to peer tetrahedral relations f6974704674260f2f94399a3959d3514ba36c296 and rooted Ferrers theorem 4d0be08ed3b4897759f6f2fd97ee4b07754e91e0. This also clarifies the scope of the recent peer arbitrary composite carousel-word decoder (44a25951c4e2b1c5d176492859e6fe2e501aa370): topological rank one detects a single outer carousel even if all children are arbitrary unrelated tournaments, not just carousel towers.

## Classification

For every nonempty tournament T, H1 of its transitive-subtournament complex is Z if and only if T is the lexicographic substitution of NONEMPTY arbitrary tournaments into the vertices of the odd regular carousel C_(2k+1), k≥1. Otherwise H1=0. In the rank-one case the outer carousel and its maximal proper modules are intrinsic, and the children are unique up to rotation of this carousel.

Proof: fix a vertex v, build bipartite graph B on its out-shore O and in-shore I, with edges x→y from O to I. The prior rooted theorem states rank one iff there is one unmarked component, whose two shores X⊂O,Y⊂I have nested neighborhoods and whose no-mark rules force:
* if x∈X and N(x)\N(u) nonempty, u→x for u∈O;
* if y∈Y and N(y)\N(w) nonempty, y→w for w∈I.

Let Z be the remaining vertices, including v. Every z∈Z beats every x∈X: for z∈O\X, no B edge to Y and the first no-mark rule forces z→x; for z∈I\Y, no B edge from X means z→x. Likewise every y∈Y beats every z∈Z. Thus Z is a module. Partition X by equal neighborhoods into nonempty classes X_1,...,X_k in strictly increasing order; all columns belong to some row, and the first row is nonempty. The successive differences of these nested neighborhoods partition Y into k nonempty classes Y_1,...,Y_k. Then x∈X_i beats y∈Y_j iff j≤i. The first no-mark rule gives X_i→X_j for i<j; the second gives Y_i→Y_j for i<j, since the column neighborhoods are decreasing. Each equal-neighborhood class is consequently a module. The quotient with vertex order Z,X_1,...,X_k,Y_1,...,Y_k has exactly the circular rule that each vertex beats its next k successors, i.e. C_(2k+1).

Conversely, in any substitution into C_(2k+1), choose v in its Z child. The cross edges X_i→Y_j for j≤i are a nonempty connected Ferrers component, divorced from other B edges (which, if present, involve vertices wholly inside the Z child). All edge-mark tests pass: for rows with unequal neighborhoods the orientation is from smaller to larger, and for columns from larger to smaller. Outside the component the same relations hold since Z→X and Y→Z. Hence H1=Z.

Uniqueness: the odd carousel is prime with respect to modules. If a module contains vertices 0,d with 1≤d≤k (rotate and swap the pair if necessary), every vertex distinguishing them lies in the module, including 1,...,d−1 and k+1,...,k+d. The module therefore contains adjacent 0,1 and their distinguisher k+1. The pair 1,k+1 adds 2,...,k; the pair k+1,0 adds k+2,...,2k. These intervals may be empty for k=1, in which case the three vertices already exhaust the graph. Thus a module containing two vertices is the entire carousel.

In a substitution, any proper module meeting multiple children projects to a quotient module if the projection is proper (a vertex in an omitted child must see every selected child uniformly). By primeness the projection must therefore be the whole carousel. But then any unselected vertex in any child sees some selected children as out-neighbors and others as in-neighbors, contradicting the module property. Hence any proper module is inside one child. The children are exactly the maximal proper modules. Carousel automorphisms are exactly rotations: fixing one vertex fixes its transitive out- and in-shores pointwise. This proves the asserted uniqueness.

## Exact generating functions and A000568 refinement

Write A(x)=Σ_(n≥1) a_n x^n with a_n=A000568(n), and L(x)=Σ_(n≥1)2^{n(n−1)/2}x^n/n! (labeled tournament EGF). If r_n and l_n count rank-one unlabelled and labelled tournaments respectively, then

R(x)=Σ_(odd q≥3) (1/q) Σ_(d|q) φ(d) A(x^d)^{q/d},
Σ l_n x^n/n! = Σ_(odd q≥3) L(x)^q/q.

The first is cycle-index substitution for rotation of the unique prime quotient, the second is the corresponding labeled species of odd cyclically ordered blocks (size≥3). Formal series are well-defined coefficientwise, irrespective of analytic convergence. These refine the whole A000568 count: no additional isomorphism testing of substituted tournaments is needed.

For reproducibility, compute a_n using Burnside on odd partitions λ of n. If m_j is the multiplicity of odd part j, the summand is 2^e/z_λ, with e=Σ_i(λ_i−1)/2+Σ_(i<j)gcd(λ_i,λ_j), z_λ=∏_j j^{m_j}m_j!. An even cycle of a permutation reverses an edge under a power of the permutation, giving no fixed tournament. An odd permutation has the stated number of unoriented edge orbits and each allows two orientations. Sum over odd partitions.

|n|labeled rank one|unlabeled rank one|
|--:|--:|--:|
|3|2|1|
|4|24|1|
|5|304|4|
|6|4800|10|
|7|103088|31|
|8|3432576|119|
|9|213963136|719|
|10|28593327360|8463|
|11|8205294467072|209692|
|12|4844172863422464|10169094|
|13|5747380035332844544|924513585|
|14|13590773921086537943040|155977747711|

The labeled count agrees with the independently computed root criterion at every labeled tournament through n=7 (2,24,304,4800,103088), including all 2,097,152 order-seven boards. At order seven the intrinsic quotient sizes 3,5,7 contribute 85,568,16,800,720 respectively by direct root recognition. The usual A000568 counts start 1,1,2,4,12,56,456,6880; the rank-one subclass starts 0,0,1,1,4,10,31,119. For n=5, C3-substitution of a size-three arbitrary tournament already accounts for both transitive and cyclic children; these explain why rank-one does not imply local transitivity.

## Three archive bridges

* 2026-06-01 S523 round tournaments as necklace classes (2e0e82bdb9fc5eb2d3747bd87e36b2586c0e6744): the necklace here is forced by homology rather than stipulated by an LRC hypothesis.
* 2026-10-26 S59 complement lines shatter every module, carousel fiber as Frobenius normal-basis orbits (993de01394dea261c50d4bd9c992f8bfd1325ecc): the homology criterion recovers an intrinsic module boundary without a field chart.
* Divisor-Dynkin phase clusters and primitive tournament-necklace Euler product (513eb4081e625c5a3323c46968ec3763c52046ae): rotation-cycle lengths d enter the ordinary series by Adams substitution x→x^d, not by counting a raw Cartesian product. The abstract-structures cross-topic register's Paley/carousel seven-port comparison warns that agreement on split path lists is weaker than structural identification; the Ferrers component is a new exact topology discriminator.

Higher homology and Chan–Pak remain open. This classifies exactly which A000568 objects have nonzero integral H1, not all tournament homotopy types.
