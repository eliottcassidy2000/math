# 127 and 163: converse sheets, signed black bundles and growth

This extends the [metagraph atlas](../../../00-navigation/METAGRAPH-ATLAS.md), its [two-color multigraph definition](../session151_spectrum_metagraph_20261103/metagraph/STRUCTURE.md), and the [weighted-core enumerator](../hn_metagraph_information_20261026/enumeration/RESULT.md). For the numerical starting points see [the 63→127 Mersenne ancestry](../berggren_sixth_moore_deletions_20261202/README.md), [an older rooted 163 witness](../../../session193_triangulated_proof_20261105/one_arc_joins/PROOF.md), and [the distinct Heegner-discriminant-163 construction](../chanpak_heegner_selector_20261122/README.md). The Heegner construction straddles a large class invariant associated to 163; it is not the same problem as attaining exactly 163 Hamiltonian paths.

## 1. Recovering the converse sheets from signed antipodal lines

A presentation is a tournament on the fixed forward Hamiltonian path \(0,\ldots,n-1\), encoded by the orientations of the nonpath arcs. Reflection \(R\) reverses the indexing coordinates and represents converse on its isomorphism class; the antipodal involution \(F\) reverses **all** nonpath arcs. A line is an unordered pair \(\{t,Ft\}\); blue means \(Rt=t\). Do not confuse this line with a physical single-arc edit.

Merging converse classes forgets chiral sheet information. Recover it as follows. For every paired (non-self-converse) node, choose one sheet as sheet 0. Give each reflected pair of black lines meeting two paired nodes sign \(+\) if it joins like sheets, sign \(−\) if it joins opposite sheets. Changing one sheet convention switches signs at that node. Loops are meaningful: a positive loop represents ordinary loops on both sheets; a negative loop represents two physical antipodal incidences that cross between sheets. For paired-to-singleton lines there is exactly one line on each sheet per reflected pair; for singleton-to-singleton lines both members of each reflection pair already meet the same original endpoints. Blue multiplicities pass unchanged. This gives exact reconstruction of the original colored multigraph from the signed merge, up to independent relabeling of its two sheets. It refines the inherited even-black-bundle theorem; a bundle can contain both signs.

The usual balance argument for [signed graphs](https://people.math.binghamton.edu/zaslav/Tpapers/mananthavady-lecture-notes.20110729.pdf) has a visible interpretation: a negative closed walk lifts to a walk from one tournament to its converse. A connected balanced component has two disconnected lifts; a connected unbalanced component has one. In the adjacency operator with loops counted twice, the even and odd sheet spaces are invariant. On paired nodes' odd basis \((e_{T}-e_{T^\mathrm{op}})/\sqrt2\), the matrix is the signed adjacency with each reflected pair counted once; a signed loop contributes twice on the diagonal. Thus the part of the adjacency operator lost on merging is exactly a signed operator, not a second unsigned copy.

The finite census through order 8 gives the following gauge-invariant figures. “Monochiral triangles” uses only links between distinct paired nodes with exactly one sign available: no loops, no ambiguous bundles. “Mixed links” counts those excluded links possessing both signs, not their multiplicities.

| Order | Tournament classes | Self-converse | Merged nodes | Mixed links | Positive triangles | Negative triangles |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 12 | 8 | 10 | 0 | 0 | 0 |
| 6 | 56 | 12 | 34 | 18 | 30 | 40 |
| 7 | 456 | 88 | 272 | 374 | 5,360 | 9,869 |
| 8 | 6,880 | 176 | 3,528 | 18,354 | 2,190,322 | 4,020,226 |

At each of 6, 7 and 8 the monochiral graph alone is connected on all paired nodes and is already unbalanced. Thus one can pass through all chiral sheets without using any mixed bundle, any loop or any self-converse node. This is a finite observation, not an all-size connectivity theorem. At order eight there are also 230 paired-node loop bundles: 66 positive-only, 150 negative-only and 14 mixed. There are 158 merged endpoint pairs supporting both colors; the largest black multiplicity is 26 physical lines, a 16/10 signed split in the elected gauge.

An independent symmetry audit is colored weighted vertex refinement. Start all vertices alike; update a vertex using its old color and, for each old neighbor color, the total blue and black edge weights, with loops in a separate bucket. The numbers of color classes by round are \(26,33,34\) at order 6, \(159,271,272\) at order 7 and \(608,3527,3528\) at order 8. Hence the merged colored multigraph has no nontrivial vertex automorphisms at these orders, despite its many local tournament automorphisms, parallel lines and the original global sheet exchange. The last unresolved pair at order eight (round two) even has different heights, 3 and 9, with the same presentation count 3: degree alone does not see the threefold automorphism of the nine. This does not claim that permutation of identical individual lines is forbidden.

## 2. Two different 127-to-163 connections

At order 7 there is exactly one \(H=127\) class; it is self-converse with trivial tournament automorphism group and 5 blue incidences. At order 8 there are 10 classes, forming 5 converse pairs; four paired nodes are strong and one is the source/sink padding of the old seven-vertex class. The first \(H=163\) classes are at order 8, where 20 strong classes form 10 converse pairs with no self-converse class. All these order-8 classes have trivial automorphism group.

- **Physical one-arc edit.** The 127 board \((190,252,56,48,224,64,13,108)\) becomes \((190,188,56,48,224,64,15,108)\) at 163 by reversing \(\{1,6\}\). The row notation records outgoing-neighbor bits on zero-based vertices. Independently count on the intersection of the two directed arc sets: there are 119 unchanged Hamiltonian paths, so the flip loses 8 and gains 44. Up to whole converse and isomorphism of endpoints, this is the sole physical one-arc class pair joining the two heights at order eight.
- **Antipodal metagraph connection.** The sole merged endpoint pair between these heights uses different owners, represented by \((190,252,120,48,224,64,9,108)\) and \((62,60,120,240,96,64,3,119)\). In lexicographic nonpath-bit coordinates, the smaller masks of its two literal antipodal lines are 506765 and 787515, exchanged by reflection. A paired mask is obtained by XOR with \(2^{21}-1\). On each literal presentation only the planted Hamiltonian path is common, since exactly its arcs survive. Allow arbitrary relabeling and converse at either endpoint: these owners are still at minimum physical arc-edit distance 3, not 1.

The earlier Heegner-rooted and Mersenne constructions are therefore supplemented by two *different* local routes at the minimum comparison order. A bare number-theoretic analogy cannot tell which route is present.

### Exact all-order growth at these two heights

The enumeration of strong cores gives:

| Height | Strong counts at orders 7, 8, 9 | Self-converse strong counts at orders 7, 8, 9 |
|---:|---:|---:|
| 127 | 1, 8, 3 | 1, 0, 1 |
| 163 | 0, 20, 8 | 0, 0, 0 |

We checked through order 9 by exact small-height augmentation; the [order-10 exhaustive spectrum](../path_spectrum_two_angles_metagraph_20261106/README.md) excludes strong owners there, and [Busch's lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) excludes every later order since the floor is already 225 at order 11. Primality of 127 and 163 means exactly one strong component has nontrivial height. All other components are singleton: a nontrivial strong tournament has at least three Hamiltonian paths. Thus every owner is its unique core padded by singleton components before and after it.

For a chiral strong pair on \(m\) vertices the merged count at order \(n\) is \(n-m+1\); for a self-converse strong core it is \(\lfloor(n-m)/2\rfloor+1\) because converse exchanges the two padding lengths. Consequently, at \(n\ge8\),
\[
 M_{127}(n)=
 \begin{cases}6n-42& n\text{ odd},\\6n-43& n\text{ even},\end{cases}
 \qquad
 M_{163}(n)=14n-102.
\]
At height 127 there are exactly two self-converse classes at odd \(n\ge9\), one at order seven, and none at even \(n\). At height 163 there are no self-converse classes **at any order**. This is an all-order answer at the two requested heights, not a general reconstruction from Hamiltonian path totals.

## 3. Where deletion forgets information, and a clean exact recurrence with the overlap kept

For each converse-merged class, record the multiset of all one-vertex-deleted classes, each merged with its own converse. This is an unlabelled multiset, not the stronger vertex-aligned version of hemimorphy. The exact number of merged owners / distinct merged deletion decks is

\[
2/1,\quad3/3,\quad10/8,\quad34/34,\quad272/267,\quad3528/3528,\quad97144/97141
\]
at orders \(3,\dots,9\). At order 9 there are exactly three collisions and each collision is a pair. A representative for the most informative one:
\[
(94,60,408,368,224,453,390,267,19)
\quad\text{and}\quad
(94,60,408,368,224,453,390,11,147).
\]
They differ on the single arc \(\{7,8\}\) and have **2,919 and 2,917** paths. Both owners are self-converse, so each one's ordinary (unmerged) deletion deck is already balanced under converse. Their coincident merged decks therefore imply coincident ordinary decks too, independently confirmed in the verifier. This is a literal example of a whole deck missing a gain-two arc operation. It is **not** the first small-order case of reconstruction failure: e.g. there is also a five-vertex self-converse pair with the same deck and heights 13 and 15. The nine-vertex example is not claimed as a new family beyond the classical [Stockmeyer reconstruction phenomena](https://onlinelibrary.wiley.com/doi/pdf/10.1002/jgt.3190010108).

There is a clean all-order recurrence before forgetting the presentation. An \(n\)-vertex presentation is exactly a compatible **ordered pair** of \((n-1)\)-vertex end-deleted presentations, plus one closing-edge bit. Compatibility is equality on the common middle \((n-2)\)-vertex board, not just isomorphism of its owner. The two halves cover every nonconsecutive arc except the closing edge. Antipodal complement applies to both halves and the new bit; reflection exchanges the halves and reflects each, leaving the closing bit fixed. Thus \( (L,R,b)\) is reflection-symmetric exactly when \(R\) is the reflected left half (with compatibility imposed). This is a finite exact recursive skeleton for the metagraph; quotienting both halves before recording their overlap loses data, as the deck examples show. It does not by itself produce a closed formula for quotient symmetry at every size.

## 4. A two-term asymptotic for the converse split

Let \(S_n\) count self-converse tournament classes. The twisted Burnside formula (cf. the [Harary–Palmer enumeration](https://doi.org/10.1112/S0025579300003910)) averages the labelled tournaments fixed by a permutation followed by global converse. An admissible reversing permutation consists of cycles of length \(2r\) for odd \(r\), and at most one fixed vertex. An odd cycle of length above one cannot occur: the odd power of the permutation that fixes that cycle would itself reverse all arcs and fix two vertices. For a cycle of length \(2r\), the opposite pairs force \(r\) odd. A reversing permutation with half-length partition \(\lambda=(r_1,\ldots,r_\ell)\vdash k\), each \(r_i\) odd, and \(\epsilon\in\{0,1\}\) fixed vertices, fixes
\[
2^{k+2\sum_{i<j}\gcd(r_i,r_j)+\epsilon\ell}
\]
labelled tournaments: \(r_i\) pair orbits inside each long cycle, \(2\gcd(r_i,r_j)\) between two, and one from each long cycle to the fixed vertex if present. Dividing by the permutation centralizer of size \(2^\ell\prod_i r_i\prod_r m_r!\) gives the summand.

Let \(L_{k,\epsilon}=2^{k^2+\epsilon k}/(2^k k!)\), the involution summand. The first correction comes from a single 6-cycle replacing three reflected pairs:
\[
S_{2k+\epsilon}
=L_{k,\epsilon}\left[
1+\frac{4}{3}k(k-1)(k-2)2^{-(4k-6+2\epsilon)}
+O(k^5\,2^{-5k})\right].
\]
Here the correction is exact when \(k=3,4\), where these are the only partition types. For the error, let \(q\) be the sum of the nonunit parts. The cross loss in free arc orbits is at least \(4q(k-q)/3\); the internal loss is at least \(2q^2/3\), since \(\gcd(r,s)\le rs/3\) and \(r\ge3\) on nonunit parts. The coefficient ratio is at most \((2k)^q\), and the number of partitions is at most \(2^q\). For \(5\le q\le k/2\) the loss is at least \(kq\), so this tail is \(O(k^5 2^{-5k})\); for \(q>k/2\) the loss is quadratic in \(k\) and beats the \(e^{O(k\log k)}\) coefficient bound. The presence of a fixed vertex only increases the loss. Thus the single-six-cycle term locates the first general correction to involution-dominated symmetry growth, beyond the small-order counts.

The lower-order weighted-core rule gives a complementary description. For self-converse pair-free core \(Q\) with \(G=\mathrm{Aut}(Q)\) and a reversing involution \(\sigma\), the weight-orbit formula counts size-\(n\) descendants using the usual cycle products over \(g\in G\). To count the self-converse descendants use **the same cycle products over the coset \(G\sigma\)** instead:
\[
[z^n]\frac1{|G|}\sum_{g\in G}\prod_{C\ {\rm cycle\ of}\ g\sigma}\frac{z^{|C|}}{1-z^{|C|}}.
\]
This follows by counting pairs of a weight and a coset element fixing it, separately on each \(G\)-orbit. For a fixed core of order \(q\), self-converse descendants are \(O(n^{\lceil q/2\rceil-1})\) versus \(\Theta(n^{q-1})\) total. An even core has no odd-size self-converse descendants, since each reversing cycle then has even length. This identifies precisely where symmetry splits in the inherited weighted-core recursion without requiring an all-order enumeration of new cores.
