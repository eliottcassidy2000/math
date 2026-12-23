# Prime-block contraction trees and all-prime count of even-order leading tournament monomials

Source [000210 Gowers U4 inverse](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000210-gowers-u4-polynomial-inverse/tex), all ten substantive sections read. Its rank-metric inverse argument erases recurrent row/column subspaces on different sides, uses an entropy-conditioned common reference, then integrates a nearly symmetric trilinear form with characteristic-specific extra conditions. The present exact Boolean-arc coefficient theorem extends the separate tournament polynomial question from [Riemann's binary leading forest](https://github.com/eliottcassidy2000/math/commit/da4fd668d618fd112bc3e4cde4f35ca473118d3b) and [Gauss's all-prime signed degree](https://github.com/eliottcassidy2000/math/commit/b146759a781d0825b6656f282f02fe88eb7a1762). The new result is the exact count and structural characterization for EVERY prime and even k.

## 1. Every tree on p vertices has unit linear-extension count modulo p
Orient every edge of a labelled tree T arbitrarily, defining a poset by transitive closure, and let e(T) count its linear extensions. For |T|=p prime, e(T) is nonzero mod p, independently of orientation.

Proof. The order-polytope integral over [0,1]^p equals e(T)/p!, since each compatible ordering simplex has volume 1/p!. Root the undirected tree anywhere. For vertex v write m_v for the size of its rooted subtree. For nonroot v and fixed parent value x, recursively integrate the product of child functions over 0<=t<=x if v precedes parent and over x<=t<=1 otherwise. This gives a polynomial in x of degree m_v whose leading coefficient is plus or minus the product of the child leading coefficients divided by m_v. Every coefficient is p-integral (all integration denominators <=m_v<p). At the root the product of its child polynomials has degree p-1 and p-adic unit leading coefficient a=± product_{v!=root} m_v^-1. Integrate over [0,1] and multiply by p!. All lower-degree terms disappear modulo p; the top term gives e(T)=(p-1)! a mod p, a unit. This proof also gives the residue for each orientation.

## 2. Prime-block recursion on sizes p^j
For |T|=p^j, e(T) is nonzero mod p iff the undirected tree admits a partition into connected blocks of exactly p vertices whose quotient tree has the same property recursively down to one vertex. This criterion is independent of orientation. Moreover each successful connected-block partition is unique.

Proof. Group the linear extensions according to their ordered consecutive p-vertex blocks. If the induced constraint forest of a block is disconnected, the number of its internal orders is divisible by p: it is a multinomial p!/(prod component_size!) times the product of the internal extension counts. If one ordered partition respects all cross-block oriented edges, all its internally valid choices work. Thus only partitions into connected blocks survive. In any such partition, an edge between blocks cuts the full tree into sides of sizes divisible by p. Conversely an edge internal to a block cuts that block into positive sizes less than p, and all other blocks lie entirely on one side or the other, so the full side sizes are not divisible by p. Hence one must cut precisely the edges of the tree whose deletion gives sides divisible by p; this determines the partition, if it works. If it works, the sum over ordered blocks is exactly
```
e(T) = e(T/blocks) * product_B e(T[B]) mod p.
```
All p-block factors are units by section 1. This proves the recursion including necessity, with no orientation hypothesis.

Let U_m count recursively good undirected trees on m named vertices (m=p^j). Set U_1=1. To build a tree on pm, choose the partition into m blocks, an arbitrary Cayley tree in each block, a recursively good quotient tree, and the endpoints of each quotient edge. The unique partition implies no overcount:
```
U_(pm)=(pm)!/((p!)^m m!)* (p^(p-2))^m * U_m * p^(2(m-1)).
U_(p^j)=(p^j)! * (p^p/p!)^((p^j-1)/(p-1)) * p^(-2j).
```
At p=2 this recovers the recursive perfect-matching tree formula. Deterministic-seed xorshift Prüfer-tree/reorientation checks, comparing exact subset-DP linear extension counts mod p to the partition criterion, gave no mismatches over 12,000 fixtures: (p,m,count)=(2,8,3000),(3,9,5000),(5,5,2000),(7,7,2000).

## 3. Signed linear extensions: one additional domino rung
On an even-oriented tree of size 2m, let S(T) be its signed extension sum, relative to the reference label order. Pair consecutive slots in each extension; if any pair incomparable swap the first such pair. This cancels over the integers. Every surviving pair must be a tree edge: consecutive comparable entries cannot be joined only by a longer directed path. The pairs make a perfect matching, unique in any tree. Contract it. Every linear extension of the directed quotient lifts to exactly one surviving domino order; swapping whole dominoes is even, so all signs agree. Thus S(T)=±e(T/M), or 0 if no perfect matching. Combining with sections 1–2 proves the exact support on size 2p^j independent of orientation. The count is
```
V_(2m)=(2m)!/(2^m m!)* U_m * 4^(m-1), m=p^j.
V_(2p^j)=(2p^j)!*2^(p^j-2)*(p^p/p!)^((p^j-1)/(p-1))*p^(-2j).
```

## 4. Full leading-monomial formula for even k>=4
Take transitive k-subset count as a multilinear Boolean arc polynomial over F_p; set variables relative to the natural labelled order. The coefficient of an arc monomial on k sites is, up to sign, the signed extension count of the graph of omitted pairs oriented in the fixed reference direction. This follows by expanding the sum of orientation-indicator monomials for all k! orders. Changing the Boolean orientation convention changes signs only. The proof also works at p=2 where signed equals unsigned.

Write k=2m and m=sum_j a_j p^j, 0<=a_j<p. By cancelling first pairs of consecutive incomparable slots across components, only all-even component sizes can survive. If their half-sizes are m_i, the signed shuffle factor is multinomial(m;m_i), because permuting two-element domino blocks is even. Thus the shuffle is nonzero mod p only if no digit carries, which forces the number of components c<=s_p(m). Also the omitted edge count >=k-c. The upper degree bound C(k,2)-k+s_p(m) is attained by forests of chains with a_j components of size 2p^j.

At equality the omitted graph must be a forest, its component sizes must be exactly these 2p^j with multiplicities a_j, and each component must pass the domino plus recursively good p-tree test of section 3. The carry-free shuffle is a unit. Hence the number of leading monomials on a named k-set is exactly
```
L_p(k) = k! * product_j [(V_(2p^j)/(2p^j)!)^(a_j) / a_j!]
       = k! * 2^(m-2*s_p(m))
          * (p^p/p!)^((m-s_p(m))/(p-1)) * p^(-2 sum_j j*a_j)
          / product_j a_j! .
```
This specializes to the known binary count. Examples: mod3 k=4,6,8,10,12 have counts 3,720,20160,453600,239500800; mod5 k=6 has 15. At k=18 mod3, count is 648*18!, reflecting a genuine three-block contraction layer. All leading monomials name every one of their k sites: in a forest complement, a missing site would force an omitted spanning star, and such a tree cannot have a perfect matching for k>=4. Therefore for n>=k the total leading monomial count is C(n,k)L_p(k), with no cancellation between distinct k-subsets.

Odd k remains a distinct additional task: the signed domino argument permits one unmatched last vertex, possibly in a nontrivial odd component. Its different near-perfect matchings may cancel, so it cannot simply be counted as an isolated singleton. We make no assertion about the odd-order leading count from the even formula.

## Historical joins
[Legacy nine-vertex good trees](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/twin_signature_parity_20261019/NINE_VERTEX_GOOD_TREES.md), [Lucas grading](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/one-law-across-all-layers-graded-by-lucas.md), [crossed matching-gauge dictionary](https://github.com/eliottcassidy2000/math/blob/main/research/crossed_tournament_tilings_matching_gauge_dictionary_20261212.md), [Redei arc contraction](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-116-arc-flip-contraction-reduction.md). Prime-size trees are the exact unit atoms of the recursion. This is the leading Boolean polynomial coefficient structure, not an extension of the full inverse theorem or a general proof of Chan–Pak. Source Lean not rerun.
