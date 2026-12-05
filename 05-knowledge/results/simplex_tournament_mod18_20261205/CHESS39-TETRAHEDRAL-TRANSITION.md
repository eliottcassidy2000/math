# The 39-point flag, tetrahedral contacts, and a three-level transition

This uses [the original 39 flag](https://github.com/eliottcassidy2000/math/commit/2b79e1311621a2330032bb4102ba3b5550f74779), [the chess position and Chess960 flag](https://github.com/eliottcassidy2000/math/commit/50ec7725a1b2ddfad3de12d6c58f8e398ab9c521), [the 36-cell line algebra](TWO-STAIRCASES-LINE-ALGEBRA.md), and [the folded staircase comparison](../collatz27_field_ring_folded_tournament_recursions_20261205/README.md). The binary cube synthesis below does not identify square slot indices with tournament vertices.

## 1. Six arc addresses and eight whole tilings, in the same cube

Let V=F2³ and select its even-parity corners. They form a tetrahedron. Any two distinct selected corners differ in exactly two coordinates; the third coordinate i is fixed at a value b. There is exactly one such tetrahedral edge for each of the six pairs (i,b). Thus the six K4 arc **addresses** are the six cube faces. The full cube has eight vertices; independently, the three free chords in a four-vertex tournament with fixed directed Hamilton path give exactly eight complete tilings. Use the three chord bits to address those eight vertices. The address identification is a choice: the full K4 relabelling action need not agree with the fixed-spine chord action. In particular, the even and odd corner tetrahedra must not be conflated.

A 6×6 square can therefore be indexed by pairs of K4 arc addresses, while an 8×8 square is indexed by pairs of whole K4 presentations. Neither interpretation contradicts the generic 6×6 reading as two order-seven triangular tilings plus their six spine marks. This is a second indexing.

Take the 6×8 incidence N_(i,b),x=[x_i=b]. Every row has weight 4. Opposite faces meet in 0 corners, faces of distinct directions in 2. Over Q, NNᵀ has eigenvalues 12 once, 4 three times, 0 twice. Over F2 the row span is the affine functions on V with basis 1,x₁,x₂,x₃, so rank N=4, but NNᵀ=0. Meanwhile NᵀN has rank 2, since its entries are 1 precisely when its two corners have the same parity. In particular the natural transport M↦NᵀMN from face-pair boards to corner-pair boards has image dimension 16 over F2 (rank N squared), yet
(NᵀMN)(NᵀLN)=0
for **all** M,L. Each transported matrix is real data, but the binary physical-slot product loses the entire middle pairing. This is the small cube version of the [zero-Gram nonzero-contact warning](MOORE-WINDOWS-ORDINAL-DEPTH.md). Restoring a framed four-dimensional interface is necessary if this particular projection is to compose; simply multiplying the arrays will not work.

## 2. The chess weights can be graded by the actual blue/black involution

Use the chord order (a,b,c) so the reflection exchanges a,c and the line flip adds u=111. There is a flag
0 < span(u) < {a=c} < V.
The four cosets of span(u) are the four actual complement lines. Two are blue and the other two black; the two cosets of the plane separate exactly those colors. The chess template is now the same hierarchy with leaf cost 1 and nonleaf block cost |block|+1:

* eight complete presentations, cost 1 each;
* four actual lines, cost 3 each;
* two color planes, cost 5 each;
* one whole cube, cost 9.

Total 39. The previous geometric chess flag lives on starting squares; this is a color-preserving flag on tiling addresses, not automatically the same physical ordering of files. At a general depth h, the cost is (h+2)2^h−1. One may attach individual tournaments with costs 1,3,5,9: keep a transitive stem and reverse the extreme arc on an interval of length k+2 to get 1+2^k paths (each interior vertex chooses which side of that reversed arc it occupies). This supplies individual block weights, not a rule gluing these tournaments into a single path enumeration. Indeed the earlier endpoint-fibre test for the seven-vertex 39 owners did not recover this weighted flag.

The K6/Richelot account can use these same six face addresses: pair opposite faces, mark an axis, and get its old weight-9 marked pair, two other opposite weight-5 pairs, four weight-3 contacts between the remaining axes, and eight weight-1 cross contacts. There is even a simultaneous geometric address group on the eight vertices and the eight weight-one cross contacts. Flip the marked axis (order 2) and quarter-turn its perpendicular square (order 4): C2×C4 acts regularly on both. No common regular elementary abelian subgroup can preserve the marked axis and both actions. In the full marked-axis symmetry group C2×D4 its projection to D4 would have to act transitively on both the four vertices and the four sides of the perpendicular square. An elementary abelian projection would have to be a Klein four in D4. The one with vertex-axis reflections is not transitive on vertices; the one with side-axis reflections is not transitive on sides. So replacing this shared quarter-turn by three commuting involutions would lose one of the physical actions.

## 3. Two exact meanings of 7, 21, and the seven-term expansion

The corner-pair square has 64 ordered cells. The unordered distinct pairs form K8 with 28 edges. Mark the transitive address 000. Its seven spokes have distinct nonzero differences; removing them leaves K7 with 21 edges. For each difference d≠0, there were four edges {x,x+d}, now three. These are the three Fano lines through d, read by their two other points. For d=111 the removed edge is the transitive blue line; the three remaining edges are one blue line and two black lines. This is a geometric 7+21 partition, not a count of Hamiltonian paths.

On the 8×8 grid, let E_i be the set of cells at which row and column agree on bit i. Each E_i has 32 cells, a pair intersection has 16 and the triple intersection has 8: in block form these are respectively two 4×4, four 2×2, and eight 1×1 squares. Thus the exact seven-term expression gives 3·32−3·16+8=56 for the non-antipodal cells. The eight surviving ordered cells represent the four actual complement lines. This is the same Boolean incidence pattern as the old unreflected staircase with three addresses at order n−1, three at n−2, one at n−3. It is not the same underlying charts; in the older gap model the middle operation contracts a gap rather than deleting another ordinary vertex.

Suggested transition range in **height**, not board dimension: up through four vertices the spectrum is {1,3,5}. Put q=(H−1)/2 and r=q+1. H=7,21,63 reads as q=3,10,31 or r=4,11,32. This window is
1,3,5 | 7 | 9,11,13,15,17,19 | 21 | 23,25,…,63.
The block sizes are 3|1|6|1|21. H=39 is q=19 and r=20, inside the last block, not a boundary. The census gives first orders 1,3,4 at 1,3,5; 5 at 9,11,13,15; 6 at 17,19,23,25; and 7 at 39. Multiplying H by 3 acts as q↦3q+1 or r↦3r−1, giving the literal 7→21→63 rail. The distinct H↦3H+2 route would instead act as r↦3r. The actual ordered join with C3 multiplies H by 3, but 7 and 21 themselves are not available starts. Once 63 is available, tripling proves its whole upward rail, not all Chan–Pak heights.

## 4. The deletion recursion has a first, precise failure at five vertices

There is a third use of the seven signs. Here the three marks are actual vertices S, and H(T−I) are the seven deletion counts. By the [Grinberg–Stanley cycle formula](https://arxiv.org/abs/2307.05569), H(T) is the sum of 2^(number of cycles) over disjoint directed odd-cycle collections of lengths ≥3, with the unused vertices taken as singletons. Inclusion–exclusion says the seven signed deletion counts measure exactly the collections missing at least one marked vertex. The correction is the weight of the collections covering all three marks.

At n=4 that correction is precisely twice the marked triangle's cyclicity. At n=5 an invisible marked pentagon first becomes possible. With marks 0,1,2, start with the transitive order 0,1,2,3,4, reverse 04 and 13, and then flip 01. The seven deletions in binary-mask order 1 through 7 have the same counts
3,5,1,5,1,3,1.
The marked triangle remains transitive. The total is 15→13: the pentagon 0→1→2→3→4→0 disappears, and the other two pentagons persist. There are four triangles on each side (their labelled sets need not agree). This is a sharp failure: at n=4 such a witness is impossible by the preceding correction formula, at n=5 it already occurs. At six vertices the first further term is the weight-four pair of disjoint triangles. At seven vertices a heptagon can first contribute. This gives a second transition range, **orders four through seven**, defined by precisely what the small chart stops measuring. It refines the earlier [eight-vertex deletion-count collision](../moore_fixed_order_spectra_20261124/FOURIER-OVERLAPS-AND-THREE-DELETIONS.md), and is not the original folded-staircase identity.

The testable construction lesson for Chan–Pak is specific: a stable deletion signature and triangle bit do not pin the height. A pentagon can furnish a genuine +2 change even under those guards. To use this as a universal selector, one still has to attach growing pieces without changing the residual pentagon gain or losing the prescribed start. The four-vertex microcosm identified the missing channel; it did not supply that global lifting step.
