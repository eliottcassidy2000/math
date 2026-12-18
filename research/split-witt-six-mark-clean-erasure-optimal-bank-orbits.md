# Five clean quartets and six for one erasure: the unrestricted six-mark bank shapes

Completes the low-distance end of [Shannon's six-mark noisy orbit table](https://github.com/eliottcassidy2000/abstract-structures/blob/7cb17130193a6f82caba4b4b24c5d6778fd7db82/abstract-concepts/split-witt-six-mark-optimal-bank-orbits.md). Here a graph edge is the complementary pair of a KEPT quartet (the reverse of the convention in the nine-read table). One symbol reports both signed valuations. The target is the whole named split depth tree, not just its charge/forest proxy.

* Clean optimum: five distinct quartets, in exactly five graph shapes; 1,332 labelled optima.
* One flagged erasure: six distinct quartets, exactly the 60 labelled hexagons. No adaptivity is needed if the common anchor can be dropped. This does not contradict [Hadamard's eight fixed reads with one common anchor](https://github.com/eliottcassidy2000/absolute-shtuka/blob/494b7af8d6fd64e31912f468dd34eac0d63fc13a/sources/split-witt-six-name-adaptive-anchor-erasures.md).

The five clean shapes, with counts, are a triangle with a two-edge tail and an isolated vertex (360); a six-vertex tree with three arms of lengths 2,2,1 (360); a triangle with pendant vertex plus a disjoint edge (180); a pentagon plus an isolated vertex (72); and a six-vertex path (360). Erasing any edge of a hexagon leaves the last of these shapes.

## Erasure classification by four-sets

Every leaf pair has to be contained in at least two kept quartets: an isolated collision on that pair otherwise disappears upon an erasure. This is equivalent to at least two kept edges on each four-set. Each edge lies in six four-sets, so five edges could only work if every four-set had exactly two. Then deleting any pair i,j would erase exactly three graph edges, forcing deg(i)+deg(j)−1_(ij edge)=3. Summing this over j distinct from i gives 3deg(i)+10=15, impossible.

At six edges the deletion inequalities give deg(i)+deg(j)−1_(ij edge)<=4. Degree at least four would force each neighbor to have degree at most one and a nonneighbor to be isolated, violating the total degree twelve. Degree three yields sum at most 3+3·2+2·1=11. Thus the graph is 2-regular, either the hexagon or two triangles. For the latter, the split between the two triangles is invisible to all six reports: every kept quartet meets the triangles 1|3. For the hexagon any lost edge gives a path, and the path has full rank nine as below.

## Clean orbit proof, with actual split counterexamples

Use vertex names 0,...,5 and ascending lexicographic order of the 15 pairs starting at bit 0. The first necessary test is that every four-set contains an edge; this excludes any bank missing an isolated collision. The labelled orbit enumeration under all 720 permutations gives only two possible four-edge banks and seven possible five-edge banks after this test. Below are the minimal integer masks and ranks on the space of pair weights modulo vertex gauges:
```
four edges: 616:8, 657:8
five edges: 617:9, 632:8, 659:9, 662:9, 684:9, 692:9, 920:8.
```
At ranks nine, the signed linear comparisons determine the full pair class, hence every quartet and the tree. In particular mask 692 is the path; omit the first scalar comparison row (while retaining the second from its symbol) and the other nine rows in the gauge listed below have determinant minus one.

At ranks eight, the following witnesses use actual *compatible splits*, not arbitrary kernel vectors. A split integer encodes the shore of names by its binary bits, and the second coordinate is its positive length.
```
masks 616,632:
 [(6,1),(17,1)] versus [(6,1),(17,1),(49,1)].
mask 657:
 [(12,1),(17,2)] versus [(12,1),(17,1),(34,1)].
mask 920:
 [(3,2),(7,1)] versus [(3,1),(7,1),(48,1)].
```
Each list defines a valid split tree: for each pair of listed splits some intersection of the two shores or complements is empty. Realize it by orienting toward one leaf (so the clades not containing that leaf are laminar) and allocating distinct residue digits for children, with these integer edge lengths. Residue size at least six suffices. The cut indicator on unordered pairs is, modulo gauges, −2 times the indicator that both endpoints are on the chosen shore, so comparing the summed cut indicators tests equality of the physically realized signed bracket reports, up to a common factor. The listed pairs are genuinely distinct by the full signed code. Since every bank of fewer than four reads can be augmented to one with four, these witnesses rule out all smaller sizes for the full tree.

## Compact reproducible census

Construct the 15 rows of edge order as combinations of range(6). For every complementary edge with remaining names a<b<c<d, form the two scalar rows from
```
W_ac+W_bd−W_ab−W_cd;  W_ad+W_bc−W_ab−W_cd.
```
Set all W_0i and W_12 to zero as gauge; the other nine coordinates in lexicographic order are free over Q. For each mask of size four or five, check the four-set test; canonicalize by applying every vertex permutation to its kept edge bits and taking the least mask. For each resulting orbit take the rank of its selected rows over F_1009. Each nine-row minor over Z has magnitude <=2^9 (row norm <=2), so this certifies full/non-full rank over Q. Check witness equality by replacing W_ij with sum of lengths times the XOR of the i,j membership bits, and using the two rows above. The automorphism orbit sizes of full-rank masks 617,659,662,684,692 respectively are 360,360,180,72,360. This census was run on all 2^15 masks with a separate bounded split-depth replay supplying the witnesses, whose explicit validity now requires no bound or search.

Archive lenses: [Klein-four tiling collapse](https://github.com/eliottcassidy2000/math/commit/d29af70278f7e36179da471a11776ca76d6bef38) motivated separating vertex-orbit quotient from physical rank; [all Golay 34-readings](https://github.com/eliottcassidy2000/math/commit/d971442ee27ea8fdabbba2335e05a99ec2cf6879) motivated checking each puncture rather than only a global minimum distance; [multi-axis tournament graders](https://github.com/eliottcassidy2000/math/commit/4037304e1682f53eb70b439714dfe3322b074eca) motivated testing isolated pair visibility and physical split distinguishability separately. These are local signed-readout statements, not an arithmetic shtuka reconstruction.
