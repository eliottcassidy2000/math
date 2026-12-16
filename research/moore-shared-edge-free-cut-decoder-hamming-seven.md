# Freely chosen cuts: six reads on the pentagon, seven on Petersen

The [earlier star-first calculation](https://github.com/eliottcassidy2000/math/blob/3c93901903d0352656f87677585f674bdd05b78c/research/moore-cycle-to-petersen-one-fault-cut-checks.md) required every vertex-star query before optimizing extra cut reads. Remove that requirement. Keep the promise of **no marked edge or exactly two distinct marked edges**, allow at most one incorrect report, and measure distinct fixed cut parity queries δ(S). The exact totals are:

| Graph | Fixed reads |
|---|---:|
| C₃, link of the hexagonal tiling | Impossible with distinct cuts |
| C₄, link of the square tiling | 5 |
| C₅, degree-two Moore graph and icosahedral vertex link | 6 |
| C₆, link of the triangular tiling | 7 |
| K₄, tetrahedron graph | 6 |
| Petersen, degree-three Moore graph | 7 |

In particular the star-first totals 7 and 13 drop to **6 and 7** on the two Moore graphs. These are not literal edge reads, or claims that a Collatz cell returns a pooled parity.

## Reduction

Give each vertex its membership word in the chosen vertex subsets. The single-edge signature is the XOR of its endpoints' words. With two marked edges the true report is the XOR of their signatures. Thus the exact requirement is pairwise Hamming distance at least three among the single-edge signatures. Their radius-one balls being disjoint is equivalent to the radius-one ball about zero being disjoint from every two-mark report's ball. The single-edge signatures are a coding device: a singleton mark is not a promised input.

On a cycle the signatures must sum to zero in F₂, and conversely a zero-sum list gives vertex words by cumulative XOR. Append a parity bit to every signature. Distances become at least four, and the XOR across all signatures remains zero, including in the new coordinate. In each coordinate there must therefore be an even number j of ones. It contributes j(m−j) to the sum of pairwise distances for m edges. Consequently

    (b+1) max_{0≤j≤m, j even} j(m−j) ≥ 4 binom(m,2)

for b cuts. At m=4,5,6 this forces b≥5,6,7 respectively. At m=3 it forces b≥5, but the triangle has just three distinct nonempty cuts. For the three finite cases, exact edge signature lists in consecutive cyclic order, written as binary words in decimal, are

    C4 : 20,19,13,10
    C5 : 0,42,45,51,52
    C6 : 0,7,25,42,75,127.

Their cumulative-XOR vertex words respectively are (0,20,7,10), (0,0,42,7,52), and (0,0,7,30,52,127). Taking one subset per set bit gives distinct nonempty cuts, each represented by the unique shore omitting vertex 0.

## Petersen's fifteen nonzero Hamming signatures

A radius-one ball in b bits has b+1 reports, so for 15 edge signatures, 15(b+1)≤2^b. Six bits fail, forcing at least seven. Label the outer five and inner five vertices of G(5,2) as follows with four-bit words written in decimal:

    outer : 0,1,2,4,8
    inner : 5,3,11,14,12.

Read the three families (outer j to outer j+1, inner j to inner j+2, and spoke j) modulo five. Their endpoint XORs, interlaced by j, are

    1,14,5,3,13,2,6,7,9,12,11,10,8,15,4.

These are precisely all 15 nonzero four-bit words. Apply the binary linear map

    (a,b,c,d) ↦ (a+b+d, a+c+d, a, b+c+d, b, c, d).

Every nonzero output has weight ≥3: the three parity checks have the seven distinct nonzero three-bit columns, so no word supported on one or two positions is in their kernel. Apply the map to vertices (it commutes with endpoint XOR) and take the seven coordinate cuts. They are all distinct and nonempty, since the vertex labels include zero and four basis vectors and the row forms of the map are distinct and nonzero. This is a literal Hamming code on the Petersen edge set, not a numerical coincidence between the edge count and a code length.

For K₄ use four vertex words whose input messages are 0 and three basis vectors. Map these by the six-bit slice above with d=0 (discard the final zero bit). The six edges have distinct XORs in this three-bit input cube and the six physical cut queries are distinct. To rule out five reads, append parity: six output words in length six would have distance at least four, so their sign vectors have inner product at most −2, giving squared norm of their sum at most 36−60<0. The tetrahedral graph can thus carry the parent-and-three-children address pattern without pretending the Pythagorean arithmetic fed these bits.

## Physical caution

If the observer only reads individual edge marks, this problem is impossible with one wrong report, even with adaptivity and access to every edge. A reported singleton on one marked edge can be produced either by a false positive in the empty input or by covering up the other marked edge. Replacing a physical bit by a parity must be justified as a measurement channel; these cuts explicitly assume that channel. The [flag-opening atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/cf58f716eded85fb3047b8cff60207e8f1581cb8/concepts/guarded-computation/located-erasure-and-adaptive-batch-opening.md) keeps the query menu distinct from the reports consumed on one branch. The [unipotent donor chart](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1e252f304fbc27465fe734d477b3d8f326ca7051/sources/bombieri-lang-binary-donor-unipotent-prime-cutoff.md) gives a separate instance of the same vertex-to-edge XOR operation. The [Collatz literal precision tradeoff](https://github.com/eliottcassidy2000/math/blob/c7dce6136bd2d2147cbc00992df922b155b46035/research/collatz-literal-cell-precision-aperture-exact-tradeoff.md) remains the obstruction to treating this as a shortcut for the actual read model.
