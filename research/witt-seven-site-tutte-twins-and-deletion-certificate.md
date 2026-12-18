# Seven sites are the first Witt square circle-count alias

Use the rank-four evaluation matroid of `1,x,x^Q,x^(Q+1)` on a subset of the affine line over F_(Q²), with Q a prime power. We use the [four-point cross-ratio test](https://github.com/eliottcassidy2000/math/blob/9ef4079a4db3e7c080c5065349377e024d01fa6e/research/ramanujan-witt-two-block-four-pins-inversive-plane.md) and the [circle-spectrum / Tutte / exact support formulas](https://github.com/eliottcassidy2000/math/blob/180a0f99b716fd94e2b3e4cb4b441ea1c28b0c50/research/witt-two-block-punctured-dual-weight-enumerator-circle-spectrum.md). The complete circle-intersection histogram determines the Tutte polynomial and all exact support counts for subspaces of the dual. It does not determine the matroid even up to relabeling. The first possible size is seven (realized at Q=4 and for every Q≥15).

## Sharp size cutoff

Every triple is independent. The only rank-three subsets of size at least four lie on a unique circle. The maximum such subsets (“blocks”) meet pairwise in at most two sites. Thus a relabeling of the blocks is exactly a relabeling of all ranks. Up through six sites the list of block sizes suffices: a block of size five or six leaves no room for a second block; otherwise at six sites every block has size four and its complementary pair is disjoint from each other complementary pair. At five or fewer sites there cannot be two size-four blocks. This proves the lower bound without enumerating fields.

## Two seven-site puncturings over F16

Use F2[t]/(t^4+t+1) and encode a polynomial by its binary coefficient mask. Take A={0,1,2,3,4,5,6} and B={0,1,2,3,4,6,8}. These are their full lists of blocks:

| A | B |
|---|---|
| 0256 | 0148 |
| 0346 | 0238 |
| 1246 | 0346 |
| 1356 | 1246 |
| 2345 | 1368 |

Both histograms from intersection sizes 0 through 5 are (3,15,30,15,5,0). A has a site in four blocks; B has none. In particular deleting that site from A leaves exactly one four-point circuit, while every deletion from B leaves two or three. So even the multiset of Tutte polynomials after one deletion distinguishes the two. This is a stronger loss than the distinction between [matroid automorphisms and linear monomial automorphisms](https://github.com/eliottcassidy2000/math/blob/7c5e0dc39e9b9adcce18f984a7f8dd2f6e7a655d/research/ramanujan-witt-hasse-circle-matroid-versus-linear-automorphisms.md): here even the matroid is not determined.

Replay the block lists by taking all triples a,b,c of the puncturing and adjoining every other site d for which `((a-c)(b-d)/((a-d)(b-c)))^4` equals the cross ratio. Remove duplicates, and sets of size three. An independent full affine-circle census uses the same test on the 16-site ambient field and deduplicates to 68 circles; all 68 projective circles occur, since removing infinity leaves at least four points. The lower bins also follow from the 3-design moments.

## All prime powers Q≥15

Work projectively in the Steiner 3-(Q²+1,Q+1,1) circle design, and move infinity off the resulting seven sites by a Möbius transformation. For a pair of distinct circles, intersections of sizes one or two are available: through a named site on a circle there are Q(Q+1) circles, of which Q² other circles meet the named circle in a second site (Q choices of that site, Q other circles per pair). The rest besides the named circle are tangent.

* Intersection one: take the common site and three private sites on each circle. First choose the three on the first circle. Choose the three on the second sequentially. A third block containing the common site cannot have size four, since it can use at most one private site from either circle. Every unwanted block without the common site must have two private sites from each circle. At the j-th choice on the second circle, the three pairs from the first and the j−1 earlier choices forbid at most 3(j−1) additional sites: the determined circle contains the earlier choice and can meet the second circle in at most one more site. Excluding the common and already chosen sites leaves a choice.
* Intersection two: take the two common sites and two private sites per circle. Choose the last private site to avoid the circle through the other three private sites, which forbids at most one additional site. For the resulting six sites the only blocks are the original two: a distinct circle using a common site contains at most three marked sites; without a common site it must contain all four privates. There are 20 triples of the six sites, of which eight lie on the two marked circles. A point off the circles determined by these triples produces no new block. Those circles meet the complement of the six in at most 2(Q−3)+12(Q−2) sites, less than Q²−5 for Q≥15.

Both constructions have exactly two blocks, each of size four. All higher binomial moments of their histograms agree (the fourth is two; higher ones are zero), and the first four moments depend only on seven and the ambient design. The block intersection is one in the first example and two in the second. Only the second admits deleting a site and preserving both circuits.

The calculation concerns the finite evaluation code. It does not reconstruct original Witt lifts or absolute descent.
