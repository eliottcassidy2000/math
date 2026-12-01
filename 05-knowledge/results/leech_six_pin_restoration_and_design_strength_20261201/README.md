# Leech pin restoration and the 24, 240, and 4,320 sections

The [first five pins](../dehn_corner_packing_leech_zero_sections_20261201/README.md) lost second-moment balance on exactly the three coordinates completing a Golay octad. The sixth pin restores it **if and only if it is outside that octad**. Seven pins never balance; eight balance just for a pinned octad. The proper coordinate sections with fourth-moment balance are exactly the 24-cell, the scaled \(E_8\) octad section, and the 16-dimensional octad-complement section with 4,320 vectors. The short proofs of these thresholds are independent of the all-subsets census below.

## 1. The shell and the restoring sixth pin

Use [Leech coordinates with minimum squared norm 4](https://arxiv.org/pdf/2102.08163#page=2). Let \(A\) be the set of coordinates retained and \(T\) the zero pins. With at least one pin, the minimum shell consists of \(4\binom{|A|}{2}\) signed two-coordinate vectors, plus \(128\) even-sign vectors per full octad in \(A\). The all-nonzero family contributes none. In a section of dimension at least two the two-coordinate family spans the section. The shell is centrally symmetric and all cross-coordinate second moments vanish. The two-coordinate family contributes a uniform diagonal, so second-moment balance is exactly equality of the surviving octad incidence counts \(r_i\) at the live coordinates.

In the Steiner system \(S(5,8,24)\), the number of octads containing a given \(j\)-set, for \(0\le j\le5\), is \(\lambda_j=\binom{24-j}{5-j}/\binom{8-j}{5-j}\), giving \(759,253,77,21,5,1\). Distinct octads meet in at most four points, by the Golay minimum weight eight applied to their symmetric difference.

Let \(T\) be a set of six pins not contained in an octad. Its six five-subsets complete to distinct octads; their triples outside \(T\) partition the eighteen live coordinates. Indeed two five-subsets share four points, so an overlap at an outside point would force the same completion. In the inclusion–exclusion for the surviving octads through a given outside point, terms through four pins give 21, the five-pin terms subtract one everywhere, and the six-pin term vanishes. Thus there are 45 surviving octads and each live coordinate occurs in 20 of them. If \(T\) is contained in an octad, the five-subsets all name that same octad. Its two outside coordinates have incidence \(21-6+1=16\), the other sixteen have 21, and 46 octads survive.

For a fixed five-set, these cases are the sixteen possible sixth pins outside its octad (restore balance) and the three inside it (keep a deficit, now on two coordinates). Counting six-sets gives \(\binom{24}{6}-759\binom86=113344\) restorative sets. Under the [octad stabilizer action](https://www.ams.org/journals/tran/2010-362-03/S0002-9947-09-04726-6/S0002-9947-09-04726-6.pdf), the octad pointwise kernel is regular on its sixteen exterior coordinates, so the restoration choices form one orbit even with all five original pins individually fixed. More precisely the nonoctadic six-sets are transitive as ordered tuples by five-transitivity and this regular action, so the set stabilizer surjects onto \(S_6\) with kernel of order 3 by orbit–stabilizer. This kernel cycles each of the six completing triples: a nontrivial member fixing a point in one triple would fix six points of that octad, act trivially on it by its order, and then belong to the octad's 2-group kernel. This is a concrete six-object extension of the [earlier quintic pin symmetry](../golay_quintic_octad_moore_leakage_20261201/README.md), not a claim about splitting fields.

## 2. Seven misses and eight restores, without a census

For seven pins, inclusion–exclusion up through the fifth term gives 24 avoiding octads. Either no six-subset is octadic, just one is, or the entire seven-set lies in one octad: two different six-subsets already share five points. The counts are accordingly 24, 25 or 30. None can distribute \(8F\) incidences evenly among seventeen coordinates.

For an eight-set \(T\), the first six terms (through size five) of inclusion–exclusion give 9. If \(T\) is an octad then \(F=9+28-8+1=30\). If \(T\) is not an octad and some octad meets it in seven points, that is the only octad meeting it in six or more, giving \(F=9+7-1=15\). Otherwise the octads meeting it in six correspond to pairwise disjoint missed pairs of \(T\): with overlapping missed pairs, two octads would meet in at least five points. Thus \(9\le F\le13\) in this case.

In fact the latter interval collapses to 13 by looking at the shortened Golay code on \(A=T^c\). Since \(T\) is not an octad, \(A\) is not a codeword (the full all-ones word is). The only nonzero codeweights available in the shortening are 8 and 12. If its dimension is \(d\), let \(z\) be the number of its active coordinates, not necessarily all sixteen retained coordinates. Counting the weights across the \(2^d\) words gives
\[
 2^{d-1}z=8F+12(2^d-1-F),\qquad
 z=24-\frac{12+4F}{2^{d-1}}.
\]
Since \(F\ge9\), \(d\ge4\); since \(F\le15\) and \(z\le16\), \(d\le4\). Now \(z=(45-F)/2\) is integral and at most 16, so \(F\) is odd and at least 13. The nonoctadic cases \(F=13,15\) cannot have uniform incidence \(F/2\).

For a pinned octad, the shortened code on \(A\) has the all-ones word and 30 octads and cannot have a dodecad (complementation inside \(A\) would give weight four). Choose a vector-space complement to the all-ones word. This has dimension four and each nonzero member has weight eight, so every nonconstant Fourier coefficient of the multiplicity function of its sixteen coordinate evaluations is zero. Each point of the dual \(\mathbb F_2^4\) thus occurs exactly once. The octads are its thirty affine hyperplanes. This proves uniform incidence and gives one-, two-, and three-point incidences \(15,7,3\) by counting hyperplanes through the relevant affine span. Hence eight pins restore balance exactly for octads.

## 3. Full second-moment census

Let \(F(A)\) count full octads in \(A\). The criterion is that \(F(A\setminus\{i\})\) is independent of \(i\in A\). Every octad-free section of dimension at least two passes, since only the two-coordinate family survives. For the sections containing an octad the full subset sweep gives:

| Retained dimension | \(F(A)\) | Balanced sets | Their form |
|---:|---:|---:|---|
| 8 | 1 | 759 | an octad |
| 12 | 3 | 35,420 | union of two octads meeting in four |
| 14 | 7 | 91,080 | ten pins containing an octad |
| 15 | 15 | 12,144 | nine pins containing an octad |
| 16 | 30 | 759 | eight pins forming an octad |
| 18 | 45 | 113,344 | six pins not contained in an octad |
| 20,21,22,23,24 | 130,210,330,506,759 | all | at most four pins |

The unpinned shell in the last row is the ordinary Leech minimum shell; the census tests its octad part and the other two coordinate families also have uniform diagonals and vanishing cross terms. At dimension twelve the two octads and their symmetric difference are the only octads in their union, and cover every coordinate twice. For a fixed octad there are \(\binom84(5-1)=280\) octads meeting it in four; every such union has three unordered generating pairs, giving \(759\cdot280/6=35420\). At fourteen and fifteen use the affine hyperplanes above and remove two or one extra sites; inclusion–exclusion gives constant incidence \(15-2\cdot7+3=4\) or \(15-7=8\). These sufficient structural descriptions account for all the observed counts. The absence of other second-moment cases in the table is a finite-exact result: the replay marks weight-eight words of the standard parity-extended cyclic Golay code, computes all \(F(A)\) by the Boolean zeta transform and checks every one of the 8,845,181 sets with an octad.

## 4. Fourth moments without relying on the full census

For a proper section of dimension \(n\ge2\) with second-moment balance, write \(r=8F/n\). Its vector count is \(2n(n-1)+128F\), and a coordinate's fourth-moment sum is \(16(n-1)+32r\). Matching the radius-two sphere imposes
\[
 n(n-1)(n-4)+16F(n-22)=0.
\]
For integer \(F\ge0\) and \(2\le n\le23\), the only candidate pairs are \((4,0),(8,1),(16,30),(20,190)\). The last is impossible: four pins leave 130 octads by Steiner inclusion–exclusion. The \(n=16\) candidate requires a pinned octad by §2. For the three remaining cases, the cross fourth-moment sum \(16+32r_{ij}\) is exactly one-third of the diagonal. Sign parity kills every monomial of degree at most six with an odd exponent, since in an octad there is always an unused sign coordinate, and the two-coordinate family has independent signs.

| Section | Vectors | Exact design strength |
|---|---:|---:|
| any four retained coordinates | 24 | 5 |
| one retained octad | 240 | 7 |
| complement of an octad retained | 4,320 | 7 |

For profiles \((6),(4,2),(2,2,2)\), the sums are \(32(n-1)+16r,\ 32+16r_{ij},\ 16r_{ijk}\). The four-coordinate shell fails already at degree six (diagonal 96 versus 120). At dimensions eight and sixteen the incidence data \((1,1,1)\) and \((15,7,3)\) give exactly the radius-two sphere's sixth moments; central symmetry adds degree seven. In both, the product of the eight coordinates of any one surviving octad has sum 8, rather than its spherical value zero, proving failure at degree eight. Thus **24** (the scaled \(D_4\) or 24-cell description) and **240** (the scaled \(E_8\) section) arise from the exact same fourth-moment test, but diverge at the next even degree.

Run `node verify.js` (about 32 MiB for the main table) for the full subset census and the cross-fourth moments.
