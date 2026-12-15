# Keeping the F=U+S shores gives a new nine-clock joint law

The [arithmetic matching chart](https://github.com/eliottcassidy2000/math/blob/c75293ee8debf6684e2acea5d4bf824f33b4f726/research/paley-nine-joint-petersen-seams-and-fus-matching-chart.md) sends the three prime tags and their three nonsquarefree copies for p²qr to a perfect matching on six labels. Forgetting the two colors gives the whole nine-clock. Here **keep** the prime and copy shores. A matching is called clean if every pair links the two shores. The nine-clock's six clean charts and nine mixed charts are a new cut, not one of the five-versus-ten Petersen cuts.

## Full marked polynomial

Encode a clean matching by a permutation σ of three objects. A one-step switch between clean matchings is a transposition, so their induced graph is K3,3 (even versus odd permutations). A mixed matching has just one cross pair (i,j); the two within-shore pairs are forced. Changing one endpoint of this cross pair gives all switches within the mixed shore, so its induced graph is the 3-by-3 rook graph. A clean σ attaches to a mixed (i,j) exactly if σ(i)=j. Thus the clean and mixed sides have respectively three and two cross neighbors per vertex. In the published duad correspondence the six clean vertices, for shores 012 and 345, are triangles of duad labels {03,04,34} and {12,15,25}; their internal exchange adjacency is between the triangles, not along them.

For a uniformly chosen minimal marked repair (spanning tree), let X count crossing switches, Y count clean internal switches and Z mixed internal switches. The exact joint probability generating function is
```
E[x^X y^Y z^Z]
 = x · (2y+x)/3 · ((3z+2x)/5)^4 · ((6yz+2xy+6xz+x²)/15)^4.
```
In particular put y=z=1. With independent terms the crossing law is
```
X = 1 + Bern(1/3) + Bin(4,2/5)
      + Bin(4,1/3 + sqrt(10)/15) + Bin(4,1/3 − sqrt(10)/15).
```
It has mean 28/5. Both shores remain connected exactly at X=1, of probability (2/3)(3/5)^4(2/5)^4; in that event their two internal trees are independent uniform trees and the single seam edge is uniform among 18. The internal counts have covariance −8/75: the last four packets each contribute covariance 6/15−(8/15)(12/15)=−2/75; the other packets affect at most one shore. The formula retains a joint allocation even after the scalar crossing law is integrated out.

**Proof.** Weight clean internal edges by y, mixed internal edges by z, and the seam by x. The rectangular incidence C has entries 1_{σ(i)=j}. Its row Gram counts the number of agreements of two permutations: C Cᵀ=3I+A_(K3,3). Thus the constant has singular value sqrt(6), the parity difference has singular value zero, and the four dimensions of within-parity zero-sum have singular value sqrt(3). On the mixed side CᵀC has diagonal 2, entries 0 for distinct cells sharing a row or column, and entries 1 for cells sharing neither. Consequently the 4-dimensional row/column-contrast space is its kernel, and the 4-dimensional interaction space is its 3-eigenspace. The corresponding rook adjacency eigenvalues are 4,1,−2 on constants, row/column contrasts and interactions. The weighted Laplacian's nonzero determinant factors are:

* 5x on the two constant directions after discarding the global constant;
* 6y+3x on the clean parity direction;
* 3z+2x four times on the mixed row/column contrasts;
* four two-by-two determinants (3y+3x)(6z+2x)−3x² on the matched interaction spaces.

Divide their product by 15 for the tree cofactor, normalize at x=y=z=1, and simplify. The one-crossing conditional independence also follows by taking a tree on each shore and adding one seam edge; no weighted product theorem is needed for that part.

## Beyond the three prime tags

For an abstract carrier with m labels on each of two shores, consider all perfect matchings and the same switch of two pairs. If there are k internal pairs per shore, the number of cross pairs is m−2k. The number of neighboring charts in the preceding and following strata is exactly
```
k -> k−1: 2k²;       k -> k+1: binom(m−2k,2).
```
To go down, choose one internal pair from each shore and choose either cross re-pairing. To go up, choose two cross pairs and use the unique re-pairing that puts both back inside their shores. All other switches preserve the stratum, so the projection of the uniform-neighbor walk has an exact birth–death transition law. The population of stratum k is
```
(m!)² / ( 2^(2k) (k!)² (m−2k)! ).
```
Choose and match internally on each shore, then match the remaining labels across shores. The ratio of successive populations is exactly the ratio of outward and inward switch counts, as required by the uniform stationary measure. This is a transferable marked-pair model, not an assertion that p^kqr has the same arithmetic balance when the repeated exponent changes (the archived equality F=U+S singles out exponent two in this family).

Archive contrasts: [the tagged divisor-coordinate split](https://github.com/eliottcassidy2000/math/blob/1b85e96e02dfa37c0b5fdb135ede00913d620756/05-knowledge/results/trijection_reset_20261020/arithmetic.md) specifies what is retained; [the ternary Golay repair](https://github.com/eliottcassidy2000/math/blob/31626563a33f491ffa4c383217fd98d5efa28eab/research/petersen-two-golay-marks-nine-integral-orthogonality.md) gives a different marked completion of the ten faces; [unequal-precision Witt comparisons](https://github.com/eliottcassidy2000/math/blob/96fc22f519faf67effde555cf8a16956279d0c2f/research/witt-projective-unequal-precision-pairwise-gluing.md) are a distinct example where preserving a named matching frame matters. No unmarked sphere count is inferred.
