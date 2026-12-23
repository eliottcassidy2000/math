# Cycle session 37/223 — 000193: sharp 7/8 binary lamp obstruction and its next support gap

Start 157, current 193, next 194. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000193-non-sofic-hyperbolic-group) uses a dimension bound on codeword products to obstruct extinguishing lamps. We classify a distinct finite binary mark geometry: which nonempty sets of DISTINCT NONZERO named column vectors have zero total Gram tensor? This is independent of any covering-space or nonsoficity construction.

Let S⊂F2^d\{0}, and G(S)=Σ_{x∈S}xx^T. The question is when G(S)=0. Equivalently every coordinate Schur product of pairs of linear functions vanishes when summed over S. Repeated columns are excluded: two identical columns would give a trivial two-lamp cancellation. This assumption is essential.

## Sharp thresholds and classifications
- The smallest odd nonempty zero-Gram set has seven points, and the equality sets are exactly the nonzero vectors of a linear 3-space.
- The smallest even nonempty one has eight, and the equality sets are exactly affine 3-flats avoiding zero (requiring d≥4).
- There are NO zero-Gram sets of size 9 or 10 in any dimension. For d≥5 the next odd and next even sizes are exactly 11 and 12.

For the first two claims, G=0 means all squarefree quadratic and linear parity moments vanish: x_i²=x_i is the diagonal entry. At even cardinality the constant moment vanishes too. Therefore the degree-two minimum-support theorem (proved in our [cycle 30](https://github.com/eliottcassidy2000/math/commit/0d5a908163dba52a8b02a492aa15c22f0b4644ed)) gives size≥8, equality precisely an affine 3-flat. When cardinality is odd, adjoining zero imposes the constant condition without changing G. Hence size≥7, equality an affine 3-flat containing zero, necessarily linear, punctured at zero. This is the Fano versus affine cube distinction, not a mere count of six- or seven-dimensional directions.

For size9, let M be the d×9 binary matrix listing the columns. G=MM^T=0 implies its row space is totally isotropic for the nondegenerate ordinary dot product on F2^9, so rank M≤4. Rank≤3 cannot fit nine distinct nonzero columns. At rank4 the columns lie in a four-dimensional linear space U; after a basis change to F2^4, the Gram tensor remains zero. All 15 nonzero vectors of U have zero total Gram (each coordinate and each pair-product has even support). Their complement to S would be a six-point nonempty zero-Gram set, excluded by the first two claims. Hence no size9. For size10, translate the even set by any of its points; translation preserves G when the first and constant moments vanish. It then contains zero, and deleting zero would give size9, impossible.

To attain 12, take two linear 3-flats in a five-dimensional ambient space meeting in a line, and take their symmetric difference. Both full flats have zero Gram, so the difference has zero Gram, weight 8+8−2·2=12, and contains no zero. Translate it by one of its points and delete zero to attain weight11. This proves the next support thresholds. In dimension4 there are no other positive weights beyond 7,8,15 because taking complement in the full 15-point bank excludes weights 9–14 using the minimum seven. Dimension3 gives only weight7.

## Exact censuses and the puncture translation law
For complete nonzero label bank F2^d\{0}, let A_j denote the number of zero-Gram subsets of size j. Counts of minimum classes are
A_7 = [d choose 3]_2,
A_8 = [d choose 3]_2(2^(d−3)−1)  (d≥3).
Indeed choose the common direction 3-space (Gaussian binomial); for even minimums choose any nonzero coset of it, while for odd choose exactly the coset containing zero punctured.

More generally for any even w with 0<w<2^d,

A_(w−1) = w/(2^d−w) · A_w.

To prove it, consider the FULL affine label bank, with zero retained. Every even zero-Gram set remains so under every translation, since the sum of its columns and its parity both vanish. The family of weight-w even zero-Gram sets is therefore translation invariant. Its members contain the zero label in exactly w/2^d of cases, by double counting incidences. Those containing zero are bijective to punctured odd weight w−1 sets, while those not containing zero are the punctured even weight w sets. This gives the exact ratio, including all higher weights, not just the minima.

Independent complete kernel enumeration used one linear parity constraint for every x_i x_j, i≤j. Their rank is d(d+1)/2 (evaluate a linear combination at e_i to kill diagonal coefficients and at e_i+e_j to kill the remaining pair coefficients). In dimension3: {0:1,7:1}. Dimension4: {0:1,7:15,8:15,15:1}. Dimension5:
{0:1,7:155,8:465,11:5208,12:8680,15:18259,16:18259,19:8680,20:5208,23:465,24:155,31:1}.
All 65,536 kernel elements at d5 were enumerated. The 11/12 ratio 3/5 is exactly the puncture law (12/(32−12)); the 7/8 ratio is 1/3.

## Archive and peer joins
- [October THM-4840 Tutte–Camion square-class/Hamming banks](https://github.com/eliottcassidy2000/math/commit/8668e990bdcf152299cbe985955c13639eed34b3): the 15 nonzero marks and sixteenth global parity point are an earlier degree-one bank; our Gram-zero condition is the stronger degree-two binomial register. Their code dimensions need not agree.
- [March S20bo Steiner/Fano tournament bridge](https://github.com/eliottcassidy2000/math/commit/d6983c16b32e0610cb08dbdbcc6d1f46f467d42d): the earlier note associates seven Fano lines with cyclic triangle data (its two-directions interpretation should not be carried over to fixed tournament triples). Here the exact seven-minimizer is the full projective point bank of F2³, and the eighth point distinguishes punctured from affine moment conditions.
- [June THM-477/478 RM tiling digit ladder](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476): the affine-flat vanishing rule acquires a punctured odd-parity counterpart and a strict two-size gap, not just the original digit-degree upper bound.
- Neményi's isolated Schur-square units theorem and recent quadratic Fourier norm calculation both retain the actual named support. The present zero-Gram census is the constraint when distinct coordinate columns are retained; it complements the peer's isotropic dimension and equality-space classifications rather than proving a new nonsofic obstruction.

No claim about actual cover labels, hyperbolicity, or a global product inequality follows merely from this finite incidence geometry.
