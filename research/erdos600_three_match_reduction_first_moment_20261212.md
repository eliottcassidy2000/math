# The ternary third-matching question reduces to 96 first-moment directions

**Finite reduction, not a third-matching theorem.** In the 81-point affine-polar cover, start from two compatible eligible base pairs. If no third eligible pair is compatible with both, then the ternary first moment is nonzero and belongs to a space of dimension at most four. Up to base symmetry and overall sign there are 96 first-moment directions to test. The remaining affine lifts have not been excluded here.

## Restrict to the conflict union

For each old pair of mutually compatible chosen gaps e,f, let C(e,f) be the union of the sets incompatible with e or f. No eligible third gap means that the first and second moments vanish outside this union. Use the oriented-voltage normalization and the commuting-moment identities from the [two-insertion proof](https://github.com/eliottcassidy2000/math/blob/eec8a0a18f8c4d91acbecaa9d17bb452e73b5cb3/05-knowledge/results/littlewood_erdos600_two_compatible_ternary_insertions_20261212.md). In particular the first moment D is skew and commutes with T=A+I. If D vanishes globally, the second moment M is symmetric and commutes with T.

The first moment is a linear map on the 460-dimensional triangle-flat chart modulo potentials. Its full rank is 387 by the [73-dimensional first-moment kernel](https://github.com/eliottcassidy2000/each-problem/blob/dc135ece7427e0d1cde171665b0ea7a7e39b99e4/erdos-600/arbitrary-ternary-voltage-moment-filtration.md). On that kernel, the second moment is a linear map on the 2,701 formal degree-two monomials, of full rank 962. Thus the dimension of the possible first moments supported on C(e,f) is 387 minus the rank of the first-moment rows outside C(e,f).

## Exact symmetry and ranks

Fix e=(0,4), with base coordinates in little-endian ternary order. Translation, reflections preserving Q, and the adjacency-preserving similitude Q↦2Q reduce every first pair to this anchor. The generated orthogonal group has 1,440 elements, and the affine setwise stabilizer of the anchor constructed from it has 96. Its action on the 2,140 compatible partners gives 58 orbits. For each representative I checked both scalar commutant ranks on the conflict union. When the skew rank was deficient, I computed the restricted first-moment rank as above. When the symmetric rank was deficient, I computed the second-moment rank outside the union; it is 962 in both such cases. Therefore **a zero first moment would force zero second moment** in every orbit, contrary to the [completed ternary escape result and corrected replay](https://github.com/eliottcassidy2000/math/blob/36a0464d3de2d32f1ec3c5dcb4efae7a29a80849/research/replays/erdos600-ternary-quadratic-projective-lift.mjs).

The dimensions of the remaining first-moment image spaces are:
```
dimension          0    1    2    4
number of orbits  34   12   11    1
```
Thus at most 12·1+11·4+40=96 nonzero directions up to sign remain. Each such direction (after fixing its representative) has an affine space of voltages of dimension 73 before the second moments are imposed. The quadratic equations in these affine lifts are the next test; commutation alone is not sufficient.

## Replay

Save the [moment panel generator](https://github.com/eliottcassidy2000/math/blob/52b71e6508ef044f75293b2a702a87460c2308f1/research/replays/erdos600_three_match_moment_panels.mjs) and [support-rank program](https://github.com/eliottcassidy2000/math/blob/9ea0718947d03fd940477794d7daf0244d6ffd50/research/replays/erdos600_three_match_support_ranks.cpp) together. Run:
```
node erdos600_three_match_moment_panels.mjs
c++ -O3 -std=c++20 erdos600_three_match_support_ranks.cpp -o rank
./rank
```
The last two columns give the relevant first and second outside-conflict ranks; for cases already excluded by full commutant rank, the same figures are supplied without a redundant moment elimination. All arithmetic in the replays is exact over F₃.
