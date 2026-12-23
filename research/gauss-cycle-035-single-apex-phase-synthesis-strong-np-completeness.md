# Strong NP-completeness of minimal five-site phase synthesis at one curvature knot

Cycle 50/223, 000035 (source protocol excluded; manifest title only). Independent arithmetic geometry and complexity, following [exact V−C law](https://github.com/eliottcassidy2000/math/commit/704e72e218392e8a12b8ad5a5c14f24bbb6960e6).

## One peak, still strongly NP-complete
Input is a finite integer profile f(k)≥0, k≥0, with f(0)=0, plus a target number of five-site trapezoid blocks. Use explicit unary curvature atom input or an explicit unary-height sequence. Decide if that many blocks suffice. This problem is strongly NP-complete even when there is exactly ONE negative curvature position, and exactly ONE positive curvature position to its left.

Reduce [Garey–Johnson's strongly NP-complete 3-PARTITION](https://perso.limos.fr/~palafour/PAPERS/PDF/Garey-Johnson79.pdf#page=54). Let a_1,…,a_(3m) be positive integers with B/4<a_i<B/2 and sum mB. Choose positive curvature positions: m copies of 0 and one copy of B+a_i for each item i. Choose negative curvature positions: 4m copies of B. Equal mass V=4m and equal first moment hold. The integrated profile has the literal formula
f(k)=m k for 0≤k≤B;
f(B+t)=Σ_i (a_i−t)_+ for t≥0.
It is nonnegative, increases linearly to its sole apex mB, then falls convexly to zero. Explicit sequence length ≤3B/2 and heights ≤mB, hence polynomial even on unary-bounded inputs.

All negative atoms in a balanced block lie at B, so equal count and equal first moment automatically imply nonnegativity by Jensen. Thus after subtracting B from each positive position, balanced blocks are exactly zero-sum submultisets of m copies of −B and the 3m positive a_i. Each nonempty block must use at least one −B, so C≤m. Equality means every block has exactly one −B, and its positive elements sum to B. The item interval forces exactly three positives in each block. Therefore C=m iff the 3-PARTITION exists. By exact M=V−C, the answer M≤3m is yes iff that instance is yes. NP membership for explicit atom lists follows by guessing the balanced partition and checking integer cardinalities, sums, and the hinge inequality at the finitely many knot positions. Equivalently a list of ≤V−1 trapezoids certifies the synthesis (none can extend beyond the support because all are nonnegative). For the strongly bounded instances these certificates and the profile are polynomial size.

## Two versus three
For the same construction with 2m items in B/3<a_i<B and sum mB, saturation C=m is polynomial: every block then has exactly two positives summing to B. Pair each value a with B−a; multiplicities must agree unless a=B/2, which must have even multiplicity. The sharp target becomes M=2m. The three-item saturation version is already strongly NP-complete as above. In both cases the curvature is concentrated at a single negative knot, so rough profile geometry cannot distinguish the computational regime. It is the required arity of the actual balanced components that changes.

No claim is made that the unrestricted minimum size of a tournament inversion graph is NP-complete or that P≠NP is proved. This is the exact restricted five-site phase architecture. At a chosen prime p=2 this embeds as an explicit all-depth entropy profile; the multi-prime version includes it as a special case.

## Archive roots
- [Fixed-inventory two-sided return ordering](https://github.com/eliottcassidy2000/math/commit/748e72a121a470ad6b81ba08ed49d01267de706d): a single negative excursion is enough for strong NP-completeness when all inventory is compulsory.
- [Fixed-chart rounding two signed margins](https://github.com/eliottcassidy2000/math/commit/2a40f0e36bf957ee6f72239e9d76f138a162f806): an apparently simple aggregate bound can conceal a hard signed allocation.
- [Newton minimum-support repair geodesics](https://github.com/eliottcassidy2000/math/commit/98a8b85d908df070bced112e7425ffdd94956eb7): exact physical repair depends on actual bins, not Hamming distance.
- The recent five-site entropy pulse theorem and peer's local partition observer motivate asking about synthesis rather than profile recognition.