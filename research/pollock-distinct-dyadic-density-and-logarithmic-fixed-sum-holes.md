# Distinct octahedral certificates keep the density, but fixed-sum holes are logarithmic

Combine [Gauss's distinct upper-half window](https://github.com/eliottcassidy2000/math/commit/78393b48395fb366ea82b1872403cb415017f4b8) with [the dyadic target profile](https://github.com/eliottcassidy2000/math/blob/5e9747617f20673d9fe10f906f20d25b8145f3d6/research/pollock-dyadic-shell-density-and-marked-solid-parity.md). The **same 143/1920 lower-density guarantee** holds with seven *pairwise distinct* positive octahedral summands. On the other hand, in the small-Q region there are order log a intrinsic holes if the six companions must still have index sum 6a. These holes obstruct every six-term packet with that total, not just the reflection or shear charts.

Write O(n)=(2n³+n)/3. Given dyadic a, singleton c and target 6O(a)+O(c)+4aQ, the lower-half chart uses positive indices a±r_i with Q=r_1²+r_2²+r_3². Require Q<a². Dividing Q by its maximal power of four and scaling the coordinates keeps the collision conditions proper affine planes: r_i=0, r_i=±r_j, or a±r_i=c. By the uniform plane comparison in Gauss's proof, every sufficiently large reduced three-square norm has a representation off all these planes; the threshold is absolute and may be ineffective. A fixed bounded reduced norm yields at most O(log a) Q values in the whole lower half. Thus among the lower-half three-square Q's at most O(log a) fail this distinct witness test, uniformly in c. In the upper half Gauss gives O(1) failures uniformly. Applying the original unique c read (1≤c≤4a) incurs only O(a log a) missing targets in the whole dyadic chart, so neither its limiting profile nor the global 143/1920 lower bound changes. This last statement concerns the density of the explicit seven-term certificate family.

## Intrinsic holes for small powers of four

Let Q=4^j with (3Q)^(3/2)<3a, and suppose the six positive companions have sum 6a. Write their signed deviations u_i, so Σu_i=0 and u_i>−a. The octahedral equality gives
```
 4aQ = 2a Σu_i² + (2/3)Σu_i³.
```
The right side is at least (4a/3)Σu_i² since each u_i³≥−a u_i². Therefore Σu_i²≤3Q and |Σu_i³|≤(3Q)^(3/2)<3a. But the equality also makes Σu_i³ a multiple of 3a. Hence
```
 Σu_i³=0,    Σu_i²=2·4^j,    Σu_i=0.
```
For j≥1 all six entries must be even. To see this, reducing the square sum modulo 4 allows zero or four odd entries. In the four-odd case, reducing modulo 8 shows exactly one of the two even entries is 2 mod 4. But odd cubes equal their bases mod 8 and even cubes are zero there, so the vanished cubic sum and linear sum together require the two even entries to add to 0 mod 8. Contradiction. Divide the six even entries by two and descend. At j=0 the only possible multiset is ±1 and four zeros. Consequently the original multiset is ±2^j and four zeros, which **never gives six distinct companions**. This works for every singleton c; its value is irrelevant after subtracting O(c).

For example all 4^j≤a^(2/3)/2 are in the proved range, providing (1/3)log₂ a+O(1) holes. Thus the logarithmic order is sharp for the additional exclusions imposed by distinctness among the targets already covered by the paired-plus-shear chart, with c and the companion index sum fixed. Both of Gauss's main charts have that sum. An alternative chart can only fill these holes by changing the six-index total (which must still respect the octahedral mod-4 lock). This does not rule out seven distinct octahedral summands in the original unmarked problem.

Compare [the minimal index-sum repair](https://github.com/eliottcassidy2000/math/blob/04645da93797ef9c008937e9b16bf793fd563277/research/shannon-pollock-octahedral-minimal-index-sum-repair.md): the sum is a marked datum, not automatically preserved by finding a different representation. The doubled norm descent also differs from the [finite Pythagorean move lock](https://github.com/eliottcassidy2000/math/blob/b1927626fe8ab2f1ea33ab0f16674fa0aafce35e/research/shannon-pollock-finite-pythagorean-bank-prime-lock.md): this time not one legal motion, but the entire distinct fixed-sum fiber is empty.
