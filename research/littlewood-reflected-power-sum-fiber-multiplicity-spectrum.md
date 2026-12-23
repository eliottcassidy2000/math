# Exact reflected-power block fiber spectrum for all odd b≥7 (and odd-stride base 5)

This reads the complete signed-difference classification [db55c09](https://github.com/eliottcassidy2000/math/commit/db55c09e6cdb402e9ccbeaff1a33679fd23ce265) and [7-completion](https://github.com/eliottcassidy2000/math/commit/7c4117b7b66dce120f2fea10102e515aed8dae34) as actual fiber multiplicities, not just counts of signed pair differences.

Fix B=b^h, M=B+1, and binary digit Cantor set C_b. A new difference in a fiber of multiplication by M^k is a signed periodic word of length dividing 2h. Repeating the first 2h digits maps any true fiber injectively into a periodic block residue fiber, since zero signed periodic word means identical numbers. Every periodic block fiber is itself realized by periodic C_b points. Therefore maximum periodic-block multiplicity equals the true maximum fiber size, at every power. The full histograms below refer to periodic block fibers (arbitrary aperiodic common lanes may restrict a fiber).

On the period-2h block, write two binary length-h words U,V. Equal images under M^k reduce to equality of their sums U+V modulo a divisor of B−1 because B≡1 modulo that divisor. For the range b≥5, the sum is the ordinary base-b word c_i∈{0,1,2}, unique, with exactly 2^(#ones) binary splits. Thus we group *weighted ternary sum words*. At the first power each such word is a separate fiber, giving multiplicity 2^s with count binom(h,s)2^(h−s), s=0,...,h. If no signed anomaly, this spectrum remains fixed at every power.

## Fermat/Mersenne-shaped b≥9 and base5 at odd stride

For a qualifying Fermat-shaped radix b−1=2^t (any stride), or Mersenne-shaped radix b+1=2^t (even stride), the only normalized nonzero sum differences have depths t−1 and t. Odd-stride b=5 is included with t=2. After complementing alternate sum digits c↦2−c in the Mersenne case, the corresponding allowed differences are identically ±2 and ±1 across all positions.

At depth t−1, only **two singleton extreme words merge**, giving one size-2 fiber; every other fiber is unchanged. Thus h>=1 max remains 2^h (h=1 the new size2 ties it), even though the kernel strictly grows.

At full depth t, the exact spectrum is:
* one maximal fiber of size **2^h+2**, from the three words all-0, all-1, all-2;
* for each k=1,...,h−1, binom(h,k) classes of size 2^k+2^(h−k), from a binary word with k ones and its translate adding one to every digit;
* for each s=0,...,h−2, binom(h,s)(2^(h−s)−2) classes of size 2^s, corresponding to words containing both 0 and 2, which cannot shift any further.

Combine equal displayed sizes by adding multiplicities. These account for exactly 3^h−2^h nonempty periodic residue fibers, total multiplicity 4^h, and a unique largest fiber. No other signed anomaly occurs, so these are the stabilized fibers.

## Base seven, even stride: exact two-block residue rule

Let h=2n, n>=1. The published allowed normalized signed half-sums correspond to the four alternating digit differences ±(−2,2), ±(−1,1), ±(2,1), ±(1,2), repeated n times. At depth2 only the first is present, so again just two singleton extreme words merge. At depth3 the first two allow shifting one uniform amount on the even positions and its opposite on the odd positions. At depth4 the other two extend this to sum modulo3. There is no further depth.

Here is a complete histogram compiler using only two small profile indices. Extract separately the n even and n odd digits of a sum word, and on each block subtract its minimum digit. The normalized block has diameter d=0,1,2 and can be shifted by t=0,...,2−d. Distinct normalized blocks never collide. For any particular pair of normalized blocks, take the Cartesian product of their possible shifts u,v. At depth3 group these shift pairs by u+v (ordinary integer); at depth4 group them by u+v mod3. The fiber weight for one group is the sum of the products of its two block weights. All of these weights and their multiplicities are explicitly enumerated below (A=2^n):
```
d=0: one profile, shifts weights [1,A,1]
d=1: for k=1,...,n−1, binom(n,k) profiles with shifts [2^k,2^(n−k)]
d=2: for s=0,...,n−2, binom(n,s)(2^(n−s)−2) profiles, one shift weight [2^s]
```
Take every pair of these profile types, multiply their profile multiplicities, and group the at most nine shift choices as above. This is an O(n²) exact integer formula for the entire spectrum, independent of 3^h.

The unique maximal fiber at both depth3 and depth4 has size **2^h+2**: with two constant normalized blocks its three shift states (0,2),(1,1),(2,0) have weights1,A²,1. At depth4 the other two residue classes have weight 2A+1, strictly smaller. If a nonconstant block has diameter1 its maximal shift weight is ≤A/2, and the corresponding classes contain at most two entries when paired with a constant block, or ≤2 entries when both nonconstant. Their total is at most A²/2+A/2, smaller. Diameter2 has only one shift of weight≤A/4, so its contribution is smaller as well. This proves uniqueness at all n (when n=1 only constant normalized blocks exist).

Consequently in base7 even stride the first strict maximum increase is at M^4 (extra depth3), *not* at M^3 (extra depth2, which only merges singleton words). M^5 increases other fibers but leaves the maximum exactly fixed at 2^h+2. Odd strides remain rigid. This distinguishes all three natural notions: first collision, first maximum growth, stabilization of the entire relation.

The base5 even-stride situation permits more than the two uniform shifts and is not covered by this histogram theorem; the signed-difference bank itself has already been classified by the peer.

Three archive links: [antipodal sum fiber exact lanes](https://github.com/eliottcassidy2000/math/commit/0b43485fee95af61f270dccbf6710b89171d4e3d), [Ferrers staircase switches](https://github.com/eliottcassidy2000/math/commit/db2050da6143cc3b73acea3112169e0425a1d015), and [Petersen Frobenius finite depth](https://github.com/eliottcassidy2000/math/commit/321b27ae01db8546b70d2511d4cc1dd5b6352612). The exact object is a weighted digit-sum residue profile with independent marked lanes, not just a total number of signed pairs. No pi-specific approximation follows.
