# Exact oriented discount for every fresh-sheet insertion below twice its prime

Let r be a fresh sheet prime, S a nonempty old bank of k primes, and normalize each bank by its own H. This gives the **entire spectrum below 2r**, strengthening the [first-change law](https://github.com/eliottcassidy2000/math/blob/eb82d441fb4e6a7b4d4177a3ce9af4cfc4f1d432/research/mixed_prime_even_slice_mass_removes_separation_and_extends_insertion_20261214.md). When the old length-r block is absorbed into the new high r-slice, its cost is not simply additive with the old b=1 array. The exact discount depends on the oriented prefix signs on the old binary cube and, after subtracting r, is independent of the size of r throughout this window.

## The small old array and its signed readout

Write m=2^k. Let A be any valid old b=1 array with raw normalized mass U(A)=Σ|A|/m<r. Let C(A)=ΣM(A)/m be its old exact cost, with M_i(A)=|incoming_i|+|outgoing_i| at each site, M=max_i M_i. Fix B as either orientation of the unit old binary checkerboard; its support is the standard cube E={0,1}^k.

At x∈E, on every old i-line exactly one of the two prefixes of B is nonzero, valued ±1. Let s_i(x) be the corresponding prefix of A multiplied by this sign, and let t_i(x) be the other prefix of A (either sign is allowed). Define
```
J_B(A;x) = max( |A(x)|,  max_i [s_i(x)+|t_i(x)|] )   if x is in E,
J_B(A;x) = M(A;x)                                    otherwise.
```
Then |A|≤J_B≤M. Define the nonnegative discount
```
Δ_B(A) = (1/(2m)) Σ_{x∈E} [M(A;x) − J_B(A;x)] .
```
The exact normalized cost of the new block with r-slices (A, −A−rB, rB) is
```
r + C(A) − Δ_B(A).
```
In particular it lies between r+(U(A)+C(A))/2 and r+C(A). Only the old binary cube is needed to compute the correction, even if A has arbitrarily high old exponents permitted by its raw mass.

## Proof: bound every prefix, not just every entry

A zero-line-sum array in d coordinates containing an entry b has absolute mass at least 2^d|b|. Induct by fixing the coordinate of that entry in one dimension, obtaining a balanced slice, and charge at least as much mass off it by line cancellation. The same applies to an outgoing or incoming prefix across one axis considered as a zero-line-sum array on the other k−1 axes: summing in any remaining direction commutes with taking the prefix. Its absolute mass is therefore at least 2^(k−1) times the absolute value of any chosen entry. Both the part of A producing that prefix and its complementary part have at least that much mass, by the triangle inequality and cancellation. Thus **every old prefix at every site has magnitude at most U(A)<r**.

Use the [exact sitewise-maximum norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md) on the three slices. At slice zero, the new-axis bill is |A| and the total bill is M(A). At slice two the bill is r|B|. At slice one the new-axis bill is |A|+r|B|, whereas the old-axis bill reads M(A+rB). Outside E, both old prefixes of B are zero, even if a site is on an old line through the cube: the unit checkerboard cancels by the time one leaves its two adjacent levels. Inside E the prefix bound gives
```
M_i(A+rB;x) = r + s_i(x) + |t_i(x)|.
```
The total slice-one bill is consequently r|B|+J_B(A). Sum the three bills and divide by 2m, giving the formula and the lower bound.

For example with old sheet p=2, take A=(−1,−1,2) and B=(1,−1). The old cost is 3. The two choices of B yield r+5/2 and r+3, respectively, for every fresh r≥5. Old raw mass and old minimum degree agree in these two orientations; the marked comparison does not.

## Exact substitution on the spectrum

Count every oriented discrepancy separately, including the zero discrepancy once. Let Z_other consist of the old b-blocks other than 1 and r, convolved independently and truncated below 2r. In this range any old b=r block is either zero or one unit checkerboard in either orientation, and no other multiple of r is relevant. By [rigidity of the high inserted slice](https://github.com/eliottcassidy2000/math/blob/eb82d441fb4e6a7b4d4177a3ce9af4cfc4f1d432/research/mixed_prime_even_slice_mass_removes_separation_and_extends_insertion_20261214.md), a new nonbinary r-axis can occur only on b=1, and there the last slice is exactly rB. All other blocks simply acquire a binary r-factor. On b=1 every such allowed high slice has a unique first slice A, and satisfying the cost window requires U(A)<r by the r-prefix cost alone. Conversely every such A produces a valid array; keep it only if its displayed cost fits.

Consequently the two bank spectra differ, below 2r, by the formal truncated multiset identity
```
Z_new − Z_old =
  Z_other ⋅ Σ_{B=±} Σ_{A: U(A)<r}
    [ z^(r+C(A)−Δ_B(A)) − z^(r+C(A)) ].
```
Terms with exponent ≥2r are discarded. All indexing is in the old coordinates; no enumeration on the enlarged bank is needed. In particular after adding any external block cost, each affected oriented discrepancy can only move earlier, never later. The cumulative count at any cutoff <2r therefore weakly increases; individual coefficients need not.

There is also a short complement to the first-change theorem beyond this window. When r is smaller than every old prime, let p be the smallest old prime. The [two-smallest-sheet theorem](https://github.com/eliottcassidy2000/math/blob/5d8295a31f6a61da88decb1abd6cbee5a6e0e22a/research/mixed_prime_first_fraction_universal_two_smallest_sheets_20261214.md) gives the exact first change at r+p+1/2, not just invariance below 2r: both spectra agree with overpartitions at previous integers and only the enlarged bank has the two fractional orientations at that first changed value. Together with the old-smaller-prime insertion theorem, the first change is always r+p+1/2.

The reusable move is to bound every compressed prefix by the same raw mass using signed balance on all orthogonal axes, so that an added large slice has fixed signs. This turns a seemingly new high-dimensional comparison into a finite correction on the old marked cube. These are finite collision spectra, not the graph gap in Erdős #600.
