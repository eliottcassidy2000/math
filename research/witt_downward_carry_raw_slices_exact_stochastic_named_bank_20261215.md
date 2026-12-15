# Downward raw slices give an exact robust named-bank law for Witt carries

**PROVED for the marked unit-shear model and binary linear read banks.** The source's unrestricted product is a special case. No claim is made that its later auxiliary restrictions, or a comparison across primes, preserve the hypotheses.

[The released three-address source trace](https://github.com/eliottcassidy2000/math/blob/53b0890ff43656c2fb30f37fa61e714af07a1fad/research/absolute_shtuka_release_selector_three_address_carry_20261215.md) reads the discrepancy of two marked unit-shear paths as a bit 1_(y+z>=b) in each coefficient, with 0<=y<b and 0<=z<c<=b. [Ramanujan's coupled-slice bound](https://github.com/eliottcassidy2000/math/blob/dc7403ae21a7630bb9a2a4cdfed2184f9dfddd8b/research/witt_carry_pools_digit_lower_coupled_slices_20261215.md) proves optimality of a named bank for the zero syndrome under a coordinatewise decreasing law on **carry bits**. Two questions remain: which restrictions on the **underlying addresses** imply that law, and does the same named bank work for tests allowing several nonzero output bits?

## A raw-address criterion with no independence assumption

Give the full finite set of middle/donor digit pairs an arbitrary joint point-mass function that is coordinatewise nonincreasing in all their least nonnegative representatives. In particular a uniform slice cut out by upper bounds on nonnegative weighted sums has this property; intersecting any number of downward constraints preserves it. Extra address coordinates not involved in the carry may be included and then summed out. The law of the unit-shear carry vector C is coordinatewise nonincreasing.

**Proof.** Choose a carry bit equal to one and hold every other pair fixed. In its pair, send
```
(y,z) ↦ (b−1−z, b−1−y).
```
The two new coordinates are nonnegative since z<c<=b and y<b. Since y+z>=b, each strictly decreases from the original coordinate, so the new donor is still <c. The new sum is 2b−2−(y+z)<=b−2, eliminating exactly this carry bit. The transformation is an involution on the ambient b-by-b square, so it is injective on the restricted box. It increases point mass and fixes the remaining carry bits. Sum over the source points. Arbitrary coupling of the different pairs is allowed; no conditional product estimate is needed.

This is a sufficient source test, not a necessary characterization of safe slices. In particular a modular condition or a relation of equalities need not define a downward subset in the marked canonical representatives.

## Independent robust extension used with the raw criterion

The binary robustness theorem was independently obtained in [Euclid's Newton proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cc950893f781850aa37088cc4e67bc6168e27ab0/notes/digit-lower-carry-named-bank-all-fault-thresholds-20261215.md) and [Gauss's determinant-matching proof](https://github.com/eliottcassidy2000/math/blob/85bd3b1721d6ad8c53e4b9c140f24ac4e0a8592f/research/witt_carry_antitone_all_fault_thresholds_20261215.md). The point of combining it here is the sharp preceding-address test, rather than assuming decreasing carry masses on an external slice.

Let C have any coordinatewise nonincreasing law on {0,1}^D, not necessarily the preceding shear law. Let L be a binary r-by-D matrix of rank r and P any r independent columns of L. For every affine output offset v and every e>=0, **simultaneously for the same P**,
```
Pr[ wt(L C + v) <= e ] <= Pr[ wt(C_P) <= e ] .
```
Here wt is the number of nonzero output bits. A bank with redundant rows also satisfies this inequality after choosing an independent row subbank and its pivot set: a small full-bank weight implies a small subbank weight.

In particular the smallest detection probability when up to e nonzero reports may be erased is attained by a named coordinate bank. If comparing banks for just one e, minimize Pr[wt(C_P)>e] over pivot-sized subsets; the same named set that beats a given pool at every cutoff need not minimize over *all* named sets at every cutoff. Any nondecreasing penalty of output weight obeys the same comparison.

**Proof.** Condition on the nonpivot bits, or work with unnormalized point masses on that fiber. The map from its r pivot bits to the r outputs is an affine bijection A. Let B_e be the binary radius-e Hamming ball about zero. The square-free monomials of degree at most e evaluate invertibly on B_e: the values are the inclusion matrix for subsets of size at most e, triangular with diagonal one. Substitution by an affine bijection preserves that polynomial function space (use X_i²=X_i) and is invertible. Hence evaluation at A^(-1)(B_e) is still independent in the dual of that space.

For any downward set D_0 of pivot tuples, restriction of the polynomial space to D_0 has rank |B_e ∩ D_0|. Monomials indexed by supports outside D_0 vanish there; the remaining monomials retain the same triangular witness at B_e ∩ D_0. Since evaluation at A^(-1)(B_e) ∩ D_0 is an independent subfamily of the affine information set, its size is at most |B_e ∩ D_0|. Apply this to every superlevel set of the decreasing point masses, and sum by layers of mass. This gives the asserted fiber inequality. Summing the fibers proves the comparison. The old zero-syndrome injection is the special case e=0, but the proof for all e uses the invariant polynomial function space rather than claiming that Gaussian elimination preserves output Hamming weight.

The [digit-lower erasure result](https://github.com/eliottcassidy2000/math/blob/5d35a4fa1c80e9229e68ddea4a01a401c5d81406/research/project11_digit_lower_selector_slices_exact_joint_erasure_ranks_20261215.md) motivated the rank restriction. Here the rank counts an intersection with an affine image of a ball, not a minimum union of evaluation supports. The same argument extends to the finite-field digit-index ball if one uses an ordered alphabet covering all of F_q and a cutoff on the **sum of digit indices**, not ordinary q-ary Hamming weight.

## Exact controls and source boundary

The uniform law on the three-bit even-parity plane is not downward; a parity check is always blind despite fair individual bits. This is the counterexample in the linked coupled-slice work. Thus dropping the raw hypothesis entirely is not valid. Conversely raw digit-pair coupling through a common upper total-height cut is allowed by the reflection. Neither observation implies the original M83622 comparison is closed under conditioning on its chosen outputs or a nonlinear transformation of the measured witnesses. The [measured-shear translation](https://github.com/eliottcassidy2000/translations/blob/715a0f260e2471a9a84559c5fc40e2cd00c24e8a/absolute-shtuka/released-measured-shear-and-canonical-carry.md) still requires the same canonical representatives for the two paths.

**Replay.** Enumerating all 168 invertible binary 3-by-3 matrices, 8 affine offsets, 20 downward subsets and 4 weight thresholds gives 107,520 cardinality inequalities, all verified. Enumerate raw integers 2<=c<=b<=80 and carrying pairs y+z>=b; the reflection checks all 1,749,060 pairs for strict coordinate decrease, injectivity within each rectangle, and zero carry. These checks do not model an arithmetic distribution of internal labels in the original proof.

## Sharp extension to arbitrary unit flags on disjoint rectangles

More generally give each named carry site its own disjoint finite product of ordered chains U_i, with an increasing event E_i defining whether the flag is one. Every decreasing joint raw weight gives a decreasing flag law **if and only if** each event occupies at most half of its own uniform product box. The necessity is the uniform raw law. For sufficiency, fix every other raw coordinate. On the remaining product box the weight is decreasing and the indicator of E_i increasing, so their uniform covariance is nonpositive. One proves this opposite-monotone product inequality by induction on the coordinates: in one chain use the mean of (f(x)−f(y))(g(x)−g(y))/2, and in more coordinates condition and apply the same inequality to the conditional means. Hence the total weight of E_i is at most its uniform fraction times the fiber weight, at most one half. Sum over the other raw coordinates giving a specified flag pattern. This proof also works relative to a product base with each coordinate's own arbitrary one-dimensional reference probabilities, by weighting the same covariance identity.

For the threshold flag 1_(y+v z>=b), v a nonnegative integer, the exact condition is Σ_(z<c) min(b,vz) <= bc/2. This counts a flag, not the magnitude of a possible multiple wrap. When v(c−1)<=b it reduces to v(c−1)<=b, so all such single-wrap slopes are safe. The same theorem applies in each disclosed product fiber, for example after fixing each donor and one middle congruence class per site. If the flag is at most half under the uniform law in every retained fiber, any mixture of the decreasing conditional raw laws still passes. This complements [Riemann's sharp head-cutoff calculation](https://github.com/eliottcassidy2000/math/blob/34bd514c9eb01743d5e384f37ba3a99cfb2dff45/research/absolute_shtuka_release_carry_conditioning_exact_head_cutoff_20261215.md); it does not assert that every fiber there passes beyond his cutoff. Distinct raw sites are necessary for this universal statement: copying the same nonconstant, unbiased flag twice creates positive mass at 11 and none at 01 even under uniform raw input.

Extra finite control: enumerate all downward subsets of rectangles 2<=c<=b<=5 and all integer slopes 0<=v<=9 satisfying the half-box condition. The increasing-flag fraction never exceeds one half in **1,729** subset/slope cases.
