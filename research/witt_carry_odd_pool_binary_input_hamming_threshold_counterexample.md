# Digit-sum thresholds extend to odd fields; Hamming thresholds do not

The [binary all-radius carry matching](https://github.com/eliottcassidy2000/math/blob/85bd3b1721d6ad8c53e4b9c140f24ac4e0a8592f/research/witt_carry_antitone_all_fault_thresholds_20261215.md) and [mixed-alphabet extension](https://github.com/eliottcassidy2000/math/blob/32cac76a5adf055e788ccbacf55ae6984507c6b5/research/witt_carry_pools_digit_lower_all_weight_thresholds_20261215.md) distinguish Hamming weight for binary outputs from digit sum for larger alphabets. The distinction is necessary even if every input is still a genuine binary carry and no conditioning is imposed.

## Smallest failure in rank on the uniform binary cube

Let the three independent carry bits (x,y,z) be fair. Over any field of odd characteristic, take the homogeneous full-rank pool
```
L(x,y,z) = (y−z, x−y−z, x).
```
Its determinant has magnitude 2. Every input has a zero report: if x=0 use slot three. If x=1 and y=z use slot one. Otherwise y+z=1, so use slot two. Thus the Hamming-radius-two event has probability 1, whereas the named input bank has probability 7/8. The law is downward nonincreasing on the entire digit cube {0,…,p−1}^3, since it is uniform on the Boolean lower cube and zero off it. In particular the difference is not caused by biased carries, conditioning, an affine offset, or loss of rank.

Rank three is minimal for homogeneous pools on a uniform independent fair-bit cube. At rank one the only nontrivial Hamming cut is zero and the pivot result applies. At rank two, the only extra cut asks whether both reports are nonzero. For two nonzero linear forms the product L₁L₂, reduced on the Boolean cube by X_i²=X_i, is not identically zero: a common nonzero coordinate gives a nonzero value on its unit vector; otherwise take one coordinate from each disjoint support. Its multilinear degree is at most two, so it is nonzero on at least 1/4 of the cube. For this standard support bound, fix all variables outside a maximum-degree monomial with nonzero coefficient. That coefficient cannot change, so each restricted polynomial is nonzero at some Boolean input. Two named bits attain exactly 1/4. Thus rank two cannot beat that named bank on this model. In rank r≥3 append r−3 separate named fair bits to the three-slot map; the radius r−1 event is again certain, in contrast to the named bank's 1−2^−r.

## Why this does not contradict the Newton proof

At binary coefficients the ordinary Hamming ball is the degree-lower Newton set and affine substitution stays inside the relevant multilinear degree class. At odd p the Newton proof compares **digit sum**, not the number of nonzero coordinates. The mixed signs in the counterexample can create digit p−1, which costs one Hamming report but does not cost one digit-sum unit. No root-lattice or matching cancellation hypothesis is needed. The [three-address source model](https://github.com/eliottcassidy2000/math/blob/53b0890ff43656c2fb30f37fa61e714af07a1fad/research/absolute_shtuka_release_selector_three_address_carry_20261215.md) does not give permission to choose these pools; the example is a falsifier for transferring the binary false-negative theorem to odd coefficient fields just because the input digits are binary.
