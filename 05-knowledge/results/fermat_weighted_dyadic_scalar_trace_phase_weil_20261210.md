# The (2,1,1,1) dyadic scalar sum loses two bits and retains an infinite signed tail

**Status:** PROVED in the product Haar chart; FINITE-EXACT mod 2^k through k=8. The calculation is a local model, not a statement that four actual Frobenius matrices occupy a specified chart independently.

Inspired by the [scalar patch trace-bit law](https://github.com/eliottcassidy2000/math/commit/66b88c266460e6b443de9658fb45cbecac79cabc) and the [cyclic-basis decoder](https://github.com/eliottcassidy2000/math/commit/9e48f34f047e89e7e352bdf5aa8572b4406c02f4), take X=U²+VW with independent Haar variables U,V,W in Z₂, and take independent copies X_i. Use the real sieve weights from the [four-trace Fermat calculation](fermat_gap_symmetric_triple_joint_sato_tate_weil_20261210.md) to define Z=2X₁+X₂+X₃+X₄. With χ₈(u)=(2/u) on odd u, the exact density relative to Haar is
```
f_Z(z) = 1 − 2^(−13−5v) χ₈(u),   z=2^v u≠0, u odd.
```
Use f_Z(0)=1 for a continuous representative. In particular Z mod 4 is exactly Haar, but mod 8 is not. The first three bits see 63/64 of the total-variation gap and 2047/2048 of the squared density defect. The full gaps are respectively 1/32256 and 1/(65536·2047). These are properties of the weighted sum even though an individual calibrated scalar chart already has a nontrivial mod-four law.

## Primitive coefficients and surviving phase

For odd a, use Fourier convention E exp(2πi aX/2^j). The product VW contributes 2^−j by orthogonality in W. The normalized Gauss sum for U² is
```
g₁(a)=0,
g_j(a)=2^(−j/2)(1+i^a)             (even j≥2),
g_j(a)=2^((1−j)/2) ζ₈^a            (odd j≥3).
```
The bases j=1,2,3 follow by listing squares. For j≥4 the odd terms cancel under translation by 2^(j−2), while the unnormalized even terms contribute twice the unnormalized sum at j−2.

By independence, the primitive coefficient of Z is zero at conductors 2 and 4: the three unweighted copies kill conductor 2 and the doubled copy kills conductor 4. At every conductor 2^j with j≥3 it is (2^(−(j−1))g_(j−1)(a))(2^(−j)g_j(a))³. The magnitude equals 2^(7/2−6j). Writing 1+i^a=√2 ζ₈^χ₄(a), the phase is ζ₈^(a+3χ₄(a)) for even j and ζ₈^(3a+χ₄(a)) for odd j. Both equal −χ₈(a), as checked on a=1,3,5,7.

Sum the primitive frequencies of level j in Fourier inversion. Grouping a by its residue mod 8 eliminates the level unless v₂(z)=j−3; at that valuation the inner character sum is 2^(j−3)√8 χ₈(z/2^(j−3)). Thus each nonzero z receives exactly one level of the density defect. The first k bits retain precisely the levels j≤k. For total variation integrate half the absolute defect over each shell of Haar mass 2^−(v+1), giving the scale factor 2^−6 per layer. For the squared defect the factor is 2^−11. This proves both gap claims and their truncations.

For reuse: multiplying any independent summand by an integer of 2-adic valuation d shifts its vanishing primitive first level from 1 to d+1. This mechanism does not require the unconditional transfer of the Haar model to a finite-field family. To use the displayed density for an actual fixed determinant register one must independently identify a common calibration and a product geometric subgroup in the four factors; individual coordinate scale units or residual translations can alter phases.

Finite arithmetic replay: enumerate the histogram of X mod 2^k by counting (U,V,W) mod 2^k, push one copy by doubling, and cyclically convolve with three unchanged copies using integers. For each k=1,…,8 all bins match integration of the exact density, i.e. use the correction only when v₂(z)+3≤k. The counts of nonuniform bins are 0,0,4,12,28,60,124,252.
