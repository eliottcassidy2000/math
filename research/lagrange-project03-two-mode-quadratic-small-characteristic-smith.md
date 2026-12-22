# Exact quadratic Smith list for two wild modes in small characteristic

The [constant determinant](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4f9fe81dd9450b3761c50a4ba70d74bd99de3c6c/research/euler-project03-two-mode-small-characteristic-constant-saturation.md) gives total precision 17 in the primitive eighth-root quadratic example. Its full list is **(0,0,2,2,6,7)**. This comes from retaining the factorial pivot together with the Fourier residual, not taking their Smith lists separately. It is a local tape calculation.

Let η be the nontrivial ratio of the two modes, h=v(η−1)>0, e=v(p), and z=η−1. Both input polynomials have degree ≤2. Assume the first six phases are read for the constant-bank assertion. Use the integral monic falling-factorial basis 1,Y,Y(Y−1) in both modes. Take forward differences in the six constant rows and absorb unit η factors in the second mode. The first two rows have unit pivots from the first mode. After removing them and the associated columns, the remaining block is
```
 2    z²    2z      2
 0    z³    3z²     6z
 0    z⁴    4z³    12z²
 0    z⁵    5z⁴    20z³ .
```
This follows from (r)_k η^r having n-th forward difference at zero (n)_k η^k z^(n−k); the first mode has its sole remaining entry 2 in row n=2. Notice that the z² in that row need not be divisible by 2. Thus one cannot split off that factorial pivot without inspecting the overlap.

## Characteristic two

Here e≥h. The first four determinantal-ideal valuations of the displayed block are
```
min(e,2h),  2h+min(e,2h),  6h+e,  9h+2e.
```
For the first, inspect the entries. For the second, minors using the first column pay e and at least 2h. In the other three columns each minor extracts z^(sum of row indices − sum of column degrees). The smallest exponent is 2, whose integer coefficient is 6; exponent 3 is attained only by the lowest row pair in degrees 0 and 2 or by the next row pair in degrees 1 and 2, with coefficients divisible by 2. An exponent-4 minor with a unit coefficient is obtained from rows 2,3 and degrees 0,1. This proves the second minimum.

For three-row minors not using the initial column, the integer determinant is the Vandermonde of the three indices (degrees 0,1,2 are monic). It is even, and rows 2,3,4 attain the minimum 6h+e. For minors using the initial column, the residual two-row minimum in rows 3,4,5 is 6h: exponents 4 and 5 have coefficients divisible by 2 (the exponent-4 coefficient is 12), and rows 3,4 in degrees 0,1 give exponent 6 with coefficient one. The last determinant follows from the initial 2 and residual rows 3,4,5, whose Vandermonde is 2.

With m=min(e,2h), including the two unit pivots, the result is
```
(0, 0, m, 2h, e+4h−m, e+3h).
```
At order eight h=1,e=4 this gives (0,0,2,2,6,7), not a sum of a factorial list and an odd ladder.

## Characteristic three and higher

Now the 2 in the display is a unit and can be cleared. Over p=3, e≥2h, and the residual three-row minimums are 3h,6h,9h. For one-row minors the exponents below 3 have coefficients divisible by 3; for two-row minors those below 6 have coefficients divisible by 3 (12 at exponent 4, 30 and 6 at exponent 5). Rows 3,4 and degrees 0,1 attain exponent 6 with coefficient one. The determinant is 2z^9. The full spectrum is therefore (0,0,0,3h,3h,3h). For p≥5 the lowest corner coefficients are units and one recovers (0,0,0,h,3h,5h), consistent with the large-characteristic ladder.

Every later constant row is an integral combination of the first six by the monic recurrence (shift−1)^3(shift−η)^3. Each positive-degree raw row is divisible by L. Consequently the constant list is the whole raw list whenever v(L) is at least its largest entry: e+3h at p=2, 3h at p=3, 5h at p≥5. This slightly lowers the sufficient threshold and makes the order-eight example unconditional whenever 8 divides L and the six named phases are available. Below threshold these calculations assert only the constant-bank spectrum.
