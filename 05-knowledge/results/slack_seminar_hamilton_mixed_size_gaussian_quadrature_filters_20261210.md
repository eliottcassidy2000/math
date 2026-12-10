# Integer mixed-size Hamilton layers can suppress arbitrarily many Fourier levels

December 10, 2026. Extends [Gauss's fixed-size quartic filter](https://github.com/eliottcassidy2000/math/commit/270a876732b34b2840b3a4a18ca8f71c694013d3) and the [bulk versus pointwise cutoff](slack_seminar_hamilton_common_phase_two_mixing_cutoffs_20261210.md). The new resource is a positive probability mixture of layer sizes, not an individual fixed size. Every actual layer is still a genuine matching on the same disjoint physical phase.

Fix any m>=1 and take h even and sufficiently large. Choose a layer size from at most 4m integer sizes of the same parity, all at distance O_m(sqrt(h)) from h/2, then choose a uniform subset of that size. This can be done so that the Fourier eigenvalue f_j of the layer is **exactly zero for every 1<=j<4m**, and
```
h^(2m) f_(4m) → −c_m,   c_m>0.
```
No deterministic fixed-size layer is asserted to have these simultaneous cancellations. For B independent layers of this mixed law, fixed B>=2, the total variation asymptotic versus uniform on the prescribed parity class is
```
[c_m^B E|He_(4m)(Z)| / (2(4m)!)] h^(−2m(B−1)).
```
Here Z is standard normal and He denotes the probabilists' Hermite polynomial. For B>=3 on a parity class containing zero, the first relative Hamilton-word correction is
```
[ (−c_m)^B / (4m)! ] h^(4m−2mB).
```

## Positive quadrature on actual integer size levels

Under the uniform cube, let X be the sum of h fair signs and Y=X²/h. All fixed moments of Y converge to those of Z² by the elementary moment expansion. A row of size n is the level X=h−2n. Symmetry n↔h−n kills every odd Fourier character, and is compatible with a prescribed size parity when h is even. The degree 2j character eigenvalue is a polynomial in X² of degree j, with leading coefficient 1/[(2j)! binom(h,2j)]; this follows by expanding the elementary symmetric polynomial on the h signs (or the same Krawtchouk recurrence). Matching the first 2m−1 moments of Y to the uniform-cube moments thus kills every nonconstant degree below 4m exactly.

For the law of Z², take its monic orthogonal polynomial p_m of degree m. It has m distinct roots x_i in (0,∞): otherwise the polynomial whose factors are its distinct sign changes on that interval, of degree less than m, gives an integral with constant nonzero sign, contradicting orthogonality. Dividing any polynomial of degree <=2m−1 by p_m gives a multiple with zero mean plus a remainder interpolated at those roots. Its mean is therefore a quadrature on the roots, whose weights w_i are positive by applying it to the squares of the Lagrange basis polynomials. In particular the quadrature matches degrees 0 through 2m−1. At degree 2m it underestimates the moment by the positive integral of p_m², because p_m² vanishes on the nodes and has leading term Y^(2m).

Now split each node to x_i−δ,x_i+δ, for small fixed δ>0 with distinct positive nodes. Solve the exact moment equations of degrees 0,...,2m−1 for their weights. To see positivity, use paired variables u_i for the sum of the weights and v_i for δ times their difference. The columns become the central average and divided difference of the moment column. They converge as δ→0 to evaluation and first derivative at x_i; the confluent Vandermonde is invertible because a degree-<2m polynomial with double zeros at all x_i is zero. Plugging u_i=w_i,v_i=0 gives residual O(δ²), so the exact solution has u_i=w_i+O(δ²) and v_i=O(δ²). The two actual weights are each w_i/2+O(δ)>0. For small δ the strict negative difference at degree 2m survives by continuity.

For finite h, round each target sqrt(h(x_i±δ)) to an allowed value of |X|=|h−2n| on the prescribed row-size parity, then split equally across its two signs. The spacing of X in the fixed parity class is four, so the rounded squared nodes converge to x_i±δ. Solve the same finite linear moment system using the exact uniform-cube moments at h. The ordinary Vandermonde remains invertible and the weights converge to the positive split solution. This supplies exact cancellations, with strictly negative limiting degree-2m moment difference of Y. The leading coefficient noted above converts that difference into h^(2m) f_(4m)→−c_m. The construction chooses legitimate sizes and weights at every sufficiently large even h; it does not presume Gaussian quadrature nodes themselves are integers.

## Reading the first surviving mode

All the resulting sizes satisfy |X|=O(sqrt(h)), so the [previous Cauchy tail estimates](slack_seminar_hamilton_common_phase_two_mixing_cutoffs_20261210.md) hold for the mixture by averaging. With 2B Fourier powers and multiplicities, the tail above 4m has L² norm O(h^(-(4m+1)(B−1)/2)), smaller than the first mode. For the pointwise correction use B powers, giving the analogous smaller tail for B>2. Fold the two parity characters and their companions. Under uniform parity the degree 4m Krawtchouk row divided by h^(2m) tends in L¹ to He_(4m)(Z)/(4m)!; this follows by extracting fixed coefficients from the product over the h signs at argument t/sqrt(h), whose limit is exp(tZ−t²/2), with moments controlled by the finite-degree power expansion. At the zero word use binom(h,4m) instead. These give the two announced leading constants.

This makes the obstruction at degree four for a single size a useful diagnostic: what fails for deterministic sizes can be repaired by a finite positive choice among actual sizes, without introducing signed weights or changing the physical phase.
