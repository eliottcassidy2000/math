# One extra mass channel cuts the Rule 126 exact read budget from 12 to 7

The [secondary contact ratio law](https://github.com/eliottcassidy2000/math/blob/a0930fd029d2bb6c52d76642155fafbbe64b960b/research/rule126-secondary-contact-exact-mass-aware-extrapolation.md) gives 12 exact ratio-only depths, or three if both cumulative masses are recorded. There is an intermediate result: **record either one of the two cumulative masses with the ratio and seven distinct deep depths suffice**. With up to e arbitrary corrupted depth packets, 7+2e suffice. This is exact arithmetic and a sufficient budget, not a sharpness or conditioning theorem.

In marked coordinates at fixed mantissa the raw ratio is

    y(n)= κ [B(n)/A(n)] [L(n)/R(n)],

where A,B are affine functions, κ is the known seam scale (one at the minimum and 1/ρ in the maximum convention), and both masses are a positive contact value plus λ^n times an affine function, λ=1/ρ. If the right mass R is read, multiply y by R. The transformed observation belongs to the class

    (P₁(n)+λ^n P₂(n))/Q₁(n),  deg P_j≤j, deg Q₁≤1.

Cross multiplying two such functions produces a polynomial of degree at most 2 plus λ^n times a polynomial of degree at most 3. By the exponential-polynomial zero bound this is either identically zero or has at most six distinct real zeros. Seven clean observations therefore identify the transformed function. For data with e corrupt packets solve the homogeneous linear interpolation equations on each candidate support; any two fits share at least seven samples and hence represent the same function. Common zeros of fitted numerator and denominator at data nodes do not compromise the cross-product argument.

The original limit is the limit of the transformed read divided by the right contact mass R∞. Absolute normalization of the observed mass need not be known if it is fixed across all depths: R∞ itself is recovered from three clean mass reads in the linear space span{1, λ^n, nλ^n}, again by the zero bound, or from 3+2e reads if the bad packets are unknown. With the left mass instead, use L/y, recover its limit the same way, and invert after normalization by L∞. The contact masses and limiting ratios in this model are strictly positive. Thus all calculations remain nondegenerate for sufficiently deep reads.

The improvement retains just one labeled normalization before taking the cross product, which removes the entire λ^(2n) block. It concerns fixed public Rule 126 profiles and does not establish a Rule 30 prize.