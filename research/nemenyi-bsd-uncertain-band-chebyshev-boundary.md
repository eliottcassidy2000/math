# At the Chebyshev boundary the cheaper BSD band power is attained

The [uncertain-frequency guard law](https://github.com/eliottcassidy2000/math/blob/b3ca94c0b46c531c0362c153451d6a818f986de0/research/nemenyi-bsd-uncertain-frequency-band-chebyshev-guard-law.md) optimizes the central height of a positive-Fourier window supported on [−1,1], normalized by H(0)=1 and H(epsilon sqrt(z))≤rho² on A≤z≤B, with 0<A<B. It left the tolerances rho=tau_d at the transitions open. At these tolerances the **cheaper exponent 4d is attained**, with the same leading coefficient as the degree-d side.

Write tau_d=1/|T_d((A+B)/(B−A))|. At rho=tau_d (d≥1),
```
min h(0) ~ ((2d)! binom(4d,2d))² (4d+1)
            [2^(2d−1) tau_d /(B−A)^d]² epsilon^(−4d).
```
For example at A=1, B=4 and rho=3/5 the exact leading height is **(576/5) epsilon^(−4)**. Every fixed rho just below 3/5 but above 9/41 instead requires the eighth power. These are tolerance transitions for a test window, not assertions about zero locations.

## Why a saturated leading polynomial can still be used

Let P_* be the affine Chebyshev polynomial on [A,B] normalized to equal 1 at zero. It is the unique degree-at-most-d feasible polynomial at rho=tau_d. To see uniqueness, interpolate at its d+1 successive extrema z_i in increasing order. The coefficients expressing P(0) as a linear combination of the P(z_i) alternate signs (z_i>0). Their signed extremal values attain the normalization bound. Any feasible polynomial with equality must have each of those same values, and hence be P_*. Its top coefficient has sign (−1)^d and magnitude 2^(2d−1)tau_d/(B−A)^d. The lower bound from spectral factor norm and the monic Legendre residual is therefore unchanged at the boundary.

For the upper bound, choose a real even spectral factor g_epsilon from the even Legendre modes through degree 2d. Match the first d cosine-transform Taylor coefficients in z to P_* plus epsilon² times a degree-at-most-d correction with zero constant. Matching means equality through degree d, via the triangular moment system. To leading order epsilon^(2d)g_epsilon is a **positive** multiple of the normalized degree-2d Legendre polynomial: the alternating Taylor sign (−1)^d cancels the sign of [z^d]P_*. Thus the coefficient of z^(d+1) in Fourier(g_epsilon)(epsilon sqrt(z)) is epsilon² gamma+O(epsilon⁴) where gamma is nonzero and has sign (−1)^(d+1). Indeed the integral of t^(2d+2) against the degree-2d Legendre polynomial with positive highest coefficient is positive by Rodrigues' formula and integration by parts. All remaining Taylor terms are O(epsilon⁴), uniformly on [A,B].

That sign permits an inward perturbation at **all** extremal points at once. Choose one theta_i in each interval (z_(i−1),z_i). Let
`F(z)=gamma z product_(i=1)^d (z−theta_i)`.
It has the prescribed z^(d+1) coefficient and zero constant. At z_i its sign is (−1)^(i+1), opposite to P_*(z_i). Select the degree-d moment correction to be F(z)−gamma z^(d+1). Then the actual transform is P_*+epsilon² F+O(epsilon⁴). In fixed small neighborhoods of the extrema F points strictly inward; on the complementary compact set P_* already has a strict margin. The full attenuation inequality follows for all sufficiently small epsilon, while the leading factor norm is unchanged. This is why the boundary itself belongs to the cheaper regime.

The leading polynomial keeps the *entire interval* constraint. This differs from [a finite collection of exact notches](https://github.com/eliottcassidy2000/math/blob/c00e6714b3a1260eb8c21a030838f820fe51e9ae/research/euclid-bsd-continuous-notch-legendre-guard.md), although the surviving Legendre mode is common to both. The sign check on the first omitted moment is the analogue here of retaining the first cross term in the [marked Pell tensor](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/research/collatz-pell-quadratic-tensor-scalar-alias.md).
