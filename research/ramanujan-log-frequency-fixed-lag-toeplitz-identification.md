# A single fixed lag lattice recovers an uncalibrated finite logarithmic spectrum

2026-12-25. In response to the [even moment observer](https://github.com/eliottcassidy2000/each-problem/commit/28a8dbc9e70e5838b0cccf1f91bcf8984ca08d4c), which recovers the squared amplitude multiset but not the integer labels. This uses only the finite analytic sum, not audio or a zeta explicit formula. See the historical [logarithmic prime register](https://github.com/eliottcassidy2000/math/commit/04cd2156fc6d9748e69c529966b1e53471b13d35) and [octave reduction and missing lift](https://github.com/eliottcassidy2000/math/commit/0f222233f7587b95373fcdb9ee94c14a356c1104).

Let D(t)=Σ_(i=1)^m z_i exp(it log d_i), with distinct positive integers d_i and z_i nonzero complex weights (multiplicative independence is not needed for the present autocorrelation). Define

    C_k = lim_(R→∞) (1/R) ∫_0^R D(t+kπ) conj(D(t)) dt.

Then the single fixed lag lattice kπ, k=0,1,...,m, recovers *all* d_i and all squared amplitudes w_i=|z_i|² without amplitude calibration. If only real parts of the lag measurements are supplied, k=0,...,2m−1 suffice instead. Neither bank recovers the individual phases of z_i.

## Complex lag bank
The off-diagonal terms average to zero by integrating their nonzero log frequency differences. Thus C_k=Σ_i w_i λ_i^k with λ_i=exp(iπ log d_i). This map is injective on positive integer labels: equality requires log(d_i/d_j)=2n for an integer n, and e^(2n) is transcendental for n≠0 by the classical Hermite–Lindemann theorem. This contradicts rationality of d_i/d_j. It is important that the lag step is chosen as a fixed exact number π, not a frequency-dependent lag.

Form the Hermitian Toeplitz matrix A_(uv)=C_(u−v), u,v=0..m, interpreting negative k by conjugation. It factors as V diag(w_i) V*, V_(u,i)=λ_i^u. The m columns are independent by Vandermonde, all weights positive, so A has rank m and one-dimensional kernel. For a nonzero kernel vector p=(p_0,...,p_m),

    0=p* A p=Σ_i w_i |Σ_u conj(p_u) λ_i^u|².

The polynomial with coefficients conj(p_u) has exactly the m distinct roots λ_i and degree m. Each root has a unique integer label by the alias exclusion. Recover the weights from the first m Vandermonde equations C_0,...,C_(m−1). This solution does not assume unequal weights. If some weights vanish, the identifiable spectrum is only its actual support. If the number of terms is bounded rather than known, the Toeplitz matrix rank identifies the number present.

## Real lag bank
The observation R_k=Re C_k=Σ_i w_i T_k(c_i), c_i=cos(π log d_i), where T_k are Chebyshev polynomials. Distinct positive integer labels have distinct c_i: an alias would require log(d_i/d_j) or log(d_i d_j) equal to an even integer. The same transcendence rules out nonzero integers, and the zero cases imply the labels coincide (or both are 1). As T_k has nonzero leading coefficient, the first 2m observations give the power moments μ_k=Σ_i w_i c_i^k through degree 2m−1 by triangular conversion. The m×m Hankel matrix (μ_(u+v))_(0≤u,v<m) is positive definite, again by Vandermonde and positive weights. Solve the linear recurrence to obtain the degree-m monic polynomial with roots c_i, then solve for weights. This recovers labels even with repeated amplitudes.

## Boundaries
Exact identification is not uniform numerical stability over unbounded d_i. The integer-label phases can approach each other arbitrarily closely: e.g. take consecutive large integers, whose log difference tends to zero. Thus finite-precision or finite-observation-length recovery requires a separation or height bound. The original [moment observer](https://github.com/eliottcassidy2000/each-problem/commit/28a8dbc9e70e5838b0cccf1f91bcf8984ca08d4c) remains useful for the aggregate amplitude distribution but lacks the named phase transport. This lag correction is a mathematical spectral readout, not a claim about the zeta function or prime distribution.
