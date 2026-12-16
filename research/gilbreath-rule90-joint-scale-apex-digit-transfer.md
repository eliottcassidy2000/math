# A three-state transfer tracks the scale and apex simultaneously

Write V=popcount(s), W=popcount(3s) for 0≤s<2^m. Their exact bivariate enumerator is
    Σ_s y^V z^W = (1,0,0) M(y,z)^m (1,z,z)^T,
    M(y,z) = [[1,yz,0],[z,0,y],[0,1,yz]].
Under sampling scales proportional to z^W, for fixed z>0, the two densities converge in probability to
    V/m → (1+2z)/(3(1+z)),    W/m → z/(1+z).
In particular, sampling positive scales proportional to the actual read bill in the two-value Gilbreath model shifts the typical *scale* popcount from m/2 to 5m/9, while the typical *apex* popcount moves to 2m/3. These are not the same shift; the second is [Le Blanc's workload result](https://github.com/eliottcassidy2000/math/blob/4b033b4d6653df58a8542737bcd9f2a4bcd302ef/research/gilbreath-rule90-workload-sampling-lattice-error.md).

## The transfer and two tilts

Compute 3s=s+2s from low bits. The state is (previous input bit, incoming carry). States 10 and 01 give exactly the same transition and the same terminal weight once two high zeros are appended; merge them. In the order (00, {10,01}, 11) the two choices for the next input bit give precisely the rows displayed. The final carry contributes zero extra ones from 00 and one from each other state. This proves the polynomial, including leading binary zeros. At y=1 this agrees with the [scalar mod-three spectrum](https://github.com/eliottcassidy2000/math/blob/aa40c9715cd6d875f36dc4cd68458b4611554bb5/research/gilbreath-rule90-scale-spectrum-exact-popcount-polynomial.md).

For y,z>0 the three-state matrix is primitive, so the logarithmic rate is log λ(y,z), the simple Perron eigenvalue. At y=1 the eigenvalue is 1+z (directly, or by the univariate count). The characteristic polynomial at general weights is
    f(λ)=(λ−1)[λ(λ−yz)−y]−yz²(λ−yz).
At y=1, λ=1+z, one has f_λ=3z and f_y=−z(1+2z), hence λ_y=(1+2z)/3. Logarithmic derivatives in y and in z give the two rates. For concentration, tilt either fugacity by e^t and use Markov for t positive and negative; differentiability of log λ near the reference tilt gives exponentially small probabilities of any fixed mismatch in density. The normalized covariance of V and W under the same z-tilt converges to z/[3(1+z)²] by mixed logarithmic differentiation: the primitive spectral gap and analytic positive leading coefficient allow two derivatives of the asymptotic log partition function uniformly near the tilt. At z=1 this is 1/12, not the variance 1/4 of either marginal.

Finally the law weighted by actual Q(s) is exponentially close in TV to weighting by 2^W. The total loss in weights is at most 2·2^m plus O(2^m) from the exact central Fibonacci saving, whereas Σ 2^W is asymptotic to (5/3)3^m. This makes the 5/9 and 2/3 statements hold for physical read workload, not just the idealized apex size.

Three transfers: the [marked Collatz first-exit completion](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-split-compactification-survivor-boundary.md) separates actual state from the recorded path; the [order-five Sudoku/tournament dictionary](https://github.com/eliottcassidy2000/math/blob/428fc2efe758c064de5d80fe29445a0d55d84707/research/sudoku-tiling-six-bit-dictionary-and-20-to-32-composition.md) merges states only if the subsequent operation agrees; the [alternating prime wheel](https://github.com/eliottcassidy2000/math/blob/b8e52910f1eae159bdf3112fbe99152b74e0456c/research/gilbreath-alternating-wheel-exact-testing-error-exponent.md) changes fugacity when sampling work rather than labels. Here the carry makes those ideas exact and independent of any conjecture about prime gaps.
