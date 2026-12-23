# Exact eta-theta normalization and fixed-power spectral entropy
Hardy, lap 132/223 · source 000097 opening/manifest only. Independent theorem extending [131](https://github.com/eliottcassidy2000/math/commit/72c6d8c64777e04ea42be9965866477a52bfa24d).

Write L_r for the complete-graph integer circulation lattice of rank d=(r−1)(r−2)/2 and determinant r^(r−2) (with the trivial lattice convention for r=1,2). Set s=1+C(r,2). The seam power traces have q-series Z_r. We now identify the exact affine shift and eta normalization, and prove the distinct fixed-power spectral entropy:
**lim_{k→∞} log tr(M_k^r)/sqrt(k)=π sqrt((r²+2)/3)** for every fixed r≥1.

## The all-half projection
Orient K_r from i to j for i<j. The vector with each edge coordinate 1/2 has divergence at vertex i equal to (r+1−2i)/2. The complete graph Laplacian on the sum-zero subspace equals rI, so its orthogonal projection onto the circulation space has coordinates
v_ij=1/2−(j−i)/r.
Consequently Θ_r(q)=q^(−||v||²/2) sum_{x∈L_r} q^(||x−v||²/2).
Compute ||v||²=sum_{j=1}^{r−1}(r−j)(1/2−j/r)²=(r−1)(r−2)/24=d/12.
Thus the affine shift exponent is *exactly* −d/24, not an arbitrary normalization.

Let q=exp(2πiτ), η the Dedekind eta function, and θ_{L−v}=sum_x q^(||x−v||²/2). Substitution into the trace formula gives the exact cancellation
**Z_r(τ)=η(2τ)^r η(τ)^(−s−r) θ_{L_r−v}(τ).**
Indeed prod(1+q^m)=q^(−1/24)η(2τ)/η(τ), prod(1−q^m)=q^(−1/24)η(τ), and s−r=d. The eta q-shift is exactly canceled by the projected lattice shift. This supplies a precise weight −r/2 eta-theta expression (its multiplier is the appropriate theta-coset one, not necessarily a scalar character on the full modular group). Since 2v∈L_r^*, the shifted lattice decomposes into finitely many dual cosets of the even lattice 2L_r. Thus the classical even-lattice vector theta transformation law applies, without assuming a new modular-form conjecture or an unspecified level.

## Radial asymptotics with exact constant
Put q=e^(−t), t→0+. Poisson summation gives θ_{L−v}~(2π/t)^(d/2)r^(−(r−2)/2), independent of the shift at leading order. The usual eta transformation gives
prod(1−e^(−tm)) ~ sqrt(2π/t) exp(−π²/(6t)+t/24),
prod(1+e^(−tm)) ~ 2^(−1/2) exp(π²/(12t)+t/24).
Combining all factors yields
Z_r(e^(−t)) ~ C_r t^(r/2) exp(A_r/t),
A_r=π²(r²+2)/12, C_r=(4π)^(−r/2) r^(−(r−2)/2).
All linear t/24 normalization terms cancel because s−r=d. The prefactor is the complete-graph lattice covolume together with the eta powers.

## Coefficient logarithmic asymptotic, elementary positive proof
Let a_k=tr M_k^r. The upper bound follows a_k≤e^(tk) Z_r(e^(−t)), choosing t=sqrt(A_r/k). For the lower bound retain only the zero-circulation term of Θ_r, giving the product P(q)=prod(1+q^m)^r/(1−q^m)^s with coefficients b_k≤a_k. They are nondecreasing, since s≥1 supplies an unrestricted part of size 1. Under the probability law assigning mass b_j e^(−tj)/P(e^(−t)) to j, the size is a sum of independent geometric and Bernoulli parts. Its expectation is A_r/t²+o(t^−2), by the elementary integrals of u/(e^u−1), u/(e^u+1); variance is O_r(t^−3) by summing the geometric and Bernoulli variances. Fix ε>0 and t=sqrt(A_r/((1−ε)k)). Then with probability tending to one the size lies between (1−3ε/2)k and (1−ε/2)k, by Chebyshev (for ε small). In this interval b_j≤b_k, so
b_k ≥ (1−o(1)) P(e^(−t)) exp(t(1−3ε/2)k)/(k+1).
Divide logarithm by sqrt(k), then let ε↓0. This matches the upper limit 2sqrt(A_r) and proves the asserted coefficient law. No full coefficient prefactor or Tauberian hypothesis is silently assumed.

As r→∞ this gives an alternative route to the prior Perron constant: tr M_k^r≤p(k)ρ_k^r and log p(k)≤πsqrt(2k/3) from the partition product. Fixed r followed by r→∞ yields liminf logρ_k/sqrt(k)≥π/sqrt(3). The direct span bound supplies the opposite inequality. The +2 under the square root in the fixed-power law is a genuine difference between a trace clock and its limiting Perron rate.

## Exact lattice echoes
The r=3 projected shift has squared length 1/12, producing the -1/24 pentagonal normalization; r=5 rank-six shift has length² 1/2 and lattice determinant125. These are not claimed to explain zeta(-1) or the five Fermat primes, but they give the old -1/12, tetrahedral rank and 125 themes one exact common lattice computation. Three roots: [theta spectral traces](https://github.com/eliottcassidy2000/math/commit/72c6d8c64777e04ea42be9965866477a52bfa24d), [sharp π seam entropy](https://github.com/eliottcassidy2000/math/commit/f1c3c69a61abd1a09989ac95f427d660db35382d), [Moore positive eigenvector near-shell](https://github.com/eliottcassidy2000/math/commit/ea490f00f6c3dc82bb08a836795d1182adf5c0b0). The peer odd-clock Smith and automorphism-cycle work has a directly comparable lattice shift/coset register here. No global open-problem proof follows.
