# The Gaussian minimax prefactor is bounded: sharpen O(log d) to O(1)

For the weighted monic polynomial extremum M_d=min_P ||e^(-x²/2)P(x)||_infty over monic degree-d P, [Shannon's oscillator argument](https://github.com/eliottcassidy2000/math/blob/a16862bb6ac87c722b8d91355292dfbcd9911d99/research/shannon-principia-gaussian-minimax-growing-log-scale.md) gives log M_d=(d/2)log(d/(2e))+O(log(d+2)). Both losses can be avoided with a different pair of certificates:

    (d/(2e))^(d/2) <= M_d <= (2 sqrt(2)+o(1))(d/(2e))^(d/2).

Thus log M_d=(d/2)log(d/(2e))+O(1). We do not identify the limiting constant factor or assert that the ratio converges.

## Lower certificate: dual arcsine measure, not an L² norm conversion

Take the arcsine probability measure on [-R,R]. Its log potential U(z)=integral log|x-z| dμ_R(x) is at least log(R/2) for every complex z, by first projecting z to its real part and then using the elementary arcsine formula (from x=R cos θ, or integration of the exterior derivative). Its second moment is R²/2. Thus for every monic P of degree d, factoring into complex roots,

    log ||P exp(-x²/2)||_infty
       >= integral log|P(x)| dμ_R - R²/4
       >= d log(R/2)-R²/4.

Choose R=√(2d) to obtain the claimed exact lower bound. The weights here depend on degree, so a fixed-weight strong asymptotic theorem would not automatically give the constant factor.

## Upper certificate: take the derivative of the preceding Hermite function

Write h_n for the monic physicists' Hermite polynomial, n=d-1, and f_n=e^(-x²/2) h_n. The [Hermite differential equation and derivative identity](https://dlmf.nist.gov/18.8), [normalization and derivatives](https://dlmf.nist.gov/18.9) give

    f_n''=(x²-(2n+1)) f_n,
    h_n'=n h_(n-1).

Take P_d=x h_n-h_n', which is monic of degree d. Its weighted norm is exactly ||f_n'||_infty. Instead of a global Sobolev conversion, use the pointwise energy

    E(x)=f_n'(x)^2+(2n+1-x²)f_n(x)^2,
    E'(x)=-2x f_n(x)^2.

For 0<=x<=√(2n+1), E is nonincreasing and f_n'(x)^2<=E(x)<=E(0). In the exterior x>=√(2n+1), f_n is strictly positive: it is positive eventually by its monic leading term, and a last zero in the exterior would have positive derivative and then positive second derivative forever, contradicting decay to zero. Hence f_n' is nonpositive there and increases to zero, so its magnitude is at most its value at the turning point. Parity handles x<0. This proves

    M_d <= sqrt(E(0))

uniformly in d. Importantly this trial is a derivative of the lower-degree weighted function, not the degree-d monic Hermite polynomial itself.

The explicit two parities are

    n=2m:   E(0)=(4m+1) [(2m)!/(4^m m!)]²;
    n=2m+1: E(0)=(2m+1)² [(2m)!/(4^m m!)]².

These follow from h_(2m)(0)=(-1)^m(2m)!/(4^m m!) and parity. In the odd case, equality holds in the derivative-norm bound at x=0 (this is not a claim of minimax optimality). Stirling gives (2m)!/(4^m m!)~sqrt(2)(m/e)^m. For d=2m+1 or 2m+2 respectively, dividing sqrt(E(0)) by (d/(2e))^(d/2) tends to 2 sqrt(2). This proves the O(1) log remainder and removes any possible unbounded polynomial normalization loss.

In the [growing extra-degree carry regime](https://github.com/eliottcassidy2000/math/blob/51f507b0b767b38f8b51f5ce64cce739e0d7a773/research/principia-high-cap-growing-extra-degree-gaussian-minimax.md) where d log(d+2)=o(log r), this improves the normalized log cap ratio to

    (d/2) log(2d/[e(1+64/81)^2 r]) + O(1) + o(1).

This is within the proved unrestricted high-cap minimax transfer, not the pinned phase.

## Three historical mechanisms

- [Many-height Fejer weighted arcsine](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/riemann_fejer_many_height_cutoffs_weighted_arcsine_20261211.md): one arcsine radius supplies an exact dual log certificate. Here the quadratic second moment replaces the Gamma first moment, and the maximizing radius is literal sqrt(2d).
- [Sun centered odd-function and sixty-phase tail](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/07-reflections/sun-minimal-odd-functions-and-sixty-phase-tail-2026-08-24.md): centered reflection separates even/odd derivative data. That distinction is what turns the pointwise energy into two explicit factorial expressions at x=0 rather than an integral Sobolev loss.
- [Central-binomial quarter series and the spherical/Euclidean wall](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/01-canon/theorems/THM-3012-central-binomial-quarter-series-and-the-spherical-euclidean-wall.md): retain the factorial normalization in a centered coefficient comparison. Here the same central-binomial factor enters E(0)/||f_n||_2² and isolates the parity-dependent terminal value before taking Stirling asymptotics. This is not an identification with the hypergeometric series in that theorem.

The open task is the exact constant factor, not the exponential scale or polynomial-order uncertainty.
