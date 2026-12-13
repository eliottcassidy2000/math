# Every parity crossover in the detuned fair pair band

Start from the [detuning formula](https://github.com/eliottcassidy2000/math/commit/fdbdf9fc46786cda454e83bc0a18868f65366c26) and the [Gaussian resonance atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/818c517c3bce0dfc4b7ba7eb6b36ce3c1ca8931c/abstract-concepts/gaussian-angle-resonance-in-guarded-xor.md). The detuning formula shows infinitely many parity-order reversals; here the dominant harmonic is strong enough to locate **every** crossing and exclude extras.

Let C₀(b),C₁(b) be the even and odd limiting constants at bias 1/2+b/√m. Set x=16b², θ₀=(arctan 4)/2, and η=arcsin(1/4). For b≥0 there is precisely one crossing x_j in each interval
`(17/2)(jπ−θ₀−η) < x_j < (17/2)(jπ−θ₀+η),   j=1,2,…`.
They are simple, and there are no other crossings. At b=0 the even constant is smaller. Moreover
`x_j=(17/2)(jπ−θ₀)+O(exp(−(64/2465)x_j)).`
This locates the zeros of the limiting crossover at fixed b; it is not a uniform approximation with m and b tending to infinity together.

## Proof by uniform control of the odd Fourier tail

In the source formula f=|cos|+|sin|, the shift eπ/4 between parities kills the even Fourier indices in C₀−C₁. The surviving l=1 harmonic is a negative constant times exp(−α₁x) sin(θ₀+ω₁x), with α_l=8l²/(1+16l²), ω_l=2l/(1+16l²). Normalize the difference by that negative constant and exp(−α₁x). It is
`sin(θ₀+ω₁x)+R(x)`,
where the odd harmonics l≥3 have relative coefficient magnitudes
`r_l = [15/(16l²−1)] [17/(1+16l²)]^(1/4) ≤ 1/l²`
and damping exp(−(α_l−α₁)x). Hence |R(x)|≤(π²/8−1) exp(−(64/2465)x)<1/4 on the whole half-line. A zero must be in one of the stated θ-windows, and the j=0 window is entirely negative in x because θ₀>η.

Inside each such window cosine has constant sign and magnitude at least √15/4. Termwise differentiation is justified by the summable uniform bounds. Since α_l−α₁≤1/34 and ω_l≤2/17, one has |R'|≤√17/136, whereas the principal derivative has magnitude at least (2/17)√15/4. Thus there is strict monotonicity on each window. The opposite boundary signs prove exactly one zero. Applying the sharper decaying tail at the zero and using the same principal derivative bound gives the location asymptotic. Finally sin θ₀>1/4 implies the original signed difference is negative at x=0, as stated.

This is an offline fair-rejection result. No conclusion about the AMM deadline or prime-derived input law is made.
