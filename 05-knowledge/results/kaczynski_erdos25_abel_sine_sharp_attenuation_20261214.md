# Exact exponential attenuation and phase of the all-Abel sine witness

[Hadamard's all-phase lower bound](https://github.com/eliottcassidy2000/math/commit/716c7dfa44db82ac6727e44328fe70fc0f94264f) uses an oscillatory perturbation supported on a compact log interval and bounded analytic approximation to hide it in noise. Its maximum probe signal can be computed sharply over **all** positive phases. The exact exponential rate on Hadamard's interval [1/2,3/2] is (2−√3)^N, with a √N prefactor, and the most sensitive phase is asymptotic to 2N/√3. This is a refinement for that binary-tape lower-bound construction, not an arithmetic realization of an Erdős #25 residue board.

## The exact tilted law

Take any fixed 0<A<B, midpoint m=(A+B)/2 and half-width h=(B−A)/2. For even N let g_N(u)=sin(N arccos((u−m)/h)) on [A,B], zero elsewhere. Consider the difference of two Abel probes

    D_N(s) = ∫ s e^(−su) g_N(u) du, s>0.

Put λ=√(AB)=√(m²−h²), ρ=(m+λ)/h>1, and let I_N be the coefficient of z^N in exp((hs/2)(z+z^(−1))) when evaluated at argument hs. Substitution u=m+h cos θ, followed by the product-to-sum identity, gives

    |D_N(s)| = π N e^(−ms) I_N(hs).

For instance the integral is s h π/2 times the difference I_(N−1)−I_(N+1) up to sign; the coefficient identity I_(N−1)−I_(N+1)=2N I_N/(hs) follows by differentiating the generating Laurent series. This also shows the probe differences do not change sign in s for a fixed N.

Change the coefficient contour to radius ρ. Equivalently let U,V be independent Poisson random variables with means hsρ/2 and hs/(2ρ). The sum of the means is ms and their difference is λs. Extracting the coefficient of the Poisson generating function gives exactly

    e^(−ms) I_N(hs) = ρ^(−N) Pr(U−V=N).

So the all-phase problem is the maximum local mass of an explicit tilted lattice law.

## Maximum, including its constant

At s*=N/λ the mean of U−V is N and its variance is ms*. The probability there is asymptotic to (2πms*)^(−1/2). One direct proof uses Fourier inversion: the modulus of the characteristic function is exp(ms(cos θ−1)), and at the centered phase the linear term cancels, leaving the Gaussian integral after scaling θ by √(ms). Outside an arbitrarily small fixed relative neighborhood of s*, the Chernoff bound is exp(−cN), uniformly in s: choose a small signed tilt depending only on that relative neighborhood, and use the exponential moment of U−V together with its mean λs. Within that neighborhood the same Fourier modulus bounds the local mass by (1+o(1))(2πms)^(−1/2), uniformly. Let the neighborhood shrink after taking the limit. Therefore any maximizing sequence of phases has s/s*→1, and

    sup_(s>0) |D_N(s)| ~ √(πλ/(2m)) · √N · ρ^(−N).

This establishes the sharp attenuation for the sine family, not an optimal constant among all hidden tapes.

The sharp midpoint integral differs by exactly h N/(N²−1), using the same product-to-sum identity. Hence this family gives pair separation at least (h log ρ+o(1))/log(1/ε) when the entire positive-phase curve is hidden at discrepancy ε, taking N just above (log(1/ε)+(1/2)log log(1/ε))/log ρ. An estimator's worst-case error is at least half the pair separation. With midpoint normalized to 1, write h=sech q, q=log ρ; within this family the coefficient h log ρ is largest at the unique positive q with q tanh q=1. (At the original width h=1/2 it is already close.)

The binary rounding in Hadamard's proof still applies on [A,B]: prefix discrepancy <1 and total variation O(N) give O((N+1)e^(−At)/t) discretization error uniformly over phases at log scale t. Taking t sufficiently large leaves the pair separation intact. This does not realize the oscillation by any special arithmetic activation rules.
