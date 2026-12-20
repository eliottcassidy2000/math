# The Gilbreath wheel interaction polynomial has an entire correction

The [interaction spectrum theorem](https://github.com/eliottcassidy2000/math/blob/70149459ea0b319f6f7b0992ec4072791a24e889/research/gilbreath-wheel-all-order-interaction-spectrum.md) bounds the aggregate absolute error from an independent-prime model. This error itself has a limiting generating function: all mixed-order correction coefficients converge, with quantitative tails.

Let R be squarefree, let E_R(S) be the Fourier energy on the exact set S of active prime coordinates, and write K=ζ(2)−1. Set d=∏_(p∈S) p and define

    U(d) = Σ_(1≤j<d, gcd(j,d)=1) F(j/d) − φ(d)K,
    F(t) = |−log(1−exp(2πit))−exp(2πit)|².

At d=1 the sum is zero (the constant mode is omitted). Conditional on S the CRT grid is the primitive d-grid, with multiplier 1/φ(d)². Also the proposed product main term has coefficient K/φ(d), since (R/φ(R)) times the Bernoulli product mass with probabilities 1/p equals ∏_(p∈S) 1/(p−1). Therefore, for every complex z, the following identity is exact:

    Σ_(S⊆primes(R)) E_R(S) z^|S|
      = K ∏_(p|R) (1+z/(p−1))
        + Σ_(d|R) U(d) z^ω(d)/φ(d)².

By Möbius inversion and the [grid discrepancy estimate](https://github.com/eliottcassidy2000/math/blob/e5d50f76e698a3743bad79fad59a5fb01a6831e1/research/euler-gilbreath-wheel-variance-increment-uniform.md), |U(d)|≪2^ω(d) log²(2d). For each fixed M≥1 the weights (2M)^ω(d)/φ(d)² on squarefree d have finite mass ∏_p(1+2M/(p−1)²). Under their normalization the log d has finite first and second moments, as independent prime selection gives summable log and log² contributions. Thus the correction converges uniformly on |z|≤M as R exhausts the primes, to the **entire** function

    B(z) = Σ_(d squarefree) U(d) z^ω(d)/φ(d)².

For the primorial through y, the error on that disk is O_M(log²(2y)/y). Apply the union bound over a selected prime p>y in the tilted distribution; conditioning on this prime contributes O_M(1+log² p) to the second log moment since the other primes have bounded log moments. The tail is then bounded by the sum of log²(2n)/n² over integers n>y. Cauchy's formula gives convergence at the same rate for every fixed derivative on any smaller disk. In particular the order-k energies differ from the order-k coefficients of the Bernoulli product by a constant plus a vanishing error, for each k.

At z=1 this recovers the finite variance correction. At z=−1 the independent main term is exactly zero whenever 2 divides R, yet the signed sum of even-order minus odd-order energy converges to B(−1). Thus parity of interaction order has a finite unnormalized residual invisible to the leading independent model. This concerns the harmonic wheel energy and does not estimate consecutive-prime windows.
