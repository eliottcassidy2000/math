# An arbitrarily short growing detuning cures a Cantor-grid resonance

The [correlation-dimension grid gain](https://github.com/eliottcassidy2000/math/blob/9e6494759a1b26187788473cae4ccef2da8eac03/research/lagrange-erdos367-pell-correlation-dimension-grid-gain.md) finds good grid sizes in macroscopic intervals. For the middle-thirds Cantor phase law, self-similarity gives a much shorter local result at the bad sizes M=3^n. In **every** window of integer sizes [M−W,M], with W→∞ and W=o(M), some grid has residual
```
O(M^(-2) [W^(-δ/2)+W/M]),   δ=log_3 2.
```
In particular any growing sublinear window works, even logarithmic. By contrast **every fixed integer detuning** K=M+t retains quadratic order, with an explicit nonzero limiting profile after rescaling. This is a statement about the atomless marked phase model, not the unrestricted Pell problem.

## Independence at the resonant boundary

Write μ for the ordinary Cantor probability and μ_t for its pushforward by multiplication by an integer t modulo one. For a Cantor phase X, write X=(A_n+X')/M, where A_n is its integer initial digit block and X' is an independent Cantor tail. Then
```
(M+t)X mod 1 = (1+t/M) X' + t A_n/M mod 1 .
```
Couple this to X'+t(A_n+X'')/M, where X'' is a new independent Cantor variable. The latter has law μ*μ_t and the circle displacement is at most |t|/M. The leading uniform-grid kernel is the periodic Bernoulli quadratic B₂, a Lipschitz function. Using the [Bernoulli leading-profile expansion](https://github.com/eliottcassidy2000/math/blob/cef5599f3c0e896dbe32f7b32dec748dddfe05f5/research/littlewood-erdos367-uniform-bank-bernoulli-limit-profiles.md), the normalized residual on the K-rescaled circle therefore satisfies, uniformly in observation phase u,
```
K² R_K(u/K) = c_b (B₂ * μ * μ_t)(u) + O_b((1+|t|)/M).
```
Here K=M+t and |t|≤M/2. The Bernoulli expansion uses only the uniform bound on Fourier coefficients of a probability; it does not require atomicity.

For any fixed integer t this profile is not zero. The first Fourier coefficient is a nonzero constant times μ̂(1) μ̂(t). Each μ̂(t) for integer t is nonzero: the product of cosines from the Cantor digits has no zero factor, since cos(2πt/3^j)=0 would imply 4t is an odd multiple of 3^j, and its tail product converges to a nonzero value. The t=0 convention gives μ̂(0)=1. This proves the fixed-offset obstruction as well as its actual profile.

To detune with no extra arms, choose t negative and average |t| on [W/2,W]. The correlation-dimension estimate from the cited proof gives average |μ̂(ℓt)|≤C ℓ^((1−δ)/2) W^(−δ/2). The Bernoulli harmonics decay as ℓ^-2 and |μ̂(ℓ)|≤1, so the average sup norm of B₂*μ*μ_t is O(W^(−δ/2)) by summation. At least one t achieves that bound, and the preceding coupling adds only O(W/M). This proves the short-window statement. The difference from an arbitrary displaced interval is exact triadic regeneration: the first n digits become an integer, leaving an independent Cantor tail to convolve with the detuning.
