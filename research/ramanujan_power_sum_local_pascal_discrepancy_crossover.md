# A local Pascal difference has a sharp discrepancy crossover

[Wang, arXiv:2612.20263v1](https://arxiv.org/html/2612.20263v1) studies sums over **independent** indices: Section 7 factors the Fourier coefficient as a product, and Theorem 1.1 gets the frequency second moment from derivative bounds, pair counts and an intermediate off-diagonal estimate. The following local diagonal restriction has a different answer. It is a finite-difference comparison motivated by the [positive Pascal expansion of Gilbreath folds](https://github.com/eliottcassidy2000/math/blob/688ae9b19774450a91d7990daf4bacfcd92139c7/research/gilbreath-positive-pascal-carry-cones.md); the absolute fold and real prime inputs are not replaced by this signed smooth model.

Fix alpha>0, 0<theta<1/2 and an integer r>=1. Take positive integer lags h_i=o(N), allowed to differ. On n=N,...,2N−1 put
```
Phi_N(n)=alpha (Delta_{h_1} ... Delta_{h_r})(n^theta),
L_N=N^(theta-r) prod_i h_i .
```
Let D_N be the full interval discrepancy modulo one of these N values.

- If L_N tends to zero, D_N tends to 1: all phases lie on a short arc adjacent to zero.
- If L_N tends to a finite positive lambda, the mod-one law converges to the pushforward of uniform t in [1,2] by alpha (theta)_r lambda t^(theta-r), where (theta)_r is the falling product. This law is not uniform.
- If L_N tends to infinity, **D_N is comparable to 1/L_N**, with constants depending only on the fixed model parameters.

Thus equal lags h=N^(beta+o(1)) have critical exponent beta=1−theta/r. More generally the crossover is at Σ beta_i=r−theta. The 2^r signed terms in the Pascal difference are tied to the same anchor N; multiplying separate power-sum Fourier moments would miss this dependency.

## Proof

Repeated use of the fundamental theorem of calculus writes Phi_N(x) as alpha times (theta)_r times the integral of (x+u_1+...+u_r)^(theta-r) over 0<=u_i<=h_i. Hence Phi_N(Nt)/L_N converges uniformly for t∈[1,2] to alpha (theta)_r t^(theta-r), and the first three derivatives in t have the corresponding uniform limits. In particular Phi_N as a real function of x is strictly monotone, with |Phi_N'| comparable to L_N/N, and its derivative does not vary wildly. This gives the first regime and the law at the critical scale by Riemann sums. At criticality the unwrapped density on the image interval is smooth and has different positive one-sided heights at its two endpoints, because |(t^(theta-r))'| is strictly monotone. Wrapping the density leaves a jump at either endpoint residue, or a nonzero difference of the two jumps if those residues coincide. Thus it is not Haar measure.

For the upper bound when L_N grows, first give x the continuous uniform distribution on [N,2N]. The density in the unwrapped phase variable is 1/(N|Phi_N'|), of size O(1/L_N), with total variation O(1/L_N) including the endpoint jumps. To compare its integral on any periodic interval indicator to the indicator's mean, integrate the mean-zero indicator against this density via its bounded period-one primitive. The error is O(1/L_N). Going from x uniform to integer n adds O((1+L_N)/N), because a target interval modulo one has O(1+L_N) monotone preimage intervals, and each lattice count differs from length by at most two. Here L_N=O(N^theta), so the lattice error is o(1/L_N) throughout the range.

For the matching lower bound use the first Fourier coefficient. Integration by parts in the phase variable gives an endpoint term
```
[e(Phi_N(x))/(2 pi i N Phi_N'(x))] from x=N to 2N
```
plus O(1/L_N²), by another integration by parts and the uniform derivative bounds. The magnitudes of the two endpoint coefficients differ by a fixed positive multiple of 1/L_N asymptotically. Therefore their phases cannot cancel the leading order. The lattice Fourier error is O((1+L_N)/N) by total variation, again negligible for theta<1/2. A frequency-one coefficient is bounded by a constant times full interval discrepancy (integrate against the interval distribution function), proving the lower bound.

**What transfers.** The first Fourier coefficient again certifies a genuine discrepancy floor, as in Wang's Section 1.2, but the scale here is dictated by cancellation on the shared anchor, not by the number of independent summands. Controlling colors/unsigned minima in the Gilbreath array still requires information that this signed smooth surrogate does not carry.
