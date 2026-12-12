# One randomized threshold bit reads the first-order Benford signal

[Hadamard's continuous log-phase profile](https://github.com/eliottcassidy2000/math/blob/c6f14223653e84dc448d172a1ecd9303b5e7156f/05-knowledge/results/hadamard_nonbinary_mantissa_first_order_phase_limit_20261212.md) identifies the sharp 1/log Y scale against Lipschitz readers. A discontinuous finite read can attain the same scale without knowing a favorable origin: use an independent uniform origin U on the circle, retain U, and report just whether the log phase lies in the clockwise arc of length a beginning at U. For every fixed irrational a in (0,1) and distinct old phase laws mu,nu, the total variation of this tagged bit is
```
(||G(·+a)−G(·)||_1 + o(1)) / log Y,
```
where G is the mean-zero L2 function with Fourier coefficients (with a consistent orientation convention)
```
Ghat(k) = C(k) (muhat(k)−nuhat(k)) /(2 pi i k),   k≠0.
```
Here C(k) is the ordered-prime coefficient in Hadamard's theorem. The norm is finite and strictly positive. The convergence of the normalized error is uniform in arc length a, so the best length is characterized by maximizing this L1 increment on the circle. If the origin is discarded, the bit has probability exactly a under either law and carries no signal.

## Proof: integrate before taking absolute values

Let Delta_Y=(mu−nu)*rho_Y, and let G_Y be its mean-zero periodic primitive. It can be defined either by Fourier division or from an ordinary cumulative signed mass with a suitable centering. The bound (log Y)|rhohat_Y(k)|≪log(2+|k|), and pointwise convergence after scaling, show **(log Y) G_Y→G in L2** by domination of the squared Fourier coefficients by a summable log²(k)/k² sequence. At almost every origin u, the signed difference of the bit probabilities is the increment G_Y(u+a)−G_Y(u); any cumulative-function conventions at atoms affect a null set of origins. Conditional total variation for one Bernoulli bit is the absolute value of that difference. Integrating against the shared origin law gives the result, because translation is isometric in L2 and the error in every increment is at most twice the primitive error. Nonzero Fourier mass cannot be killed by e^(2 pi i k a)−1 for irrational a, so the limiting constant is positive. Continuity of translates in L1 gives attainment of the optimal arc length.

More generally divide the circle into r equal arcs from the tagged origin and report the arc index. The first-order TV constant is
```
(r/2) ||G(·+1/r)−G(·)||_1.
```
It vanishes exactly when the signed old law is invariant under rotation by 1/r, since the multiplier C(k) never vanishes. For a decimal phase law supported on finitely many odd integer denominators, every nonzero signed difference fails that invariance: a rational ratio of two denominators cannot equal an integer power of 10 times 10^(1/r) for r≥2. Thus even a randomly shifted two-bin read has positive first-order signal in the decimal example. The result is for a revealed, independent offset, not for an unshifted decimal digit or for rounding a reciprocal that has already become zero.
