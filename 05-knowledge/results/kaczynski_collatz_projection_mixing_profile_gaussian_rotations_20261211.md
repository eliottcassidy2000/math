# A quotient of the Collatz carry clock has a rotation-averaged mixing profile

December 11, 2026. [The complete carry-clock walk](hadamard_collatz_biased_carry_tour_mixing_profile_20261211.md) has a Gaussian-shift cutoff profile on \(Q_n=A^n-B^n\). Observing only the endpoint modulo \(Q_n/d\), with fixed \(d\mid Q_n\), preserves the cutoff location but **changes its profile**. The limiting likelihood becomes a finite rotation average of a Gaussian shift. When \(d\mid A-B\) the average has one complex Gaussian coordinate; at the literal cyclotomic quotient \(d=A-B\) it is extremely close to a radial Bessel profile. This is a quotient law for finite trajectories, not a Collatz descent result.

## Projected profile for every fixed quotient

Keep the bias range and carry assumptions of the [full-clock theorem](hadamard_collatz_biased_carry_tour_mixing_profile_20261211.md), including possibly varying \(\beta_n\in(0,1)\). Suppose \(n e^{-2t_n\gamma_{\beta_n}}\to\lambda\in(0,\infty)\), on a sequence of \(n\) for which \(d\mid Q_n\). Write
\[
 H=\langle A/B\bmod d\rangle,\qquad h=|H|,
\]
with \(h=1\) for \(d=1\), and let \(Z_a\) for \(a\in H\) be independent circular complex Gaussians with \(\mathbb E|Z_a|^2=1/h\). Define
\[
 D_{d,H}(\lambda)=\frac12\mathbb E\left|
 e^{-\lambda}\frac1d\sum_{j=0}^{d-1}
  \exp\left(2\sqrt\lambda\,\Re\sum_{a\in H}e^{2\pi ija/d} Z_a\right)-1\right|.
\]
The total variation distance of the projected walk from uniform modulo \(Q_n/d\) tends to \(D_{d,H}(\lambda)\). If \(d>1\), this is strictly less than the unprojected \(2\Phi(\sqrt{\lambda/2})-1\) for every \(\lambda>0\): the individual likelihoods all have the old marginal law, and the finite average strictly improves Jensen's bound. For strictness one can take a neighborhood where one \(Z_a\) is large positive real and the others small, so at least one rotation yields a likelihood above 1 and another below 1. As \(\lambda\to\infty\), all fixed-rotation likelihoods go to zero almost surely and the profile tends to 1.

## Where the rotations come from

On the full clock, let \(f_n\) be the likelihood relative to uniform, with its deterministic all-short anchor removed. It suffices to compute
\[
  \tfrac12\mathbb E_{\rm unif}\left|\frac1d\sum_{j=0}^{d-1}f_n(x+jQ_n/d)-1\right|,
\]
which is the exact TV on the quotient. The projection is an \(L^2\) contraction. Hence the discarded heavy-carry and multi-site-cluster terms, as well as the uniformly small high-degree factorial tail, stay negligible by the full-clock proof. Only its separated \(\pm1\) pulse expansion needs to be projected.

A positive unit carry at site \(i\) has additive frequency \(a_i=A^{n-1-i}B^i\bmod Q_n\), up to reversing the cyclic index. This follows from the geometric inverse of the cyclic carry matrix. Under translation by \(jQ_n/d\) its character is multiplied by \(e^{2\pi i j a_i/d}\); negative carries have the conjugate multiplier. Since \(d\mid Q_n\), both \(A,B\) are units modulo \(d\), \(h\mid n\), and the \(a_i\bmod d\) run equally often over \(A^{n-1}H\). The extra unit \(A^{n-1}\) merely permutes the offsets \(j\).

Split the phase-corrected complex sum of unit carries, with normalization \(n^{-1/2}\), according to these \(h\) classes. In the full-clock moment argument, leading terms pair opposite signs at the very same site; thus pairs cannot connect two different classes. This proves the joint independent circular Gaussian limit with variance \(1/h\) per class. For every finite list of the \(d\) rotations, the elementary-symmetric pulse expansion converges jointly to the corresponding Wick polynomials of \(2\Re S_j\), where \(S_j=\sum_{a\in H}e^{2\pi ija/d}Z_a\) and each marginal \(2\Re S_j\) is \(N(0,2)\). The full-clock factorial bound permits summing the finite Taylor levels in \(L^2\), in each of the finitely many rotations. Their likelihoods are therefore \(\exp(2\sqrt\lambda\,\Re S_j-\lambda)\). Averaging before taking the absolute value gives the claim. In particular, keeping the moving complex phase in the unit pulses is essential; taking the real score alone before projection would not give this vector of rotated scores.

## A quadratic late signal and the radial limit

For \(d>1\) all \(a\in H\) are nonzero modulo \(d\), so the linear signal cancels upon averaging rotations. Taylor expansion in \(L^1\) gives
\[
 D_{d,H}(\lambda)=\lambda\,\frac{g^{g-1}e^{-g}}{\Gamma(g)}+O_d(\lambda^{3/2})\qquad(\lambda\downarrow0),
\]
where \(g=h\) if \(-1\notin H\), \(g=h/2\) if \(d>2\) and \(-1\in H\), and \(g=1/2\) for \(d=2\). Indeed the centered second-order likelihood is \(\lambda(V-1)\), with
\[
 V=\frac2d\sum_j(\Re S_j)^2
   =\sum_{a\in H}|Z_a|^2+\Re\sum_{\substack{a,b\in H\\a+b=0\bmod d}}Z_a Z_b.
\]
Without opposite pairs this is gamma of shape \(h\) and mean 1. With distinct opposite pairs it is the sum of independent \(|Z_a+\overline Z_{-a}|^2\), a mean-one gamma of shape \(h/2\). Modulo 2 it is instead \(2(\Re Z_1)^2\). The positive part of a centered mean-one gamma has mean \(g^{g-1}e^{-g}/\Gamma(g)\), by the incomplete-gamma recurrence at \(g\). Thus the projected late profile is order \(\lambda\), while the full-clock profile is order \(\sqrt\lambda\).

For the literal factor \(d=A-B\), \(H=\{1\}\). As a family of profile functions the rotation average approaches the radial likelihood \(e^{-\lambda}I_0(2\sqrt\lambda\,|Z|)\) as \(d\to\infty\); no interchange with the walk limit is needed. Here \(I_m\) is the modified Bessel function defined by the Fourier coefficients of \(e^{x\cos\theta}\). In fact the squared \(L^2\) difference of these two limiting likelihoods is exactly
\[
                  2\sum_{k\ge1} I_{kd}(2\lambda).
\]
The discrete likelihood's squared norm is \(d^{-1}\sum_j e^{2\lambda\cos(2\pi j/d)}\) by the Gaussian moment formula; radialization is an orthogonal average with squared norm \(I_0(2\lambda)\), and the discrete average keeps precisely the multiples of \(d\). This gives a factorially small bound for the difference of their TV profiles on any fixed \(\lambda\)-range, using \(I_m(2\lambda)\le e^{\lambda^2}\lambda^m/m!\). In particular the literal \(d\) is finite, but its radial approximation at bounded signal is exceptionally accurate.

Fresh archive draws: the [even-resonance Bessel residual](https://github.com/eliottcassidy2000/math/commit/7974529664b0c3b6d081ecf5b11a33a2b29dd55c) suggested indexing which orders survive a projection; [seven-commensuration on the lonely-runner circle](https://github.com/eliottcassidy2000/math/commit/803b8d558ef8e6ada210987841ecdfaab766ba95) suggested doing the finite group average before taking absolute values; and the [Hermite path-cover tower](https://github.com/eliottcassidy2000/math/commit/3a0614aaf9b712a354566593306c31a85afc20ad) suggested retaining the whole vector of rotated limits rather than its single real marginal.
