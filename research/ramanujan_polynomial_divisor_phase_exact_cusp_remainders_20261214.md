# The exact pointwise remainder is a single weighted cusp approximation

Work in the clipped first-moment model, not actual divisor frequencies. Let \(P\) be the log-2-periodic prefactor, \(\theta_m=-\log m\bmod\log2\) its marked cusp addresses for odd \(m\ge1\), and \(w_m>0\) the mass at \(\theta_m\). The [preceding flat-germ and residual-singularity result](https://github.com/eliottcassidy2000/math/blob/3ebf0e656a0d3c6d79a52836684acf9d5ad53d9b/research/polynomial_divisor_phase_algebraic_flat_germs_and_residual_singularity_20261214.md) gives a superpolynomial tail for the \(w_m\), density of every tail of the addresses, and \(LP=-\sum_m w_m\delta_{\theta_m}\) for \(L=(\partial+\tau)(\partial-(1-\tau))\).

At any noncusp phase \(\theta\), let \(F_\theta\) be the two-exponential solution of \(LF=0\) initialized by \(P(\theta),P'(\theta)\), in the local increment coordinate. Let \(d_m=\operatorname{dist}(\theta,\theta_m)\) on the log circle. For every real \(s>1\), define
\[
 D_{\theta,s}(h)=
 \frac{F_\theta(h)+F_\theta(-h)-P(\theta+h)-P(\theta-h)}{h^s}.
\]
Then
\[
 \liminf_{h\downarrow0}D_{\theta,s}(h)=0,\qquad
 \limsup_{h\downarrow0}D_{\theta,s}(h)
  =\frac{(s-1)^{s-1}}{s^s}\limsup_{\substack{m\to\infty\\m\ \mathrm{odd}}}
      \frac{w_m}{d_m^{\,s-1}}.
\]
In particular the symmetric second curvature always returns to the homogeneous curvature on some sequence. Its lower limit is the homogeneous curvature minus \(\frac14\limsup_m w_m/d_m\), allowing \(-\infty\). The finite second-order Taylor expansion exists exactly when this ratio tends to zero. This makes the arithmetic-versus-residual split an exact pointwise criterion.

## Separate low-address cusps before taking the limit

The normalized exponentials of the cusp addresses are fractions \(2^j/m\) in \([1,2]\). With \(m\le T\) any two distinct ones are separated on the circle by \(\gg T^{-2}\), including near the endpoint after allowing a factor of 2. Indeed cross-multiplication gives a nonzero integer numerator, and log is bi-Lipschitz on the bounded enlarged interval. Take \(T=h^{-1/3}\); the radius-\(h\) interval can contain at most one cusp with \(m\le T\). The mass of the higher ones is \(O_A(T^{-A})\) for each fixed \(A\).

The exact Green propagation gives the unnormalized symmetric deficit
\[
  \sum_{d_m<h} w_m\, (h-d_m) \bigl(1+O(h)\bigr).
\]
Here the error is uniform termwise: the difference of the two exponential solutions at distance \(u\) is \(u+O(u^2)\), and propagation on the opposite side gives the same leading coefficient. All contributions have the same sign. Thus the high addresses contribute \(o(h^s)\), by choosing \(A>3(s-1)\). The one possible remaining atom has
\[
 \frac{h-d}{h^s}\le \frac{(s-1)^{s-1}}{s^s d^{s-1}},
\]
with equality at \(h=sd/(s-1)\). Since \(\theta\) is not a cusp, the candidate low address tends to infinity as \(h\to0\). These facts give the limsup upper bound. For its lower bound choose a subsequence of addresses on which the indicated weight-to-distance ratio approaches its limsup. If that limsup is nonzero then \(d_m\to0\); take \(h=sd_m/(s-1)\) and retain only the corresponding nonnegative contribution. A zero limsup needs no separate lower estimate.

## A quiet sequence exists at every noncusp phase

Take successive strict records for the distance to \(\theta\) among addresses seen in increasing order. If the new record has odd address \(M\), the old record and the new one have mutual distance at least \(c/M^2\) by rational separation and at most twice the old record's distance to \(\theta\). Thus the ball of radius \(c/(4M^2)\) about \(\theta\) contains no address below \(M\). Its normalized deficit tends to zero, by the superpolynomial mass tail. There are infinitely many record changes because the cusp set is dense and \(\theta\) is not itself a cusp. This proves the liminf, and the nonnegative symmetric deficit bounds each one-sided deficit, giving the stated second-order Taylor criterion in either direction.

## Quantify the exceptional set

For any fixed \(s>1\), failure of the homogeneous \(o(h^s)\) remainder occurs precisely in the countable union over integers \(j\ge1\) of the limsup sets
\[
  \{\theta:d_m<(j w_m)^{1/(s-1)}\ \text{for infinitely many odd }m\},
\]
after excluding cusps. Each has Hausdorff dimension zero because the radii are summable to any positive power. Positivity of all \(w_m\) and density of every tail imply that requiring \(w_m/d_m^{s-1}\) to be arbitrarily large infinitely often gives a dense \(G_\delta\) set of noncusps. The set failing flatness at *some* finite order is also dimension zero: take a union over integer orders \(s\ge2\). Thus the singular set motivating the measure-versus-category contrast is not merely null; its Hausdorff dimension vanishes.

The calculation isolates a single jump rather than relying on a favorable cancellation of many small jumps. It complements the [Frobenius-size readout](https://github.com/eliottcassidy2000/math/blob/cd74f255b15b55ce3d63b98ce805677b9709779c/research/polynomial_divisor_cusp_sizes_recover_frobenius_root_counts_20261214.md): the weights there recover a fixed-point-count distribution, and here the same weights set the exact Diophantine radii for each order. Neither result estimates the original divisor-hit rate.
