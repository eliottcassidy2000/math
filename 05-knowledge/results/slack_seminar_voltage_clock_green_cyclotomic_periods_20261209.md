# Voltage-clock amplitude and the rational prime/composite split

Extend [Gauss's voltage cross-correlation formula](slack_seminar_signed_voltage_gap_curvature_20261209.md) and [the signed winding clock](slack_seminar_signed_toll_nonzero_winding_clock_20261209.md). The [older wedge reader](rh_wedge_aliquot20_highbit_pythagorean_mesh_20261209.md) also distinguishes an actual phase signal from one coordinate system which reads it; here the exact readout is the intersection of two frequency supports.

There are R≥2 endpoints on each side and a signed period \(V\ne0\). Let a,b be the two nonnegative normalized gap vectors, each of sum 1. Set \(C(j)=\sum_i a_i b_{i+j}\), with indices mod R. The eventual physical energy agrees with the relaxed voltage-sorted energy, whose second difference is \(2V^2 C(W)\). Subtract its quadratic part (with the correct linear term) to get the periodic correction \(P(W)\).

## Exact Green kernel and sharp oscillation

Put \(G_R(j)=j(R-j)/R\) on \(0\le j<R\), extended periodically. Its second difference is \(2(\mathbf1_{j=0}-1/R)\). Thus up to an additive constant the *entire* periodic correction is
\[
 P(W)=V^2\sum_{j\bmod R}C(j)G_R(W-j)+\mathrm{const}.
\]
Both sides have the same second difference and a periodic sequence with zero second difference is constant. In particular the exact sharp universal amplitude is
\[
 \max_W P(W)-\min_WP(W)\le V^2\frac{\lfloor R^2/4\rfloor}{R}.
\]
This follows since C is a probability vector and the correction is a convex combination of translates of G. Equality holds exactly when both gap vectors are point masses, since the minimum of a translate of G occurs at a unique index and equality in the range bound forces all positive terms to use that minimum simultaneously. The cross-correlation is a point mass only when each input is. If the endpoints in each list must be distinct, all gaps are positive: the bound is then a supremum, approached by concentrating both gap vectors.

## Rational gaps: prime R cannot hide two nonuniform marginals

Assume a,b have rational entries. Write \(A(X)=\sum_{i=0}^{R-1}a_iX^i\), similarly B. Their live spectral classes are whole cyclotomic classes, because at \(\zeta_R^k\) of order d a rational polynomial vanishes exactly if the irreducible \(\Phi_d\) divides it. Therefore the **minimal period** of P is exactly
\[
 \operatorname{lcm}\{d>1:d\mid R,\ \Phi_d\nmid A,\ \Phi_d\nmid B\},
\]
where the empty lcm is 1. Indeed the nonzero Fourier coefficients of the second difference and of P have the same support off the constant character. A character of order d forces the translation period to be a multiple of d.

If R is prime, the only nontrivial cyclotomic class is all nonzero frequencies. Since A has degree ≤R−1, vanishing there forces \(A=\Phi_R/R\), i.e. uniform gaps. Thus with prime R, *two nonuniform rational gap vectors always give a genuinely oscillating correction of full period R*. At composite R, two nonuniform rational gap vectors can give an exactly quadratic clock (period 1).

In fact every nontrivial divisor d of R is attainable as the minimal period with both marginals strictly positive rational and nonuniform. Take both gap vectors \(R^{-1}(1+\epsilon c_d(i))\), where \(c_d(i)=\sum_{(k,d)=1}\exp(2\pi\mathrm i k i/d)\) is the integer Ramanujan sum; its integrality follows from \(\sum_{e\mid\gcd(d,i)}e\mu(d/e)\). Choose any sufficiently small positive rational \(\epsilon\). Orthogonality gives precisely the order-d off-constant support. If R is composite, use two distinct divisors d,e>1 on the two sides to get a constant correction with neither marginal uniform. Strict positivity means these examples can be integrated into distinct sorted endpoint fractions in the phase comparison model.

The distinction is arithmetic: without rationality, different nonzero frequencies can be chosen even at prime R≥5 (subject to the conjugate pairing for real sequences). The prime/composite test therefore concerns rational signed voltage data, not every real transport or an absolute arithmetic construction.
