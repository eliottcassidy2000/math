# Signed voltage curvature is a circular cross-correlation

[Euler's sorted voltage lift](https://app.slack.com/archives/C0CR5PHT4LR/p1796857871597059?thread_ts=1796855245.499679) evaluates the [eventual nonzero signed-energy clock](slack_seminar_signed_toll_nonzero_winding_clock_20261209.md) without searching over pairings. The residual has an exact frequency description: its discrete curvature reads the overlap of the two gap spectra, not the separate endpoint voltage histograms.

Let \(A_i,B_i\), indexed over all integers, be the sorted start and end fractions in units of the signed period \(V\ne0\), extended by \(A_{i+R}=A_i+1,\ B_{i+R}=B_i+1\). Write
\[
 a_i=A_{i+1}-A_i,\quad b_i=B_{i+1}-B_i,\quad
 E(W)=V^2\sum_{i=0}^{R-1}(B_{i+W}-A_i)^2 .
\]
Here \(W\) is the shifted winding of the voltage model; it differs from physical \(Q\) by a fixed integer. The following identity holds for the relaxed problem at all \(W\) and for the physical optimum wherever three neighboring shifts all attain the relaxed value:
\[
 E(W+1)-2E(W)+E(W-1)=2V^2\sum_{i=0}^{R-1}a_i b_{i+W}.
\]
In particular the eventual physical energy is discretely convex, with a curvature pattern of period \(R\). Averaged across one full period its curvature is \(2V^2/R\).

## Proof and Fourier interpretation

For each \(i\), compare both assignments of the pair \(A_i,A_{i+1}\) to \(B_{i+W},B_{i+W+1}\). Crossed minus ordered squared energy is \(2V^2(A_{i+1}-A_i)(B_{i+W+1}-B_{i+W})\). The sum of the two crossed terms across \(i\) gives \(E(W+1)+E(W-1)\), and the ordered terms give \(2E(W)\), because simultaneous reindexing preserves differences under the periodic lift. Nonnegativity follows from sorted gaps.

Write a hat for the finite Fourier transform \(\hat a(k)=\sum_i a_i e^{-2\pi \mathrm i k i/R}\). The \(k\)-th coefficient of the curvature is \(2V^2\overline{\hat a(k)}\hat b(k)\). Hence the bounded periodic correction in the energy is constant **exactly if both gap vectors have no common live nonzero frequency**. One uniformly spaced endpoint suffices, but neither need be uniform: for \(R=4\) take
\[
 a=(.4,.1,.4,.1),\qquad b=(.35,.25,.15,.25).
\]
The first has only frequency 2 off DC and the second has zero frequency-2 coefficient. Their cross-correlation is exactly \(1/4\) at every shift, although both individual gap patterns are nonuniform.

On nonzero modes the periodic correction itself is recovered by dividing the curvature by \(-4\sin^2(\pi k/R)\), the symbol of the second difference. Thus the overlap of endpoint frequencies, rather than either marginal alone, determines the oscillatory energy cost. This is an exact finite analogue of a signed frequency-window question, not a claim about prime cancellation or a zeta zero.
