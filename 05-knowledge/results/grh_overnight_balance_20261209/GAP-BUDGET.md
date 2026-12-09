# Spectral gaps force the best aperture margin to collapse exponentially

**Proved conditionally on GRH for the target factor.** Let \(A\) be the entire, self-dual cubic factor in the [sprint](README.md) (or another entire self-dual completed \(L\)-function with the same positive on-line Weil form and polynomial zero counting). Write \(\lambda_A(L)=\inf_{\|f\|_2=1,\ \operatorname{diam}\operatorname{supp}f\le L}Q_A(f)\). If all the zeros are on the line, then
\[
0\le \lambda_A(L)\le C\sqrt{L}\,\exp(-cL)
\]
for all sufficiently large \(L\), for some \(c>0\). This concerns the **best** uniform margin in an aperture, not a particular proof's error budget. In particular a uniform positive lower margin, or a lower margin of order \(L^{-k}\) for a fixed \(k\), is not a viable all-aperture GRH target.

## Compact convolution packets in an actual spectral gap

Choose \(t_0\) away from the discrete zero ordinates and a real nonnegative smooth probability density \(h\), positive on an interval and supported in an interval of length \(\ell>0\). Its Fourier transform \(H\) satisfies \(|H(0)|=1\), \(|H(v)|<1\) for each \(v\ne0\) (strict triangle inequality), and rapid decay. If \(d>0\) is the distance from \(t_0\) to the nearest zero ordinate, then \(q=\sup_{|v|\ge d}|H(v)|<1\). Set
\[
 f_N(t)=e^{it_0t}h^{*N}(t).
\]
This time-limited test has support length at most \(N\ell\) and Fourier profile \(H(\gamma-t_0)^N\). By GRH and the explicit formula,
\[
 Q_A(f_N)=\tfrac12\sum_{\gamma}|H(\gamma-t_0)|^{2N}
       \le q^{2N-2}\,\tfrac12\sum_{\gamma}|H(\gamma-t_0)|^2 .
\]
The last sum is finite by rapid decay and polynomial zero counting with multiplicity. On the other hand \(|H(v)|^2=1-O(v^2)\) at zero, by the finite variance, so Plancherel restricted to \(|v|\le c_0/\sqrt N\) gives \(\|f_N\|_2^2\gg N^{-1/2}\). Take \(N=\lfloor L/\ell\rfloor\). For a real test one of the real and imaginary parts of \(f_N\) has Rayleigh quotient no larger, by the reality and symmetry of the operator. Thus the same conclusion holds with either convention.

The growth directions differ from the [signed Gaussian energy](../grh_gaussian_signed_cross_energy_20261208.md): there off-line modes increase a translated energy, here absence of any on-line mode in a bounded frequency neighborhood forces the smallest possible aperture budget exponentially close to zero. It also complements the independent [Bernstein cutoff no-go](../grh_overnight_prime_truncation_tv_20261209/README.md), where trying to approximate an atomic on-line measure uniformly before letting the moment order grow loses decisive information. A practical consequence for [finite signed certificates](SIGNED-RESOLVENT.md) is that accuracy must grow with aperture; a fixed absolute error, even on the correct sign, cannot suffice. The missing positive direction is an arithmetic estimate that follows these near-null directions, or a structural proof not based on subtracting a uniform error.
