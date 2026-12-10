# Sparse rational prime-band data determine the Dirichlet zero divisors without GRH

December 10, 2026. The [sparse short-band GRH test](dirichlet_grh_arbitrarily_short_near_quadratic_log_knots_20261210.md) only used a critical-scale upper bound on sampled values. Keep the sampled values themselves instead, move all kernel zeros off the entire closed detection strip, and one can read **every nontrivial zero with multiplicity**, not only a [rightmost line](dirichlet_rightmost_zero_line_energy_attainment_lag_20261210.md). The readout is by meromorphic continuation from an infinite stream, not a stable finite zero-finding algorithm or a proof of a zero-location conjecture.

Fix any rational \(A>1\) and modulus \(q\). Use the same rational-width infinite box convolution \(\kappa\) supported in a fixed \([0,L]\subset[0,\log A)\), and the same predetermined integer cutoffs \(X_n\) (there are \(O((\log X)^2(\log\log X)^3)\) through \(X\)). This time use
\[
K(t)=t^{-2}\kappa(-\log t).
\]
At each cutoff retain one rational number for each reduced residue \(r\bmod q\), approximating
\[
F_r(X_n)=\sum_{\substack{X_n<p<AX_n\\p\equiv r\bmod q}}
       \frac{\log p}{p^2}K(X_n/p)
\]
to absolute error at most \(X_n^{-3}\). The same finite-box enclosures as before give computable entries of \(O(\log X_n)\) bits at this precision. No prime-power input and no zero locations are needed. The finite character transform of these reports supplies the corresponding complex value for each character, principal included, with the same order of error.

## Turn the sparse reports into a holomorphic error

Set \(f_r(u)=e^u F_r(e^u)=e^{-u}\sum_{p\equiv r}\log p\,\kappa(\log p-u)\). The derivative bound from the box construction, the trivial count \(O(e^u)\) on its support, and Leibniz's rule give
\[
|f_r^{(m)}(u)|\le (1+u)C^{m+1}m!(\log(m+2))^{2m}.
\]
Construct \(\widetilde f_r\) from the sampled values of \(f_r\) by Lagrange interpolation at \(m=\lfloor\delta u\rfloor\) consecutive log knots beginning just below \(u\); the prescription may change at each query \(u\). As in the sparse short-band proof the node amplification is at most \(D^m\), and the derivative remainder is at most
\[
(1+u)\,(C\delta/\log u)^{\lfloor\delta u\rfloor}.
\]
For the measured node values the absolute error in \(f_r\) is \(O(e^{-2u})\), since the original reports have error \(X^{-3}\) and all the chosen node logs differ from \(u\) by \(o(1)\). Choose fixed \(\delta>0\) so \(D^m\le e^{u/4}\). The remainder is superexponentially small in \(u\), and therefore \(F_r(X)-X^{-1}\widetilde f_r(\log X)=O(X^{-5/2})\). Define the reconstructed functions arbitrarily on a bounded initial interval. Their Mellin integrals and those of the actual signals then differ by a holomorphic function on \(\Re s<5/2\). In particular, they have **identical poles and residues** throughout the closed strip \(1\le\Re s\le3/2\), including at points on its edges. No GRH bound is used in interpolation.

## Read the principal and critical poles

Let \(w=2-s\), \(M(s)=\int K(t)t^{s-1}\,dt\), and form the Mellin integral of the reconstructed character signal with measure \(X^{s-1}dX\). Initially for \(0<\Re s<1\), the Mellin integral of the true signal is, up to an entire function from the initial cutoff,
\[
M(s)\sum_{p\nmid q}\chi(p)(\log p)p^{-w}.
\]
With the current normalization, \(M(s)=\int_0^L\kappa(y)e^{-(s-2)y}dy\). Its entire box-product factors have zeros only on \(\Re s=2\), so it is nonzero throughout the detector strip. The displayed prime series is
\[
-\frac{L'}{L}(w,\chi)
-\sum_{k\ge2}\sum_{p\nmid q}\chi(p)^k(\log p)p^{-kw}.
\]
Terms \(k\ge3\) are holomorphic on \(\Re s<5/3\). The \(k=2\) term is the prime logarithmic derivative channel at \(2w\) for \(\chi^2\). Near every point of \(\Re s=3/2\) except possibly the real point it is holomorphic: \(L(1+it,\chi^2)\) has no zero on this line, and its own higher prime powers converge absolutely nearby. At \(s=3/2\) the \(k=2\) term, **with the minus sign displayed above**, contributes a known residue \(+1/2\) exactly when \(\chi^2\) is principal. Imprimitive Euler factors have their roots on \(\Re w=0\), irrelevant here. The principal pole at \(s=1\) is likewise known and is not a zero readout.

It follows that at \(s=2-\rho\), for every nontrivial zero of the inducing primitive function with \(\Re\rho\ge1/2\), the residue of the reconstructed transform divided by \(M(s)\) is its positive multiplicity, plus the indicated \(1/2\) correction only at the central point in a quadratic/principal channel. There are no other unexplained poles in that region. The functional equations, with the conjugate channel when applicable, give the reflected half. Thus the complete nontrivial zero divisor is determined by the rational short-band stream, permanently including central zeros even when prime squares have their own pole.
