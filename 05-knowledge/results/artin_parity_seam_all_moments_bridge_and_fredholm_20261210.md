# All parity seam moments from a closed bridge

[Euler's bulk parity spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1796868307073449) locates the interval-to-circle seam and gives the second trace correction \(\tfrac12\log 2\). The whole sequence of seam corrections has a closed convolution formula. A cyclic trace sees a closed walk, and the lost translation freedom is precisely its range. The second trace sees \(\log 2\), the third already sees \(\zeta(3)\), and the entire determinant seam is a single nonnegative weighted square for a real spectral parameter in its convergence disk.

Put \(k(u)=\tfrac14\operatorname{sech}(u/2)\), let \(K_T\) be its interval convolution on \([0,T]\), and write \(k_j=k^{*j}\) on the full line. For \(n\ge2\) define
\[
 C_n=2\sum_{j=1}^{n-1}\frac1j
               \int_0^\infty x\, k_j(x)k_{n-j}(x)\,dx .
\]
Then for every fixed \(n\),
\[
 \operatorname{Tr}K_T^n=T k_n(0)-C_n+O_n(e^{-cT})
\]
for some \(c>0\). In particular,
\[
\begin{aligned}
 \operatorname{Tr}K_T^2&=T/4-\tfrac12\log2+O(e^{-T}),\\
 \operatorname{Tr}K_T^3&=(\pi^2/32)T-\tfrac{21}{32}\zeta(3)+O(e^{-cT}),\\
 \operatorname{Tr}K_T^4&=(\pi^2/24)T-\tfrac{\pi^2}{12}\log2-\tfrac34\zeta(3)+O(e^{-cT}).
\end{aligned}
\]
The third and fourth traces quantify what the endpoint seam retains after the bulk spectrum has converged.

## Closed increments and the range identity

In the cyclic trace integral translate all times by the first time, then set the increments to \(y_1,\ldots,y_{n-1}\), with \(y_n=-\sum_{j<n}y_j\). If \(R\) is the range of the partial sums including zero, the allowed initial point has length \((T-R)_+\). Hence exactly
\[
 \operatorname{Tr}K_T^n
 =\int_{\mathbb R^{n-1}} (T-R)_+\prod_{j=1}^n k(y_j)\,dy_1\cdots dy_{n-1}.
\]
The bulk term is \(T k_n(0)\), the seam deficit is the integral of \(R\), and the error is the integral of \((R-T)_+\). The bridge density is exchangeable under all \(n\) increments (permuting the hyperplane coordinates has absolute determinant one in this measure) and symmetric under negation. Apply the [Spitzer permutation identity](https://www.ams.org/tran/1956-082-02/S0002-9947-1956-0079851-X/) for the mean maximum of exchangeable increments: it is the sum over lengths \(j\) of \(1/j\) times the mean positive part of that length's partial sum. Twice the maximum expectation gives the mean range. The weight of partial sum \(x\) is \(k_j(x)k_{n-j}(-x)\); at \(j=n\) the sum is zero. This gives the stated \(C_n\). For the error, use \(R\le\sum_{j<n}|y_j|\) and the exponential moments of \(k\).

The convolution densities have simple degree recursions:
\[
 k_1(x)=\frac1{4\cosh(x/2)},\qquad
 k_2(x)=\frac{x}{8\sinh(x/2)},\qquad
 k_{j+2}(x)=\frac{j^2\pi^2+x^2}{4j(j+1)}\,k_j(x).
\]
These follow from the multiplier \((\pi/2)\operatorname{sech}(\pi y)\) and two differentiations of \(\operatorname{sech}^j\). For the cubic seam the only integral is \(I_{1,2}=\frac1{16}\int_0^\infty x^2/\sinh x\,dx=7\zeta(3)/32\), multiplied by \(3\). For the fourth seam \(I_{1,3}=\pi^2\log2/32+9\zeta(3)/64\) and \(I_{2,2}=3\zeta(3)/8\), with weights \(8/3\) and \(1\). The exponential series for \(\sinh^{-1},\sinh^{-2},\cosh^{-2}\) evaluate all such integrals. More generally an odd \(n\) seam has a positive rational combination of odd zeta values times powers of \(\pi^2\), and an even \(n\) seam can also have \(\log2\). Only the two parity-compatible denominator families occur.

## The entire determinant seam is a square

For \(|z|<2/\pi\), put \(m(y)=(\pi/2)\operatorname{sech}(\pi y)\) and \(u_z(x)=\sum_{j\ge1}z^j k_j(x)/j\), the inverse Fourier transform of \(-\log(1-zm(y))\). The previous identity gives the parity-kernel instance of the continuous strong Szegő or Kac--Achieser formula:
\[
 \log\det(I-zK_T)=
 \frac{T}{2\pi}\int_{\mathbb R}\log(1-zm(y))\,dy
 +\int_0^\infty x\,u_z(x)^2\,dx+O(e^{-cT}).
\]
The error is uniform on compact subdisks, with \(c\) allowed to depend on the subdisk. To see the square, divide \(C_n\) by \(n\) and symmetrize \(j\leftrightarrow n-j\): the weights become \(1/[j(n-j)]\), exactly the convolution of the two logs. To sum trace errors, choose a small \(c>0\) with \(|z|\int e^{c|x|}k(x)\,dx<1\); the bridge-range bound and \((R-T)_+\ll_c e^{-cT}e^{cR}\) make the weighted trace errors summable. The square is literal, not an absolute square for complex \(z\); for real \(z\) in the disk it is nonnegative. For this parity difference, all cyclic seam orders can therefore be recovered from one real weighted second moment.
