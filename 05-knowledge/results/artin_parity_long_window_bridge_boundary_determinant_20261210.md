# Explicit long-window parity determinant: the seam is a bridge range

Let \(K_T\) have kernel \(k(t-s)=\frac14\operatorname{sech}((t-s)/2)\) on \([0,T]\). The bulk symbol is \(m(y)=(\pi/2)\operatorname{sech}(\pi y)\), using inverse Fourier transform \((2\pi)^{-1}\int e^{iyx}\cdot\,dy\).

For \(0\le z<2/\pi\), set \(\theta=\arccos(\pi z/2)\), \(a=1-\theta/\pi\). Then
\[
 \log\det(I-zK_T)=-\tfrac T2(a^2-\tfrac14)
 +\int_0^\infty\frac{[\cosh(ax)-\cosh(x/2)]^2}{x\sinh^2x}\,dx
 +O_z(e^{-\delta_z T}),\qquad \delta_z>0.
\]
The boundary contribution is a positive constant for \(z>0\). Its first two nonzero Taylor terms are \((\log2)z^2/4+7\zeta(3)z^3/32\). This is an explicit sech specialization of the classical Kac trace-cycle method, not a new general determinant theorem. A related comparison is Euler's interval-to-circle low-rank seam in the seminar.

## The exact closed-walk formula

Write \(x_1+\cdots+x_j=S_j\), impose \(S_n=0\), and let \(R=\max_{0\le j\le n}S_j-\min_{0\le j\le n}S_j\). Integrate on the bridge by taking \(dx_1\cdots dx_{n-1}\) and \(x_n=-S_{n-1}\). The exact relation for \(n\ge2\) is
\[
 \operatorname{Tr}K_T^n=\int (T-R)_+\prod_{i=1}^nk(x_i)\,dx_1\cdots dx_{n-1}.
\]
Indeed the first vertex of the original cyclic trace may be translated over an interval of length \((T-R)_+\), and the remaining coordinates have unit Jacobian. Thus
\[
 \operatorname{Tr}K_T^n=T k^{*n}(0)-B_n+\mathcal R_n(T),\quad
 B_n=\int R\prod_i k(x_i)\,dx,\quad
 \mathcal R_n(T)=\int (R-T)_+\prod_i k(x_i)\,dx.
\]
Both \(B_n\) and \(\mathcal R_n\) are nonnegative. For \(n=1\) use \(B_1=\mathcal R_1=0\).

The bridge measure is invariant under permutations (the slice Lebesgue normalization differs from Euclidean hyperplane measure only by a constant) and simultaneous sign reversal. Apply the permutation-average maximum identity of [Spitzer](https://doi.org/10.1090/s0002-9947-1956-0079851-x): the average maximum of the partial sums equals \(\sum_{j\le n}\mathbb E[(S_j)_+]/j\). Symmetry doubles it to get the range. With \(k_j=k^{*j}\),
\[
 B_n=2\sum_{j=1}^{n-1}\frac1j\int_0^\infty x k_j(x)k_{n-j}(x)\,dx .
\]
Exchanging \(j\) and \(n-j\) shows that dividing \(B_n\) by \(n\) replaces \(2/j\) by \(1/[j(n-j)]\). This is the exact algebra that assembles the seam from two copies of the Wiener–Hopf log symbol. In particular \(k_2(x)=x/[8\sinh(x/2)]\), so \(B_2=\frac12\log2\) and
\[
 B_3 = 3\int_0^\infty x k(x) k_2(x)\,dx
      =\frac{3}{16}\int_0^\infty \frac{x^2}{\sinh x}\,dx
      =\frac{21}{32}\zeta(3).
\]
The identity for \(k_2\) follows by integrating the difference of shifted tanh functions after multiplying two sech factors. In the last integral expand \(1/\sinh x=2\sum_{\ell\ge0}e^{-(2\ell+1)x}\). Consequently the cubic trace is \((\pi^2/32)T-(21/32)\zeta(3)+O(e^{-\delta T})\).

## Sum and evaluate

For each fixed \(|z|<2/\pi\) choose \(0<\delta<1/2\) so \(|z|\|k\,e^{\delta|\cdot|}\|_1<1\). Because \(R\le\sum|x_i|\) and \((R-T)_+\le\delta^{-1}e^{\delta(R-T)}\), the \(\mathcal R_n\) series with weights \(z^n/n\) is \(O_z(e^{-\delta T})\), by bounding the weighted \(n\)-fold convolution at zero by its sup–\(L^1\) convolution bound. The same domination allows summing \(B_n\) and exchanging integrations. With \(g\) the inverse Fourier transform of \(\log(1-zm)\), the logarithmic determinant therefore equals
\[
 T g(0)+\int_0^\infty x g(x)^2\,dx+O_z(e^{-\delta T}).
\]
For example, \(-g(x)=\sum_{j\ge1}z^j k_j(x)/j\), and the symmetrized formula for \(B_n/n\) is exactly its square coefficient.

For real \(0\le z<2/\pi\), write the symbol as \(\log[(\cosh\pi y-\cos\theta)/\cosh\pi y]\). Factoring numerator and denominator in \(e^{-\pi|y|}\) gives
\[
 g(x)=-2\sum_{r\ge1}\frac{\cos(r\theta)-\cos(r\pi/2)}{(r\pi)^2+x^2}
     =-\frac{\cosh(ax)-\cosh(x/2)}{x\sinh x}.
\]
The logarithm series can be integrated termwise by summability of the \(L^1\) norms \(O(r^{-2})\). The last equality is the elementary Fourier series of the periodic resolvent of \(-d^2/d\theta^2+(x/\pi)^2\); one may check it by integrating the cosine coefficients of \(\cosh((1-\theta/\pi)x)\) on \([0,\pi]\). Its continuous value at zero is \(-(a^2-1/4)/2\). This proves the asserted formula. As \(z\uparrow2/\pi\) the seam constant is \(\log(1/\theta)+O(1)\): on \(x\ge1\) its only nonuniformly integrable term is \(e^{-2\theta x/\pi}/x\) and the remainder decays uniformly exponentially. The fixed-\(z\) exponentially small error is not uniform at that endpoint.
