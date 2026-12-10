# Before the first prime delay, parity enters the Artin window at rank one

For the [remote Pick time-window form](artin_remote_pick_budget_weil_time_window_limit_20261210.md), a short window has an explicit archimedean scale. There are no prime shifts at all for \(0<T<\log 2\). Rescale every unit vector \(h\) supported on \([0,T]\) to a unit vector \(f\) on \([0,1]\), \(h(x)=T^{-1/2}f(x/T)\), and use the Fourier convention \(\widehat f(\xi)=\int f(x)e^{-i\xi x}dx\).

Let \(q\) be the conductor, \(D\) the degree, and \(m_0,m_1\) the multiplicities of \(+1,-1\) for complex conjugation. Uniformly over such \(f\) in the natural logarithmic form domain,
\[
\begin{split}
\mathcal W(h)={}&D\log(1/T)+\log q-D\log(2\pi)
 +\frac D{2\pi}\int_{\mathbb R}\log|\xi|\,|\widehat f(\xi)|^2\,d\xi\\
&+\frac{T(m_1-m_0)}4\left|\int_0^1 f(x)\,dx\right|^2
+O_\rho(T^2).
\end{split}
\]
Thus the leading shape is a universal logarithmic Fourier energy; the **first parity-dependent correction is exactly rank one** and reads only the mean of the time window. This is unconditional, and makes no claim about the critical window once prime delays enter.

## The explicit calculation

For the completion with factors \(\Gamma_\mathbb R(s)\) and \(\Gamma_\mathbb R(s+1)\), the archimedean Fourier symbol is
\[
A(y)=\log q-D\log\pi
 +m_0\Re\psi(1/4+iy/2)+m_1\Re\psi(3/4+iy/2),
\]
where \(\psi=\Gamma'/\Gamma\). For \(a>0\), the function
\[
g_a(y)=\Re\psi(a+iy/2)-\log(|y|/2)
\]
is even, locally integrable at zero and \(O_a(y^{-2})\) at infinity by Stirling. Its exact total mass is
\[
\int_{\mathbb R}g_a(y)\,dy=2\pi(a-1/2).
\]
Indeed \(\int_{-R}^R\Re\psi(a+iy/2)dy=4\Im\log\Gamma(a+iR/2)\), using the log branch real at \(a\). The Stirling imaginary part is
\((R/2)\log(R/2)-R/2+(a-1/2)\pi/2+O_a(R^{-1})\). Subtracting the integral of the logarithm proves the mass formula.

After rescaling, the error from the leading logarithm is therefore
\[
\frac{T}{2\pi}\int_{\mathbb R}
 [m_0 g_{1/4}(y)+m_1 g_{3/4}(y)]|\widehat f(Ty)|^2\,dy.
\]
Replace the final term by \(|\widehat f(0)|^2\) to get the rank-one contribution. For the remainder first average \(|\widehat f(Ty)|^2\) and \(|\widehat f(-Ty)|^2\), since the kernel is even. Because the support has length one and the norm is one, the second derivatives of these squared transforms are uniformly bounded. The symmetric difference from the value at zero is \(O(\min(T^2y^2,1))\). Integrating against the \(O(y^{-2})\) tail and the locally integrable part, with the outside factor \(T\), gives \(O(T^2)\) uniformly.

In particular the bottom energy obeys
\[
\lambda(T)=D\log(1/T)+\log q-D\log(2\pi)+D\lambda_{\log}+O_\rho(T),
\]
with one universal constant \(\lambda_{\log}\), the bottom of the unit-interval log-Fourier form. For scale, it lies between \(-1/\pi\) (use \(|\widehat f|\le1\) in the negative region \(|\xi|<1\)) and \(1-\gamma\) (test the unit constant function, using the log moment of its squared sinc transform). The coefficient \(D\) of \(\log(1/T)\) is thus exact and independent of parity; the sign-sensitive piece sits in the order-\(T\) mean direction.
