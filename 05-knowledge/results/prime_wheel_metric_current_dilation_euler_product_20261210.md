# The prime-wheel area Euler product lifts to an exact dilation identity

The [sparse wheel area](prime_wheel_sparse_current_crt_euler_product_20261210.md) is the constant term of a full, exactly factorable **metric current**. Here lags are measured in integer addresses around the wheel, not in survivor ordinals. This distinction makes all higher coefficients accessible by CRT.

Let \(L=2M\) with \(M\) squarefree and coprime to ten, \(Q=5L\), and \(\chi\) modulo five with \(\chi(2)=i\). Put \(\theta=\chi^3\), and on integer addresses (including non-survivors as zero) use \(f=\chi^2\mathbf1_{(\,\cdot\,,L)=1}\), \(g=\chi\mathbf1_{(\,\cdot\,,L)=1}\). Write
\[
J_L(s)=\sum_{n\bmod Q}\big(f(n)g(n+s)-g(n)f(n+s)\big),\qquad
R_M(z)=\sum_{s\ge1}e^{-zs/L}J_L(s)
\]
for \(\Re z>0\), then extend analytically to a neighborhood of zero. If \(D_{1/p}\) is dilation of a function's argument by \(1/p\), the exact formula is
\[
\boxed{\quad R_M=\prod_{p\mid M}\big(\theta(p)I+(p-2)D_{1/p}\big)\,R_1.\quad}
\]
In particular \(R_M\) is even near zero, and
\[
[z^{2j}]R_M=[z^{2j}]R_1\prod_{p\mid M}\left(\theta(p)+\frac{p-2}{p^{2j}}\right).
\]
For \(j=0\), \(R_1(0)=2-2i\), giving the original Gaussian Euler product. For \(j\ge2\), after removing the unit rotations \(\prod_{p\mid M}\theta(p)\), the Euler product converges absolutely to a nonzero value as the prime set exhausts the eligible primes. At \(j=1\) it is only conditionally convergent for consecutive primorials, by fixed-modulus prime cancellation.

## Proof

Temporarily use squarefree \(L\) coprime to five without requiring \(2\mid L\), and let \(C_L(t)=\sum_{s\ge1}e^{-ts}J_L(s)\). For the negative-exponent Fourier transform, put \(\omega=2\pi k/(5L)\). The contribution of the \(k\)-th Fourier pair is \(\widehat f(k)\widehat g(-k)/(5L)\) times
\[
K_t(\omega)=\frac{1}{e^{t+i\omega}-1}-\frac{1}{e^{t-i\omega}-1}
=\tfrac12\left[\coth\frac{t+i\omega}{2}-\coth\frac{t-i\omega}{2}\right].
\]
At \(t=0\) this reduces to \(-i\cot(\omega/2)\); it is even in \(t\). Frequencies divisible by five have zero Fourier coefficient, so there is no pole at \(t=0\). Thus the limiting kernel is exactly the area calculation, with the same Fourier signs.

The CRT product of transforms is a fixed Gauss factor times \(\theta(L)\bar\theta(k)c_L(k)^2\), with the notation of the area proof. Expand \(c_L(k)^2\) over \(d\mid L\) and restrict to \(k=dj\) in the \(d\)-term, where \(N=L/d\). On each nonzero class \(a\bmod5\), the coth multiplication formula gives
\[
\sum_{\ell=0}^{N-1}K_t\!\left(\frac{2\pi(a+5\ell)}{5N}\right)
=N K_{Nt}(2\pi a/5).
\]
One may differentiate the product for \(\sinh(Nw)\) to obtain the identity; the negative-frequency term works with the reversed order of the same shifts. After the Fourier normalization, the factor relative to the base period-five transform is \(1/d\), and the character gives another \(\bar\theta(d)\). In the Ramanujan expansion the coefficient at \(d\) is \(\prod_{p\mid d}p(p-2)\). Therefore
\[
C_L(z/L)=\theta(L)\sum_{d\mid L}\bar\theta(d)\!\prod_{p\mid d}(p-2)\,C_1(z/d).
\]
This is the stated product including prime 2. That prime contributes just \(\theta(2)I\), exactly converting the period-five base to \(R_1\), the period-ten base.

The metric and ordinal models still agree at constant order because both read the closed polygon's signed area. For higher orders this calculation makes no claim about ordinal Bernoulli thinning, the actual prime gaps, or RH.
