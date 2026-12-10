# Critical Fredholm determinant and the Dirichlet crossover for the parity window

Normalize the archimedean parity operator by \(P_T=(2/\pi)K_T\) and put \(D_T(w)=\det(I-wP_T)\). For fixed complex \(s\), locally uniformly,
\[
 \boxed{\displaystyle
 \lim_{T\to\infty}\frac{e^{3T/8}}{T}\,D_T(1-s/T^2)
 = C\,\frac{\sinh(\sqrt{2s}/\pi)}{\sqrt{2s}/\pi}.}
\]
The factor is interpreted as an entire power series. The constant is
\[
 C=\exp\!\int_0^\infty\frac{1}{x}
 \left[\frac{(\cosh x-\cosh(x/2))^2}{\sinh^2 x}-1+e^{-x}\right]\,dx .
\]
The scaling is from the full continuum operator, not just a formal matching of pointwise edge and subcritical asymptotics. At \(s=0\), it gives \(D_T(1)\sim C T e^{-3T/8}\).

## Control of all spectral factors

Use [Gauss's fixed-index edge theorem](artin_parity_kernel_carleman_sturm_liouville_both_edges_20261210.md): for decreasing eigenvalues \(\ell_j(T)\) of \(P_T\), indexed from \(j=1\), \(T^2(1-\ell_j)\to\pi^4 j^2/2\). To upgrade to a determinant, compare Fourier symbols on the zero extension:
\[
 \operatorname{sech}(\pi y)\le (1+\pi^2y^2/2)^{-1}.
\]
Writing \(\alpha=\sqrt2/\pi\), the right-hand side, compressed to \([0,T]\), is \(\alpha^2(\alpha^2+L_R)^{-1}\); its kernel is \((\alpha/2)e^{-\alpha|t-u|}\). Differentiating its Green kernel gives the Robin conditions \(f'(0)=\alpha f(0)\), \(f'(T)=-\alpha f(T)\). The \(j\)-th Robin eigenvalue is at least \((\pi j/(T+2/\alpha))^2\): extend each test linearly from its endpoint values to zero over intervals of length \(1/\alpha\). The Dirichlet energy of the extension is exactly the Robin energy, and its norm cannot decrease. Min–max on that extended interval gives the inequality.

Thus for \(T\ge1\),
\[
 0\le \frac{\ell_j}{T^2(1-\ell_j)}
 \le \frac{\alpha^2 (T+2/\alpha)^2}{\pi^2j^2 T^2}.
\]
The relative determinants are products of \(1+s\ell_j/[T^2(1-\ell_j)]\). The uniform summable majorant and each fixed-index limit give
\[
 \frac{D_T(1-s/T^2)}{D_T(1)}\ \longrightarrow\
 \prod_{j\ge1}\left(1+\frac{2s}{\pi^4j^2}\right)
 =\frac{\sinh(\sqrt{2s}/\pi)}{\sqrt{2s}/\pi},
\]
locally uniformly in complex \(s\). The right side is the relative Dirichlet determinant on the unit interval.

## Uniform matching to the subcritical determinant

Here the kernel \(p=(2/\pi)k\) is a symmetric probability density with exponential moments. The [subcritical bridge formula](artin_parity_long_window_bridge_boundary_determinant_20261210.md) gives for \(0<w<1\)
\[
 \log D_T(w)=-\frac T2[(1-\theta/\pi)^2-\tfrac14]+J(\theta)
             -\sum_{n\ge2}\frac{w^n}{n}r_n(T),
\quad \theta=\arccos w,
\]
where \(J(\theta)=\int_0^\infty [\cosh((1-\theta/\pi)x)-\cosh(x/2)]^2/(x\sinh^2x)\,dx\) and \(r_n(T)\) is the integral of \((R-T)_+\) against the unnormalized length-\(n\) bridge measure with step density \(p\).

**Uniform bridge estimate.** For \(n\ge2\) and \(u>0\) the bridge mass of \(R>u\) is at most
\[
 \frac{C_1}{\sqrt n}\exp[-c_1\min(u^2/n,u)].
\]
Indeed some absolute partial sum exceeds \(u/2\), either in the first half or in the reversed first half of the bridge (using the endpoint zero). Integrating out the remaining steps costs at most \(O(n^{-1/2})\), the sup norm of a convolution of at least \(\lfloor n/2\rfloor\) steps. This follows by integrating \(\operatorname{sech}(\pi y)^{\lfloor n/2\rfloor}\), using its Gaussian bound near zero and exponential decay away from zero. For the unrestricted first half use the exponential maximal bound: with step log moment generating function \(\le C_2 v^2\) for small \(|v|\), a nonnegative exponential submartingale bounds the walk maximum by \(e^{-v u/2+C_2 n v^2}\); choose \(v\) proportional to \(\min(u/n,1)\) and sum over the two signs. Integrating the displayed bridge-tail estimate over \(u>T\) gives
\[
 0\le r_n(T)\le C_3\exp[-c_3\min(T^2/n,T)].
\]
To see the bound after integration, pull out half the exponent at \(T\); the remaining integrable bound is majorized by the sum of a Gaussian on scale \(\sqrt n\) and an exponential on scale one.

For \(w=1-s/T^2\), \(s>0\) fixed, the contribution \(n<T\) tends to zero as \(O(e^{-c_3T}\log(2T))\); the remaining sum is bounded by
\[
 C_3\sum_{n\ge T}\frac1n e^{-s n/T^2-c_3T^2/n}.
\]
Its \(T\to\infty\) limit is the convergent Riemann integral \(C_3\int_0^\infty e^{-s v-c_3/v}\,dv/v\), which tends to zero as \(s\to+\infty\). This is the required uniform matching, stronger near the edge than a fixed-\(w\) exponential bound.

For \(\theta\downarrow0\), write
\[
 J(\theta)=\log(\pi/(2\theta))+\log C+o(1).
\]
Indeed subtract \(e^{-2\theta x/\pi}-e^{-x}\) inside the \(dx/x\) integral and integrate the subtraction exactly. The remainder has uniform integrable domination: on \(x\ge1\) the sole slow term is \(e^{-2\theta x/\pi}\), and near zero the subtracted numerator is \(O(x)\). At \(w=1-s/T^2\), write \(h=\sqrt{2s}/\pi\). The bulk term plus \(3T/8\) tends to \(h\), and \(J(\theta)-\log T\) tends to \(\log C-\log(2h)\). Subtracting the relative determinant, the limsup and liminf of \(\log D_T(1)+3T/8-\log T\) lie within the above bridge error of
\[
 \log C+h-\log(2\sinh h).
\]
Send \(s\to+\infty\). The bridge error and \(h-\log(2\sinh h)\) both tend to zero. This proves the critical constant and, by the relative determinant limit, the full crossover.
