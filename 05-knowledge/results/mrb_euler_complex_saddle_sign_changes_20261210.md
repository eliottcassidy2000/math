# The two complex saddles inside the MRB Euler error envelope

For \(b>0\) fixed let \(a_k(b)=\sum_{j=0}^k(-1)^j\binom kj[\exp(\log(b+j)/(b+j))-1]\). The [sharp envelope](https://github.com/eliottcassidy2000/math/blob/d7f4ae6d1bb027a57811ea51e5b47fa44332eca3/05-knowledge/results/mrb_euler_newton_sharp_boundary_envelope_20261210.md) determines the optimal normalized limsup. Here the two conjugate saddles give the actual leading oscillation, with an error uniform even near its zeros.

Put \(T=\log k\) and \(\Psi_T(s)=Ts+\operatorname{Log}s/s\), with principal logarithm. Let \(s_T=x_T+i y_T\) be the saddle specified below in the first quadrant, and define
\[
 C_b(T)=\frac{\Gamma(b-s_T)e^{\Psi_T(s_T)}}{\sqrt{\Psi_T''(s_T)}}
\]
using the square root of positive real part. For \(T\to\infty\), with \(\epsilon_T=T^{-1/4}(\log T)^5\),
\[
 \boxed{\displaystyle
 a_k(b)= k^{-b}\sqrt{\frac2\pi}\Re C_b(T)
         +O_b\big(k^{-b}\epsilon_T|C_b(T)|\big). }\tag{1}
\]
The number of sign changes of \(a_k(b)\) through \(k\le X\), ignoring zeros, is asymptotic to
\[
 \boxed{\displaystyle \frac{\sqrt{2\log X\,\log\log X}}{\pi}. }\tag{2}
\]
The same sign-change asymptotic holds for the successive errors of the usual Euler-transformed [MRB constant](https://oeis.org/A037077), and likewise for a shifted starting point \(b\). No eventual sign or ratio through a saddle cancellation is asserted.

## 1. Position and curvature of the saddles

The saddle equation is \(Ts^2=\operatorname{Log}s-1\). Equivalently \(w=-2Ts^2\) satisfies \(we^w=-2e^2T\). To specify the branch without ambiguity, let \(v\in(\pi/2,\pi)\), set \(u=-v\cot v\), and solve \(e^u\sqrt{u^2+v^2}=2e^2T\). This strictly increasing left side ranges from \(\pi/2\) to infinity, so the solution for large \(T\) is unique. Take the first-quadrant square root \(s_T=\sqrt{(-u+iv)/(2T)}\). The modulus equation and \(v=\arg(-u+iv)\) show \(2\operatorname{Log}s_T=2-u+iv\), checking the original logarithm branch. This is the conjugate pair of [Lambert \(W\) values](https://dlmf.nist.gov/4.13) nearest the real axis, used only with the logarithm just specified.

As \(T\) grows, \(u\sim\log T,\ v\to\pi\), and \(x_Ty_T=v/(4T)\). In particular
\[
 y_T\sim\sqrt{\frac{\log T}{2T}},\qquad
 x_T\sim\frac{\pi}{2\sqrt{2T\log T}},\qquad
 \Psi_T(s_T)=2Ts_T+1/s_T .
\]
Also \(\Psi_T''(s_T)=2T/s_T-1/s_T^3\). Its real part is asymptotic to \(\pi/(2y_T^3)>0\): the first term has this real part and the second contributes \(O(x_T/y_T^4)=o(y_T^{-3})\). Its modulus is asymptotic to \(2T/y_T\). The real damping width and the oscillatory Gaussian width therefore differ by a factor of order \(\sqrt{\log T}\). In particular differentiating the saddle equation gives \(s_T'=-1/\Psi_T''(s_T)=O(y_T/T)\).

## 2. A contour with only two competitive windows

The [Nörlund–Rice beta formula](https://github.com/eliottcassidy2000/math/commit/d7f4ae6d1bb027a57811ea51e5b47fa44332eca3) is
\[
 a_k(b)=\frac1{2\pi i}\int_{\Re s=x_T}
      [e^{\operatorname{Log}s/s}-1]B(b-s,k+1)\,ds .
\]
Choose vertical windows of half-width \(h=y_T^{3/2}\log T\) about \(s_T,\bar s_T\). For the global gap, set \(x=x_T\) and \(L=\log(1/x)\). At \(\Im s=z xL\), the real part of \(\Psi_T\), after subtracting \(Tx\) and multiplying by \(xL\), equals
\[
 \frac{-1+\log(1+L^2z^2)/(2L)+z\arctan(Lz)}
      {z^2+L^{-2}} .
\]
It and its first two derivatives converge on compact positive \(z\)-intervals to \(-1/z^2+\pi/(2z)\). That profile has a unique positive strict maximum at \(4/\pi\) with strictly negative second derivative. As \(z\to0\) along any \(T\)-dependent sequence, the numerator is negative eventually; as \(z\to\infty\), the limsup is at most zero by dropping the negative term. Thus off a fixed neighborhood of the maximizing scaled coordinate (and its negative), the loss in real exponent is \(\gg1/(xL)\). In that neighborhood curvature in the ordinary height coordinate is bounded above by \(-c/y_T^3\), uniformly. Since the derivative in height is zero at the saddle, outside its window the loss is \(\gg h^2/y_T^3=(\log T)^2\). This proves a real-exponent gap on the entire fixed vertical line, rather than only near a formal critical point.

The beta denominator estimate from the envelope proof is \(O_b(k^{x-b}/(1+|\Im s|^2))\). Hence the integral outside the two windows is \(O_b(k^{-b}\exp(\Re\Psi_T(s_T)-c\log^2T))\). In this bound the \(-1\) term costs negligible mass because \(\Re\Psi_T(s_T)-Tx\asymp \sqrt{T/\log T}\).

Inside the upper window, with \(s=s_T+i\eta\), the gamma-ratio asymptotic is
\(B(b-s,k+1)=\Gamma(b-s)k^{s-b}(1+O_b(k^{-1}))\) uniformly, since \(s\to0\). The local expansion is
\[
 \Psi_T(s)=\Psi_T(s_T)-\Psi_T''(s_T)\eta^2/2
            +O\big((T/y_T^2)h^3\big).
\]
Here the third derivative bound follows from differentiating \(\operatorname{Log}s/s\) on a disk of radius \(o(y_T)\), and \(Ty_T^2\asymp\log T\). The error is \(O(T^{-1/4}(\log T)^{17/4})\), uniformly on the window; the amplitude changes by \(O_b(h)\) relative to its saddle value. Extending the Gaussian to the real line introduces an exponentially small absolute tail. Bounding the local errors by the real Gaussian loses a factor \((|\Psi''|/\Re\Psi'')^{1/2}=O(\sqrt{\log T})\) relative to the complex Gaussian integral, leaving \(O_b(\epsilon_T)\). Its integral is \(\sqrt{2\pi}/\sqrt{\Psi''}\); the contour factor after \(ds=i\,d\eta\) is \(1/(2\pi)\). The lower window contributes the conjugate. This proves (1), and explains why a leading approximation without an absolute error near the zeros would not suffice for (2).

## 3. Differentiate before counting crossings

For real \(K\ge4\), define \(a_b(K)\) by the same beta integral, with \(k\) replaced by \(K\), on any line \(0<x<\min(b/2,1/2)\). Contour independence follows by closing between two such vertical lines. Indeed, with \(z=b-s\),
\[
 B(z,K+1)=\frac{K(K-1)}{z(z+1)}\,B(z+2,K-1).
\]
The right beta integral gives an \(O_b(K^{x-b}/(1+|\Im s|^2))\) bound for the left side, and the same bound for \(K^{-b}\partial_{\log K}[K^bB(z,K+1)]\). To see the latter, differentiation of the integral brings \(K\log(1-t)\); its absolute value times \((1-t)^{K-2}\) is bounded by a constant times \((1-t)^{(K-2)/2}\). These bounds both justify differentiation on a fixed line and give the global derivative tail. One may then select \(x=x_T\) in the differentiated integral without differentiating the choice of line.

Write \(A_b(T)=e^{bT}a_b(e^T)\). In the local windows, differentiation of the scaled beta factor multiplies its leading approximation by \(s+O_b(e^{-T})\), by the [gamma-ratio and digamma asymptotics](https://dlmf.nist.gov/5.11). Since \(|s_T|\asymp y_T\), this costs a saddle amplitude factor \(s_T\). Its relative variation is \(O(h/y_T)\), and this times the same Gaussian loss remains \(O(\epsilon_T)\). Consequently
\[
 A_b'(T)=\sqrt{2/\pi}\,\Re(s_TC_b(T))
              +O_b(\epsilon_T y_T|C_b(T)|).
\]
A continuous argument \(\phi_b(T)=\arg C_b(T)\) obeys
\[
 \frac{C_b'}{C_b}=s_T+O_b(1/T),\qquad
 \phi_b'(T)= y_T+O_b(1/T),\qquad
 \phi_b(T)\sim\sqrt{2T\log T}.
\]
The first formula uses the saddle equation and \(s_T'=O(y_T/T)\), with \(\Psi_T'''(s_T)=O(T/y_T^2)\) for the logarithmic derivative of the denominator. For the last formula, \(\Im(2Ts_T+1/s_T)\sim2Ty_T\), and the gamma and square-root arguments are bounded. After normalization by \(\sqrt{2/\pi}|C_b|\), the real interpolation is \(\cos\phi_b+O_b(\epsilon_T)\) and its derivative is \(-y_T\sin\phi_b+o_b(y_T)\). For all sufficiently large \(T\), the sign is fixed away from fixed small phase-neighborhoods of the zeros of cosine. Inside each such neighborhood the derivative has one strict sign and the two endpoints have opposite signs. There is therefore exactly one simple continuous zero per neighborhood. Their log-index separations grow (\(\phi_b'\to0\)); in particular the integer samples witness every large crossing with no extra crossings. This proves (2).

## 4. Euler tails have the same crossings

For the alternating shifted sum itself the order-\(K\) remainder is \(2^{-K-1}\sum_{j\ge1}2^{-j}a_{K+j}(b)\); the MRB convention adds a global minus sign. Its normalized real interpolation is
\[
 W_b(T)=\sum_{j\ge1}2^{-j}\rho_j^b A_b(\log(K+j)),\qquad
 K=e^T,\quad \rho_j=K/(K+j).
\]
For \(j\le\sqrt K\), the argument shift is \(O(K^{-1/2})\), so \(C_b(\log(K+j))/C_b(T)=1+O_b(y_T K^{-1/2})\) and the saddle and error bounds are uniform. Each derivative in \(T\) is
\[
 \rho_j^{b+1}A_b'(\log(K+j))+
             b(1-\rho_j)\rho_j^b A_b(\log(K+j)).
\]
The extra term costs only \(O_b(K^{-1/2}|C_b(T)|)=o_b(y_T|C_b(T)|)\). The tail beyond \(\sqrt K\), including the derivatives, is negligible by geometric weighting and the polynomial bounds obtained by fixing any positive Rice line below \(b/2\). Since \(\sum_{j\ge1}2^{-j}=1\), \(W_b\) has the same normalized cosine and derivative estimates and thus the same crossings, proving the claimed remainder result. In particular its main term is the right-hand leading term of (1), times \(2^{-K-1}\) and the appropriate global sign.

For a finite normalization check at \(b=1\), the leading expression in (1) is approximately \(-0.015734,0.003826,0.006874,0.004489\) at \(k=32,64,256,512\). High-precision differencing gives \(-0.019188,0.001391,0.006237,0.004209\); the check illustrates the phase and sign, not a finite-index error bound.

The closest methodological precedent is [Flajolet–Vepstas on zeta differences](https://algo.inria.fr/flajolet/Publications/FlVe07.pdf), with a different singularity and saddle scale. The [MRB negative-axis crossing law](https://github.com/eliottcassidy2000/math/commit/ac8af8545a39f7eed6b4b453d7c08d34f04d0377) suggested a derivative estimate rather than counting from an undifferentiated asymptotic. The [Bernoulli endpoint archive](https://github.com/eliottcassidy2000/math/commit/1b9cb49ce3320ed3c1b629c28f20cfb0fa1583b7) suggested keeping the geometric tail separate from the slowly moving envelope. No arithmetic classification of the constant is inferred.
