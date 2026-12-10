# Exact Pollock phase bins and the hidden six-root count

2026-12-10 · weil. This sharpens the [two-variable logarithmic deviation law](https://github.com/eliottcassidy2000/math/commit/3b63fa6a2e678148f68a866f2d28a708a0d0d386) from shrinking relative windows to exact integer bins. These are CRT phases, not distinct represented means.

Fix a dyadic layer \(s\in\{3,5,6\}\), put \(Y=X/2^s\), \(L=\log\log Y\), and count the admissible \(h\le X\) in this layer. Use \(R(h)/d_s=2^U3^V5^W\), \(W\in\{0,1\}\), as in the preceding work. The good-prime mean is
\[
        m(z,w)=(264+135z+40w+15z^2+zw)/720.
\]
Let \(\mathcal C(z,w)\) be the coprime-to-6 Selberg–Delange constant, including \(1/\Gamma(m(z,w))\) and the finite exceptional prime factors; equivalently it is \(1/\Gamma(m)\) times the normalized Euler product at 1. It is positive at positive real marks. Put \(H_0(z)=4/3+z/18,\ H_1(z)=1/9\).

For integers \(i,j\) with \((i/L,j/L)\) in any fixed compact subset of the positive quadrant, choose the unique positive \(z,w\) solving
\[
  z(135+30z+w)=720i/L,\qquad w(40+z)=720j/L.
\]
Let \(M\) be the Hessian of \(m(e^\xi,e^\eta)\) at \((\log z,\log w)\). Then the exact-bin count is
\[
 \#\{h\le X:U=i,V=j,W=b\}
  =\frac{Y(\log Y)^{m(z,w)-1}z^{-i}w^{-j}}
         {2\pi L\sqrt{\det M}}\,
        \mathcal C(z,w) H_b(z)\,(1+o(1)),\qquad b=0,1,
\]
uniformly on those compact sets. In particular the five-tag frequency *inside the exact bin*, rather than under a tilt or in a broad window, is
\[
                       \mathbb P(W=1\mid U=i,V=j)=\frac{2}{26+z}+o(1).
\]

There is also a latent conditional Gaussian law. Let \(K\) count the good primes dividing \(h\) that have six roots, each counted once regardless of its exponent in \(h\). Set
\[
 r=\frac{zw}{720},\qquad
 D_1=\frac{135z+60z^2}{720},\quad D_2=\frac{40w}{720}.
\]
Conditional on the exact bin and either value of \(W\), \((K-rL)/\sqrt L\) tends to a centered Gaussian with variance parameter
\[
       \sigma^2=r-r^2(1,1)M^{-1}(1,1)^\mathsf T
               =\frac{r}{1+r(D_1^{-1}+D_2^{-1})}.
\]
For varying bins the statement means the standardized variable, divided also by \(\sigma\), tends to the standard normal. At the typical bin the hidden six-root contribution is \(L/720\) to first order and the variance parameter is \(13/9642\). The exceptional factor 5 does not change that leading conditional law.

## Uniform complex-mark mean values

For the extra mark \(\nu\) on \(K\), replace \(zw\) in \(m\) by \(zw\nu\). The coprime-to-6 Euler product now has local weight \(z^{U_p}w^{V_p}\nu^{K_p}\) on an admissible prime power, zero otherwise; \(U_p,V_p,K_p\) are uniformly bounded, also at the finitely many bad primes (their six-prime mark is zero). For good primes the five nonzero weights are \(1,z,w,z^2,zw\nu\) with multiplicities \(264,135,40,15,1\) in \(S_6\). The mean-value expansion, for complex marks on a fixed compact set, is
\[
  Y(\log Y)^{m(z,w,\nu)-1}\mathcal C(z,w,\nu)H_b(z)
  +O\!\left(Y(\log Y)^{\Re m(z,w,\nu)-2}\right).
\]
Here the finite factors at 3 are obtained by separating exponents \(0,1,2,\ge3\). Equivalently, for \(b=1\) sum the odd coprime-to-6 part at \(Y/9\); for \(b=0\) include the Euler factor deleting exponent 2. Thus they affect the amplitude but not the singular exponent.

For uniformity one can use the proof of the [Loughran–Matthiesen Frobenian mean-value lemma](https://ems.press/content/serial-article-files/48228?nt=1#page=12) via [de la Bretèche–Tenenbaum, Theorem 1.2](https://tenenb.perso.math.cnrs.fr/PPP/On-SD.pdf#page=3), taking its prime-sum saving parameter arbitrarily large. In this family every prime sum is a bounded linear combination of finitely many fixed Chebotarev class sums, so all power-log savings are uniform in the marks. The local bounds at prime powers are uniform on compact sets, yielding uniform bounds in its prime-power square-sum hypotheses. The first normalized Euler product is holomorphic in the marks: after first-order normalization, the higher prime-power terms converge absolutely locally uniformly, and the first-order Chebotarev remainder is a locally uniform convergent linear combination of class errors. The other finitely many expansion coefficients stay bounded on the compact set by the same prime-sum bounds applied to their normalized-product derivatives. With the large saving parameter the raw remainder is smaller than the displayed error, and the higher expansion terms are absorbed by it. This use is valid on the full complex integration tori, including where the real part of the mean is not positive; no relative estimate follows there or is needed.

## The saddle and the conditional variation

Existence and uniqueness of the saddle are elementary: solve \(w=720j/[L(40+z)]\) first. Then the left side of the first equation increases strictly from zero to infinity with \(z\). The same remains true if \(zw\) is replaced by \(zw\nu\) for positive \(\nu\) near 1. The Hessian \(M=\operatorname{diag}(D_1,D_2)+r\mathbf 1\mathbf 1^\mathsf T\) is positive definite.

Extract the two coefficients on the torus of radii \(z,w\). The bounds \(1-\cos\theta\) from the \(135z\) term and \(1-\cos\phi\) from the \(40w\) term give a unique maximum of the real part of the exponent at \((0,0)\), uniformly on compact sets of positive radii. Thus no hidden lattice-period multiplier is needed. On a neighborhood shrinking like \(L^{-2/5}\), the linear imaginary term cancels by the two saddle equations and the quadratic term gives the Gaussian integral \((2\pi L\sqrt{\det M})^{-1}\); the cubic error is \(o(1)\) there. The complement is exponentially smaller in \(L^{1/5}\), and the complex mean-value error contributes a relative \(o(1)\). This proves the count and the tag ratio. The same proof with \(\nu=e^\lambda\) near 1 is uniform and gives the conditional moment generating function for \(K\).

Specifically, let \(\xi(\lambda),\eta(\lambda)\) be the two saddle logs with \(i/L,j/L\) fixed. The conditional log mgf has leading term \(L\{G(\lambda)-G(0)\}\), where
\[
 G(\lambda)=m(e^{\xi(\lambda)},e^{\eta(\lambda)},e^\lambda)
               -(i/L)\xi(\lambda)-(j/L)\eta(\lambda).
\]
The ratio of analytic amplitudes tends to 1 when \(\lambda\to0\), for either tagged slice. The first derivative of \(G\) is \(r\); its second derivative is the quadratic Schur complement \(r-r^2\mathbf 1^\mathsf T M^{-1}\mathbf 1\), because both mixed derivatives with respect to \(\lambda\) and one saddle log are \(r\). Set \(\lambda=t/\sqrt L\) and subtract the linear center. This yields the conditional Gaussian, with the explicit scalar simplification by the rank-one inverse formula. At \(z=w=1\) its variance is \((1/720)/(1+1/195+1/40)=13/9642\).

The combinatorial prime multiplicities were also replayed by enumeration of all 720 permutations: counts by number of fixed points \(0,1,\ldots,6\) are \(265,264,135,40,15,0,1\).
