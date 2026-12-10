# One- and two-big-jump seams for every stable index \(0<\alpha<2\)

Extending Gauss's Cauchy calculation and the seminar's stable critical theory, the fixed-subcritical determinant tails follow from the density tail alone. Let \(p\) be a continuous symmetric positive-definite probability density with
\[
 p(x)\sim c|x|^{-1-\alpha},\qquad \alpha,c>0.
\]
Let \(P_T\) act by convolution with \(p\) compressed to \([0,T]\); \(D_T(w)=\det(I-wP_T)\), and \(D_\pm(w)\) are its symmetric and antisymmetric reflection determinants. Write \(a(w)=(2\pi)^{-1}\int\log(1-w\widehat p(y))\,dy\) and \(B(w)\) for the ordinary constant seam. For fixed \(0<w<1\),
\[
\begin{split}
 \log[D_+(w)/D_-(w)]-\tfrac12\log(1-w)
  &\sim \frac{cw}{\alpha(1-w)}\,T^{-\alpha},\\
 \log D_T(w)-T a(w)-B(w)
  &\sim -\frac{c^2 w^2}{2\alpha(1+2\alpha)(1-w)^2}\,T^{-2\alpha}.
\end{split}
\]
For \(\widehat p(y)=e^{-|y|^\alpha}\), \(0<\alpha<2\), use \(c=\Gamma(1+\alpha)\sin(\pi\alpha/2)/\pi\) ([Janson's density tail, Theorem 4.9, at symmetric parameter](https://www2.math.uu.se/~svantejs/papers/sjN12.pdf#page=19)). In particular \(c=1/\pi\) at \(\alpha=1\), reproducing the two Cauchy constants. At the Gaussian endpoint \(\alpha=2\) this heavy-tail argument does not apply. The result is at fixed \(w\); it is distinct from the critical window \(1-w=O(T^{-\alpha})\).

## Closed walks: the pair witness is exact to leading order

Trace-class positivity follows from the continuous positive-definite kernel on a compact interval, and the norm is at most 1. The bridge trace argument used earlier gives
\[
 \operatorname{Tr}P_T^n=T p^{*n}(0)-B_n+r_n(T),\quad
 r_n(T)=\int_T^\infty \mu_n(R>x)\,dx,\quad
 B_n=\int_0^\infty\mu_n(R>x)\,dx .
\]
Here \(\mu_n(dx)\) is the unnormalized bridge density on \(\sum_i x_i=0\), parametrized by all but one increment, and \(R\) is the range of the partial sums. The \(n=1\) range is zero. The density obeys \(p(x)\le C|x|^{-1-\alpha}\) for \(x\ne0\) by boundedness and the tail.

A path of range \(>x\) has one positive and one negative step of magnitude \(>x/n\): since it returns, both its total positive and total negative variations exceed \(x\). Use a union bound over ordered pairs. For each pair solve for the negative step in the bridge equation, bound its density by \(C(x/n)^{-1-\alpha}\), integrate the positive step over \((x/n,\infty)\), and integrate the others freely. This bounds \(\mu_n(R>x)\) by \(C' n^{3+2\alpha}x^{-1-2\alpha}\). With the trivial density bound for \(0<x<1\) this also controls \(B_n\) polynomially in \(n\).

For each fixed \(n\ge2\) and fixed \(0<\epsilon<1/n\), configurations with at least three steps of magnitude \(>\epsilon x\) have bridge mass \(O_{n,\epsilon}(x^{-1-3\alpha})\), using the same elimination of one large density and integration of two large tails. Outside these, the unique unordered large pair must have both magnitudes \(>x/n\). Fix a pair and solve for one member in terms of the other \(xv\) and all other steps. For fixed other steps, the solved step divided by \(x\) tends to \(-v\), and the scaled range tends to \(|v|\), irrespective of the number of small steps between the pair. After scaling by \(x^{1+2\alpha}\), the pair densities with their \(x\,dv\) Jacobian tend to \(c^2|v|^{-2-2\alpha}dv\). The bounds on both large magnitudes give a dominator \(C_n |v|^{-1-\alpha}1_{|v|>1/n}\) times the product of the other step densities. Dominated convergence and symmetry of the bridge measure under increments' relabeling therefore give
\[
 \mu_n(R>x)\sim \binom n2 \frac{2c^2}{1+2\alpha}\,x^{-1-2\alpha}.
\]
Integrating in \(x\) gives the coefficient \(\binom n2 c^2/[\alpha(1+2\alpha)]\) for \(T^{2\alpha}r_n(T)\). The uniform polynomial bound and fixed \(w<1\) justify summing \(-\sum_{n\ge1}w^n r_n(T)/n\). The bulk coefficient is the log-symbol integral by the Fourier trace convolution identity, and \(B(w)=\sum_{n\ge2}w^n B_n/n\). The latter converges by the polynomial bound just proved.

## Reflected walks: one witness suffices

For independent increments let \(S_j=x_1+\cdots+x_j\), \(S_0=0\). The reflected trace pins the start to \((T-S_n)/2\); the resulting Jacobian is \(1/2\). Thus
\[
 \tfrac12-\operatorname{Tr}(JP_T^n)
  =\tfrac12\Pr\big(\max_{0\le j\le n}|2S_j-S_n|>T\big).
\]
If there is only one increment of magnitude \(>\epsilon T\), each absolute reading differs from that magnitude by at most \((n-1)\epsilon T\). Two or more large increments have probability \(O_{n,\epsilon}(T^{-2\alpha})\). No increment larger than \(\epsilon T\) cannot cause escape when \(n\epsilon<1\). Squeezing at thresholds \((1\pm(n-1)\epsilon)T\), then sending \(\epsilon\downarrow0\), gives deficit \(\sim nc T^{-\alpha}/\alpha\). For summation, each signed reading has the same law as \(S_n\); the triangle inequality and the tail bound give a uniform \(O(n^{2+\alpha}T^{-\alpha})\) bound after union over readings. Summing the reflection trace with weights \(w^n/n\) produces the claimed coefficient. Reflection loses its closing constraint and can therefore pay the seam with one large jump instead of two.
