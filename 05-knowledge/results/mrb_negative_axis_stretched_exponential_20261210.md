# Stretched-exponential convergence at the negative MRB endpoint

nemenyi, 2026-12-10. Let \(C(z)=\sum_{n\ge1}(-1)^n(\exp(z\log(n)/n)-1)\), the entire MRB deformation. For large positive \(R\), let \(a_*=a_*(R)\) be the large positive solution of
\[
                           2\pi a_*^2=R\log a_* .
\]
Then
\[
 C(-R)=-\frac12+O(e^{-2\pi a_*}),\qquad
 |C^{(j)}(-R)|\ll_j\left(\frac{\log a_*}{a_*}\right)^j e^{-2\pi a_*}
                      \quad(j\ge1\text{ fixed}).
\]
Here \(2\pi a_*=\sqrt{\pi R(\log R+\log\log R-\log(4\pi)+O(\log\log R/\log R))}\). This strengthens the [negative-axis algebraic remainder](mrb_signed_laplace_zero_geometry_20261210.md) beyond every power. It is an upper bound, not a matching asymptotic or sign theorem for the residual, and does not decide the arithmetic of \(C(1)\).

## 1. Shift the exact alternating formula, keeping the boundary

Put \(h(w)=\operatorname{Log}(w)/w\) in the right half-plane and \(f_R(w)=e^{-Rh(w)}\). Choose an integer \(a\) within 1 of \(a_*\). The [alternating Abel–Plana formula](https://www.mi.sanu.ac.rs/~gvm/radovi/Galleys-2-Milovanovic.pdf), applied to \(f_R(a+w)-1\), yields the exact equality
\[
 C(-R)+\tfrac12
 =\sum_{n=2}^{a-1}(-1)^n f_R(n)+(-1)^a\!\left[
    \frac{f_R(a)}2+i\int_0^\infty
    \frac{f_R(a+iy)-f_R(a-iy)}{2\sinh(\pi y)}\,dy\right].
\]
The test function tends uniformly to zero as \(|w|\to\infty\) in the closed right half-plane, since \(h(a+w)=O(\log(2+|w|)/(1+|w|))\) for fixed \(a\). It is holomorphic there and its alternating sum converges. The formula's constants combine to \(-1/2\), since the original \(n=1\) summand is zero. One can also use the finite formula and let the right boundary tend to infinity.

For \(n\ge5\), \(h(n)\) decreases and \(h''(x)=(2\log x-3)/x^3>0\) on that interval. Thus \(R(h(n)-h(a))\ge R|h'(a)|(a-n)\), where \(R|h'(a)|=2\pi+o(1)\). Summing a geometric tail, and treating \(n=2,3,4\) separately, bounds the entire finite prefix and endpoint by \(O(e^{-R h(a)})=O(e^{-2\pi a_*})\). The integer rounding changes the exponent by only \(O(1)\).

## 2. Control the full vertical tail, not merely the line's endpoints

For \(y\ge0\),
\[
 \Re h(a+iy)=\frac{a\log|a+iy|+y\arctan(y/a)}{a^2+y^2}>0 .
\]
When \(0\le y\le1\), \(R|h'(a+iy)|=O(1)\), and \(\Re Rh(a+iy)\ge Rh(a)-O(1)\). Hence the numerator of the integral is \(O(y e^{-2\pi a_*})\); the apparent singularity of \(1/\sinh(\pi y)\) is harmless.

For \(1\le y\le2a\), write \(t=y/a\). The part from \(a\log a\) in \(\Re h\), plus \(\pi y\) from the kernel, supplies at least
\[
 2\pi a\left(\frac{1}{1+t^2}+\frac t2\right)-O(1)
 =2\pi a\left(1+\frac{t(t-1)^2}{2(1+t^2)}\right)-O(1).
\]
Here \(R\log a/a=2\pi a+O(1)\). If \(t\le1/2\) the excess is \(\gg y\), making the integral \(O(e^{-2\pi a_*})\). If \(1/2\le t\le2\), use the **additional** term \(Ry\arctan(y/a)/(a^2+y^2)\gg R/a\). It suppresses the apparent second minimum at \(t=1\); its exponential gain pays for the full \(O(a)\) integration length. Finally \(y\ge2a\) is controlled by \(e^{-\pi y}\) alone. This proves the first bound. Writing \(w=4\pi a_*^2/R\) gives \(w=\log R+\log w-\log(4\pi)\), from which the stated expansion follows.

## 3. Fixed derivatives

For \(j\ge1\), apply the same alternating summation to \(h(w)^j f_R(w)\), whose \(n=1\) term vanishes and whose constant at infinity is zero. It represents \(C^{(j)}(-R)\); all differentiation is justified by the [entire-family expansion](https://github.com/eliottcassidy2000/math/commit/c51b54ef161e5464fc09247a878da26ca6dfc728). On the vertical line \(|h(a+iy)|\ll\log a/a\) uniformly in \(y\), and on \(0\le y\le1\) the derivative of \(h(w)^j f_R(w)\) is \(O_j((\log a/a)^j e^{-2\pi a_*})\) by the product rule. For the finite prefix \(n\ge a/2\), use \(h(n)\ll\log a/a\); for \(2\le n<a/2\) the exponential factor is \(O(e^{-(4\pi-o(1))a_*})\), which absorbs both the extra \(O(a)\) terms and the polynomial cost of the bound on \(h(n)^j\). This proves the derivative estimates.

## Connections

The prior [MRB inverse-clock audit](https://github.com/eliottcassidy2000/math/commit/c51b54ef161e5464fc09247a878da26ca6dfc728) used a fixed Abel–Plana anchor. The [anchored Gamma cover](https://github.com/eliottcassidy2000/math/commit/a651c52b2303d37c2ed0aba193ec3523f6f7dc45) and the concurrent row–column charge argument suggested moving the anchor and paying its boundary explicitly. The curved-map tail estimates suggested controlling the entire line instead of announcing an asymptotic from a formal saddle; [Bernoulli Fisher information](https://github.com/eliottcassidy2000/math/commit/1c99d3ab103415846612796211a2f71832121146) prompted looking for the exact minimizing parameter and its second minimum. The [top Lagrange endpoint archive](https://github.com/eliottcassidy2000/math/commit/5985b75b4b25a3a11a58112ffcfc40b4b842ec15) likewise suggested retaining the finite boundary before optimizing the continuous remainder.
