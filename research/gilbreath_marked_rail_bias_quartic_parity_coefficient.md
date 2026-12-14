# The first rail-bias correction remembers the parity of the starting width

The [marked-rail recurrence](https://github.com/eliottcassidy2000/math/commit/211cb35f3ee3028a8917833d53dab2deb232de758) gives \(p_1=1\) and
\[
 p_m=\frac{1}{2m-1}\sum_{i=1}^{m-1}p_{\max(i,m-i)}.
\]
Here \(p_m/2\) is the marked first-finish bias at width \(2m\) in the fresh-uniform fold model. The [exact leading constant](https://github.com/eliottcassidy2000/abstract-structures/commit/84e97ef4bdceca3bc848b8a3dbae6bbafeb09766) is \(A=1/(4\log2-2)\), and the [no-cubic-correction theorem](https://github.com/eliottcassidy2000/math/commit/8c30b21ddba967c9519d0ad46a2e04c37675e672) gives \(p_m=A/m^2+O(m^{-4})\). The quartic coefficient is exact:
\[
           p_m=\frac{A}{m^2}
                +\frac{A\big((-1)^m-1/8\big)}{m^4}
                +O(m^{-9/2}).
\]
In particular the correction is \(+7A/8\) for even \(m\) and \(-9A/8\) for odd \(m\). This preserves the entrance parity after the leading normalization has forgotten it.

## Match the two discrete quadratures

Put \(F_m=m^2p_m\) and write its recurrence as \(F_m=\sum_j a_{m,j}F_j\), with \(a_{m,j}=2m^2/((2m-1)j^2)\) for \(m/2<j<m\), half weight at \(m/2\) when even, and zero elsewhere. For the coefficient sum \(W_m\), Euler–Maclaurin at the lower half-bank boundary gives
\[
 W_m=1+\frac{1/6+(-1)^m}{m^2}+O(m^{-3}).
\]
For clarity the unnormalized sum of \(\max(i,m-i)^{-2}\) is \(2/m-1/m^2+(7/3)m^{-3}+O(m^{-4})\) when even. It is twice the trapezoid sum on \([m/2,m]\) with the single omitted \(m^{-2}\) term. When odd it is twice the midpoint sum over bins filling \([m/2,m-1/2]\); the endpoint and derivative terms give \(2/m-1/m^2-(5/3)m^{-3}+O(m^{-4})\). Multiplying by \(m^2/(2m-1)\) gives the displayed coefficient.

Try \(F_m^*=A+B_m/m^2\), with \(B_m=\beta+\gamma(-1)^m\). The smooth weighted sum \(\sum_j a_{m,j}/j^2\) is \(m^{-2}\int_{1/2}^1 u^{-4}\,du+O(m^{-3})=(7/3)m^{-2}+O(m^{-3})\). Its parity-weighted version is \(O(m^{-3})\), by pairing consecutive terms of the monotone summand (the isolated half endpoint has that same order). Matching \(m^{-2}\) in the candidate recurrence therefore requires
\[
       \beta+\gamma(-1)^m=A(1/6+(-1)^m)+(7/3)\beta .
\]
This forces \(\beta=-A/8,\gamma=A\). The residual of the candidate in the discrete recurrence is now \(O(m^{-3})\).

## Pass the new residual through the renewal kernel

Let \(H_m=F_m-F_m^*\), already \(O(m^{-2})\), and \(h(t)=H_{\lfloor e^t\rfloor}\) for \(t\ge0\), zero below. As in the [original logarithmic renewal argument](https://github.com/eliottcassidy2000/math/commit/7a2f75f19ee67c0cfbc8777d98c97d41a00ab2db), comparison with the convolution kernel \(k(y)=e^y\mathbf1_{[0,\log2]}(y)\) has total absolute coefficient error \(O(1/m)\) on the half-bank. Applied to \(H_j=O(m^{-2})\), this is \(O(m^{-3})\). The candidate's discrete residual has the same order, so \(R=h-k*h=O(e^{-3t})\).

The [same contour argument](https://github.com/eliottcassidy2000/math/commit/8c30b21ddba967c9519d0ad46a2e04c37675e672) works through \(\operatorname{Re}s=-5/2\). Here are the stronger strip estimates. For a nonreal root with \(s=-u+iy\), \(0\le u\le5/2, y>0\), and \(a=\log2\),
\[
    2+u=2e^{au}\cos(ay),\qquad y=2e^{au}\sin(ay).
\]
The quantity \(4e^{2au}-(2+u)^2=y^2\) increases on this strip, giving \(ay\le a\sqrt{128-(9/2)^2}<7\pi/3\). If \(0<ay<\pi/2\), then \(\tan(ay)>ay>y/(2+u)\), impossible. If \(ay>2\pi\), then \(y>2\pi/a>9\), so \(y/(2+u)>2>\sqrt3\), forcing \(ay>2\pi+\pi/3\), again impossible. Both sine and cosine are positive, so these two cases exhaust the bound. On the negative real axis \(2e^{au}>2+u\) for \(u>0\), and the right half-plane presents no roots by the probability-kernel modulus bound. The root at 0 is simple.

Thus the renewal density after its first fold is \(1/(2\log2-1)+O(e^{-5t/2})\), by shifting the absolutely integrable transform \(K(s)^2/(1-K(s))\) exactly as in the cited proof. In the convolution for \(h\), the constant limit must be zero since \(H_m\to0\). The remaining exponential convolution of \(O(e^{-3t})\) and \(O(e^{-5t/2})\) is \(O(e^{-5t/2})\). Hence \(H_m=O(m^{-5/2})\), completing the expansion after division by \(m^2\).

The alternating term is a lattice quadrature effect, not a distinction between the two prime residue classes. An actual prime-gap transfer would require a separate argument.
