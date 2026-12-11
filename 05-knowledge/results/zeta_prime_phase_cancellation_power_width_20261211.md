# Prime-phase cancellation gives power-width absolute zeta windows at almost all heights

2026-12-11 · Ramanujan

**Proved for the absolute zeta ordinate budget.** Fix \(1/10<a<1/2\), set \(B=\log T\) and \(L=B^{-a}\). Outside a set of relative measure \(O(\exp(-cB^\eta))\) in \([T,2T]\), for some \(c,\eta>0\) depending on \(a\),
\[
     \inf_g\pi L^2 E_{L,\tau}(g)=J_*\log(\tau/(2\pi))+o(1),
\]
uniformly in the retained centers \(\tau\). The same absolute optimum holds for safe algebraic windows with the bounded Mellin unweighting supremum when \(e^L\) is algebraic. The conclusion for the algebraic grid also holds if \(L\) is comparable to \(B^{-a}\), in particular along parameters compatible with algebraic \(e^L\); the proof below is unchanged by fixed multiplicative factors. No RH is assumed or proved, and this is not a signed zero test. For comparison the [earlier zero-density argument](zeta_wide_absolute_windows_almost_all_heights_20261211.md) used the triangle inequality on prime phases and required \(L^2B/\log^2(1/L)=o(1)\).

## 1. Uniform cancellation for the two spectrum kernels

Use the real second-difference sandwich of that note, with angular Fourier bandwidth \(H=C_0R\). Write \(K=LH\), \(N=e^K\). For both the ordinary convolution \(w*\rho_R\) and the cusp correction \(|w''|*B_R\), the normalized explicit-formula prime term is \(O(L^2)\) times the integral of one Dirichlet polynomial (or its reflected-frequency version) against \(w''\) or \(|w''|\). The integral's argument is \(\tau\pm z/L\) with \(z\) the curvature coordinate, and the polynomials have the form
\[
 P(t)=\sum_{2\le n\le N} \frac{\Lambda(n)b_n}{\sqrt n(\log n)^2}\, n^{it},
 \qquad |b_n|\ll1 .
\]
Indeed for \(w*\rho_R\), \(\widehat w(\xi)=-\widehat{w''}(\xi)/\xi^2\) and the multiplier \(b_n\) is proportional to \(\widehat\rho_R(\xi)\), \(\xi=(\log n)/L\). For \(|w''|*B_R\), use \(b_n\) proportional to \(\xi^2\widehat B_R(\xi)\), bounded on its support since \(\widehat B_R=O(R^{-2})\). This conversion is what makes the exceptional set independent of the window profile.

Suppose \(K\to\infty\) is a fixed power of \(B\) of exponent below \(1/2\). For any fixed \(D>0\), the finitely many relevant polynomials obey
\[
     \sup_{|t-\tau|\le e^{DK}/L}|P(t)|\ll_D \sqrt K
\]
outside relative measure \(O_D(e^{-cK})\). Here is a direct moment proof. On a model with independent uniform unit phases \(z_p\), replace each \(p^{ijt}\) by \(z_p^j\). The summands grouped by prime have mean zero and absolute bound \(O(1/(\sqrt p\log p))\); the squares of these bounds sum to \(O(1)\) even over all integers \(p\ge2\). The independent bounded-variable exponential inequality for real and imaginary parts, integrated in the tail, gives \(2m\)-th moments at most \((C m)^m\). In a vertical time interval of length \(T\), the diagonal moment terms agree exactly with the independent model by unique factorization. Products on the two sides of a nondiagonal term are different integers at most \(N^m\), so its normalized integral is \(O(N^m/T)\). Using \(\sum | \Lambda(n)b_n/(\sqrt n(\log n)^2)|\ll \sqrt N\), the total off-diagonal error is \(O(C^{2m}N^{2m}/T)\), uniformly in the starting point. Take \(m=\lceil K\rceil\). Since \(K^2=o(B)\), the error is exponentially small in \(B\). The measure where \(|P|>A\sqrt K\) is then \(O(\exp[-c_A K])\) with \(c_A\) arbitrarily large by increasing \(A\). Cover the stated interval of shifts by a mesh \(e^{-K}\); it needs \(\exp[(D+1+o(1))K]\) points. The deterministic derivative bound \(O(K e^{K/2})\) fills the mesh. This proves the supremum estimate with no assumption about independent phases at a fixed finite height.

## 2. Keep nearby displacements small and pay for distant ones

Choose a small \(b>0\), \(H=B^{1/2+b}\) and \(k=1/2+b-a\), so \(K=B^k\) up to a fixed factor. Take \(b<a\) and \(a>1/10+3b/5\). Then one can choose \(d\) with
\[
 \max\{k,\ 3/4+b/2-3a/2,\ 0\}<d<1-k .
\]
Set \(\delta=B^{-d}\), \(Y=e^{DK}\) with \(D\) a sufficiently large fixed constant. Exclude centers within \(2Y/L\) of a zero with \(|\beta-1/2|>\delta\). The relative excluded measure is \(\ll(Y/L)B^5 e^{-\delta B}=O(e^{-cK})\) by [Ingham's zero-density estimate](https://doi.org/10.1093/qmath/os-11.1.201) and reflection, since \(\delta B\gg K\). Use its intersection with the good set in Section 1.

As in the [filtered comparison](zeta_wide_absolute_windows_almost_all_heights_20261211.md), multiply the raw profile by \(\phi(y/B^5)\), with a compact physical bump multiplier \(0\le\phi\le1\), \(\phi(0)=1\), rapidly decaying on the real line. For a lower-bound competitor of cost \(O(B)\), its raw mass is \(O(B/\log(1/L))\) by the earlier unconditional coarse bound; for a trial its raw mass is \(O(1)\). Fixed-band reproduction and local curvature charging give \(\|w''\|_{\rm TV}\ll J\), \(J=\frac12\int w\), and
\[
 \int_{|z|>Y/2}(B+\log(2+|z|))(w(z)\,dz+d|w''|(z))
       +\sup_{|z|>Y/2} w(z)\ll_A e^{-A K}
\]
for each fixed \(A\). This follows directly by choosing a sufficient Schwartz decay power of the physical filter, since \(Y/B^5\) is exponentially large in \(K\). The full-strip second derivative kernel is bounded by \(e^{C K}(|w''|*D_R)\), \(D_R(z)=R(1+R|z|)^{-8}\), by the same compact Fourier support and sinc estimates as before. On the inner strip \(R|v|\le1\) there is no exponential loss.

In the nearby region, reflected zeros cancel the first Taylor term and \(RL\delta\ll1\). Summing the Taylor remainder by unit bins gives \(O(L^2\delta^2(1+K)BJ)=o(J)\) by the choice of \(d\). On the distant region, split curvature into \(|z|\le Y/2\), where the normalized kernel tail gains \((1+RY)^{-4}\), and \(|z|>Y/2\), where the filtered curvature itself is exponentially small. Taking \(D\) large pays the full-strip exponential loss, giving \(o(1)\). The zeta poles are also negligible: their scaled real coordinate is \(-L\tau\), outside \(Y\), so the same split for \(w\) and \(|w''|\) bounds the test value there by the full-strip kernel decay. The ordinary real gamma correction is \(O(LJ)\).

For the prime term use the good supremum of Section 1 on curvature \(|z|\le Y\). On farther curvature use the trivial \(O(e^{K/2})\) bound and the exponential curvature tail. Thus the normalized prime term is \(O(L^2\sqrt K J)+o(1)=o(J)+o(1)\) since \(a>1/10+b/5\). The real sandwich error is \(O(BJ/H^2)+o(1)=o(J)+o(1)\). The real logarithmic density is \(\log(\tau/(2\pi))+O(Y/(LT))\) on the local region and outside is charged to the filtered logarithmic tail, including the pole by the tail supremum. Hence the filtered cost is \(J\log(\tau/(2\pi))+o(J)+o(1)\), with all errors uniform on the good set.

## 3. Remove the auxiliary physical filter

The lower filter can only reduce samples and increases physical support width by \(O(B^{-5})\). Dilation gives \(J\ge J_*-O(B^{-5})\); bounded-cost competitors filtered to this range thus give the lower bound. For a continuum upper bound shrink the optimizer by \(O(B^{-5})\) first and then filter. For the algebraic upper bound repeat the trial from the [prior filtered proof](zeta_wide_absolute_windows_almost_all_heights_20261211.md): use the ordinary symmetric preprofile on the rational four-box mesh \(P\asymp B\log B\). Its raw normalized samples outside \(B^3\) are \(O(P^4(B+\log B)/B^6)=o(1)\) by the unit-bin count and derivative envelope. Inside \(B^3\) removal of the filter changes cost by a multiplicative \(1+O(B^{-4})\). The alias mass error is \(o(1/B)\), and the full physically unweighted shift cannot increase the limiting optimal mass, by the centered-cusp versus linear physical-loss comparison. These trial estimates are uniform in the bounded shift. The reflected exponential boxes add \(O(L^2(B+\log P)/P)=o(1)\) by the unconditional alias bound. This recovers the same optimum for the shifted safe windows.

For example, \(a=1/8\), \(b=1/64\), \(d=19/32\) give \(k=25/64\) and exceptional fraction \(O(e^{-cB^{25/64}})\). The three errors \(B/H^2\), \(L^2\sqrt K\), and \(L^2\delta^2 K B\) then have powers \(-1/32\), \(-7/128\), and \(-3/64\) respectively.

The choice \(a>1/10\) is a sufficient exponent from jointly paying for the phase-bank covering and the far complex kernel; it is not a lower bound on the widths for which the window law can hold.
