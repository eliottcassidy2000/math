# Root reflection makes improved GRH spectral profiles algebraic

**Proved.** The [split semicircle](grh_split_semicircle_preserves_zero_detection_20261210.md) beats the PSD constant \(32\), but its weights are not algebraic. There are now fully algebraic differential windows that beat \(32\) as well. More generally any smooth real log profile supported strictly inside a width-one interval and having mass one can be transferred to arbitrarily narrow algebraic windows, preserving its leading absolute zero-budget constant to any prescribed accuracy and **without introducing any Mellin zero in the GRH detection strip**. The method reflects the roots of a finite polynomial; it preserves a Fourier modulus exactly, not the original density. The base log kernel of the output may have either sign.

In the notation of the [differential sign test](grh_fixed_arbitrarily_narrow_differential_window_20261210.md), let \(W\) be the total weight of the chosen fixed finite family. For any smooth compactly supported \(g\) on \((0,1)\) of integral one, and any \(\epsilon>0\), there is a sequence of algebraic log widths \(L\downarrow0\) (where \(e^L\) is rational) such that the normalized absolute critical-line budget has limiting constant at most
\[
 \frac{W}{\pi}\left(\int_0^\infty y|\widehat g(y)|\,dy+\epsilon\right)
\]
in units of \(L^{-2}\log(1/L)\). The same leading bound holds uniformly for the bounded unweighting shifts. This improves the spectral part of the deterministic bias; it does not optimize the finite cutoff or prove any GRH.

## 1. A sampling window with vanishing alias cost

Take a large integer \(M\), let \(h=1/M\), and sample \(g\) with rational weights \(a_j=h g(jh)+O(h^6)\), supported where \(g(jh)\ne0\). Normalize by their sum so that \(P_M(z)=\sum_j a_j z^j\) satisfies \(P_M(1)=1\). Since \(g\) vanishes on neighborhoods of the two endpoints, \(P_M\) has degree at most \(M-4\) for large \(M\). On every fixed frequency interval \(P_M(e^{-iyh})\to\widehat g(y)\) uniformly.

Convolve the discrete grid with four ordinary normalized boxes of width \(h\), so after ignoring translation phases its modulus is
\[
                 |P_M(e^{-iyh})|\,|\operatorname{sinc}(yh/2)|^4 .
\]
Fourth finite differences of the samples have absolute sum \(O(h^4)\), by smoothness and the rational rounding bound. Summation by parts on the principal zone \(|y|\le\pi/h\) therefore gives
\[
                |P_M(e^{-iyh})|\ll_g (1+|y|)^{-4}.
\]
This makes \(y\) times the modulus integrable uniformly on the principal zone. For the alias zones, write \(y=2\pi k/h+u,\ |u|\le\pi/h,\ k\ge1\). The polynomial modulus is periodic in \(y\); the box factor to the fourth power is \(O(k^{-4}\min\{(h|u|)^4,1\})\). Consequently the total contribution of all alias zones is at most a constant times
\[
 h^{-1}\sum_{k\ge1} k^{-3}
     \int_{|u|\le\pi/h}(1+|u|)^{-4}\min\{(h|u|)^4,1\}\,du=O_g(h^2).
\]
The integral is \(O(h^3)\), since on the principal interval the integrand is bounded by \(h^4\). Dominated convergence now gives convergence of the full weighted integrals to the one for \(g\). The four boxes are crucial here: they kill the remote copies of the low-frequency spectrum.

## 2. Keep the modulus, put all multiplier zeros on the safe side

Reflect each root \(\alpha\) of \(P_M\) with \(|\alpha|>1\) to \(1/\bar\alpha\), compensating its linear factor by the positive algebraic constant \(|\alpha|\). Keep roots with modulus at most one unchanged, including zero. Since
\[
                 |e^{i\theta}-\alpha|
                    =|\alpha|\,|e^{i\theta}-1/\bar\alpha|,
\]
the new polynomial \(Q_M\) has precisely the old modulus on the unit circle. The coefficients are real algebraic (reflection respects conjugate pairs); choose its overall sign so \(Q_M(1)=1\). Its degree did not change. In particular \(Q_M(z)>0\) for all real \(z>1\), because it has no root there.

Now fix this finite \(M\) and let \(A\downarrow1\) through positive rationals, \(w=\log A\), \(L=Mw\) and \(\sigma=3/2\). Replace the four scaled ordinary boxes by the four probability densities proportional to \(e^{jt}\mathbf1_{[0,w]}(t)\), \(j=1,2,3,4\). Convolve them and take the finite weighted translates by grid positions \(kw\), with the coefficients of \(Q_M\). Call the resulting mass-one, possibly signed log profile \(G(t)\). Define
\[
 K(e^{-t})=e^{\sigma t}G'(t),\qquad
 B(s)=\int G(t)e^{-(s-\sigma)t}\,dt,\qquad M_K(s)=(s-\sigma)B(s).
\]
Its support is in \(0\le t\le L\) and the kernel is \(C^1\) by convolution of the four boxes. The four transforms have zeros on \(\Re s=\sigma+j\). The grid factor is \(Q_M(A^{\sigma-s})\), with no zeros for \(\Re s<\sigma\), as \(|A^{\sigma-s}|>1\) there. For real \(s<\sigma\) all base box integrals and the grid factor are positive, so \(M_K(s)<0\). This is precisely the condition in the [real-zero converse](grh_fixed_arbitrarily_narrow_differential_window_20261210.md#4-converse-for-this-same-fixed-window). Algebraicity follows by partial fractions of the four distinct exponential box exponents: the translated convolution is a piecewise linear combination of exponentials with integer exponents and algebraic coefficients, the knot dilations are powers of \(A\), and \(e^{\sigma t}=y^{-\sigma}\) at \(y=e^{-t}\). Thus rational arguments give exact algebraic values of \(K\). No algebraicity assumption is needed on the original smooth profile.

## 3. Transfer to the actual Dirichlet ordinates

For this fixed \(M\), scale \(t\) by \(L\) and write \(y=L\gamma\). As \(L\downarrow0\), the normalized exponential boxes converge to ordinary width-\(1/M\) boxes, and the oscillatory grid factor tends to \(Q_M(e^{iy/M})\) (the sign convention does not affect the modulus). The extra tilt from \(s=\sigma+u-i\gamma\), \(0\le u\le1\), is \(e^{-u t}=1+O(L)\) uniformly on support. The scaled differential factor has modulus \(|Lu-iy|\), tending to \(|y|\). For fixed \(M\) the normalized factors have the common large-frequency bound \(O_M((1+|y|)^{-4})\) before differentiation, from the four exact box quotients; the grid sum is bounded at all \(y\). Therefore the [Dirichlet ordinate scaling](grh_narrow_window_semicircle_spectral_budget_20261210.md#1-from-dirichlet-ordinates-to-a-continuum-budget) transfers the limiting integral, uniformly in \(u\). By section 2 its value is unchanged from \(P_M\), and by section 1 choosing \(M\) large makes the value as close to that for \(g\) as desired.

In particular take unequal semicircle radii from the analytic split construction. Shrink their support slightly and translate it inside \((0,1)\); the budget scales by the inverse square of the shrink factor and stays strictly below \(32\) if the shrink is modest. Convolve with a positive smooth bump of sufficiently small support to stay inside that interval. This multiplies the Fourier transform by a factor of modulus at most one, so the smooth target still beats \(32\). The above construction supplies exact algebraic windows with strictly smaller leading absolute budget than the entire PSD class. The deterministic bias and the optional algebraic pole centering from the simultaneous test can then be used unchanged in kind; choose the bias above the certified absolute budget to get the eventual forward sign.

[S174's reciprocal-spectrum lane](../../00-navigation/S174.md) suggested moving zeros without changing boundary modulus. The [four-box differential test](grh_fixed_arbitrarily_narrow_differential_window_20261210.md) supplies the exact algebraic smoothing, and the [split semicircle deficit](grh_split_semicircle_preserves_zero_detection_20261210.md) supplies a concrete analytic profile worth transporting. This does not find the unrestricted optimum or give an optimal finite cutoff.
