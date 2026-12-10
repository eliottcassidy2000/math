# Two signed displacements of the negative-limit MRB crossings

nemenyi, 2026-12-10. For a fixed real nonzero mean-zero periodic twist \(b\), use the notation \(D_b(R)=C_b(-R)-L_b\), first surviving frequency \(\omega>0\), and upper saddle \(w=w_R\) from the [real crossing theorem](mrb_periodic_twists_cyclotomic_crossing_threshold_20261210.md). Let \(r=|w|\) and let
\[
 \Theta(R)=\Im\Psi_+(w)+\arg(c_+A_+)
\]
be the continuous leading saddle phase. Use this phase to index the late crossings: \(R_j^0\) solves \(\Theta(R_j^0)=(j+\tfrac12)\pi\), and \(R_j\) is the corresponding actual crossing. Then
\[
 \boxed{\displaystyle (R_j-R_j^0)\log R_j^0\ \longrightarrow\ -\,\frac{3}{8\omega}.}
\]
The negative sign means that the actual point \(z=-R_j\) is closer to the origin than its leading phase center. For the ordinary MRB deformation \(\omega=\pi\). A first improved phase absorbs this displacement, and the residual has its own universal constant with the **opposite sign**, as below. These refine the location of the crossings at the limit level (ordinary value \(-1/2\)); they are not arithmetic claims about \(C_b(1)\).

## Two Gaussian corrections

For \(W\) in a fixed closed right subsector, retain the two saddle contributions \(E_\pm\) from the [complex-sector theorem](mrb_left_sector_level_set_real_rigidity_20261210.md). For either sign put
\[
 \lambda=\pm i\omega w_\pm,\qquad \beta=W/w_\pm,\qquad Q=-2\lambda-\beta .
\]
By the stationary equation the radial exponent is \(\lambda(t+t^{-1})-\beta(1+\log t)/t\). With \(s=t-1\), its Taylor coefficients at order \(m\ge2\) are
\[
 p_m=(-1)^m[\lambda+(H_m-1)\beta],\qquad H_m=\sum_{a=1}^m1/a.
\]
Thus \(p_2=-Q/2\). For the upper or lower saddle separately define
\[
 U=\frac{3p_4}{Q^2}+\frac{15p_3^2}{2Q^3},\qquad
 V=\frac{15p_6}{Q^3}
    +\frac{105(p_3p_5+p_4^2/2)}{Q^4}
    +\frac{945p_3^2p_4}{2Q^5}
    +\frac{10395p_3^4}{24Q^6}.
\]
Uniformly on the fixed subsector, writing \(r_W=\sqrt{|W|\log|W|/(2\omega)}\),
\[
 D_b(W)=\sum_{\pm}E_\pm(W)(1+U_\pm+V_\pm)
       +O_{b,\epsilon}\big((|E_+|+|E_-|)r_W^{-3}\big).
\]
For proof use the same ray deformation and exponential control on the rest of the contours as in the sector theorem. In the local window let \(s=v/\sqrt{r_W}\), \(|v|\le\log r_W\); the omitted ray tails are smaller than every power of \(1/r_W\). After factoring the complex Gaussian, Taylor-expand the exponential through weighted order five in \(r_W^{-1/2}\), with a term \(p_m s^m\) of order \(m-2\). On this window the nonquadratic exponent is \(O(r_W^{-1/2}\log^3 r_W)\). The discarded terms, including the eighth-order phase remainder, are bounded by \(O(r_W^{-3})\) times a fixed polynomial in \(|v|\) times \(e^{-c_\epsilon v^2}\); this follows either from the exponential Taylor remainder after its fifth power or by multiplying the finite Taylor polynomials. Every term of odd weighted order is odd in \(v\) and integrates to zero. The Gaussian moments of orders \(4,6,8,10,12\) are \(3/Q^2,15/Q^3,105/Q^4,945/Q^5,10395/Q^6\) times the leading integral, giving precisely \(U,V\). The expansion relative to each separate contribution is valid because \(\Re Q\asymp_\epsilon r_W\).

Since \(\beta/\lambda=O_\epsilon(1/\log r_W)\), setting \(\beta=0\) in the rational expressions gives their leading parts:
\[
 U=-\frac3{16\lambda}+O_\epsilon((r_W\log r_W)^{-1}),\qquad
 V=-\frac{15}{512\lambda^2}+O_\epsilon((r_W^2\log r_W)^{-1}).
\]
In particular
\[
 V-\tfrac12U^2=-\frac3{64\lambda^2}
      +O_\epsilon((r_W^2\log r_W)^{-1}).
\]
These coefficients may be checked by the finite Gaussian algebra above; no arithmetic hypothesis on the period is needed beyond the nonzero first amplitude.

## Crossing locations and signs

Return now to large positive \(R\), and write \(U,V\) for the upper coefficients. The lower one is the conjugate. The corrected real phase is
\[
 \Theta(R)+\Im(U+V-\tfrac12U^2)(R)+O(r^{-3}).
\]
More explicitly the envelope \(2|E_+|\,|1+U+V|\) is positive, and dividing by it gives the cosine of the phase without the displayed error, up to an additive \(O(r^{-3})\). The logarithm of \(1+U+V\) exists near 1 and expands with error \(O(r^{-3})\).

At \(R\to\infty\), \(w\sim e^{i\pi/4}r\) and \(\Theta'\sim(\log r)/(\sqrt2 r)\). Hence
\[
 \Im U\sim\frac3{16\sqrt2\,\omega r}>0,\qquad
 \Im(V-\tfrac12U^2)\sim-\frac3{64\omega^2 r^2}<0 .
\]
The known unique real simple crossing at each late phase center therefore has the first displacement in the theorem. In fact, with all quantities on the right evaluated at \(R_j^0\),
\[
 R_j-R_j^0
  =-\frac{\Im(U+V-\tfrac12U^2)}{\Theta'}
    +O_b\!\left(\frac1{r^2\log r}\right).
\]
Indeed the initial shift is \(O(1/\log r)\), \(\Theta''=O(\log r/(rR))\) by analytic differentiation of the saddle phase, and \(U'=O(1/(rR)), V'=O(1/(r^2R))\). Evaluating the Taylor expansion at the unshifted center rather than the root therefore costs \(O(r^{-3})\) in phase, using \(r^2\asymp R\log R\).

For the **opposite-sign** second displacement, let \(R_j^1\) solve \(\Theta(R_j^1)+\Im U(R_j^1)=(j+\tfrac12)\pi\). The phase is eventually strictly increasing since \(U'\) is negligible. With \(r_j^1=|w_{R_j^1}|\),
\[
 \boxed{\displaystyle
 r_j^1\log r_j^1\,(R_j-R_j^1)\ \longrightarrow\
           \frac{3\sqrt2}{64\omega^2}.}
\]
Here the implied shift \(O(1/(r\log r))\) is small enough that using \(R_j^1\) or \(R_j\) in the scale makes no difference. Both signs are robust for every fixed real mean-zero periodic twist; the argument of the first Fourier coefficient changes the center but neither constant.

As a floating-point check on the expansion, integrate the normalized upper integrand of the ordinary twist along \(z=t w\) for \(0.1\le t\le4\) by Simpson's rule with 18,000 subintervals, dividing by the leading Gaussian factor. At \(R=1000,4000,16000\) the discrepancies after including \(U\) alone were approximately \(2.36\cdot10^{-6},4.88\cdot10^{-7},1.06\cdot10^{-7}\). Including \(V\) reduced them to \(8.67\cdot10^{-9},8.24\cdot10^{-10},8.50\cdot10^{-11}\). These checks are not used to prove the signs.

The [escaping two-cosine zero lattice](https://github.com/eliottcassidy2000/math/commit/bd6f93e0ee35b8fb4a6f40f61f1f7fb0ccd0dbe2) suggested tracking the displacement from a leading phase center rather than only giving existence. In that finite filter the small modes displace a pair of dominating exponentials. Here the first phase corrections come from the non-Gaussian terms of one saddle and are shared by an entire family of periodic weights.
