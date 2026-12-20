# A sixth-power supercritical mixture in the nine-probe diamond

The [five-probe supercritical law](https://github.com/eliottcassidy2000/math/commit/ff52a820a440d8cfb313c552caeda5f8040e1a12) and [joint mixture](https://github.com/eliottcassidy2000/math/commit/5d43f35ee2a92bbb4349a014bf5be270129784f4) involve one macroscopic gap. The [critical diamond](https://github.com/eliottcassidy2000/math/commit/f919abb29a0cde0c6a17594286acaa254548bd47) can instead keep **both** unjoined endpoints macroscopic. At its supercritical activation the transition width is \((\log(1/b))^{-1/6}\), not the five-probe cube-root width.

Use \(k=9,r=3\) fully spaced probes, fixed surplus \(Z>0\), and approach \(s=2/3\) from above. Put \(B=s^2(1-s),\ b=\varepsilon/B,\ \alpha=(3s-2)/(1-s)\), \(R=2(1-e^{-Z/2})\), \(a=\alpha/b\), and \(c=1-aR\). Let \(V\) be the Lebesgue volume of \(\varepsilon\)-optimal placements in the surplus-gap simplex. Uniformly as \(b\downarrow0,\ a\to a_*=1/R\),
\[
 \frac{V}{b^6}=C_Z+\frac{\log 2}{8640}(c_+)^6\log(1/b)
       +o\!\left(1+(c_+)^6\log(1/b)\right).
\]
Let \(\Omega_Z=\{x,y\ge0:-\log(1-x)-\log(1-y)\le Z\}\). The exact positive finite macroscopic constant is
\[
 C_Z=\frac{a_*^6}{6!}
  \int_{\Omega_Z}
 \frac{(x+y)^6\,dx\,dy}
 {(1-x)(1-y)(1+2x)(2+x)(1+2y)(2+y)(x+2y)(2x+y)} .
\]
In particular \(c(\log(1/b))^{1/6}\to\xi\) gives limiting normalized volume \(C_Z+\log(2)(\xi_+)^6/8640\).

## Exact normalization and the two charts

Write \(w_i=1-e^{-z_i}\) for surplus gaps. Among the eight gap coordinates, four are boundary gaps. The four interior vertices form the diamond; call its unjoined endpoint coordinates \(x,y\), with \(P=x+y\), and call its joined center coordinates \(v,w\), with \(Q=v+w\). The strict split optimum stretches the two unjoined endpoints equally, so its extra score over the tight grid, divided by \(B\), is \(\alpha R\). The normalized interior linear deficit from the tight grid is \(-\alpha(P+Q)\). The critical normalized interior quadratic is
\[
 (x+2y)v+(2x+y)w+vw.
\]
At the threshold the coefficients of boundary loads immediately to the left of \(x\) are \(1+2x,2+x\), with \(y\) giving the reflected two coefficients. Indeed the coefficients of pair terms at distance 1 and 2 are exactly their distances after division by \(B\); no cubic can see both unjoined endpoints, and any cubic that sees one endpoint contains two small coordinates. The polynomial coefficients vary smoothly with \(s\), and all remaining nonlinear monomials contain either a boundary index or an interior edge. Thus the critical global comparison gives, throughout the admissible region and for \(a\) bounded,
\[
 \sum_{\mathrm{boundary}}w_i+P Q+vw
 \ \ll\ b(c_++P+Q).
\]
To obtain this bound, compare the critical normalized polynomial to the perturbed one after separating the exact linear penalty and the constant optimum shift; the coefficient errors are \(O(b)\) times the boundary-plus-edge polynomial and can be absorbed.

## The macroscopic region

On \(P\ge\kappa>0\), the comparison forces centers and boundaries to be \(O(b)\). Scale all six by \(b\). For fixed endpoints the limiting constraints are a simplex with linear coefficients
\[
 (1+2x,\,2+x,\,2+y,\,1+2y,\,x+2y,\,2x+y)
\]
and total load at most \(a_*P\). The original Jacobian tends to \(1/[(1-x)(1-y)]\). The fixed surplus condition converges to \(\Omega_Z\) away from its null boundary. Dominated convergence on \(P\ge\kappa\) gives the stated integral truncated there. The omitted part of this limiting integral vanishes as \(\kappa\downarrow0\), since its numerator is \(P^6\), its center denominator is of order \(P^2\), and the other factors are bounded on \(\Omega_Z\).

## The logarithmic region and no third contribution

For \(\sqrt b\le P\le\kappa\), the comparison gives \(Q\ll b(c_++P)/P\), so \(Q/P\ll c_++\kappa\). All six linear load coefficients in the macro chart remain valid up to a uniform relative \(O(\kappa+c_++\sqrt b)\) error in their weighted sum: the center pair contributes a factor \(O(Q/P)\) relative to the linear center loads, the negative \(-aQ\) contribution after normalizing by \(b\) is \(O(b/P)\) relative to them, and all other corrections involve small coordinates or \(O(b)\) coefficient changes. The available right side is exactly \(c+aP\). If it is negative the section is empty; otherwise its six-dimensional simplex volume is given by the same product of coefficients up to the indicated relative error. For sufficiently small \(\kappa\), the surplus bound is inactive on these sections, by the bounds on \(Q\) and on the boundary coordinates.

Use \(u=x/P\), so \(dx\,dy=P\,dP\,du\). The center factor is \(P^2(2-u)(1+u)\), and the original and boundary factors approach 1 and 4 respectively after multiplication. After normalizing by \(b^6\), the region contributes
\[
 (1+O(\kappa+c_+)+o(1))\frac{\log2}{4320}
 \int_{\sqrt b}^{\kappa}\frac{(c+aP)_+^6}{P}\,dP .
\]
Here the ratio integral is \(2\log2/3\). Subtracting \(c_+^6\) from the numerator changes the integral by at most \(O(|c|^5\kappa+\kappa^6)\), by the mean value bound for \(x_+^6\). This yields precisely the claimed logarithmic term up to the stated error after letting \(\kappa\downarrow0\).

Finally \(P<\sqrt b\) contributes \(o(b^6)\). If \(Q\le2\sqrt b\), the interior coordinates occupy \(O(b^2)\) volume and the four boundary coordinates contribute \(O(b^4(c_++\sqrt b)^4)\). Otherwise one center has value \(u\ge\sqrt b\); each of the other center and two endpoint coordinates is \(O(b(c_++u)/u)\) by adjacency to that site, and each boundary coordinate is \(O(b(c_++u))\). Integration in \(u\) bounds the normalized volume by \(O(b\int_{\sqrt b}^1(c_++u)^7/u^3\,du)=o(1)\). All Jacobians are bounded under the fixed surplus.

The same charts identify the joint analog of the five-probe mixture if \(c(\log(1/b))^{1/6}\to\xi\): the two components have weights proportional to \(C_Z\) and \(\log(2)(\xi_+)^6/8640\). The macros follow the displayed integrand; in the log component the scale is uniform on \((0,1/2)\) and the endpoint ratio has density proportional to \(1/[(2-u)(1+u)]\). In either chart the scaled six simplex loads are independently uniform after dividing them by their available total. This follows by applying the same dominated convergence to bounded tests on each chart.

The free endpoint pair is a [wired missing contact](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73); the [Collatz first-hit record](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) suggests using two named scales even if the endpoint sum is fixed; the [Paley Gram carry law](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034) supplies the contrasting case where a shared charge forces two factors to move together. This is the fully spaced limiting pulse model, not a pointwise estimate for Erdős #935.
