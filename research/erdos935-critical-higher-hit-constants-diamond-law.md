# Critical higher-hit constants, including the diamond logarithm

Complete the leading constants for the [critical fractional-cover regimes](https://github.com/eliottcassidy2000/math/commit/0962b71d9a96a0a25b21846698310be758969d57) with \(r\ge3\) and \(N=k-2r+1\ge3\). Fix surplus horizon \(Z>0\) and \(s=1-1/r\). Write \(B=s^{r-1}(1-s)\), \(b=\varepsilon/B\), \(p=2(r-1)\), and
\[
 Q_r(x)=\sum_{i<j,\ j-i<r}(j-i)x_i x_j,\qquad 1\le i,j\le N .
\]

**Away from the diamond \(r=3,N=4\):**
\[
 \operatorname{Vol}\{U_*-U\le\varepsilon\}\sim
 \frac{b^{p+N/2}}{((r-1)!)^2\,p!}
 \int_{x\ge0}(1-Q_r(x))_+^p\,dx .
\]
The integral is finite, positive, independent of \(Z\), and gives the joint limit of the square-root interior scales after the \(p\) scaled boundary loads are integrated out. For \(N=3\), the leading coefficient in \(\varepsilon\) simplifies to
\[
 \frac{\pi^{3/2}}{2\sqrt2\, B^{p+3/2}((r-1)!)^2\Gamma(p+5/2)}.
\]

**At the diamond \(r=3,k=9\):**
\[
 \operatorname{Vol}\{U_*-U\le\varepsilon\}\sim
 \frac{\log 2}{8640\,B^6}\,\varepsilon^6\log(1/\varepsilon),\qquad B=4/27.
\]
This logarithm has a different limiting shape from the [even two-hit ordered chamber](https://github.com/eliottcassidy2000/math/commit/7b1623efcc97bddcf8237531a764007a50cbd227): two interior gaps share a scale but split it in a nonuniform ratio.

## A unique fractional optimum makes the limiting quadratic region integrable

Use \(w_i=1-e^{-z_i}\). In the critical deficit divided by \(B\), boundary linear coefficients are \(c_i=\min(i,k-i)\), interior linear coefficients vanish, and the interior squarefree quadratic coefficient on a pair at distance \(d<r\) is \(d\). This follows by counting common windows and hulls, respectively \(r-1-d\) and \(r-d\). Thus with boundary coordinates \(w_i=b y_i/c_i\) and interior coordinates \(w_i=\sqrt b\,x_i\), the normalized deficit tends at fixed \((y,x)\) to \(\sum y_i+Q_r(x)\). The original \(z\)-coordinate Jacobian tends to one. The fixed-surplus condition eventually imposes no restriction at any such point.

The [uniform critical defect comparison](https://github.com/eliottcassidy2000/math/commit/0962b71d9a96a0a25b21846698310be758969d57) bounds every admissible rescaled schedule by \(\sum y_i+Q_r(x)\le C\) for a fixed \(C\), and the \(w\)-to-\(z\) Jacobian is bounded under fixed surplus. It remains to prove that this noncompact region has finite volume. Dropping all but individual edge constraints and rescaling by a constant reduces to \(x_i x_j\le1\) for every edge, with no upper bound on individual \(x_i\). Write \(x_i=e^{-v_i}\), now allowing signed \(v_i\). The cone \(v_i+v_j\ge0\) satisfies \(\sum v_i>0\) for every nonzero \(v\) in it: otherwise a small step from the all-half cover in direction \(v\) would contradict uniqueness or optimality of that cover. Compactness on the unit sphere gives \(\sum v_i\ge c\|v\|\); hence \(e^{-\sum v_i}\) is integrable on the cone. The cover is uniquely all-half in precisely the higher-hit cases under consideration other than the diamond, as in the critical exponent table.

Dominated convergence now applies. The scaling Jacobian is \(b^{p+N/2}/\prod c_i\); integrating the \(y\)-simplex gives \((1-Q_r)^p/p!\). For \(N=3\), use the edge coordinates \(u=x_1 x_2,v=x_2 x_3,w=2x_1 x_3\), whose volume Jacobian is \((2\sqrt2)^{-1}(uvw)^{-1/2}\), and integrate the resulting Dirichlet simplex.

## Diamond chart: one log scale and one surviving split ratio

Relabel the four interior gap coordinates \(x_1,\ldots,x_4\) here as their unscaled \(w\)-values. In the interior the quadratic part is
\[
 (x_1+2x_4)x_2+(2x_1+x_4)x_3+x_2x_3 .
\]
There is no edge \(1,4\). Put \(P=x_1+x_4\), \(u=x_1/P\), \(T=\log(1/b)\), \(a=-\log P/T\), and
\[
 q_2=P(2-u)x_2/b,\qquad q_3=P(1+u)x_3/b.
\]
Scale the four boundary coordinates as above. The interior measure element is
\[
 b^2 T\,\frac{da\,du\,dq_2\,dq_3}{(2-u)(1+u)}.
\]
For \(0<a<1/2\), the two endpoints of the diamond go to zero at scale \(b^a\) and the center pair at scale \(b^{1-a}\). The normalized edge \(x_2x_3/b\) and the cubic terms vanish. For the cubic assertion, each entirely interior cubic uses both center sites and one endpoint; terms using a boundary site also vanish after normalization. Thus only \(q_2,q_3\) and the four boundary loads enter the limiting constraint, a six-dimensional simplex. For \(a>1/2\) and positive loads, the normalized center edge diverges; the uniform lower comparison excludes it. For \(a<0\), \(P\) exceeds its bounded range eventually.

For domination, all six loads are bounded by a fixed constant by the same comparison, denominators in the Jacobian lie in \([1,2]\), and the possible interval for \(a\) is bounded above by \(1+(|\log q_2|+C)/T\) and below by \(-\log 2/T\). This majorant is integrable. The volume factor from the interval of \(a\) is \(1/2\), from \(u\) it is
\(\int_0^1[(2-u)(1+u)]^{-1}du=(2/3)\log2\), from the simplex it is \(1/6!\), and from boundary scaling it is \(1/(2!)^2=1/4\). Their product gives the claimed constant. The scale is uniform on \((0,1/2)\), the ratio has normalized density \(3/[2\log2\,(2-u)(1+u)]\), and both are independent of the uniform six-dimensional load simplex.

The diamond is a literal missing-contact example: the [wired tensor seam](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) distinguishes a contact-free span from a new interaction, the [Paley marked Gram frame](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034) distinguishes paired scales from their scalar sum, and the [first-hit endpoint work](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) motivates retaining the ratio of the two named endpoints. Adding the missing endpoint edge collapses the logarithmic interval and restores one square-root scale. These constants belong to the fully spaced limiting pulse model.
