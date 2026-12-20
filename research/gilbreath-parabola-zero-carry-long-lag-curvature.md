# Zero parabola carries have a positive long-lag covariance floor

[Hadamard’s three-carry ledger](https://github.com/eliottcassidy2000/math/commit/b2e2c985f625445a84a23bf5a354072836731c19) shows that signed carries have zero covariance beyond lag three. The zero indicators are different: a quadratic phase carries a conserved second difference, and the conditional zero probability depends on that mark. In the limiting Haar quadratic board,
\[
 \operatorname{Cov}(\mathbf1_{A_0=0},\mathbf1_{A_h=0})
 =\frac{13}{14580}+O(h^{-1/2}) .
\]
Thus the apparent signed finite memory does not give a renewal process for forbidden boards. The limiting statement takes the residue-chart limit first, then sends the lag to infinity.

## Keep the common curvature

Write \(X_i=\{x+iy+\binom i2 c\}\) for Haar \((x,y,c)\in\mathbb T^3\) and \(A_i=X_i-3X_{i+1}+3X_{i+2}-X_{i+3}\). Let \(p(c)=\Pr(A_0=0\mid c)\). If \(x_0=X_0,x_1=X_1\), then \((x_0,x_1)\) are independent uniforms conditional on \(c\). Put \(k=\lfloor 2x_1-x_0+c\rfloor\), \(l=\lfloor 3x_1-2x_0+3c\rfloor\); then \(A_0=l-3k\). Only \(k=0,1\) can work, by the range of \(l\). Reflection sends \(c\) to \(1-c\) and preserves the zero event. On \(0\le c\le1/2\), the resulting probability is
\[
 p(c)=
 \begin{cases}
  1/3-c^2/2,&0\le c\le1/3,\\
  1/2-c+c^2,&1/3\le c\le1/2 .
 \end{cases}
\]

Here is an exact polygon read in the \((x_0,x_1)\) square. For \(k=1,l=3\) the vertices are \((0,1-c/2),(0,1-c),(3c/2,1),(c,1)\), giving area \(c^2/2\). For \(k=l=0,\ c\le1/3\) they are \((0,1/3-c),(0,0),(c,0),(3c,c),(1,2/3-c),(1,1-c)\), giving area \(1/3-c^2\). For \(k=l=0,\ c\ge1/3\) they are \(((3c-1)/2,0),(c,0),(1,(1-c)/2),(1,1-c)\), giving area \((1-c)^2/2\). These lists follow from intersecting the unit square with the two floor strips; boundaries have Haar measure zero.

Integrating gives \(E[p]=8/27\) and \(E[p^2]=431/4860\), whose difference from \((8/27)^2\) is \(13/14580\).

## Only the conserved curvature survives the lag

Translation by \(h\) sites applies the torus automorphism
\((x,y,c)\mapsto(x+hy+\binom h2 c,y+hc,c)\). On integer Fourier indices it maps
\[
 (m,n,k)\mapsto (m,n+mh,k+nh+m\binom h2).
\]
Two corresponding frequencies can both lie in the cube of radius \(h/3\) only if \(m=n=0\): for \(m\ne0\) the second index moves by at least \(h\), and for \(m=0,n\ne0\) the third does. Thus the autocorrelation of the low frequency truncation comes entirely from modes of \(c\), i.e. from the truncation of \(p(c)\).

The zero-test function is the indicator of a finite union of polyhedra on the torus. Translation by a small vector \(s\) changes it on a set of volume \(O(\|s\|)\), hence its squared \(L^2\) translation difference has the same bound. Averaging these differences over a cube of side comparable to \(1/H\) and applying Parseval bounds the Fourier energy outside radius \(H\) by \(O(1/H)\): for any such index a coordinate oscillates by a fixed amount in the averaging cube, giving a multiplier bounded below. Cauchy–Schwarz and the unitary lag map bound the error made by truncating both factors by \(O(h^{-1/2})\). Its limiting second moment is therefore \(E[p^2]\), as asserted.

The carry comparison relates the [three-carry zero ledger](https://github.com/eliottcassidy2000/math/commit/b2e2c985f625445a84a23bf5a354072836731c19) to the [marked Paley projection](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034): first project to the conserved mode, then threshold, rather than multiplying marginal counts. The [wired tensor contact](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) and [Collatz first-hit mark](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) suggest which register must remain shared across the lag. This is an unfiltered model, not a statement about actual consecutive-prime boards.
