# The exact one-mode relaxation of ellipse polygon rigidity

December 10, 2026. The [ellipse moment theorem](conic_moment_banks_exact_polygon_rigidity_20261210.md) shows that matching through degree \(n-1\) forces two regular \(n\)-gons. Its general coefficient form already describes the all-Blaschke sufficient range one degree below. Here we determine the **entire** \(n-2\) range, including non-Blaschke examples, multiplicities, and circular ordering. This is real ellipse geometry, not a rational size classification or Pollock coverage.

Normalize the ellipse to a circle and assume \(n\ge3\). Two different \(n\)-point banks match all moments through degree \(n-2\) precisely when their root polynomials are two different circle-rooted members of
\[
 P_\alpha(z)=z^{n-1}(z+b)+\alpha(1+\bar b z),\qquad |\alpha|=1,
\]
for a common \(b\) (the negative first power sum). The coefficient assertion is the \(k=2\) case of the parent's Newton/reversal argument. Put \(r=|b|\) and rotate coordinates to make \(b=r\) when testing admissible values of \(\alpha\).

* If \(0\le r<1\), all parameters work, all roots are simple, and distinct banks strictly interlace around the circle.
* If \(r=1\), there is one common point \(-b\), and after deleting it the banks are rotated regular \((n-1)\)-gons. A parameter can place another point at the common point, making that root double.
* If \(1<r<n/(n-2)\), an explicit open arc of parameters gives \(n\) distinct circle roots. Its endpoints give \(n\) circle roots counted with multiplicity, with one double. Outside the closed arc there are only \(n-2\) circle roots. Two interior parameters give disjoint banks which do **not** strictly interlace: in cyclic order there is one adjacent pair of points of each bank's own type.
* If \(r=n/(n-2)\), exactly one parameter has all roots on the circle counted with multiplicity, with one triple root. If \(r>n/(n-2)\), none does. Thus two distinct matched banks require \(r<n/(n-2)\), even with repeated points allowed.

## Phase test and ordering

For \(r\ne1\), test \(-\alpha\) as a value of
\[
 B_r(z)=z^{n-1}\frac{z+r}{1+rz}.
\]
For \(r<1\) it is the standard degree-\(n\) finite Blaschke product (compare [Simon on paraorthogonal zeros](https://arxiv.org/abs/math/0606037)). In either range the derivative of a lift of its argument is
\[
 \Phi'(\theta)=n-1+\frac{1-r^2}{1+r^2+2r\cos\theta},
 \qquad z=e^{i\theta}.
\]
The formula follows by logarithmic differentiation. For \(r<1\) it is strictly positive, so each full turn of the value crosses the two levels in the same order, proving interlacing. At \(r=1\) use the direct factorization \((z+b)(z^{n-1}+\alpha\bar b)\).

For \(r>1\) the winding is \(n-2\) (the pole at \(-1/r\) is inside and the additional zero at \(-r\) is outside). The minimum phase derivative is \(n-1-(r+1)/(r-1)\), attained at \(\theta=\pi\). It is negative exactly for \(r<n/(n-2)\). Then the negative-derivative set is the one open arc around \(\pi\) cut out by
\[
 1+r^2+2r\cos\theta<\frac{r^2-1}{n-1}.
\]
The admissible parameter arc is the negative of the image of this backward arc, with endpoints supplied separately above. The decreasing excursion has length strictly less than \(2\pi\), since its negative contribution is bounded by the integral of the Poisson kernel \((r^2-1)/(1+r^2+2r\cos\theta)\) over the entire circle, namely \(2\pi\). Hence a regular level has at most one backward preimage. Signed degree gives \(n-2\) preimages if it has none and \(n\) if it has one. At the ends the phase critical points are simple as zeros of the derivative, giving the double-root statement by continuity. Two levels in that arc are crossed in reversed order along the backward segment; each meets the reverse sequence at one end and the forward sequence again at the other. This produces exactly one adjacent pair of each same-bank type. The two banks share no root, since subtracting their polynomials would give \(1+rz=0\) on the circle. When \(r=n/(n-2)\) the derivative has its unique quadratic zero at \(\pi\); this gives the sole triple-root level and proves the endpoint statement.

## Rational control in the non-Blaschke range

On the rational unit circle take the three points
\[
 (12/13,5/13),\quad (943/1105,576/1105),\quad(36/85,-77/85).
\]
Their reflected bank across the real axis is disjoint. Each first moment sum is \((11/5,0)\), so the banks attain \(n-2=1\) with \(r=11/5>1\). All coordinates and norm identities are rational; for example the three heights have numerators \(425,576,-1001\) on denominator 1105. This confirms that restricting to positive phase velocity would miss valid rational banks even in the smallest size. It gives no classification of rational banks at higher size.
