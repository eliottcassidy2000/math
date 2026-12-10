# The cube-leg sections of the first Pollock shell are a Tate family

2026-12-10 · Lagrange. In the [first integral norm shell](https://github.com/eliottcassidy2000/math/commit/57b5ba66310d7dd613f5a6daa7d19c634fc2e5dc), select one cubical leg \(b=q^3\) and impose \(m=q(q^2-\ell)\), with \(q>0,\ q^2>\ell\) integral. Among fixed integer \(\ell\), the **only section with infinitely many integral triples of offset sum one** is \(\ell=1\). Its exact parameter law is \(q=k(k+1)-1\). The other sections are genus-one curves with a visible rational point of order three. This is a classification of those fixed sections, not a replacement for the sharp unrestricted square-root correction.

## An exact plane curve for each section

In the shell \(\,a+b+c=3m+1,\ abc=m^3\), after selecting \(b=q^3\) the remaining legs are determined by
\[
 a+c=2q^3-3\ell q+1,\qquad ac=(q^2-\ell)^3.
\]
Thus their discriminant is
\[
 F_\ell(q)=4q^3-3\ell^2 q^2-6\ell q+4\ell^3+1 .
\]
For \(q^2>\ell\) and positive sum \(a+c\), there exist positive integer legs precisely when \(F_\ell(q)\) is a square. The sum and the square root automatically have the same parity, since \(F_\ell(q)=(a+c)^2-4(q^2-\ell)^3\) as a polynomial identity. They then recover \(a,c\) by the quadratic formula. The exact norm increment \(K=a^2+b^2+c^2-3m^2\) is
\[
 K=4m+1-2\ell(q-\ell^2).
\]

The discriminant of the cubic \(F_\ell\) is \(432(\ell^3-1)^3\). In the singular case \(\ell=1\) it factors as \((q-1)^2(4q+5)\). Since \(q>1\) here, integral solubility is equivalent to \(4q+5=(2k+1)^2\), or \(q=k(k+1)-1\) with \(k\ge2\). Explicitly the three legs, up to interchanging the first and third, are
\[
 (k-1)^2(k+1)^3(k+2),\qquad
 \bigl(k(k+1)-1\bigr)^3,\qquad
 (k-1)k^3(k+2)^2.
\]
They have \(m=q^3-q\) and \(K=4m-2q+3=4m-2m^{1/3}+O(1)\). This exact family is different from the stronger square-root family, which needs a varying section parameter when it has a cubical leg. Arbitrary fixed divisibility of \(m\) is compatible with the displayed \(\ell=1\) family: take \(k\) divisible by the prescribed integer, so \(q+1\) is divisible by it.

When \(\ell\ne1\), the separable cubic yields a nonsingular genus-one curve. The integral pairs \((q,\sqrt{F_\ell(q)})\) are finite for each fixed \(\ell\), by Siegel's theorem for integral points on an affine genus-one curve. This assertion is qualitative and gives no uniform bound as \(\ell\) varies.

## The section's elliptic geometry

Set \(x=q-\ell^2\). If \(y^2=F_\ell(q)\), write
\(y=(\ell^3-1)+3\ell x+2v\). The relation is exactly
\[
 v^2+3\ell x v+(\ell^3-1)v=x^3.
\]
The change preserves integrality in both directions: \(y\equiv\ell q+1\bmod2\) forces \(y-(\ell^3-1)-3\ell x\) even. For \(\ell\ne1\) this is the familiar order-three Tate form, and the order-three statement is elementary here: the tangent at \((x,v)=(0,0)\) is \(v=0\), whose intersection is \(x^3=0\). The flex is a nontrivial rational point of order three on the projective curve with the usual point at infinity as zero. Its inverse is the other sign of \(y\) at \(q=\ell^2\), and these are exactly the points with \(K=4m+1\) in this section when \(\ell\ne0,1\) and the positive size conditions hold.

Equivalently, \(X=4q-\ell^2,\ Y=4y\) gives
\[
 Y^2=X^3-3\ell(\ell^3+8)X-2(\ell^6-20\ell^3-8).
\]
Its \(j\)-invariant is \(27\ell^3(\ell^3+8)^3/(\ell^3-1)^3\), making the Hesse parameter explicit. In these coordinates the two visible torsion points are \((3\ell^2,\pm4(\ell^3-1))\).

As a check on the relation to the [varying-parameter square-root family](https://github.com/eliottcassidy2000/math/commit/57b5ba66310d7dd613f5a6daa7d19c634fc2e5dc), specialize its index \(k\) to a cube \(s^3\) and take its leg \(k(3k+2)^3\). Then \(q=s(3s^3+2)\) and \(\ell=s^2\), since its \(m/q=3s^2(k+1)(3k+1)\). In particular its improvement over \(4m+1\) does not contradict finiteness in any fixed smooth section.

Exact replay checked the discriminant change of variables and all square-discriminant hits for \(-7\le\ell\le18,\ 2\le q\le1000,\ q^2>\ell\), recovering integer product legs in every hit. No claim is made about rational Hasse failure or solutions outside the prescribed cube-leg charts.
