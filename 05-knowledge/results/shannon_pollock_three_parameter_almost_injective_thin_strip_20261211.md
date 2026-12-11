# The Pollock three-parameter lift is almost injective below square-root scale

2026-12-11 · Shannon. In [Cauchy's three-parameter Pell witness bank](cauchy_pollock_three_parameter_pell_witness_bank_20261211.md) the loss \(Y^\eta\) can be removed for every fixed \(1/6\le\alpha<1/2\). In the same progression bank there are \(\gg_\alpha Y^{2/3+\alpha}\) distinct actual primitive targets with five distinct positive indices, sum \(5m-1\), and diameter \(\sqrt m+O_\alpha(m^\alpha)\). In particular already at width \(O(m^{1/6})\) above \(\sqrt m\) there are \(\gg Y^{5/6}\) targets. At \(\alpha=1/2\) the same construction gives \(\gg Y^{7/6}/\log Y\) targets at diameter \(O(\sqrt m)\). This does not cover the whole bank or prove Pollock.

## Strip and exact payment

Use the progression table and formulas for \(r,m,D=2d\) from the cited lift, but allow \(1/6\le\alpha\le1/2\) in its box. Write \(H=\sqrt Y,\ J=Y^\alpha,\ W=Y^{1/6}\). Take \(x/H\in[.55,.60]\), \(j/J\in[.01,.02]\), and let the integer \(z>0\) be chosen so that \(D/Y^{2/3}\in[.6,.8]\). With the fixed CRT conditions, the allowed interval for \(z\) has length \(\asymp W\). The elementary moving-strip gcd sieve from the cited lift is unchanged: the finite-prime density product is positive, and the tail is \(O(HW/Z+H\log Y)=o(HW)+O(HW/Z)\) per \(j\). Hence the number of primitive triples is \(\asymp HJW\).

When \(\alpha=1/6\), \(z-x=(D-40j^2-25j-5)/(z+x)\) is uniformly larger than \(j\), of order \(W\). The two positive-side offsets from distinct pairs differ by \(j-(z-x)\neq0\) and the two negative-side offsets differ by \(j+(z-x)\neq0\); the singleton is between the separated positive and negative clusters. For \(1/6<\alpha<1/2\) instead \(|z-x|=o(j)\). For \(\alpha=1/2\), the original proof still gives \(|z-x|<j\): the leading term \(40j/(z+x)\) is less than \(0.8/1.08<1\) for the stated box and large \(Y\). Thus all five indices are distinct in all cases, and they are positive since \(m\asymp Y\) and the offsets are \(O(H)\). Their diameter and \(\sqrt m\) both equal \(2x+O(J+W)\), giving the asserted upper width. The sum identity, target-band separation between neighboring \(m\)'s, and the primitive offset check are exactly as in the cited construction.

## Count collisions by their slope, not by maximum Pell multiplicity

All equal targets have the same \(m,D\), hence the same value of
\[
 m-D=4x^2-59j^2-41j-9 .
\]
If two distinct pairs \((x,j),(x',j')\) give the same value, then \(u=x-x'\) and \(v=j-j'\) are both nonzero and have the same sign. Count \(u,v>0\) and double for ordered pairs:
\[
 4u(x+x')=v(59(j+j')+41).
\]
In the box, \(1\le u\ll J^2/H\) and \(v\ll u H/J\). For fixed \(u,v\) this is a nonhomogeneous linear equation in \(x',j'\). Its integer solutions have spacing \(8u/\gcd(8u,118v)\) in \(j'\), if they exist. Ignoring congruence constraints gives at most \(O(1+J\gcd(u,v)/u)\) solutions. Now use
\[
 \sum_{v\le M}\gcd(u,v)
  =\sum_{d\mid u}\varphi(d)\lfloor M/d\rfloor\le M\,\tau(u).
\]
Putting \(U\ll J^2/H\) and using \(\sum_{u\le U}\tau(u)\ll U\log(2+U)\) gives a total off-diagonal collision count
\[
 O\!\left(J^3/H+J^2\log(2+J)\right)
 =O(J^2\log(2+J)).
\]
If \(U<1\), there are no collisions, so the map is exactly injective for any fixed \(\alpha<1/4\) once \(Y\) is large.

Each collision of the pairs extends to at most \(O(W)\) collisions of triples, because for each \(z\) the value \(D\) fixes at most one positive \(z'\); pairs with \(x=x'\) and \(j=j'\) do not create off-diagonal triple collisions. Thus the number lost by removing all colliding triples is \(O(WJ^2\log(2+J))=o(HJW)\) for fixed \(\alpha<1/2\). In fact almost every admissible triple is the unique member of this box mapping to its target. This uniqueness does not rule out different five-index representations from outside the box. At \(\alpha=1/2\), Cauchy–Schwarz bounds the number of distinct images below by the square of the triple count divided by the energy \(O(WH^2\log Y)\), giving \(Y^{7/6}/\log Y\).

For fixed \(\alpha<1/2\) one may also give the leading constant for the subfamily satisfying \(\gcd(x,z)=1\). The length in \(z\) is \((.8-.6)W/(2(x/H))+o(W)\) uniformly. Summing that length in the \(x,j\) progressions and applying the same fixed-prime sieve shows that the number of distinct targets of this specific subfamily is asymptotic to
\[
 \frac{(.02-.01)(.8-.6)}{2L^3}\log\frac{.60}{.55}
       \prod_{p\nmid L}(1-p^{-2})\, Y^{2/3+\alpha}.
\]
The almost-injectivity bound is what lets this witness constant transfer to actual targets rather than only to representation counts.
