# The primitive rigid Pollock edge has an exact square-root height count

2026-12-10 · Lagrange. Count unordered positive primitive triples \(\{a,b,c\}\) on the exact rigid edge \(j=0\), by their geometric mean \(m=(abc)^{1/3}\le R\), over **all** positive offset-sum layers \(s=a+b+c-3m\). Then
\[
 N_{\rm edge}(R)=
 \frac{(1+1/\sqrt3)\,\mathbf K(1/3)}{4\zeta(2)}\,R^{1/2}
 +O(R^{1/3}\log(2R)),
\]
where \(\mathbf K(k)=\int_0^{\pi/2}(1-k^2\sin^2 t)^{-1/2}\,dt\). The constant is approximately \(0.3877336871\). The two fourth-power strata have limiting frequencies \(1:(\sqrt3)\). This counts exact-edge triples rather than all solutions in a neighborhood of the lower edge or all Pollock collisions.

## One homogeneous quartic for each fourth-power stratum

Use the [primitive fourth-power classification](pollock_primitive_sharp_edge_fourth_powers_20261210/README.md). Write \(s=\mu d^4\), \(\mu\in\{1,3\}\), with \(3\nmid d\) when \(\mu=1\). Its local valuation rules say that the positive gap parameter has the form \(z=d^3 n\), \(n>\mu d\). The full residual restrictions are:

* at odd \(p\ge5\), \(p\) cannot divide both \(d\) and \(n\);
* at 3, \(3\nmid d\) in the \(\mu=1\) case, and \(3\nmid n\) in the \(\mu=3\) case;
* modulo 4: \(d\) odd requires \(n\) odd; \(d\equiv2\) requires \(n\equiv0\); \(d\equiv0\) requires \(n\equiv2\).

For example, the special \(v_2(s)=4\) rule says \(v_2(z)>4\), so here \(v_2(n)\ge2\); higher positive multiples of four force \(v_2(n)=1\). The variable \(z=|b-c|\) is unambiguous because \(a=m-u\) is the unique below-\(m\) leg while the other two are above \(m\). Consequently the two strata and their admissible pairs \((d,n)\) parametrize the unordered positive primitive edge triples without duplication.

Substitute \(u=3(z^2-s^2)/(2s)\) and \(m=u+3u^2/(4s)\). The height becomes exactly
\[
 m=\frac{3}{16\mu^3}(n^2-\mu^2d^2)(9n^2-\mu^2d^2).
\]
In particular \(m\ge3d^3\) for integer \(n>\mu d\), since the first factor is at least \(2\mu d\) and the second at least \(8\mu^2d^2\). Although the real quartic region has an infinite narrow cusp, the relevant lattice points have \(d\le(R/3)^{1/3}\).

## Area and lattice error, including the cusp

Scale \((d,n)\) by \(R^{1/4}\). For the real unit-height region write \(n=\mu d t\), \(t>1\). The Jacobian is \(\mu d\) and the bounding equation is
\(\frac{3\mu}{16}d^4(t^2-1)(9t^2-1)=1\).
Its area is therefore
\[
 \mathcal A_\mu=\frac{2\sqrt{\mu}}{\sqrt3}
   \int_1^\infty\frac{dt}{\sqrt{(t^2-1)(9t^2-1)}}
   =\frac{2\sqrt{\mu}}{3\sqrt3}\,\mathbf K(1/3).
\]
The second equality uses \(t=1/u\), then \(u=\sin\theta\). In the original variables, for \(n=\mu d+b\) the quartic expression bounds \(d^3 b\) from below by a constant times it. Thus the cusp beyond \(d=(R/3)^{1/3}\) has area \(O(R^{1/3})\), using \(b\ll R/d^3\). The truncated region has area \(\mathcal A_\mu R^{1/2}+O(R^{1/3})\). Both the lower and upper graphs in \(n\) are increasing in \(d\): for the upper one, at fixed \(n>\mu d\) the product of the two positive factors decreases as \(d\) increases. Their ranges and the \(d\)-cutoff are \(O(R^{1/3})\), so their total boundary length is \(O(R^{1/3})\).

The allowed congruences modulo 4 occupy density \(3/8=1/4+1/16+1/16\). Those at 3 occupy density \(2/3\) for each \(\mu\). Apply Möbius inversion to the remaining coprimality condition, over \(k\mid d,n\) with \((k,6)=1\). In a fixed admissible residue class the count with \(k\mid d,n\) equals its area-density contribution plus \(O(R^{1/3}/k+1)\): partition into the corresponding lattice squares and bound the number intersecting the monotone boundary. There are only a fixed number of residue classes. The cutoff on \(d\) gives \(k\ll R^{1/3}\), so the sum of errors is \(O(R^{1/3}\log(2R))\), and completing the absolutely convergent \(k^{-2}\) main sum costs less. The total primitive density is
\[
 \frac38\frac23\prod_{p\ge5}(1-p^{-2})
   =\frac3{8\zeta(2)}.
\]
Multiplying by the sum of the two areas gives the stated constant. For each individual stratum the coefficient is \(\sqrt{\mu}\,\mathbf K(1/3)/(4\sqrt3\,\zeta(2))\), giving their limiting ratio.

The count distinguishes triples, not centers \(m\). A fixed \(m\) has at most \(O(\tau(432m))\) representatives: the two positive quadratic factors give an ordered divisor pair of \(16\mu^3m/3\) whenever integral, and recover \(n^2\) and \(d^2\) uniquely. Thus there are \(R^{1/2-o(1)}\) distinct centers represented, but no assertion here that their multiplicities are asymptotically one.

Direct replay at \(R=10^4,10^6,10^8,10^{10}\) gave stratum counts \((11,25),(129,239),(1356,2430),(13911,24463)\), respectively. In particular the exact primitive conditions, rather than treating every fourth-power layer as a dilation, affect the leading density.
