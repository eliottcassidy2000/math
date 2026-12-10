# Almost every primitive Pollock edge height determines its triple

The [primitive rigid-edge census](pollock_primitive_edge_census_elliptic_constant_20261210.md) counts triples rather than heights. In fact the same leading constant counts **distinct represented heights \(m\)**. Except for \(O(X^{\theta+\varepsilon})\) values \(m\le X\), for some \(\theta<1/2\), a represented height determines the unique primitive rigid triple and hence its offset-sum layer. This concerns the rigid family only.

Write the normalized census parameters as \(s=c d^4,\ z=d^3 w\), \(c\in\{1,3\}\), and put \(t=cd\). Then \(0<t<w\) and
\[
 m=\frac{3}{16c^3}Q(w,t),\qquad
 Q(w,t)=(w-t)(w+t)(3w-t)(3w+t).
\]
For \(c=1\) the value \(144m\) is represented by \(27Q\); for \(c=3\) it is represented by \(Q\). Both forms have nonzero discriminant. The proof works without needing to pigeonhole their separate 2- and 3-adic conditions.

The four projective roots of the form in the ratio \(t/w\) are \(1,-1,3,-3\); their cross-ratio \(1/4\) has six distinct anharmonic transforms. Therefore the four-root stabilizer in \(\operatorname{PGL}_2(\mathbf Q)\) is the Klein four group with actions \(z\mapsto z,-z,3/z,-3/z\). The first two have linear representatives preserving \(Q\), whereas the other two have representatives \((w,t)\mapsto (\pm t,3w)\) or their scalar multiples, multiplying \(Q\) by 9. No rational scalar compensates the factor 9 in degree four. Thus the rational linear automorphisms of \(Q\) are just the coordinate sign changes, and none joins different points in the cone \(0<t<w\). The same holds for \(27Q\). Also \(27Q\) and \(Q\) are not rationally isomorphic: a possible ratio of the forms is a fourth power or 9 times a fourth power, and 27 has neither shape.

Now [Stewart–Xiao, the essentially-represented-values bound](https://arxiv.org/abs/1605.03427) shows that all but \(O(X^{\theta_1+\varepsilon})\) values of each fixed form, \(\theta_1<1/2\), have a unique representation orbit under its rational linear automorphisms. Therefore each type separately gives a unique pair in the positive cone outside a power-saving exceptional set. [Fouvry–Waldschmidt, Theorem 1.1](https://arxiv.org/abs/2206.03733) bounds the number of common values of the nonisomorphic quartics \(Q,27Q\) by \(O(X^{\theta_2+\varepsilon})\) for some \(\theta_2<1/2\). Taking the larger exponent proves uniqueness across the two types outside the claimed exceptional set.

Finally even exceptional heights have at most \(X^{o(1)}\) census representations: for either \(c\), each of the positive integers \(w-t,w+t\) is a divisor of the fixed nonzero \(Q(w,t)\), and the ordered pair determines \(w,t\). The ordinary divisor bound suffices. Thus removing duplicated heights from the primitive-triple count does not change its leading \(\sqrt X\) constant, and the power error remains a power saving. In particular for a typical represented height the offset-sum layer is not extra information.
