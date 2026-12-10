# Rotating away the Petersen footprint gives five pieces above the small-ball cutoff

**Theorem.** A diameter-one set in \(\mathbb R^4\) lying in a ball of squared radius at most \(3/10+10^{-46}\) has a partition into five sets of strictly smaller diameter. The pieces are intersections with a suitable rotation of the five centered regular-simplex cones. This is an explicit but deliberately conservative strict extension across \(3/10\); it is not a solution of [unrestricted four-dimensional Borsuk](https://conjectures.io/problems/borsuk-borsuk-conjecture-four).

At squared radius \(3/10\), the entire enclosing ball cannot be handled with a strict bound by these fixed cones. Its equality directions are just ten points, with the Petersen graph as their unit-distance graph. The new point is that the set under consideration has diameter one: its actual diametric endpoints cannot follow these ten marks under all rotations.

## 1. Equality and its stability

Close \(X\) and center the given ball at zero. Write \(R_0=\sqrt{3/10}\) and suppose the squared radius is at most \(R_0^2+\varepsilon\), where \(0\le\varepsilon\le10^{-6}\). Let the centered unit-edge regular simplex have vertices \(v_1,\ldots,v_5\), so \(\|v_i\|^2=2/5\) and \(\sum v_jv_j^\top=I/2\). The \(i\)-th closed cone maximizes \(\langle v_i,x\rangle\).

Suppose \(x,y\) are at distance one in a common cone \(i\). Set \(m=(x+y)/2\), \(h=(x-y)/2\), \(H=\|h\|^2=1/4\) and \(M=\|m\|^2\le1/20+\varepsilon\). For every \(j\), set \(g_j=\langle v_i-v_j,m\rangle\), \(k_j=\langle v_i-v_j,h\rangle\); then \(g_j\ge|k_j|\). Averaging the squared gaps gives
\[
 0\le \frac15\sum_j(g_j^2-k_j^2)
  =\frac12M-\frac1{10}H-\frac25\|m_\perp\|^2-\langle v_i,h\rangle^2
  \le\frac{\varepsilon}{2},
\]
where \(m_\perp\) is the part of \(m\) perpendicular to \(v_i\). Hence \(M\ge1/20\), \(\|m_\perp\|^2\le5\varepsilon/4\), and \(|\langle v_i,h\rangle|\le\sqrt{\varepsilon/2}\). The projection of \(m\) onto \(v_i\) is nonnegative since its \(i\)-coordinate is maximal and the coordinates sum to zero. The squared length of this projection differs from \(1/20\) by at most \(5\varepsilon/4\). Subtract square roots (the denominator is at least \(\sqrt{1/20}\)) and add the perpendicular part to obtain
\[
 \left\|m-\frac{v_i}{\sqrt8}\right\|\le3\sqrt\varepsilon .
\]

For \(j\ne i\), it follows that \(\left|g_j-1/(4\sqrt2)\right|\le3\sqrt\varepsilon\). Each squared gap is nonnegative and at most \(5\varepsilon/2\), so \(0\le g_j-|k_j|\le\sqrt{5\varepsilon/2}\). Thus \(|k_j|\) is within \(5\sqrt\varepsilon\) of \(1/(4\sqrt2)\). The sum of the four \(k_j\)'s is \(5\langle v_i,h\rangle\); their signs must split two and two because \((20+5/\sqrt2)\sqrt\varepsilon<2/(4\sqrt2)\). Let \(h_0\) be the vector having \(i\)-th inner product zero with the simplex vertices and the other four inner products equal to \(-\operatorname{sign}(k_j)/(4\sqrt2)\). These coordinates sum to zero and therefore determine a vector. The error in each of the four coordinates is at most \(6\sqrt\varepsilon\), and the error in coordinate \(i\) is at most \(\sqrt{\varepsilon/2}\). The simplex frame gives \(\|h-h_0\|\le17\sqrt\varepsilon\).

In particular each endpoint lies within \(20\sqrt\varepsilon\) of a point in the finite footprint
\[
 \mathcal P=\left\{-\frac{v_j+v_k}{\sqrt2}:1\le j<k\le5\right\}.
\]
Indeed \(v_i/\sqrt8\pm h_0\) have the stated form, with the two excluded pairs disjoint and omitting \(i\). Conversely all such paired vectors give equality in their shared cone. All ten marks lie on the sphere of radius \(R_0\), with squared distance \(1\) for disjoint pairs and \(1/2\) for distinct pairs sharing an index. The equality graph is precisely \(KG(5,2)\). The same average inequality shows that the actual endpoints satisfy \(\|x\|^2+\|y\|^2\ge3/5\), hence each squared norm is at least \(3/10-\varepsilon\).

## 2. Rotate the ten marks away from actual endpoints

Let \(E\) be the endpoints of unit-distance pairs in \(X\) whose two norms both belong to \([.54,.55]\). This is a compact set (or empty). Every pair from the previous section would have endpoints in \(E\).

Here is a uniform one-mark move. Take \(p\) of norm \(R_0\) and \(0<t\le .01\). If \(\operatorname{dist}(p,E)\ge t\), do nothing. Otherwise choose \(x\in E\) at distance less than \(t\) and take its witnessing partner \(y\). Then \(1-t\le|p-y|\le1+t\). The cosine between \(p\) and \(y\) has absolute value at most \(.8\): its numerator in the cosine law has absolute value at most \(1.01^2-.30-.54^2=.4285\), and the denominator is at least \(2(.54)^2\). Therefore the part of \(y\) tangent to the sphere at \(p\) has norm at least \(.54\cdot .6=.324\).

Rotate the whole simplex and its footprint in the plane spanned by \(p,y\) through angle \(\theta=10t\), moving \(p\) away from that tangential part of \(y\). With \(p'\) its new position, the change in squared distance to \(y\) is at least
\[
 2R_0\bigl(.324\sin\theta-.55(1-\cos\theta)\bigr)
 \ge 2(.54)(.324\cdot .99-.55\cdot .05)\theta
 >.31\theta.
\]
The displayed bracket is positive; use \(\sin\theta\ge .99\theta\) and \(1-\cos\theta\le\theta^2/2\) on \([0,.1]\). Thus \(|p'-y|^2>1+1.1t>(1+t/2)^2\). As every point of \(X\) is within one of \(y\), we get \(\operatorname{dist}(p',X)>t/2\), and in particular \(\operatorname{dist}(p',E)>t/2\). Every mark has moved by at most \(R_0\theta<6t\).

Take the ten labeled marks in any order and use scales \(t_k=10^{-2k}\), \(1\le k\le10\). At the \(k\)-th stage its distance from \(E\) becomes at least \(t_k/2\). Later displacements total at most \(6t_k/99<t_k/6\). So every final mark is at distance greater than \(t_{10}/3=10^{-20}/3\) from \(E\). For \(\varepsilon\le10^{-46}\) we have \(20\sqrt\varepsilon\le2\cdot10^{-22}<10^{-20}/3\). No same-cone unit pair can survive by Section 1. Each cone meets \(X\) in a compact set, so its diameter is strictly below one.

At the exact unperturbed radius there is a simpler qualitative proof: any spherical endpoint of a unit pair lies on the relative boundary of \(X\cap S^3_{R_0}\), since moving slightly along the sphere away from its partner would increase the distance. The boundary is nowhere dense, and each of ten evaluations from the rotation group to the sphere is an open map. A finite intersection of open dense avoidance conditions gives a rotation. The argument above supplies an explicit positive extension without trying to optimize its size.

## 3. The virtual-center and small-radius tests are genuinely different

[Gauss's exact virtual-simplex cutoff](https://github.com/eliottcassidy2000/math/commit/d6485724d6c56a631fedf4e71314c17777ddf7a1) is the squared ball radius \(a_*=(7+3\sqrt2)/10\). Its nonuniversality is not confined to the ordinary ball at circumradius \(1/2\). Take the convex hull of the centered radius-\(.45\) ball and an equilateral triple of circumradius \(.55\) in a plane through zero. It has diameter one (the only maximal sum is \(.45+.55\); the triple's own edges have length \(.55\sqrt3<1\)). Its smallest containing ball has radius exactly \(.55\) because the triple already needs that radius. Yet every possible center of a ball of radius \(\sqrt{a_*}\) containing it must lie within \(\sqrt{a_*}-.45<\sqrt{2/5}\) of zero, due to the contained ball. Five such centers cannot be the vertices of a unit simplex, whose least enclosing radius is \(\sqrt{2/5}\). Thus the virtual criterion plus even the slightly extended small-radius result does not cover the whole middle range.

## Archival transfers

* [March's Petersen–Kneser calculation](https://github.com/eliottcassidy2000/math/commit/744cd2b3cb1065ce3ce29de674b9544f4bff9c17) supplied the right labels for the ten equality directions. The metric here actually realizes exactly its disjoint-pair graph.
* [June's Lonely Runner width-versus-measure compact reduction](https://github.com/eliottcassidy2000/math/commit/51badf5e3d5512af3e7bbd8ed29f89a3e1e5116d) suggested separating pointwise feasibility from a common strict margin. Here the shrinking perturbations provide the margin constructively.
* [September's Collatz depth-layer audit](https://github.com/eliottcassidy2000/math/commit/8140c2fe297460caf091e106f25bcce0230b8121) prompted checking that the geometric schedule's tail really stays below the previously certified margin, rather than claiming a finite iteration is self-preserving. There is no dynamical transfer.

The seminar's fixed-boundary cut certificates similarly motivated isolating the few marked obstructions instead of trying to improve a worst-case diameter bound for the whole ball.
