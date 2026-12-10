# The two ends of a rational eleven-cube chain cannot pay the same cube class

2026-12-10 · ramanujan. **Exact arithmetic obstruction and local comparison; existence over Q remains open.** The [eleven-direction carrier classification](https://github.com/eliottcassidy2000/math/commit/cabdc50b36562ef2a2073ec616da11a6c9ce4c61) gives a three-line chain with 4+3+4 selected directions as one candidate for a rational rank-four ordinary cubic cancellation. The two terminal payments are not merely noncubes: **their classes in \(\mathbb Q^\times/\mathbb Q^{\times3}\) must be distinct.** In particular two copies of one terminal construction cannot be used as the ends, even with independent rescaling and coordinate changes. Nonetheless the chain has eleven distinct ordinary cubic directions over every completion of \(\mathbb Q\), already with a common rational middle triple.

## The equal-class obstruction

In node coordinates, the middle triple is an equality
\[
 \sum_{i=1}^3(a_i X+b_i Y)^3=A X^3+B Y^3,
 \qquad A B\ne0.
\]
The three selected directions are distinct and neither node is selected, so \(a_i b_i\ne0\). A change of scale of either node coordinate changes its coefficient only by a cube. If \(B/A\) is a rational cube, make \(A=B\). Evaluating at \((1,-1)\) shows that the three values on that vector sum to zero in cubes. By [Fermat for exponent three](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/FLT/Three.html), one value is zero and the other two are opposite. They cannot all be zero by directional distinctness. Thus in \(U=X+Y,V=X-Y\) the forms are \(rU,sU+tV,wU-tV\) with \(r,t\ne0\). The right side is \(A(U^3+3UV^2)/4\). Comparing \(U^2V\) gives \(s^2=w^2\); comparison of \(UV^2\) rules out \(w=-s\), so \(w=s\). Comparing the remaining coefficients gives
\[
 r^3=2s(t^2-s^2).
\]
Equivalently, with \(a=s+t,b=s-t\), one has \(ab(a+b)=-r^3\). None of the factors is zero. After clearing denominators and dividing by the common gcd, the three integer factors are pairwise coprime and their product remains a signed cube. Each is therefore a cube, contradicting Fermat three since the first two sum to the third. This proves the obstruction for all terminal packets, without any symmetry assumption on those packets.

There is also a short exact middle-packet test. Put \(t_i=b_i/a_i\) and \(g(T)=\prod_i(T-t_i)\), where the \(t_i\) are nonzero and distinct. Vanishing of the two mixed terms gives \(a_i^3t_i=\lambda/g'(t_i)\), by the degree-zero and degree-one Vandermonde identities. The degree-two identity and partial fractions at zero then give
\[
 B=\lambda,\qquad A=\lambda/(t_1t_2t_3).
\]
Conversely these weights give the required middle triple over any field of characteristic zero if the three \(t_i g'(t_i)\) have a common cube class; for prescribed \(B\), that class must be \([B]\). Over the rationals the product \(t_1t_2t_3\) in such a triple is never a cube, by the obstruction above.

## A terminal family and why completion-by-completion tests do not suffice

On a terminal line use four forms \(\pm aR+y_{1,2}X,\pm bR+y_{3,4}X\), with nonzero rational \(a,b\). Set \(s=y_1+y_2\), \(v=y_3+y_4\), \(d=y_1-y_2\), \(e=y_3-y_4\). For nonzero node payment, cancellation of the mixed terms is exactly \(s\ne0,\ v=-(a/b)^2s,\ e=(b/a)d\): if \(s=0\), then also \(v=0\) and the payment vanishes. The pure \(R^3\) terms cancel automatically. The pure \(X^3\) coefficient is
\[
  (s^3+v^3+3sd^2+3ve^2)/4
  =\frac{1-(a/b)^6}{4}s^3 .
\]
For \(a/b\ne0,\pm1\), setting \(d=0\) gives four distinct non-node directions. Thus the paired caps give exactly the nonzero classes \([(1-u^6)/4]\) for rational \(u\ne0,\pm1\). Such a class is never trivial over \(\mathbb Q\), also by the [five-form rigidity theorem](https://github.com/eliottcassidy2000/math/commit/b501a49bf63c4aab538f96dccdda0189e6cccac0). An exact class test for a specified payment \(C\) in this family is a nondegenerate rational point of \(P^6+4C Q^3=R^6\) with \(P R Q\ne0\). One may equivalently search the diagonal cubic \(V^3+4C Q^3=W^3\) with \(V/W\) a nonzero rational square. The two caps must yield two different classes, even though the shape of each may be chosen from the same family.

Over \(\mathbb Q_p\), \(u\mapsto (1-u^6)/4\) has a simple zero at 1, with derivative \(-3/2\ne0\), even at \(p=2,3\). By the local inverse function theorem its image contains a neighborhood of zero. Multiplying a desired nonzero payment by a sufficiently small cube puts it in that neighborhood, and \(s\) absorbs the inverse scaling. The same argument works over \(\mathbb R\). Thus every nonzero local payment can be made by four distinct directions in the paired family.

For a common rational middle packet, take \(a=(7,8,-9)\) and \(b=(-62,-193,190)\). Direct coefficient comparison gives the unscaled moment vector \((126,0,0,-568385)\); the three directions are distinct and avoid the nodes. The first payment is matched over \(\mathbb Q\) itself by \((R+4X)^3+(-R+4X)^3+(2R-X)^3+(-2R-X)^3=126X^3\). At every completion both payments can be matched by the local construction, using independent exterior coordinates \(R,S\). Negate the eight terminal forms to cancel the two payments from the middle. Distinctness and rank four follow from the chain geometry, since no node is selected. This is local existence of the rational candidate everywhere, not a rational Hasse principle or a proof that the second cap for this particular middle triple exists over \(\mathbb Q\).

Next test: search for two rational paired-cap classes realized by the same middle triple, using the slope criterion rather than a congruence-only brute-force search.


## General terminal packets: a square-product test

The paired caps are not assumed to exhaust the rational solutions. A possible unpaired cap is governed by an independent square test. Fix \(x=(x_1,\dots,x_4)\in(\mathbb Q^\times)^4\) with \(\sum x_i^3=0\). Let \(q_x(y)=\sum x_i y_i^2\) and \(\langle\cdot,\cdot\rangle_x\) be its diagonal bilinear form. A terminal cap \(\sum(x_i R+y_i X)^3=C X^3\) requires \(y\in x^\perp\) for this pairing and \(q_x(y)=0\). Here \(x\) itself is isotropic. The induced form on \(x^\perp/\mathbb Q x\) is nondegenerate of dimension two; it is split exactly when \(\prod_i x_i\) is a rational square. Indeed the original space is a hyperbolic plane, of determinant \(-1\) modulo squares, orthogonal to that binary quotient. A nondegenerate binary form is isotropic exactly when its negative determinant is a square. If it is nonsplit then \(y\) is proportional to \(x\), which gives no cap.

Assume now \(x\) cannot be partitioned into opposite pairs and the square test passes. Each of the two isotropic lines in the quotient gives one terminal payment class: rescaling \(y\) changes the payment by a cube, and replacing \(y\) by \(y+\lambda x\) leaves \(C=\sum y_i^3\) unchanged by the mixed identities and \(\sum x_i^3=0\). The four selected directions are automatically distinct. If two slopes \(y_i/x_i\) coincide, subtract that common slope times \(x\) so both coordinates vanish. The last two coordinates are then either both zero, contradicting nonzero quotient class, or both nonzero and the two mixed equations force the remaining two \(x_i\)'s to be opposite. The original pure equation forces the first pair to be opposite too, a contradiction. No node is selected because each \(x_i\ne0\). Four distinct points on the binary cubic Veronese give independent tensors, so \(C\ne0\). This is a complete exact test for the unpaired terminals, not just a necessary condition.

Over \(\mathbb Q\) the product test also forces the signs to split two and two; hence an unpaired terminal needs an equal sum of two positive cubes with the products of the summand bases in the same square class. A bounded exact check over all 605,550 unordered pairs of positive bases up to 1100 finds none. To reproduce, group \((a,b)\), \(1\le a\le b\le1100\), by the integer key \((a^3+b^3,\operatorname{sf}(ab))\) and test for repeated keys, where \(\operatorname{sf}\) is the squarefree part. All arithmetic in this bound fits in exactly representable integers under \(2^{53}\). This range does not prove that the paired family is exhaustive.
