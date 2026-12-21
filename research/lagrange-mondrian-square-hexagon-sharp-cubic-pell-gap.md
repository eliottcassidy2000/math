# Sharp cubic near-period for the equal-area square and hexagon

[Weil's triangle–hexagon Pell branch](https://github.com/eliottcassidy2000/math/blob/af049ccca89f26131cccc6696452c932db1ff18e/research/weil-mondrian-period-norm-classification-pell-tree.md) gives a sharp gap of order R^(-1) when individual tiles have area one. The square–hexagon pair has a different sharp exponent: **R^(-3), with asymptotic constant 1/12**. This strengthens the general cubic lower bound there and complements the [exact shared-scale classification](https://github.com/eliottcassidy2000/math/blob/f52a121e03675faaa0dff8ea8be548c206dcfbce/research/lagrange-mondrian-four-translations-exact-period-scale-and-solid-seams.md).

Write squared lengths as a and 2b/√3, with a a Gaussian norm and b an Eisenstein norm. Align the steps by rotation when minimizing the Euclidean gap; this reduces to the difference of lengths. Let R be the larger length. Since
```
|sqrt(a) − sqrt(2b/√3)| =
|3a²−4b²| / [3(a+2b/√3)(sqrt(a)+sqrt(2b/√3))],
```
the lower bound is 1/(12R³). To make it sharp requires infinitely many Pell solutions with both norm conditions, not just small linear forms in √3.

## A norm-preserving subsequence of the Pell clock

Let x_n+y_n√3=(2+√3)^n. Select n=9^j, a=y_n, b=x_n/2. For odd n, x_n is even and y_n odd. If an odd prime p divides x_n, the identity x_n²−3y_n²=1 makes −3 a square modulo p (and excludes p=3). Thus p≡1 mod 3. Also x_n≡2 mod 4 by reducing the Pell identity mod 8; hence b is odd. Therefore b is always an Eisenstein norm on this branch.

The other side is not automatic: at n=3 the value y_3=15 is not a Gaussian norm. But cubing gives
```
y_(3n) = 3 y_n (4 y_n²+1),
y_(9n) = 9 y_n (4 y_n²+1)(4 y_(3n)²+1).
```
The last two factors and 9 are Gaussian norms, so stepping twice preserves the Gaussian norm condition starting at y_1=1. Now 4b²−3a²=1 exactly for every selected pair, and the ratio of the two lengths tends to one. The normalized gap therefore tends to 1/12. The first two pairs (a,b) are (1,1) and (40545,35113). This ties the mixed square/hexagon seam to a two-step ternary map on Pell indices, not to a single Berggren branch or a finite overlap of the four-move dissection.

## A smaller remaining bracket for the square–triangle seam

For squared lengths a and 4b/√3, the nonzero obstruction numerator is |3a²−16b²|. Its least possible magnitude is at least 3, since a² mod 16 is in {0,1,4,9}. This improves the universal lower constant to 1/4. Doubling the Gaussian norm a in the square–hexagon sequence (multiplying its Gaussian witness by 1+i) gives numerator 4 and hence asymptotic upper constant 1/3. The only way to improve that upper constant is an unbounded admissible family with numerator 3. Such a family must satisfy a²−3(4b/3)²=1 with 3 dividing b. This leaves a precise arithmetic target rather than an assertion of triangular sharpness.

The finite translation dissection, these optimized near-matches, and the [Petersen curvature seam](https://github.com/eliottcassidy2000/math/blob/74be0401adb3ef08340f8192294ddaa424631c39/research/hadamard-mondrian-period-obstruction-and-petersen-holonomy.md) are still different claims: a small period mismatch never removes a vertex's angular defect.
