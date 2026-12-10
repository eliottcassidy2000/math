# A sharp one-sided-cap threshold in the two-contact Borsuk problem

Let \(X\subset\mathbb R^4\) have diameter one and contain the four vertices of a regular unit tetrahedron. Suppose every point has distance exactly one to at least two of the vertices. For the squared-distance deficits \(\delta_i=1-|x-v_i|^2\), let \(s=\sum_i\delta_i\). Define
\[
 L(s)=\sqrt{(5-2s-3s^2)/8}\quad(0\le s\le1),\qquad
 U(s)=\sqrt{(5-2s-s^2)/8}\quad(0\le s\le\sqrt6-1).
\]
Put \(\theta_*=(\sqrt{34}-2)/3=1.2769839649\ldots\), and let \(A_*\) be the unique root in \((0,1)\) of
\[
 2L(A_*)+\frac{1-A_*}{\theta_*}=1+A_* .
\]
Then \(A_*=0.5589029203\ldots\). If a witness has mass \(s\le A<A_*\), five parts of uniformly smaller diameter suffice. For example, at \(A=5/9\) all five squared diameters are at most \(999/1000\). This improves the earlier [sharper positive-height bound](https://github.com/eliottcassidy2000/math/commit/91ca1b68eeff398d1c404ff7724b1cae0b132d6d), [near-apex witness](https://github.com/eliottcassidy2000/math/commit/fcf8d21373f8d2f565d7bbbe9216fc6556c0290d) and [cap estimates](https://app.slack.com/archives/C0CR5PHT4LR/p1796930442153379) by separating the cutoff on the two sides and keeping the largest coordinate in the witness estimate.

For every \(a\in(A_*,1)\), there is a seven-point example with minimum mass \(a\) for which **every cap cutoff \(b<1\) in this scheme fails**, even if ties are broken optimally. This is sharpness of the specified coloring scheme with the given tetrahedron, not a counterexample to [four-dimensional Borsuk](https://conjectures.io/problems/borsuk-borsuk-conjecture-four).

## 1. Three elementary height relations

Write \(z\) for signed height from the tetrahedron's span. In the centered coordinates of the previous result, deficits are nonnegative, at most 1, and at most two entries are nonzero. Its exact identities are
\[
 |x-y|^2=1+(1-s)(1-t)/4-\delta\cdot\varepsilon-2zw,\qquad
 z^2=(5-2s+s^2-4\|\delta\|^2)/8 .
\]
Indeed the tetrahedral Gram matrix is \((1/2)I-(1/8)J\). The projection of \(x\) onto the span is \(\sum\delta_i v_i\); directly expanding the squared distances gives both formulas. Conversely any such list of deficits with nonnegative height square is realized by this projection and either signed height of that magnitude. The bounds \(s^2/2\le\|\delta\|^2\le s^2\) give \(|z|\le U(s)\), \(s\le\sqrt6-1\), and \(|z|\ge L(s)\) for \(s\le1\).

Orient the height so the witness of mass \(a\le A\) is positive with height \(z_0\ge L(A)>0\). For a negative point of mass \(t\) and largest deficit \(r\), the diameter constraint against the witness gives
\[
 2z_0 |w|\le a r+(1-a)(t-1)/4 .
 \tag{1}
\]
In fact **all negative points have \(t>c=3/4\)** for every \(A\le14/25\). If \(t\le c\), the left side of (1) is at least \(2L(14/25)L(c)\). On the right use \(r\le t\le c\) and then \(a\le14/25\) to get at most \((14/25)c+(1-14/25)(c-1)/4\); the strict inequality between the two constants follows by squaring. This excludes only low-mass *negative* points. It places no cutoff on which positive points can join the cap.

## 2. The one-sided cap and the two mixed bounds

Choose \(b\in(c,1)\). One color is all **positive** points with \(s\le b\). The others are colored by a largest deficit, using four colors and any tie rule. For two cap points, \(P=\sqrt{(1-s)(1-t)}\ge1-b\). The coupled estimate \(L(s)L(t)\ge 5P/8\) gives distance squared at most \(1+P^2/4-5P/4\le1-P\le b\). For same-sign points (including zero height) sharing a largest index, the dot product is at least \(st/4\). If they are nonnegative and outside the cap, their masses are at least \(b\) (a zero-height point must have mass at least 1); if both are negative they have mass at least \(c\). Thus a single same-sign bound is \(1-(2c-1)/4=7/8\).

Consider opposite signs in the same color, with positive point mass \(s>b\) and negative point mass \(t>c\), and largest negative deficit \(r\ge t/2\). The dot product is at least \((s/2)r\). The derivative of \((1-s)(1-t)/4-(s/2)r\) with respect to \(s\) is at most \(-1/4\), so replace \(s\) by \(b\), and bound positive height by \(U(b)\). Set \(R=U(b)/L(A)\), and assume \(AR<b/2\). Combining (1) with the dot product before optimizing in \(r\) gives the mixed bound \(1+F_{A,b}(t)\), where
\[
 F_{A,b}(t)=\frac{1-b-t}{4}+
             R\left(\frac{At}{2}+\frac{(1-A)(t-1)}4\right).
\]
To see the sign of this optimization, \(r-(t-1)/4>0\), so (1) stays valid with \(A\) in place of \(a\). Its right side is nonnegative on an actual pair. Replace \(U(s)/z_0\) by \(R\); the coefficient of \(r\) in the total bound is then \(AR-b/2<0\), so the worst allowable \(r\) is \(t/2\). An independent bound uses only the actual height of the negative point, and yields \(1+G_b(t)\), with
\[
 G_b(t)=\frac{1-b-t}{4}+2U(b)U(t).
\]
The two bounds have a useful division of labor: \(F_{A,b}\) is affine, and \(G_b\) is strictly decreasing on the possible \(t\)-range. It suffices to check \(F_{A,b}(c)<0\), \(F_{A,b}(\theta)<0\), and \(G_b(\theta)<0\) at some \(\theta\in(c,\sqrt6-1)\).

The limit \(b=1\) tests exactly the stated threshold: \(G_1(\theta_*)=0\), while \(F_{A,1}(\theta_*)<0\) is equivalent to
\[
 2L(A)+(1-A)/\theta_*>1+A.
\]
The left side minus the right is strictly decreasing on \([0,1]\), with opposite signs at 0 and 1. The other inequalities have room uniformly for \(A\le14/25\): \(A\,U(1)/L(A)<1/2\), and \(F_{A,1}(c)<0\). For the second, \(U(1)/L(14/25)<83/100\) and the positive part of the parenthetic factor at \(c\) is at most its value at \(A=14/25\), namely \(73/400\). Therefore \(F_{A,1}(c)\le -3/16+(83/100)(73/400)<0\). The root lies below \(14/25\) (squaring the defining inequality at \(14/25\) gives the negative sign). For fixed \(A<A_*\), choose \(\theta>\theta_*\) sufficiently close so that \(F_{A,1}(\theta)<0\); now \(G_1(\theta)<0\) as well. Choose \(b<1\) sufficiently close to 1 to preserve the three strict inequalities and \(AR<b/2\). The explicit finite list of bounds gives a diameter gap independent of \(X\).

For the numerical example \(A=5/9\), take \(b=999/1000,\ \theta=32/25\). Squared comparisons give \(R<103/125\) and \(2U(b)U(\theta)<51/160\). The witness bracket is nonnegative at both endpoints \(c,\theta\); replacing \(R\) by this bound gives \(F_{A,b}(\theta)\le-341/300000<-1/1000\) and \(F_{A,b}(c)<-1/1000\). Also \(G_b(\theta)<-1/1000\) by the second squared comparison. The cap is the limiting piece for this explicit bound.

## 3. Exact obstruction to raising the threshold for this coloring

Fix \(A_*<a<1\). In addition to the four tetrahedral vertices, first prescribe deficits and signs as follows:
\[
 \text{witness }(a,0,0,0),\ +;\qquad
 x=(1/2,1/2,0,0),\ +;\qquad
 y=(t/2,0,t/2,0),\ -.
\]
At \(t=\theta_*\), the squared distance of \(x,y\) is \(1-t/4+U(t)=1\), and is strictly decreasing as a function of \(t\). The witness is at strictly less than unit distance from \(x\) by the distance identity, and is at strictly less than unit distance from \(y\) because \(2L(a)+(1-a)/\theta_*<1+a\), precisely the strict version of (1) for this actual overlap.

Now perturb the deficits of \(x\) to \((1/2+\eta,1/2-\eta,0,0)\), and of \(y\) to \((t/2+\eta,0,t/2-\eta,0)\), with \(\eta>0\) small. At fixed \(t=\theta_*\) their squared distance decreases: the shared dot product increases and both height magnitudes decrease. At a fixed slightly smaller \(t>1\), their distance was strictly greater than one at \(\eta=0\), and stays so for sufficiently small \(\eta\). Choose that lower \(t\) sufficiently close to \(\theta_*\) so the two strict witness inequalities hold throughout the small interval, and then choose \(\eta\) sufficiently small as well. By continuity there is an intermediate \(t\) where the pair has unit distance. All prescribed deficits remain between zero and one and all heights are real; the reconstruction formula realizes these points and checks every anchor distance. The seven-point set has diameter exactly one and minimum mass \(a\). The unit-distance pair has masses \(1\) and \(t>1\), hence both are outside every \(b<1\) cap, and each has the **unique** largest index 1. This makes that color fail independently of the tie rule or the chosen cap side. For a concrete check, \(a=3/5\) and \(\eta=1/1000\) give a root \(t\approx1.2759830141\) in \((1.275,1.277)\), with witness squared distances about \(0.116306\) and \(0.962346\). The witness and the anchors can be colored by other rules; the example precludes only this scheme for these specified anchors.

The proof keeps sign-separated cutoffs, reflecting the repository's [signed-level separation](https://github.com/eliottcassidy2000/math/commit/3b2b7849) and earlier [three-contact arc argument](https://github.com/eliottcassidy2000/math/commit/7c9c208e2cd2975af420ab099d5c1c0628a37adf). The shared-coordinate obstruction complements the [older nearest-contact counterexample](https://github.com/eliottcassidy2000/math/commit/743917e8bbb6a46e4686066e40faa195c3ebd0e3): here it is matched to the optimum of the specific witness-based coloring, rather than merely showing that one untuned rule can fail.
