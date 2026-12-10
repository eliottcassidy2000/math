# Puncturing the two-contact cap raises the witness allowance to 19/25

Let \(X\subset\mathbb R^4\) have diameter one and contain a regular unit tetrahedron. Suppose each point has distance one to at least two of its vertices. As in the [one-sided-cap sharp threshold](https://github.com/eliottcassidy2000/math/blob/2b1b731278c62a2445432313afab2ea913fd643a/05-knowledge/results/borsuk_two_contact_one_sided_cap_sharp_threshold_20261210.md), the four deficits are \(\delta_i=1-|x-v_i|^2\) and their sum is the mass \(s\).

**Result.** A witness of mass at most \(19/25=0.76\) suffices for five pieces of squared diameter at most \(999/1000\). The previous \(0.5589029\ldots\) obstruction concerned a cutoff below 1 and no anchor neighborhoods. The new rule removes four anchor neighborhoods from the cap and safely raises its positive cutoff to \(1.223\). This does not solve unrestricted [four-dimensional Borsuk](https://conjectures.io/problems/borsuk-borsuk-conjecture-four).

Use the notation and distance identities of the linked one-sided-cap proof:
\[
 |x-y|^2=1+(1-s)(1-t)/4-\delta\cdot\varepsilon-2zw,\quad
 L(s)^2=(5-2s-3s^2)/8,\quad U(s)^2=(5-2s-s^2)/8.
\]
Here \(L\) is the height lower bound for \(s\le1\) and \(U\) is the upper bound. If \(u,v\) are the at most two nonzero deficits (pad by zero), the exact height square is
\[
 z^2=uv+(1-s)(5+3s)/8.
\]

## Assignment and anchor balls

Write \(A=19/25,\ b=1223/1000,\ c=339/500,\ r=93/500\). Orient the positive side toward the witness. Put all points of each closed radius-\(r\) anchor ball in its own anchor color; the balls are disjoint. Outside the balls, put positive-height points of mass at most \(b\) in the fifth color and assign all others by a largest deficit to the four anchor colors.

All negative points have mass greater than \(c\). Indeed a negative point of mass \(t\le c\) has height magnitude at least \(L(c)\), while the distance to the witness forces
\[
 2L(A)L(c)\le A c+(1-A)(c-1)/4.
\]
For this inequality one bounds the deficit overlap by \(a t\) and uses monotonicity in the actual witness mass \(a\le A\) and in \(t\). The inequality is false: the right side is \(0.49596\), and squaring gives \(4L(A)^2L(c)^2>(0.49596)^2\). Zero-height points have mass at least one. Thus every point outside the balls assigned to an anchor color has mass at least \(c\) and has distance at most \(\sqrt{1-c/2}\) from its anchor. Pairing one such point with a ball point costs at most \(r+\sqrt{1-c/2}<0.9991\) in distance, using \(\sqrt{1-c/2}<0.8131\). Its squared distance is below \(999/1000\). Two points within the same ball are at distance at most \(2r\).

## The punctured positive cap

Put \(\rho=r^2,\ d=b-1\). Outside the balls the larger deficit is at most \(1-\rho\). If \(s\ge1-\rho\), this gives
\[
 uv\ge(1-\rho)(s-1+\rho),\qquad
 z^2\ge \rho(1-\rho)-\rho(s-1)-3(s-1)^2/8 .
\]
For the product bound, the larger deficit lies in \([s/2,1-\rho]\) and the function \(u(s-u)\) decreases on that interval. The displayed quadratic is concave, so on \([1-\rho,b]\) its minimum is bounded below by its smaller endpoint value, namely \(M=\rho(1-\rho)-\rho d-3d^2/8=0.007035833784\). If \(s<1-\rho\), the ordinary bound \(L(s)^2\ge L(1-\rho)^2\ge \rho(1-\rho)>M\) applies. Thus all cap heights are at least \(\sqrt M\).

For cap pairs with both masses at least 1 the squared-distance excess above 1 is at most \(d^2/4-2M<-1/1000\). For masses on opposite sides of 1 the product term is nonpositive. For both masses at most 1, write \(P=\sqrt{(1-s)(1-t)}\). The coupled lower height bound gives squared distance at most \(1-P\). If \(P<1/1000\), use instead the uniform cap heights, giving at most \(1+(1/1000)^2/4-2M<999/1000\). These cases cover the cap.

## Anchor colors outside the balls

Same-sign pairs sharing their largest index and with both masses at least \(c\) have squared distance at most \(1-(2c-1)/4\). For the mixed case the positive point has mass greater than \(b\). The earlier two mixed bounds apply verbatim even when \(b>1\):
\[
 \begin{aligned}
 D-1&\le F(t)= (1-b-t)/4+R(At/2+(1-A)(t-1)/4),\\
 D-1&\le G(t)= (1-b-t)/4+2U(b)U(t),\qquad R=U(b)/L(A).
 \end{aligned}
\]
Here \(D\) is squared distance. For completeness, retain the maximum \(r_y\) of the negative deficits in both the dot product \(\delta\cdot\varepsilon\ge(s/2)r_y\) and the witness bound. In the first estimate the coefficient \(AR-b/2\) of \(r_y\) is negative, so the worst value is \(t/2\). The positive mass can be replaced by \(b\) in the nonheight terms, since their derivative in that mass is at most \(-1/4\). In the other estimate use height \(U(t)\) directly.

The constants are rationally checkable. One has \(R<779/1000\) by squaring, hence \(AR<b/2\). At \(t=c\) and \(t=\theta=1093/1000\) the witness bracket is positive, and replacing \(R\) by \(779/1000\) gives \(F(c)\le-0.03959872\) and \(F(\theta)\le-0.00110332\). Affineness handles the interval between. For \(t\ge\theta\), \(G\) is decreasing and \(2U(b)U(\theta)<0.328\) by squaring, so \(G(t)<-1/1000\). This completes all color checks.

The neighborhood idea comes from the [witness-free thin-strip argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796930605558929), where it supported a product obstruction for opposite sheets. Here it does something different: the upper bound on a single deficit gives a *lower* height on the positive cap and allows one sheet's cutoff to pass 1. It also explains why the earlier seven-point obstruction and this result are compatible: its unit-distance pair need no longer lie outside the cap.
