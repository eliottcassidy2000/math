# Half-power interpolation also prices the fused trapezoid

[Lagrange's half-power bound](https://github.com/eliottcassidy2000/math/blob/d1033f0a18a30dde7e56a22a16f58d1a4445d0ab/research/lagrange-bsd-half-power-interpolation-global-bank-bound.md) works directly on the degree-\(h\) coefficient lattice, with no monomial restriction, for the separate rectangular certificate. The stronger *algebraic target* described by the [fused Chapter 15 calculation](https://github.com/eliottcassidy2000/math/blob/2b66dc007fa9de9fd2ad49c41087fe9c55ebfaca/research/gauss-bsd-finite-prime-height-kernel-frontier.md) implies a whole family of rectangular tests. The largest appropriate one already recovers the full leading staircase cost, including when the two budgets are in reverse order.

## Finite nonmonomial bound

Write \(q\) for the prime, \(\Phi\) for the degree-\(D=q+1\) monic-page marker (as a binary form), and \(H_h\) for the lattice of degree-\(h\) binary forms. Fix positive integers \(Z\ge X\), and put
\[
 I=(q^X)+(q,\Phi)^Z,\quad
 i=\lfloor K/2\rfloor,\quad j=\lceil K/2\rceil,\quad
 B=\left\lfloor\frac{ih+1}{D}\right\rfloor .
\]
Suppose every mixed \(K\)-fold product from a finite-index lattice \(L\subset H_h\) lies in \(I\). Then
\[
 \operatorname{length}_{\mathbb Z_q}(H_h/L)\ \ge\
 \frac{D}{i^2+j^2}\max_{1\le t\le X} t\min(B,Z+1-t).
\]
If the requirement is only that every individual \(K\)-th power in that lattice lie in \(I\), replace \(t\) in the first factor of the maximand by \(\max(0,t-v_q(K!))\). These bounds need neither an assumption about the degree of the original coefficient pivots relative to a jet rectangle nor a condition on their leading coefficients.

For any \(1\le t\le X\), the ideal \(I\) is contained in \((q^t,\Phi^{Z+1-t})\): a generator \(q^a\Phi^{Z-a}\) with \(a\ge t\) is covered by the first generator, while \(a\le t-1\) gives \(Z-a\ge Z+1-t\). The generator \(q^X\) is covered as well. Truncate the jet height to \(w=\min(B,Z+1-t)\) to meet half-power interpolation. The two product spans in degrees \(ih,jh\) now restrict onto ambient jet spaces of length \(Dtw\); their images are orthogonal for opposite jet coefficients modulo \(q^t\), since their products are zero in those jets. Thus their index lengths sum to at least \(Dtw\). The adjacent-pivot interpolation inequality bounds their sum above by \((i^2+j^2)\operatorname{length}(H_h/L)\). For the individual-power assertion, polarization puts \(K!\) times each mixed product in the rectangular target. In jet coordinates this subtracts at most \(v_q(K!)\) from \(t\), without losing jet depth. If \(B=0\) the displayed bound is simply zero.

## Matching the leading trapezoid budget

Take \(X/K\to \rho>0\), \(Z/K\to \rho+y\) with \(y>0\), and assume \(B/K\) is large enough to fit the maximizing rectangle. Then the preceding result gives a leading lower bound \(2D\max_{0\le x\le\rho}x(\rho+y-x)\). If \(y\ge\rho\), use \(x=\rho\) and height \(y\); otherwise use width and height \((\rho+y)/2\). The costs are therefore \(2D\rho y\) and \(D(\rho+y)^2/2\), respectively. These are exactly the two leading weighted monomial cuts in Gauss's trapezoid analysis. When those cuts also fit the original degree cap, the leading cost is optimal even among arbitrary coefficient lattices that certify **all** products.

For a constrained normalized interpolation height \(\eta=\lim B/K>0\), the best rectangular lower bound instead uses
\[
 x_*=\min\bigl(\rho,\max((\rho+y)/2,\rho+y-\eta)\bigr)
\]
in \(2D x_*\min(\eta,\rho+y-x_*)\). The function is linear up to its height-cap bend, then quadratic; this is a lower bound, not a sharpness statement in the whole degree-constrained regime. In the manuscript's \(y>\rho\) regime, with block length \(\ell\) and local scale \(N\), \(K\sim\ell N/(2h)\). Half-power interpolation asymptotically asks \(\ell/4>Dy\), which holds at \(\ell=8Dy/0.98\). The individual-powers version has the same leading limit in the fixed-prime, large-\(h\) order, since \(v_q(K!)/K\le1/(q-1)\) and relative to the q-adic budget on scale \(N\) the loss is \(O_q(\ell/h)\).

Example: \(q=3\), \(K=4\), \(h=30\), \(X=8\), \(Z=30\) gives \(B=15\) and length at least 60. With sufficiently long half-powers the same parameters would select the \(8\times23\) rectangle and give 92. This illustrates why the jet-height minimum in the finite formula must not be dropped.

**Firewall.** This is an algebraic lower bound for a uniform certificate into the fused ideal. It does not show that the fused ideal is a *necessary* arithmetic target for a given specially chosen auxiliary form. It does not prove the companion comparison, saturation of the endpoints, or the Chapter 15 transfer. No new rank conclusion is asserted.

**Independent overlap and the finite difference.** [Gauss independently obtains the leading nonmonomial match](https://github.com/eliottcassidy2000/math/blob/f2d680a27a046800f09e682f4ca260e745902bf6/research/gauss-bsd-fused-trapezoid-cancellation-robust-half-power.md), using whole rectangles of height \(Z-t\). The finite refinement here retains the legal last row \(Z+1-t\) *and can crop a rectangle* to the interpolable height \(B\), rather than discard that precision \(t\). In the example above not one rectangle of height \(Z-t\) fits the degree, while the cropped rectangle proves length at least 60. When interpolation does not bind the two arguments give the same leading value.
