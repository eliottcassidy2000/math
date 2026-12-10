# Uniform anchored Borsuk covers in higher dimensions without an apex witness

**Proved.** Let \(X\subset\mathbb R^d\) have diameter at most one and contain \(d\) vertices of a unit regular simplex. Suppose each point is at distance one from all but at most \(k\) of those anchors. There is a uniform \(d+1\)-piece cover, with all squared diameters bounded strictly below one by a constant depending only on \(d,k\), in either of these ranges:
1. \(k=2\) and \(d\ge4\);
2. \(k\ge2\) and \(d\ge1024 k^6\).

This extends the [four-dimensional two-contact result](borsuk_tetrahedron_two_contact_full_20261210.md) and closes the compact accumulating-anchor case for two missed contacts in higher dimensions. The bound also allows an unbounded number of missed contacts of order \(d^{1/6}\) without a witness. It is an anchored statement, not unrestricted Borsuk.

## The two covers and the inequalities they need

Use \(\delta_i=1-|x-v_i|^2\), \(s=\sum_i\delta_i\), and signed normal height \(z\). The simplex frame calculation gives
\[
 |x-y|^2=1+(1-s)(1-t)/d-\delta\cdot\epsilon-2zw,\qquad
 z^2=(d+1-2s+s^2)/(2d)-\|\delta\|^2/2 .
\]
In particular for
\[
 U(s)^2=\frac{1-s^2/k}{2}+\frac{(1-s)^2}{2d},
 \qquad L(s)^2=\frac{1-s^2}{2}+\frac{(1-s)^2}{2d}\quad(s\le1)
\]
we have \(|z|\le U(s)\) and \(|z|\ge L(s)\) when \(s\le1\). Here and below \(U\) is used on its nonnegative range. It is decreasing there for \(d\ge k\), and the actual mass is at most \(k\) since there are at most \(k\) positive deficits, each at most 1.

Put the anchors aside until the end. A site color assigns a nonanchor to one of its largest deficits, which is at least \(s/k\). Two points in that color have \(\delta\cdot\epsilon\ge st/k^2\ge st/d\). The anchor's own squared distance is at most \(1-s/k\) to its assigned points; a positive cutoff on assigned masses therefore lets us attach every anchor harmlessly.

**Low witness cover.** Suppose a witness of mass \(a\le A\) exists and use the cap \(s\le b<1\) as the extra color. Orient its height \(z_0>0\). If
\[
                 2L(A)L(b)>Ab
\]
then every cap point has the positive sign: a negative point satisfies
\(2z_0|w|\le\delta_0\cdot\epsilon+(1-a)(t-1)/d\), whose right side is at most \(Ab\) in the cap. The same-sign cap has a uniform gap since \(2zw\ge \sqrt{(1-s)(1-t)}\) and \((1-s)(1-t)/d\le \sqrt{(1-s)(1-t)}/d\). Outside the cap use the site colors. If \(b>1/2\), same-sign pairs have a gap at least \((2b-1)/d\).

For an opposite-sign site pair, write \(s,z\) for the positive point, \(t,w\) for the negative one, and \(E=\max\epsilon_i\). Then the witness bound is at most \(aE+(1-a)(t-1)/d\), while the same site gives \(\delta\cdot\epsilon\ge sE/k\). Take \(R_0\ge U(b)/L(A)\). Replacing \(z/z_0\) by \(R_0\) in the witness bound is safe because its upper bracket is nonnegative for this point. Replacing \(a\) by \(A\) is safe because \(E-(t-1)/d\ge0\). If \(R_0 A<b/k\), the coefficient of \(E\) is negative, so use \(E\ge t/k\); after that the bound decreases in \(s\) since \(d\ge k^2\). Substituting \(s=b\) gives
\[
      |x-y|^2-1\ \le\
       \frac{[R_0(1-A)-(1-b)](t-1)}d
                  +\left(\frac{R_0 A}{k}-\frac{b}{k^2}\right)t. \tag{1}
\]
Any strict negative bound on the two endpoints of a containing mass interval suffices.

**High minimum cover.** When all nonanchor masses are at least \(A>0\), put only negative points with \(|z|>h(s)\) into the extra color, using
\[
 V(t)=A+t-1+(d/k^2-1)At,\qquad
 h(t)=\frac{\rho V(t)_+}{2d\,U(A)},\qquad0<\rho<1.
\]
Use site colors for everything else. In an opposite-sign site pair, the positive point's height is \(\le U(A)\) and its mass is \(\ge A\), so
\[
                 |x-y|^2-1\le -V(t)/d+2U(A)|w|.
\]
It is therefore enough that negative points outside the height cap have \(V(t)\) bounded positively away from zero. Same-sign site pairs with \(s+t\ge1+A/2\) have a gap \(A/(2d)\); otherwise both masses are at most \(1-A/2\), and their geometric lower height gives a gap as in the low cap.

The high cover also works on the extra color under two simple checks. First its points must have height bounded away from zero; then two masses at most 1 are safe because \(L(s)^2\ge(1-s)^2/2\), and masses straddling 1 are safe by the nonpositive mass product term. Second choose a test mass \(T_*\ge\sqrt k\) with
\[
                  \rho V(T_*)>(T_*-1)\sqrt{2d}\,U(A). \tag{2}
\]
At \(T_*\) this gives \(h(T_*)>(T_*-1)/\sqrt{2d}\ge U(T_*)\), using \(2dU(T_*)^2=d(1-T_*^2/k)+(T_*-1)^2\). If \(T_*\) is already beyond the actual range, no comparison with a real height there is needed. By monotonicity no cap point exceeds \(T_*\). For \(1\le s,t\le T_*\), \((s-1)/V(s)\) is increasing (its derivative has numerator \(V(1)=dA/k^2>0\)), so
\[
 2h(s)h(t)-(s-1)(t-1)/d\ge
 \frac{V(s)V(t)}d
 \left(\frac{\rho^2}{2d\,U(A)^2}
              -\frac{(T_*-1)^2}{V(T_*)^2}\right)>0.
\]
The gap is uniform since \(V(s),V(t)\ge V(1)>0\).

## Parameters for two missed contacts

Use the prior four-dimensional argument for \(d=4\). For \(d\ge5,k=2\), all actual masses are \(<29/20\), since \(U_{d,2}(s)^2\le U_{4,2}(s)^2\) and the latter's nonnegative range ends at \(\sqrt6-1\).

In the low cover use \(A=9/20,\ b=89/100,\ R_0=22/25\). For all \(d\ge5\), \(2L(A)L(b)\ge \sqrt{(1-A^2)(1-b^2)}>Ab\). Also
\[
  \frac{U(b)^2}{L(A)^2}\le
           \frac{1-b^2/2}{1-A^2}<R_0^2,
\]
since the fractional correction from the \(1/d\) term in the numerator is smaller than that in the denominator. The coefficient condition \(R_0A<b/2\) holds. At \(t=0\), (1) is at most \(-187/(500d)\); at \(t=29/20\) it is at most \(-373/200000\) (worst at \(d=5\)). These are strictly negative.

Use the high cover with the same \(A\), \(\rho=19/20\), and \(T_*=17/12\). The inequality (2) follows by squaring: writing \(x=d-5\ge0\),
\[
 V(T_*)=197/192+(51/320)x,\qquad
 2d\,U(A)^2=3837/800+(719/800)x.
\]
The constant, linear, and quadratic coefficients of the squared left minus right side of (2) are all positive. For \(t\le3/4\) one has \(h(t)<1/8<L(3/4)\), using \(U(A)>2/3\) and \(V(3/4)/d\le(1/5)/5+27/320\). Thus a negative point outside the cap must have \(t>3/4\), where \(V(t)>1/5\). Every cap point has height bounded away from zero: for \(s\le3/4\) use \(L(3/4)>1/8\) and otherwise use \(h(3/4)>0\). The conditions of the high cover hold.

## Parameters for a growing number of missed contacts

Assume \(d\ge1024 k^6\). In the low cover use \(A=1/(4k)\), \(b=3/4\), \(R_0=1\). The cap inequality follows from \(L(s)^2\ge(1-s^2)/2\); \(U(b)\le L(A)\) because \(b^2/k\ge A^2\) and \(1-b\le1-A\). Also \(A<b/k\). Formula (1) becomes
\[
                   \frac{(b-A)(t-1)}d-\frac{t}{2k^2}.
\]
It is negative uniformly for \(0\le t\le k\): before 1 both contributions have the negative sign with no common zero, and for \(t\ge1\) use \(d\ge2k^2\) and \(b-A<3/4\).

For the high cover take \(\rho=1/2\), \(T_*=\sqrt k\), and the same \(A\). Then \(V(A)\ge -1+d/(32k^4)>0\) by \(d\ge2k^2\). This supplies both the positive mixed-sign margin outside the cap and the uniform minimum height inside it. Finally \(V(\sqrt k)\ge d/(8 k^{5/2})\) and \(U(A)<1\), so (2) holds since \(d/(16 k^{5/2})>\sqrt{2dk}\). This completes both ranges. As before, a uniform gap also survives sufficiently small perturbations of the anchored simplex and of the required contacts by Hausdorff compactness.

The [rational replay](../../04-computation/verify_borsuk_higher_dim_two_cover_20261210.js) checks the numerical comparisons for the two-contact parameters and representative growing-sparsity inputs.

The closest earlier input is the [near-apex cover with up to \(\lfloor\sqrt d\rfloor\) missed contacts](https://app.slack.com/archives/C0CR5PHT4LR/p1796930553032019), which needs a small witness in every dimension; the full result here trades the allowed missed-contact count for removal of that witness. Archive transfers: [monotone inverse cutoffs](https://github.com/eliottcassidy2000/math/commit/70a6809847b098f41d4da9296a807cbeb47e5c25) suggested solving the height barrier at its unique ratio boundary; [Collatz's moving ballot barrier](https://github.com/eliottcassidy2000/math/commit/d72161a941a5192bad9791a694edefc3f214036b) suggested scaling the site budget with the dimension; [harmonic Dixon cancellation](https://github.com/eliottcassidy2000/math/commit/4d4eb7a2877c83183ebd3dbe131ae4c438af9efb) suggested retaining the mass-dependent coefficient through the last comparison.
