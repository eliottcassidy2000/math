# The near-full Smith repair sites retain a marked backward carry

December 10, 2026. Extends the [two endpoint Poisson laws](affine_smith_endpoint_simplex_cap_crossover_20261210.md) by recovering information inside each surviving site: overshoot, extreme coordinates, and the first nonzero backward carry. This is a digit/Smith result, not an Artin holomorphy proof.

## The marked law

Fix a prime \(p\) and integer \(h\ge1\), and let \(d\to\infty\). Choose integer \(s\) and extension degree \(t\) with
\[
 d/(p^h s)-\log d\to c\in\mathbb R,\qquad
 t V_d(s)\to a\in(0,\infty),
\]
where \(V_d(s)\) is clipped simplex volume, as in the earlier endpoint law. Write \(U_{ij}\) for the complementary base-\(p\) cyclic fraction in coordinate \(i\) and rotation \(j\), oriented so \(pU_{ij}=b_{ij}+U_{i,j-1}\) with leading digit \(b_{ij}\). Put \(D_j=\sum_i U_{ij}\). For every rare site \(j\) with \(D_j<s\), keep the marks
\[
 H_j=d(1-D_j/s),\qquad
 \Xi_j=\sum_{i=1}^d\delta_{dU_{ij}/s-\log d}.
\]
The sites \(j/t\) converge to a rate-\(a\) Poisson process on the unit circle. Each site independently carries a rate-one exponential \(H\) and a Poisson point process \(\Xi\) of intensity \(e^{-x}\,dx\), independent of \(H\). This includes joint convergence of extreme-coordinate counts above finitely many fixed cut levels, not only the largest coordinate. For \(h=0\), at the cap crossover \(d/s-\log d\to c\), the same statement holds except that \(\Xi\) is restricted to \((-\infty,c)\). In both cases \(a\) is defined using the clipped volume. These conclusions persist conditional on a fixed nonzero subfield-degree residue modulo \(p^m-1\) for fixed \(m\mid t\).

For \(h\ge1\), with probability tending to one, *every* repair site in the entire circle satisfies
\[
 D_{j-\ell}=p^\ell D_j\quad(0\le\ell<h),\qquad
 D_{j-h}=p^hD_j-B_j.
\]
Here \(B_j=\#\{i:U_{ij}\ge p^{-h}\}\) converges as a mark to \(\operatorname{Poisson}(e^{-c})\), independently of \(H\). Thus the first \(h-1\) backward steps are exact multiplications at all surviving sites; at the \(h\)-th step the law of the missing additive carry is explicit. If \(B_j=0\) the run of exact multiplications lasts longer. The probability that at least one repair site has its first nonzero backward carry exactly at depth \(h\) tends to
\[
 1-\exp[-a(1-e^{-e^{-c}})].
\]

## 1. One site: translations price extreme directions and overshoot together

Use the uniform law on the unrestricted simplex \(\sum_i u_i<s,\ u_i\ge0\). For distinct coordinates \(i_1,\ldots,i_k\) and fixed real \(x_1,\ldots,x_k\), subtract \((s/d)(\log d+x_\nu)\) from coordinate \(i_\nu\). Incorporating \(H>y\) (\(y\ge0\)) at the same time leaves a simplex scaled by
\[
 \left(1-\frac{y+k\log d+\sum_\nu x_\nu}{d}\right)_+.
\]
Its volume ratio is the \(d\)-th power of that expression. Multiplication by \((d)_k\) gives the limit \(e^{-y-\sum_\nu x_\nu}\). Subtracting upper-end thresholds gives the same mixed factorial moment calculation for counts in any finite family of disjoint intervals bounded below. These identities imply the product exponential/Poisson law: for example condition on \(H>y\), divide by \((1-y/d)^d\), and the mixed factorial moments are those of the independent Poisson counts. All moments used for each finite family are uniformly bounded in any fixed order by the same translation bound; the Poisson joint law is moment-determinate. The marginal tail of \(H\) tends to \(e^{-y}\), which yields independence.

When \(h\ge1\), the simplex cap \(u_i=1\) loses mass at most \(d(1-1/s)_+^d=o(1)\). When \(h=0\), clipping conditions on no point above \(d/s-\log d\), an event of limiting probability \(e^{-e^{-c}}>0\). The limiting Poisson process has no atom at \(c\); independent increments give exactly its restriction below \(c\), with no change to the overshoot law.

## 2. Transfer to the whole circle

Truncate to \(L=\lceil4\log_p d\rceil\) leading digits in each rotated fraction. A coupling with continuous independent uniforms at any one site has coordinate errors \(O(p^{-L})\) deterministically, so on the hit event it moves \(H\) by \(O(d^2p^{-L}/s)=o(1)\) and each extreme-coordinate location by \(O(dp^{-L}/s)=o(1)\). The parent endpoint proof bounds the probability of changing hit status by \(o(V_d(s))\) using scaled clipped volumes. By the one-site law and the absence of limit atoms at finite mark thresholds, the probability of changing any specified finite list of mark tests is likewise \(o(V_d(s))\); only neighborhoods of the thresholds can change the report. Over all \(t\) sites, the test discrepancies have probability \(o(1)\).

A pair of nearby truncated hit windows incurs the same fresh leading column charge \(e^{-\Omega_p(d)}\) as for unmarked hits: its \(d\) fresh digits must sum to at most \(p(s+O(dp^{-L}))=o(d)\). Marks only restrict these events further. Consequently the independent blocks of length \(d^2\), separated by \(L\) discarded positions, have at most one hit per block with probability \(1-o(1)\) in aggregate. For finitely many disjoint spatial arcs and mark cells with null boundaries, their joint generating function is the product over blocks of \(1+\sum_\nu (z_\nu-1)P(\text{cell }\nu\text{ in block})\), up to \(o(1)\). The sums of probabilities tend to rate \(a\) times arc length times limiting mark mass, and maximal block probability tends to zero. This proves the assertion for the marked process. The fixed subfield residue remains independent by deleting windows touching one prescribed raw column, then mixing its \(d\) independent digits modulo \(p^m-1\); nothing in the argument requires a mark to be one-dimensional.

## 3. Reading the actual carry

Among hit sites the limiting mark count at the moving threshold \(d/(p^hs)-\log d\to c\) gives \(B_j\). The unrestricted simplex probability that any coordinate is at least \(2p^{-h}\), conditional on a hit up to \(o(1)\), is bounded by
\[
 d(1-2p^{-h}/s)_+^d=o(1).
\]
The same estimate with a small truncation correction applies on the discrete circle; multiplying the single-site conditional probability by the bounded expected number of hits still gives \(o(1)\). Thus for every hit, all complementary digits preceding the \(h\)-th are zero (since \(p^{-(h-1)}\ge2p^{-h}\)) and every \(h\)-th digit is 0 or 1. The exact circular recurrence therefore gives the two backward identities, not an approximate carry model. The total \(h\)-th depth carry over repair sites has limiting generating function \(\exp(a[\exp(e^{-c}(z-1))-1])\): a Poisson number of sites, each with its own Poisson carry. Forgetting the inner marks would reduce this law incorrectly to a single Poisson random variable.
