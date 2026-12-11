# An explicit tower cutoff for every ordinary Singer mark

December 11, 2026. [Euler's ordinary-prefix extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796950028427939) identifies the polynomial identities on the trace-zero Fermat curve, extending [the cubic Lucas classification](slack_seminar_erdos44_singer_cubic_lucas_classification_20261211.md). The same determinant gives a universal finite bound for each fixed **ordinary** mark outside those identities, even off the prescribed dilation grid. It is independent of the prime (except through which marks are identities).

Fix \(d=p^a d_0\), \(p\nmid d_0\). Assume a primitive Singer chart in characteristic \(p\) contains \(0,d,3d,e\), and the first three are distinct. If \(e\) is not an identity on the trace-zero Fermat curve, then
\[
 k\le \left\lfloor d_0(d+e)/3\right\rfloor,\qquad q=p^k .
\]
In particular a nonidentity fixed fourth ordinary mark cannot persist through a fixed-characteristic tower, rather than merely being avoidable in a growing prefix. The exceptional identities are exactly \(e=d,3d\) for \(p\ge5\), \(e=d(2^j-1)\) for \(p=2\), and \(e=d_0 3^j\) for \(p=3\) (positive marks).

**The degree of the marked point is forced.** Represent the primitive class by \(h\in K^\times\), \(K=\mathbb F_{q^3}\). Since the anchors are distinct, \(h^d\notin\mathbb F_q\), and the collinearity with its cube forces \(\operatorname{Tr}(h^d)=0\). Therefore the projective point
\[
 P=(h:h^q:h^{q^2})
\]
lies on the geometrically integral plane curve \(U^{d_0}+V^{d_0}+W^{d_0}=0\). It is smooth since \(p\nmid d_0\); when \(d_0=1\) it is a line. Its coordinates are already in \(\mathbb F_{p^{3k}}\), so its degree \(s\) over \(\mathbb F_p\) divides \(3k\). But the coordinate ratio \(h^q/h\) has order \(q^2+q+1\), because the map \(h\mapsto h^{q-1}\) identifies the projective quotient with the norm-one multiplicative subgroup. This ratio must lie in \(\mathbb F_{p^s}\), so \(s>2k\). The only divisor of \(3k\) that large is \(3k\) itself. In particular each permissible point consumes a full degree-\(3k\) Frobenius orbit.

**Count the intersection, not just its rational points.** Membership of \(e\) says that the determinant of the three columns \((1,T^d,T^e)\) evaluated at \(U,V,W\) is zero. This is a homogeneous polynomial of degree \(d+e\) over \(\mathbb F_p\). If it is not identically zero on the Fermat curve, the intersection is finite of degree at most \(d_0(d+e)\) by Bézout. It contains the entire Frobenius orbit of \(P\), which proves the cutoff.

For clarity, the identity list can also be checked directly: independent \(d_0\)-th-root rotations of \(U,V,W\) force \(d_0\mid e\). Put \(X=U^{d_0}=t,Y=V^{d_0}=1,Z=-t-1\), \(n=e/d_0\), \(s_0=p^a\). The determinant becomes
\((t+2)^{s_0}t^n+(-2t-1)^{s_0}+(t-1)^{s_0}(-t-1)^n\).
In characteristic two it reduces to \(t^{s_0+n}+1+(t+1)^{s_0+n}\), forcing \(s_0+n\) to be a power of two. In characteristic three it reduces up to a nonzero sign to \((t-1)^{s_0}[t^n+1+(-t-1)^n]\), forcing \(n\) to be a power of three. These binomial identity characterizations follow by removing Frobenius powers and looking at the nonzero linear coefficient unless the reduced exponent is one. In \(p\ge5\), whenever \(s_0>1\) and \(p\nmid n\), differentiating and evaluating at \(-2\) disproves the identity. Factor common Frobenius powers until \(s_0=1\), and use the already proved cubic coefficient classification.

This cutoff remains a scoped Singer result. It does not extend the separate even-order perfect-difference-set obstruction to odd non-Singer planes.
