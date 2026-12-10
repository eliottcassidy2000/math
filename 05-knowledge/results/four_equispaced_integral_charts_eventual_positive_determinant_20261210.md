# The eventual exact positive determinant on four equally spaced charts
December 10, 2026. The [three/four-chart calculation](three_four_integral_trace_charts_exact_positive_determinant_20261210.md) gives determinant 65 at spacing 2. For spacing \(s\) on \(0,s,2s,3s\), the leading-coefficient budget alone has order \(s^3\), but the actual minimum has order \(s^5\). For all sufficiently large integer \(s\), its exact value is
\[
 \boxed{(2s+1)(2s^3-s-1)(s-1)\sim4s^5.}
\]
The minimizers, up to signed reversal of the ordered chart values, have magnitudes \((2s+1,\,2s^3-s-1,\,1,\,s-1)\). No explicit threshold for the eventual statement is claimed.

Write the positive magnitudes of the alternating twist as \(a,b,c,d\), so its values are \((-a,b,-c,d)\). The determinant is \(abcd\). The exact Newton divisibilities are
\[
 s\mid a+b,\qquad
 2s^2\mid a+2b+c,\qquad
 6s^3\mid a+3b+3c+d.
\]
They also imply \(2s^2\mid b+2c+d\) and that all signed values are congruent modulo \(s\). The candidate in the box comes from the tuple \((2s+1,2s^3-s-1,1,s-1)\), which directly satisfies all three Newton divisibilities. In particular it at most costs \((4+o(1))s^5\).

## Exact regimes for any competitor on that scale

Consider any sequence \(s\to\infty\) with competing determinant \(O(s^5)\). The largest magnitude is at least \(3s^3/4\), by the third divisibility and positivity of its weighted sum. By reversing the tuple we may assume that maximum is either endpoint \(a\) or interior \(b\). The parameters below are positive integers uniformly bounded along such sequences; the boundedness follows from the product bound and the indicated orders of the individual factors.

**Endpoint maximum \(a\).** The adjacent second sum \(b+2c+d\ge2s^2\) forces another magnitude of order at least \(s^2\); then the remaining two are bounded by the product bound. Bounded magnitudes of opposite signs cannot be congruent as signed values modulo unbounded \(s\). So the \(s^2\) magnitude is \(c\), the bounded positive magnitudes satisfy \(b=d\), and the divisibilities give
\[
 c=j s^2-b,\qquad a=6h s^3-3j s^2-b.
\]
In this regime \(abcd/s^5=6h j b^2+o(1)\ge6+o(1)\).

**Interior maximum \(b\), nonzero contrast.** Put \(L=a-3c-2d\). The difference of the two second-sum conditions gives \(2s^2\mid L\). If \(L\ne0\), another magnitude is at least \(s^2/3\), and the other two are bounded. By the sign congruence the bounded two must be \(a=c\). Consequently
\[
 b=k s^2-a,\qquad d=j s^2-a,\qquad 3k+j=6h s .
\]
Here \(j\ge1\) is bounded and \(3\mid j\). With \(k=2hs-j/3\), the determinant ratio is \(2hj a^2+o(1)\ge6+o(1)\).

**Interior maximum \(b\), zero contrast.** Now \(a=3c+2d\), while \(c+d=w s\) for a positive integer \(w\) by sign congruence. Thus \(a\ge2ws\), and one of \(c,d\) is at least \(ws/2\). Since \(b\gg s^3\), the other is bounded and \(w=O(1)\). If \(c\) is the bounded one, the exact constraints give
\[
 a=2ws+c,\quad d=ws-c,\quad b=2h s^3-ws-c ,
\]
with \(h\ge1\). If \(d\) is the bounded one, they instead give \(a=3ws-d,\ c=ws-d,\ b=2h s^3-2ws+d\). To check these, substitute \(a=3c+2d,\ c+d=ws\) in the second and third differences, in either order. The leading determinant ratios are respectively \(4h w^2 c+o(1)\) and \(6h w^2 d+o(1)\).

Each displayed \(h\) is bounded since the largest magnitude is also \(O(s^3)\): in the first two cases another magnitude has size \(\gg s^2\); in the zero-contrast case the product of the two order-\(s\) magnitudes is \(\gg s^2\). The other named parameters are bounded for the same reason, with the positive leading terms controlling their integer multipliers. These estimates apply uniformly after restricting to a fixed \(O(s^5)\) product bound. Thus a competitor with ratio at most \(4+o(1)\) must eventually be in the first zero-contrast subcase, with \(h=w=c=1\): every other integer choice has a strictly higher leading constant. This reproduces the explicit tuple, proving the eventual exact value.

The extra cost over the leading coefficient comes from the second-difference conditions and the **one vanishing contrast** \(a-3c-2d\). Keeping that contrast separates the unique optimal regime from all other integral sign patterns.
