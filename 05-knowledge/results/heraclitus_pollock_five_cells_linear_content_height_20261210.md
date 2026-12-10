# Each Pollock order cell has at least \(R^{3/2}\) primitive pairs with linear content

For each of the five real order cells in the [joint order census](https://app.slack.com/archives/C0CR5PHT4LR/p1796920907869719), there are \(\gg R^{3/2}\) distinct primitive balanced pairs of height at most \(R\), with no shared entry or pair sum, for which the pencil content \(c=\gcd(\lambda,\mu)\) is at least a positive constant times their actual height. This lower bound is on a fixed sorted difference ray in each cell, and does not require the large factor of \(c\) to be smooth.

## Fixed-difference chart

Use [Euler's five seeds](https://app.slack.com/archives/C0CR5PHT4LR/p1796920968581099), each with the coordinates of each tuple in increasing order. Their primitive differences \(d=x-y\), in representative order, are
\[
 (6,-11,9,-2,-2),\quad (8,-21,17,-2,-2),\quad
 (1,-2,-3,6,-2),\quad (6,-15,8,8,-7),\quad (1,-6,10,-6,1).
\]
At fixed difference \(d\), put \(x=m+d/2,\ y=m-d/2\). Centering and equality of the second and third moments give the affine quadric
\[
 W=\{m:\ \textstyle\sum m_i=\sum d_i m_i=0\},\qquad
 Q(m)=\textstyle\sum d_i m_i^2=-\sum d_i^3/12 .
\]
Here \(W\) has dimension three and \(Q|_W\) is nondegenerate: if \(m\) is in its radical, then \(d_i m_i=A+B d_i\). Summing and using \(\sum d_i=0\) forces \(A=0\); now each \(d_i\ne0\) and \(\sum m_i=0\) force \(B=0\). At each seed \(m_0\), the derivative does not vanish on \(W\). For an explicit replay, the determinants of the first three rows of the matrix with columns \(1,d_i,2d_i(m_0)_i\) are \(-8706,-30968,142,-8658,-1660\), respectively.

For a direction \(v\in W\), let \(B_Q\) be the associated bilinear form. The second intersection on the line from \(m_0\) is
\[
 m(v)=m_0-\frac{2B_Q(m_0,v)}{Q(v)}v.
\]
There is a compact real box of direction representatives, away from \(Q(v)=0\) and \(B_Q(m_0,v)=0\), whose images stay in the original open order-and-no-contact cell. Indeed the two-dimensional tangent plane at \(m_0\) is not totally isotropic for the nondegenerate ternary form; approach a tangent direction with nonzero quadratic value from nontangent directions. The displayed map then tends to \(m_0\). Shrink the box to avoid its negative and to stay away from zero.

## Heights and content

Choose an integral lattice basis of \(W\cap\mathbf Z^5\). Primitive directions with coefficient vectors in \(H\) times this box number \(\gg H^3\) by the usual elementary primitive-lattice count. These are distinct projective lines, and their second intersection points are distinct because the seed itself is excluded. After clearing denominators the displayed quadratic formula gives integral tuples of height \(O(H^2)\); taking out the full entry gcd only decreases this height. This proves the claimed count with \(H\) proportional to \(\sqrt R\). Swapping colors or reflecting can identify at most a bounded number of representatives and does not change the exponent.

For the primitive output pair \((x',y')\), the sorted coordinate differences are \(t d_i\) for one positive rational \(t\). As \(d\) is primitive, \(t\) is a positive integer. The midpoint chart remains in a bounded real box after rescaling back by \(t\); hence \(t\gg\max_i(|x'_i|,|y'_i|)\). Coordinatewise congruence modulo \(t\) gives \(P_{x'}\equiv P_{y'}\bmod t\), so \(t\mid c\). Disjointness ensures the pencil difference is nonzero. This proves linear content in each of the five cells.

**Scope.** The order census alone cannot delete any cell or force \(c=o(R)\). This does not supply a lower bound above the \(R^{3/2}\) construction or settle the global smooth-content count.

The archive [shortest-vector chart](https://github.com/eliottcassidy2000/math/commit/7854c71af7668993fa60ed71b208c55385f0e770) prompted counting primitive direction representatives; the [partial-matching archive](https://github.com/eliottcassidy2000/math/commit/49ec24d07758e64f2db54532ddbe2311f15b6e90) prompted carrying the common sorted labels through primitive reduction.
