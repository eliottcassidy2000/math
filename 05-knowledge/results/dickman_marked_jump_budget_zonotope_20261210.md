# The marked jump budget is a zonotope, with a mixed facet at four views

December 10, 2026. Refines the unknown \(O(dq)\) tolerances in the [algebraic arrow clock](dickman_time_arrow_algebraic_marked_clocks_20261210.md) and [totient-convergent crossover](https://github.com/eliottcassidy2000/math/commit/fdb4dd4ac321641c2e049ccf2796b9c2fb7beafc). The [adaptive quadratic threshold](dickman_adaptive_quadratic_clock_threshold_20261210.md) is a finite-count boundary effect, whereas the theorem here isolates the exact large-count interior. There is already a four-view constraint that does not reduce to the three natural pairwise discrepancy bounds.

## Statement

Observe the forward and reversed stationary Dickman path on fixed marked gaps \(h_j=c_jd\), \(j=1,\dots,m\), with \(c_j>0\), \(c_1=1\), and \(d\downarrow0\). Prescribe positive total jump counts \(N_j=k_j+\ell_j\) for each of the two competing explanations combined. Put \(q=N_1\to\infty\) and define normalized discrepancies
\[
 x_j=\frac{N_j-c_jq}{dc_jq},\qquad j=2,\ldots,m.
\]
There is an explicit symmetric zonotope \(Z_{\mathbf c}\) governing packets with \(k_j,\ell_j\ge1\). Necessity puts \(x=(x_2,\ldots,x_m)\) within \(O_{\mathbf c}(d)\) of it. Conversely, any compact subset of its interior is feasible for all sufficiently small d and sufficiently large q, with positive transition densities in each explanation on the same open cube. No restriction on whether \(dq\) vanishes is needed in that converse. On the boundary, further finite-size tests can matter.

The zonotope is the image of independent intervals:
\[
 x_j=\tau+2\sum_{2\le i<j}\delta_i+\delta_j+b_j,\qquad
 |\tau|\le1,\quad |\delta_i|\le c_i/2,\quad |b_i|\le c_i/2.
\]
For two gaps \(1,\alpha\), it reduces to the exact interior band
\[
 |N_2-\alpha q|<\alpha(1+\alpha)dq .
\]
The strict inequality here means a fixed interior margin in the normalized variable, not a claim uniform up to the boundary. It replaces the unknown constants on admissibility of a large convergent denominator with an explicit critical coefficient.

## Derivation and sufficiency

Use \(H_j\) for the observed heights. On a common exact packet all jumps can be taken positive in both explanations (the zero-jump sheets have competing mass zero). On edge j let A and B be the two innovation sums, so
\[
 A=H_j-e^{-h_j}H_{j-1},\ B=H_{j-1}-e^{-h_j}H_j,
 \quad e^{-h_j}k_j\le A\le k_j,\quad e^{-h_j}\ell_j\le B\le\ell_j .
\]
As before, \(H_0=q/(2d)+O(q)\), all heights have relative differences \(O(d)\), and \(N_j=c_jq(1+O(d))\). Write \(H_j=q/(2d)+qy_j\). Then \(\delta_j=y_j-y_{j-1}\) obeys \(|\delta_j|\le c_j/2+O(d)\), by subtracting A and B. Adding, one finds
\[
 A+B=c_j q+dq\big(c_j(y_{j-1}+y_j)-c_j^2/2\big)+O(d^2q),
 \quad -c_j^2+O(d)\le (A+B-N_j)/(dq)\le0 .
\]
It follows that \(x_j=y_{j-1}+y_j+b_j+O(d)\) with \(|b_j|\le c_j/2\). At edge one \(x_1=0\), so \(2y_0=-\delta_1-b_1+O(d)\). Substitution gives the zonotope with the shared coordinate \(\tau=\delta_1-b_1\) in \([-1,1]+O(d)\). Clipping the finitely many variables gives the \(O(d)\) distance bound.

For sufficiency every point in the interior has a preimage with strict box margins: the image is full-dimensional, centered and convex, so a point in a fixed compact interior subset can be written as \((1-\eta)\) times a point of the image, for some uniform \(\eta>0\). Split \(\tau=\delta_1-b_1\) with both coordinates strict, and take \(2y_0=-\delta_1-b_1\), \(y_j=y_{j-1}+\delta_j\). On each edge choose \(k_j\) the nearest integer to \(N_j/2+q\delta_j\), and \(\ell_j=N_j-k_j\). Strictness gives both counts \(\gg q\). Define
\[
 E_j=-c_j^2/2-c_j b_j \in(-c_j^2,0).
\]
Split \(E_j=A_j'+B_j'\), where
\(A_j'\in(-c_j(c_j/2+\delta_j),0)\) and
\(B_j'\in(-c_j(c_j/2-\delta_j),0)\), strictly. This is possible since the two lengths sum to \(c_j^2\). Now start at \(H_0=q/(2d)+qy_0\) and choose actual differences
\[
 H_j-H_{j-1}=k_j-N_j/2+dq\,t_j,\qquad
 2t_j=A_j'-B_j'+c_j\delta_j .
\]
The normalized heights differ from the target \(y_j\) by \(O(d+1/q)\), so the total innovation has \((A+B-N_j)/(dq)=E_j+O(d+1/q)\). The formula for the actual difference makes \((A-B-(k_j-\ell_j))/(dq)=A_j'-B_j'+O(d+1/q)\), since \(A-B=(1+e^{-h_j})(H_j-H_{j-1})\). Thus the two innovations are separately strict, at distances \(\gg dq\) from their respective endpoints. This also permits a common observation cube of radius \(\gg dq\). Crucially the integer rounding is absorbed into the *actual* height differences before taking this expansion; it does not cost an error \(1/(dq)\).

## Four views: an explicit extra facet

For gaps \(1,\alpha,\beta\), let the two normalized discrepancies be \(x,y\). The independent interval generators are along \((1,1),(1,2),(1,0),(0,1)\): from \(\tau,\delta_2,b_2,\delta_3+b_3\), respectively. The four pairs of facets are
\[
 |x|\le1+\alpha,\quad |y|\le1+\alpha+\beta,\quad
 |y-x|\le\alpha+\beta,\quad |y-2x|\le1+\alpha+\beta .
\]
Each is found by taking the support function in a normal perpendicular to one of those four generator directions; these are all directions of the edges of the polygon. For \(\alpha=\beta=1\), the point \((1.9,0)\) passes the first three bounds strictly but fails the last. Thus individual coordinate budgets and their ordinary pairwise difference still miss a mixed constraint produced by the shared middle height. This is a concrete geometric distinction between a list of tolerances and the actual collection of realizable jump packets. No claim is made that this exact-view geometry survives polynomial measurement noise.
