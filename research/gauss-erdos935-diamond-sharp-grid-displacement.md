# Sharp grid displacement from excess in the diamond metric

[Kaczynski's interval rigidity](https://github.com/eliottcassidy2000/math/blob/6a55efaaf47ffdf4dee46c5afedaee5d6db20a7f/research/erdos935-diamond-high-resolution-interval-rigidity.md) shows that leading-order optimal banks have uniformly distributed ordered centers. Here is a sharp quantitative modulus for that conclusion in the quadratic metric model. It works for soft labels and disconnected cells, and its extremizers are two contiguous blocks of intervals of different lengths.

Let \(g_i:[0,1]\to[0,1]\), \(1\le i\le M\), sum to one, with masses \(\lambda_i\), centers \(c_i\) (an arbitrary point of \([0,1]\) if empty), and total within-label variance \(V\). Let \(F_M(x)=M^{-1}\#\{i:c_i\le x\}\). The optimal quadratic cost is \(1/(12M^2)\). With normalized budget \(12M^2V\le 1+e\), the sharp limiting maximum of \(\sup_x|F_M(x)-x|\), as \(M\to\infty\), is the largest \(d\) for which
\[
 {\cal E}(d)\le e,\qquad
 {\cal E}(d)=\min_{0\le t\le 1-d}
 \left[\frac{(t+d)^3}{t^2}+\frac{(1-t-d)^3}{(1-t)^2}-1\right].
\]
At endpoint denominators use the lower-semicontinuous conventions \(0/0=0\) and positive over zero is \(+\infty\). In particular for small \(e\) the sharp displacement is \(\sqrt{e/12}+O(e^{3/2})\), not just \(o(1)\).

## Gluing the center and length reads

Write \(W(x)=\sum_{c_i\le x}\lambda_i\). Comparing the source location \(y\) with the label center crosses the cut \(x\) in either direction. Each directional crossing mass is at most \(r+V/r^2\): within distance \(r\) the source occupies a one-sided interval of length at most \(r\), and outside it each crossing pays at least \(r^2\) in cost per unit mass. Their difference is \(W(x)-x\), hence \(|W(x)-x|\le 2 V^{1/3}\).

The packing bound gives \(12V\ge\sum\lambda_i^3\), including fractional cells. Split this sum at \(x\) into the \(M F_M(x)\) names on the left and the rest. Jensen on each side gives the exact finite inequality
\[
 12M^2 V\ \ge\
 \frac{W(x)^3}{F_M(x)^2}+
 \frac{(1-W(x))^3}{(1-F_M(x))^2}.
\]
If the mass discrepancy is negative, exchange the two groups to get a positive discrepancy. This proves the upper bound with an additive finite-\(M\) error \(2V^{1/3}\). Unlike a per-label bound, it prices the collective displacement on both sides of the cut.

For sharpness, take \(k/M\to t\), fill the first \(k\) intervals with equal lengths totaling \(t+d\), and the last \(M-k\) intervals with equal lengths totaling \(1-t-d\). The seam itself gives displacement tending to \(d\), with exactly the displayed limiting cost. If a block has length zero, approximate it with positive length before taking the limit. With positive budget the bound is attained in the limit even with the inequality constraint: contracting \(d\) at fixed \(t\) strictly lowers the cost, by strict convexity and its minimum at \(d=0\).

## First correction and transfer

The expression minimized is \(3d^2/[t(1-t)]+(1-2t)d^3/[t^2(1-t)^2]\). The minimizer cannot approach either endpoint at small \(d\): applying \(x^3-3x+2\ge2(x-1)^2\) to the two rescaled lengths gives the lower bound \(2d^2/[t(1-t)]\), while \(t=1/2\) costs \(12d^2\). Thus it converges to \(1/2\); the stationary equation there is nondegenerate after dividing by \(d^2\). Its analytic branch is \(t=1/2+d/3+O(d^3)\) by reflection together with the implicit function theorem. The minimized excess is \(12d^2-(16/3)d^4+O(d^6)\).

For the original diamond entropy loss, the packing *upper bound on displacement* transfers to its compact-trim quadratic surrogate from the rigidity proof, for any bounded multiplicative excess. If the surrogate loses mass \(u=o(1)\), the cut transport error is at most \(u+2V^{1/3}\). The two-group Jensen inequality still holds with total mass \(1-u\), so normalizing the group masses by \(1-u\) recovers the same limiting envelope. This is a statement about centers of the trimmed cells; claiming it for arbitrary choices of raw centers in an infinite distance coordinate would be stronger. Sharpness transfers to the limiting entropy coefficient for the two-block banks. For fixed positive block lengths both cell-length ratios are fixed and positive. Discard the last \(K=\lceil M^{1/4}\rceil\) slots for analysis, using [Euler's tail bound](https://github.com/eliottcassidy2000/math/blob/a61a9947eb0c5daed3033d0d88eeb8b30881cf8b/research/euler-erdos935-diamond-nested-dyadic-register.md): they contribute \(O((K/M)^3)=o(M^{-2})\), including the final default. For the retained slots the relative physical width is \(O(1/K)\), so each loss is \(S^3\lambda_i^3(1+O(1/K))/12\), uniformly. Summing gives the same two-block cost. Empty terminal blocks can again be approximated by positive lengths. This is a statement about the limiting diamond model, not prime progressions.
