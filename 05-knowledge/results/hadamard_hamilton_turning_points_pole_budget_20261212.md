# A pole budget for imbalanced Hamilton response

The fixed-type limiting Hamilton response, with normalized occupancy offset on the square-root scale, is a product over the distinct positive squared curl scales (s_j). Write (x=t^2), let (m_j) be the number of real rotation planes at scale (s_j), and let (\rho_j) be the total squared standardized offset in that eigenspace. Null directions do not enter. The logarithmic derivative is
$$
D(x)=\sum_j\left(\frac{2m_js_j}{1-s_j^2 x^2}-\frac{\rho_j s_j}{(1-s_jx)^2}\\right).
$$
This note uses the established differentiated local limit for physically lifting strict signs to finite type blow-ups. The bounds below concern the limiting curve, not a count of every stationary point in finite blow-ups.

## The number of displaced scales, not the total number of scales

Let (r>0) be the number of distinct scales and (k) the number of them with (\rho_j>0). On (0<x<1/\max_j s_j), (D) has at most (2k) zeros, counted with multiplicity. If the strongest scale is displaced, the bound is (2k-1). In particular these bounds hold on the physical interval (0<x<1).

**Proof.** The rational function has (r) simple negative poles with positive residues, since the negative-pole term is (m_j s_j/(1+s_j x)). On the positive side a pole is simple with negative residue if undisplaced, and double with negative leading coefficient if displaced. Thus the reduced denominator has degree (2r+k), while decay (D=O(x^{-2})) gives numerator degree at most (2r+k-2). The function is not identically zero, as its negative residues are nonzero.

Consecutive negative poles force (r-1) negative roots, by the signs (+\infty,-\infty) within each intervening gap. Between consecutive positive poles the sign just to the right of the left pole is always negative. If the right pole is undisplaced, the sign just to its left is positive. This spends another (r-k-I) roots outside the interval of interest, where I is 1 if the strongest scale is undisplaced and 0 otherwise. Subtraction gives the claimed bound. Notice that coincident spectral scales must be aggregated before applying it, and that the forced outside roots are counted in disjoint intervals.

The two-curl-scale strict (+,-,+) example in the seminar attains the (k=1) bound. This explains why adding arbitrarily many balanced planes cannot turn a single displaced scale into three changes of direction. A strict (+,-,+) or any other demonstrated finite sign pattern persists at fixed interior samples by differentiated convergence; the upper bound for the limit alone does not rule out extra close finite-size stationary points.

## Exact threshold in the single-displaced-scale case

If all displaced mass (\rho) belongs to scale (s>0), divide (D(x)) by the strictly positive (s/(1-sx)^2). Its sign is the sign of (G(x)-\rho), where
$$
G(x)=\sum_j \frac{2 m_j s_j}{s}\frac{(1-sx)^2}{1-s_j^2x^2}.
$$
This is a *strictly convex* threshold curve, since for every (a>0)
$$
\frac{(1-sx)^2}{1-a^2x^2}
=-\frac{s^2}{a^2}
+\frac{(1-s/a)^2}{2(1-ax)}
+\frac{(1+s/a)^2}{2(1+ax)}.
$$
The reciprocal terms have positive second derivatives and the last coefficient is always positive. Also (G'(0)=-4\sum_j m_js_j<0). If (G'(1)\le0), the threshold strictly decreases on the physical interior. Otherwise it has a unique interior minimizer (x_*). Exactly two interior simple turning points occur iff (G(x_*)<\rho<\min(G(0),G(1))); equality with the minimum gives a tangency, not a sign reversal. The remaining cases are read from the two monotone sides. In particular a displaced scale (s\ge(\max_j s_j)^2) precludes an interior minimum: the derivative of each ratio before the positive prefactor has sign (s_j^2 x-s).

The spectral dictionary here separates poles introduced by the balanced geometry from pole order changed by the offset. Only the latter can increase the turning-point budget, even though both contribute to the response.
