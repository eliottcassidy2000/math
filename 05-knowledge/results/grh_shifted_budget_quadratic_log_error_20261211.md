# A one-sided root reflection restores the shifted GRH budget at quadratic-log scale

**Proved.** For the safe algebraic four-box windows, the two-term absolute spectral optimum persists uniformly for the full bounded unweighting-shift supremum provided
\[
                     L^2\log(1/L)\,\Lambda=o(1),
  \qquad \Lambda=\log(1/L)+\sum_\chi w_\chi\log(q_\chi/(2\pi)).
\]
Here \(L\) is log width, \(w_\chi\) are the normalized positive weights of an arbitrary finite primitive-character mixture that can vary with \(L\), and \(e^L\) is algebraic. This extends the [unshifted prime-free law](grh_prime_free_spectral_sampling_second_order_20261211.md) to a full shifted-budget regime just short of that law's \(L^2\Lambda=o(1)\) range. As before the optimum is \(\Lambda J_*+H_*+o(1)\) in the \(\pi L^2/W\) normalization. It is not a GRH proof or an estimate for signed zero cancellation.

## 1. Inward reflection is one-sided even off the unit circle

Let \(P_0\) be the raw grid polynomial from a symmetric real log profile and \(P\) its reflected polynomial, replacing every exterior root \(\alpha\) by \(\beta=1/\overline\alpha\) and scaling the leading coefficient by \(|\alpha|\). Then the circle moduli agree. More importantly, for \(0<r\le1\) and \(|z|=1\),
\[
                              |P(rz)|\le |P_0(rz)|.
\]
In one reflected pair,
\[
  |rz-\beta|^2-|\beta|^2|rz-\alpha|^2
                        =(1-|\beta|^2)(r^2-1)\le0.
\]
Unchanged factors cancel. Translating the grid to the center multiplies both moduli by the same radial factor, so the comparison persists after centering. The needed exponential unweighting \(e^{-uLt}\), \(0\le u\le1\), moves in this **inward** direction for the chosen grid variable \(z=e^{-iy/P}\). There is no assertion in the outward direction.

For the shifted window built with exponential boxes, the box factors now have tilts changed by a bounded amount in physical coordinates. On their short width these remain \(O(L/P)\) in the dimensionless parameter. Centered box mass ratios are \(1+O(L^2/P^2)\) under the shift, and the [quadratic product-modulus estimate](grh_growing_conductor_two_term_uniform_20261211.md) remains uniform. One may therefore compare with the raw symmetric, ordinary-box profile shifted by \(e^{-uLt}\), incurring a pointwise upper error bounded by
\[
                 C L^2P^{-2}(1+|y|/P)^{-4}
\]
before the scaled differential factor. Here the complex-shift modulus of the raw grid is uniformly bounded by its original coefficient variation times a bounded shift factor. If using nonnegative rather than centered log coordinates, the common outer factor \(e^{-uL/2}\) only decreases the actual upper budget. This is the unweighting of a fixed mass-one window, not a new mass renormalization for each \(u\).

## 2. A real-variable angular identity controls the shifted cusp

For the real even raw ordinary-box transform \(F_0\), let \(f(z)=z F_0(z)\) and \(\epsilon=uL\). This incorporates \(|y-i\epsilon|\) in the differential factor exactly. The same fixed-support reproduction estimates give \(\|f'\|_1+\|f''\|_1=O(1)\) and a uniform \(L^1\) bound on \(f''\) on horizontal lines \(|\Im z|\le L\), for these near-optimal profiles. Since \(f,f'\) are real on the axis, complex Taylor bounds the \(L^1\) difference between \(f(y-i\epsilon)\) and \(f(y)-i\epsilon f'(y)\) by \(O(\epsilon^2)\).

For real \(a,b\) one has the exact angular identity
\[
       \sqrt{a^2+b^2}
         =\int_{\mathbb R}|a+bt|\,\frac{dt}{2(1+t^2)^{3/2}}.
\]
Use \(a=f(y)\), \(b=\epsilon f'(y)\), and integrate in \(y\). For \(|t|\le1/\epsilon\), compare the linear expression with \(f(y+\epsilon t)\). Translation preserves its \(L^1\) norm and the Taylor error is at most \(O(\epsilon^2 t^2)\|f''\|_1\). Its average under this density costs \(O(\epsilon^2\log(2/\epsilon))\). For the omitted tail use \(\|f\|_1+\epsilon |t|\|f'\|_1\), which costs \(O(\epsilon^2)\). Adding the complex Taylor error gives
\[
                    \int_{\mathbb R}|f(y-i\epsilon)|\,dy
                          \le \int_{\mathbb R}|f(y)|\,dy
                                     +O(\epsilon^2\log(2/\epsilon)).
\]
The logarithmic moment changes by \(O(\epsilon)\), which is enough: use the weighted \(L^1\) derivative bound for positive log weight, and a uniform near-zero derivative bound for its integrable negative part.

A simple real zero of a fixed \(f\) can in fact contribute a gain of order \(\epsilon^2\log(1/\epsilon)\) under imaginary shift. On an interval about the zero, factor out the linear term and integrate \(\sqrt{y^2+\epsilon^2}-|y|\); the remaining nonvanishing factor changes in modulus only quadratically. Thus one should not expect a no-log bound for every symmetric raw profile. This observation is not a necessary conductor threshold for optimized reflected windows.

## 3. Apply the prime-free sandwich uniformly to the shifted raw profile

The prime-free sampling proof applies to the amplitude \(w_\epsilon(y)=|f(y-i\epsilon)|\) as well. The required second-derivative measure bound does not require \(f(y-i\epsilon)\) to be real. In fact for a smooth complex \(g\), the second derivative of \(\sqrt{|g|^2+\eta^2}\) is the sum of \(\Re(\overline g g'')/\sqrt{|g|^2+\eta^2}\) and a nonnegative curvature term by Cauchy–Schwarz. Testing first against cutoffs, then against \(\log(2+|y|)\) with cutoffs and integrating by parts once, bounds the total and weighted variation in terms of the corresponding \(L^1\) norms of \(g',g''\). Letting \(\eta\downarrow0\) gives exactly the distributional bounds needed for the same sandwich. For the current shifted profiles those norms are uniformly bounded by reproduction and the raw grid tail estimates. Also \(w_\epsilon\) is even, by realness and symmetry of the raw profile.

Choose the previous near-linear grid with \(P=\lceil\Lambda\log(2+\Lambda)\rceil\). The ordinary alias errors are \(o(1)\) in the two-term expression. Multiply the angular estimate by \(\Lambda\); the new cost is \(O(\Lambda L^2\log(1/L))=o(1)\) uniformly in \(u\in[0,1]\). Sampling and the box errors cost \(O(L+L^2(\Lambda+\log(2P)))=o(1)\) by the same prime-free formula and direct positive-envelope bound. The lower bound for a supremum includes its \(u=0\) member. This proves the full shifted claim without requiring the reflected grid itself to remain symmetric.
