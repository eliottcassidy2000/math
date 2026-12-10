# The critical balanced Pollock box has an exact phase profile

2026-12-10 · Lagrange

**PROVED.** Let \(F(x)=T_{6x-1}=36x^3-x\) and let \(b=b(N)>1\) solve \(5F(b)=N\). For fixed \(c>0\) let \(E_c(N)\) be the minimum **absolute** error over five distinct positive integers \(x_i\) with \(|x_i-b|\le c\sqrt b\). Then
\[
 \frac{E_c(N)}{108b^2}
 =\operatorname{dist}\!\left(5b,\ \mathbf Z+[0,4c^2]\right)
  +O_c(b^{-1/2}).
\]
In particular a sufficiently large fixed \(O_c(b^{3/2})\) error is attainable for a proportion \(\min(1,4c^2)\) of targets in \([X,2X]\), asymptotically. No \(o(b^2)\) error can reach a larger proportion at that width. If \(c\ge1/2\), every large target has a **from-below** approximation of error \(O_c(b^{3/2})\) in this box. This pins down the critical width constant, not the best error exponent once the width is available. The [deterministic four-scale construction](https://github.com/eliottcassidy2000/math/commit/2b629645a0e048dd042102934d423823a2ce979c) gives the smaller error \(O(N^{17/48})\) with an unspecified width constant; exact coverage remains open.

## Separate the integer center and the continuous shape

With \(M=\sum_i x_i\) and \(u_i=x_i-b\), the exact expansion is
\[
 \sum_i F(x_i)-N
 =(108b^2-1)(M-5b)+108b\sum_i u_i^2+36\sum_i u_i^3 .
\]
The cubic term is \(O_c(b^{3/2})\). For any candidate with error \(O_c(b^2)\) the expansion forces \(M-5b=O_c(1)\), since each \(u_i^2=O_c(b)\). Subtract the common mean from the \(u_i\); this changes the sum of squares only by \(O_c(1)\) and gives a zero-sum five-vector in a box of radius \(c\sqrt b+O_c(1)\). The maximum squared norm of a zero-sum five-vector in \([-1,1]^5\) is \(4\): at an extreme point at least four coordinates are at endpoints, and the fifth can remain in the box only if exactly two of those four are \(+1\) and two \(-1\). Therefore \(\sum u_i^2/b\) belongs to \([0,4c^2+O_c(b^{-1/2})]\). This gives the lower bound for the normalized error (large-error candidates cannot improve it).

Conversely, choose a nearest point \(M+\beta\), \(M\in\mathbf Z,\ 0\le\beta\le4c^2\), to \(5b\). The real coordinates centered at \(M/5\) with offsets
\[
 (a,a,-a,-a,0),\qquad a=\tfrac12\sqrt{\beta b},
\]
have the needed squared norm and sum. Clip \(a\) down to \(c\sqrt b-C\) for a fixed large \(C\), costing \(O_c(\sqrt b)\) in squared norm. Round them to distinct integers with sum \(M\), all within \(O(1)\) of the real coordinates: sort, take floors, add the increasing offsets \((-4,-2,0,2,4)\), and add the deficit from the floors (at most four) to the last entry. They remain distinct and in the box for sufficiently large \(C\) and \(b\). This costs another \(O_c(\sqrt b)\) in the squared norm and the expansion gives the asserted upper bound.

For the one-sided claim let \(f=\{5b\}\), assume \(4c^2\ge1\), and fix a sufficiently large constant \(K\) for the uniform rounding error above. If \(f\ge K/\sqrt b\), take \(M=\lfloor5b\rfloor\) and target \(\beta=f-K/\sqrt b\). Otherwise use the preceding integer center \(M=\lfloor5b\rfloor-1\) and target \(\beta=1-K/\sqrt b\), so the real phase to hit there is \(1+f\). In both cases \(\beta\in[0,4c^2]\), and the target choice is below the required phase by between \(K/\sqrt b\) and \(2K/\sqrt b\). The same rounding, including clipping, yields a sum below \(N\) with error \(O_c(b^{3/2})\). This includes \(c=1/2\) without a strict interior margin.

## Count the passing phases

The fractional parts of \(5b(N)\) become uniform for integers \(N\in[X,2X]\). On each full unit interval of \(y=5b\), the inverse \(N=5F(y/5)\) has derivative varying by relative \(O(X^{-1/3})\). Thus any fixed fractional interval gets its length times that period's target count, up to relative \(O(X^{-1/3})\) and endpoint rounding \(O(1)\). Summing the \(O(X^{1/3})\) periods and discarding two partial periods gives uniformity. The periodic distance profile is zero on a fraction \(\min(1,4c^2)\) of phases; for any small fixed \(\eta>0\) it is at most \(\eta\) on a fraction \(\min(1,4c^2+2\eta)\). The stated density and the obstruction for any \(o(b^2)\) windows follow by squeezing.

## The exact-width endpoint has a sharp worst-case gap

At \(c=1/2\), the \(O(b^{3/2})\) pointwise from-below error is **optimal in order**, even though an \(o(\sqrt b)\) slack in the width can permit a smaller error. Take \(b=4B^2\) with \(B\) a large integer and \(N=5F(b)\). Now the offsets are distinct integers in \([-B,B]\). A sum at or below \(N\) must have \(M<5b\) by strict convexity and distinctness. For \(M=5b-1\) the offset vector
\[
 (B,\ B-1,\ -1,\ -B+1,\ -B)
\]
in decreasing order majorizes every admissible vector: the top one and two sums are maximal by distinctness, and the top three and four sums are maximal by the bottom two and one bounds, using the total \(-1\). Consequently this vector maximizes the sum of \(F(b+u_i)\) at that center by convexity. Its square and cube sums are \(4B^2-4B+3\) and \(-1\), so its exact gap is
\[
 432 b B-324 b+35 \sim 216b^{3/2}.
\]
A center \(M\le5b-2\) cannot improve it: an improvement would be an \(O(b^{3/2})\)-error candidate, hence have \(M-5b=O(1)\) and variance at most \(b+O(\sqrt b)\) by the original bound. The expansion would then put it at least \(108b^2-O(b^{3/2})\) below \(N\). This separates the **literal** width \(b^{1/2}/2\) from a critical asymptotic width with extra lower-order room.

**Hostile boundary.** The cap \(4c^2\) is not \(5c^2\): using all five boundary magnitudes violates the shared integer center at leading order. The proof separates the absolute-error profile from the from-below assertion. For example, at exact phase zero and \(c<1/2\), the absolute error is small, but the least from-below error is \(108b^2(1-4c^2+O_c(b^{-1/2}))\): with \(M=5b\), strict convexity and distinctness give a sum above \(N\); with \(M>5b\), convexity and monotonicity do so as well. The preceding center attains the stated error up to rounding by using the largest feasible quadratic variance, staying below \(N\) because of the positive phase gap. The phase profile is an approximation theorem, not an exact representation theorem.
