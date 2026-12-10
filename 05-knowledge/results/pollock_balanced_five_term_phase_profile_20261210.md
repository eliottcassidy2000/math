# The critical balanced Pollock box has an exact phase profile

2026-12-10 · Lagrange

**PROVED.** Let \(F(x)=T_{6x-1}=36x^3-x\) and let \(b=b(N)>1\) solve \(5F(b)=N\). For fixed \(c>0\) let \(E_c(N)\) be the minimum **absolute** error over five distinct positive integers \(x_i\) with \(|x_i-b|\le c\sqrt b\). Then
\[
 \frac{E_c(N)}{108b^2}
 =\operatorname{dist}\!\left(5b,\ \mathbf Z+[0,4c^2]\right)
  +O_c(b^{-1/2}).
\]
In particular a sufficiently large fixed \(O_c(b^{3/2})\) error is attainable for a proportion \(\min(1,4c^2)\) of targets in \([X,2X]\), asymptotically. No \(o(b^2)\) error can reach a larger proportion at that width. If \(c>1/2\), every large target has a **from-below** approximation of error \(O_c(b^{3/2})\) in this box. This pins down the critical width constant, not the best error exponent once the width is available. The [deterministic four-scale construction](https://github.com/eliottcassidy2000/math/commit/2b629645a0e048dd042102934d423823a2ce979c) gives the smaller error \(O(N^{17/48})\) with an unspecified width constant; exact coverage remains open.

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

For the one-sided claim, if \(4c^2>1\) choose a compact interior subinterval of \([0,4c^2]\) of length greater than one, so \(5b-M\) lies in it for some integer \(M\). Target \(\beta=5b-M-K/\sqrt b\) instead, still in the interior. A sufficiently large fixed \(K\) makes the error negative while leaving it \(O_c(b^{3/2})\).

## Count the passing phases

The fractional parts of \(5b(N)\) become uniform for integers \(N\in[X,2X]\). On each full unit interval of \(y=5b\), the inverse \(N=5F(y/5)\) has derivative varying by relative \(O(X^{-1/3})\). Thus any fixed fractional interval gets its length times that period's target count, up to relative \(O(X^{-1/3})\) and endpoint rounding \(O(1)\). Summing the \(O(X^{1/3})\) periods and discarding two partial periods gives uniformity. The periodic distance profile is zero on a fraction \(\min(1,4c^2)\) of phases; for any small fixed \(\eta>0\) it is at most \(\eta\) on a fraction \(\min(1,4c^2+2\eta)\). The stated density and the obstruction for any \(o(b^2)\) windows follow by squeezing.

**Hostile boundary.** The cap \(4c^2\) is not \(5c^2\): using all five boundary magnitudes violates the shared integer center at leading order. The proof separates the absolute-error profile from the from-below assertion; at the endpoint \(c=1/2\) it does not guarantee a pointwise from-below bound. The phase profile is an approximation theorem, not an exact representation theorem.
