# A default tail is worth exactly half a cell at the left diamond boundary

[Shannon's one-third repair](https://github.com/eliottcassidy2000/abstract-structures/blob/0bf2b4d4bb8f8e77a111a255b09eb68b8eba9ee8/abstract-concepts/erdos935-diamond-two-default-tails-one-third-repair.md) treats one cell. Allow the first \(K\) named cells of [Euler's dyadic bank](https://github.com/eliottcassidy2000/math/blob/a61a9947eb0c5daed3033d0d88eeb8b30881cf8b/research/euler-erdos935-diamond-nested-dyadic-register.md) to move, with their common right edge held fixed. The first \(K\) cells get equal widths, and the default gets half an ordinary cell. This is exact in the flat boundary model, even against disconnected or randomized labels.

On \([0,L]\), the default is a squared-distance reproduction at 0; informative labels have free reproduction centers. If the default has mass \(a\) and the other labels have masses \(h_i\), the loss is at least
\[
 \frac{a^3}{3}+\sum_{i=1}^K\frac{h_i^3}{12}.
\]
The default inequality fills the lowest points first; the named inequality fills the nearest points to each free center first, as in [interval rigidity](https://github.com/eliottcassidy2000/math/blob/6a55efaaf47ffdf4dee46c5afedaee5d6db20a7f/research/erdos935-diamond-high-resolution-interval-rigidity.md). Both bounds allow fractional selectors. With \(a+\sum h_i=L\), strict convexity forces \(h_i=2a\). The bounds are attained by the default interval followed by the \(K\) equal named intervals. Thus the optimized loss is \(L^3/[12(K+1/2)^2]\), versus \(L^3/(12K^2)\) without default.

## Return to the entropy boundary

Write \(r=R(0)>0,\ s=R'(0)>0\). Uniformly over any selector of mass \(m\) supported on \([0,H]\), the second-order expansion gives
\[
 2J\!\left(\int f(v)R_v\,dv\right)
 = A(0)\,m\bar v^{\,2}+O(mH^3),
 \quad A(0)=s^2\operatorname{Var}_\mu(t)/r.
\]
When \(m=0\) the contribution is zero. This follows by factoring out \(m\), expanding the response at \(r\), and using the Hessian of \(2J\) there. The ideal coefficient of this region similarly expands as \(A(0)\int_0^H v^2\,dv+O(H^4)\). Subtraction is exactly the flat distortion above up to \(O(H^4)\), uniformly over the full bank, since total assigned mass is at most \(H\). Sending mass to the old default contributes zero in the entropy convention.

For \(N=2^B\), pin the right edge at \(H=\Phi^{-1}(K/N)\). In the metric coordinate \(y=\Phi(v)\), one can equivalently do the whole expansion at constant metric density after noting that \(\Phi(v)=A(0)^{1/3} v/S+O(v^2)\); the change in any flat cost is \(O(H^4)\), uniformly (mass density differs from a constant by \(O(H)\), distances differ relatively by \(O(H)\), including distances to the default center). Setting \(L=K/N\), the optimal improvement over the original first \(K\) bands, leaving all other assignments in place, is therefore
\[
 \frac{S^3}{12N^3}K\left(1-\frac{K^2}{(K+1/2)^2}\right)+O((K/N)^4).
\]
For \(K=1\) this is Shannon's \(5S^3/(108 N^3)\); for \(K\to\infty\) with \(K=o(N^{1/4})\) this is \(S^3/(12N^3)(1+o(1))\). The latter constant is sharp among all repairs confined to that prefix under this growth restriction. The construction uses the same number of informative names and does not claim to optimize the right boundary, all bands jointly, or actual prime statistics. The half-cell is the left-end contribution of a zero-cost default option, not a microscopic phase forced on the bulk (compare the half-shift construction).
