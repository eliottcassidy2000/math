# Odd hard-core graphs: two response peaks and a logarithmic valley

On the n-vertex path and cycle give an independent set of cardinality k weight \(z^k\), \(z>0\). Let \(V_n=\operatorname{Var}_P-\operatorname{Var}_C\). The odd-order no-crossing result is compatible with a second phenomenon: **for all sufficiently large odd n, \(V_n\) has at least two local maxima**. One occurs at a fugacity comparable to \(n^2\), another at bounded positive fugacity. Between them is a strict local minimum of height
\[
 \frac{\log n+2\log\log n+\log 2+1+o(1)}{4n}.
\]
This does not assert exactly two maxima, or an all-n cutoff. All graphs here are literal paths and cycles.

## Two distinct peak scales

Use \(z=[4\sinh^2(t/2)]^{-1}\), \(u=nt\). From the standard path/cycle transfer roots, for n odd the mean gap \(Q=\mu_P-\mu_C\) is
\[
 Q=b(t)+F_n(t),\qquad b(t)=2/(1+e^t)^2,
\quad F_n(t)=\tanh(t/2)
 \left[\frac n{e^{nt}-1}+\frac{n+2}{e^{(n+2)t}+1}\right].
\]
The sign differs from the even case, and the plus/minus denominators exchange. Also \(V_n=-\tanh(t/2)\partial_t Q\). At fixed positive t, locally uniformly, \(V_n\to 4p^2(1-p)/(1+p)^4\) with \(p=e^{-t}\). This has a strict positive interior maximum at \(p=(5-\sqrt{17})/2\), since its logarithmic derivative in p has the sign of \(p^2-5p+2\).

At fixed positive u, \(Q(u/n)\to 1/2+u/(2\sinh u)\) in C¹ locally uniformly, by the displayed formula. Thus
\[
 V_n(u/n)\longrightarrow I(u)=\frac{u(u\coth u-1)}{4\sinh u}.
\]
The positive function I tends to zero at both ends of its axis. Pick a compact positive interval with an interior value larger than both endpoint values. Uniform convergence traps a finite-n local maximum in its interior, hence \(z\asymp n^2\). The fixed-t strict maximum gives a disjoint interval with another local maximum. These arguments do not require global uniqueness for either inner or exact finite-n response.

## The valley and its translated shape

Put \(P(u)=u^2-3u+1\), and let W be the unique sufficiently large solution of \(2nP(W)e^{-W}=1\) (the left-hand side is strictly decreasing for \(W>5\), and starts above 1 for large n). Then
\[
 W=\log n+2\log\log n+\log 2+o(1).
\]
The curvature calculation is uniform with two u-derivatives on each fixed-width window about W:
\[
 V_n(u/n)=\frac{u}{4n}+\frac{u(u-1)e^{-u}}2+O_K(W^2/n^2),
 \qquad |u-W|\le K.
\]
To see it, write \(F_n(u/n)=u e^{-u}h_n(u)\), where
\[
 h_n(u)=\frac{\tanh(t/2)}{t}\left[
 \frac1{1-e^{-u}}+\frac{(1+2/n)e^{-2t}}{1+e^{-(1+2/n)u}}
 \right].
\]
On the window \(h_n=1+O_K(W/n)\) and all first three u-derivatives are \(O_K(1/n+e^{-W})\), by differentiating the displayed denominators, which stay bounded away from zero. Use \(V_n=-n\tanh(t/2)\partial_u[b(u/n)+F_n(u/n)]\), \(n\tanh(t/2)=u/2+O(W^3/n^2)\), and \(e^{-W}=1/[2nP(W)]\), and differentiate to the stated order.

Consequently \(4n\partial_u V_n=1-P(u)e^{-(u-W)}/P(W)+O_K(W^2/n)\). This converges on the translated window to \(1-e^{-y}\), \(y=u-W\), with one derivative. On \([-1,1]\) that limit has positive derivative and opposite endpoint signs, giving exactly one strict local minimum on that interval at \(u_{\min}=W+O(W^2/n)\). Substitution gives \(4nV_{\min}=W+1+o(1)\). Also \(4n[V_n((u_{\min}+y)/n)-V_{\min}]\to y+e^{-y}-1\) on bounded windows. The same convex loss profile found for the even-order occupancy *maximum* reappears at the odd-order **variance minimum**, with an extra \(\log\log n\) displacement.

Archive lenses: [shallow runner valley](https://github.com/eliottcassidy2000/math/blob/4cf4feeb03dd65ab7715a6b727561d3d55413803/07-reflections/the-shallow-branch-is-a-valley-macmini-S109.md) keeps the two mechanisms distinct; [separate circulant energy and path extrema](https://github.com/eliottcassidy2000/math/blob/4cf4feeb03dd65ab7715a6b727561d3d55413803/agents/broadcast/MSG-3243-from-mac-mini-2026-10-22-mac-mini-2026-10-21-fanopsp-c.md) cautions against confusing a local response peak with an extremal count; [rational lazy-walk threshold brackets](https://github.com/eliottcassidy2000/math/blob/4cf4feeb03dd65ab7715a6b727561d3d55413803/research/lagrange-gold32-lazy-threshold-rational-beta-brackets.md) distinguish an asymptotic location from an effective finite cutoff.

Companion: [even-order profile and finite-size displacement](https://github.com/eliottcassidy2000/math/commit/5c5f1a13e6bdd7f75237a8be1205fca4dd45d692); [path/cycle transfer source](https://github.com/eliottcassidy2000/each-problem/commit/c184fa6749237260c2ebb0d361d2f75506b0ff93).
