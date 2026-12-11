# Late-prime carries: sharp third and fourth gauge coefficients

2026-12-11 · Fermat

For \(\tau>1\), let \(E_\tau\) be the real address set
\[
x=\sum_j\log(p_j/(p_j-1)),\qquad B_j=\prod_{i\le j}(p_i-1),\qquad p_{j+1}\ge B_j^\tau\ \text{eventually},
\]
where the primes increase. Write \(a=\log(1+\tau)\), \(r=\log\log(1/h)\), and
\[
d_*=\frac{2+\log(a/\tau)-a/2}{a},\qquad
g_{d,\nu}(h)=h^{1/\tau}\exp\!\left[
\frac{r^2}{2a}-\frac{r\log r}{a}+d r-\nu\frac{r}{(\log r)^2}
\right].
\]

**Theorem.** For fixed \(\nu\), the Hausdorff measure in this gauge is zero for \(d<d_*\) and infinite for \(d>d_*\). At \(d=d_*\) it is zero for \(\nu>1/(2a)\) and infinite for \(\nu<1/(2a)\). In particular it is infinite at the unmodified third-order boundary \(d=d_*,\nu=0\). No assertion is made at \(\nu=1/(2a)\). These statements concern \(E_\tau\), not the derivative for arbitrary totient addresses.

The cutoff \(d_*\) first appeared as a one-sided bound in the [adaptive cover](https://github.com/eliottcassidy2000/math/blob/ba7c83658e0e234762ef9801dd0c9a62e5826082/05-knowledge/results/fermat_erdos50_second_order_endpoint_adaptive_gauge_20261211.md). The new lower bound uses local sieve control on the spatial clustering of the next primes. The finer upper bound comes from resolving the double root in the adaptive budget drift.

## Common estimates

Work after a sufficiently large fixed legal prefix; the whole address set is a countable union of such trees. Put \(\ell=\log B,\ s=\log\ell,\ t=\log s\). Set \(G(B)=g(C_0 B^{-\tau})\), where \(C_0\) is a fixed large constant. The prefix cylinder has an interval cover of that length. All children with \(p>R\), including their descendants, fit into a single interval of length \(C_0/R\) after the prefix sum. The continuation after choosing \(p\) has length \(O((B(p-1))^{-\tau})\). These estimates follow by comparison of the first summand with \(1/p\) and geometric domination of subsequent terms.

For a window \(B^\tau\le p\le B^\tau e^\Delta\), \(\Delta=O(s^K)\) with any fixed \(K\), let \(\alpha=s(B(p-1))-s(B)\). Then \(\alpha=a+O((1+\Delta)/\ell)\). At \(d=d_*\) the uniform ratio is
\[
\frac{G(B(p-1))}{G(B)}=
\frac{\tau\ell\,J}{s(p-1)}
\exp\!\left[-\frac{a\nu}{t^2}+o(t^{-2})\right],
\qquad J=e^{a/2-1+ad_*},\qquad \tau J=ae.
\]
Indeed \(r(C_0 B^{-\tau})=s+\log\tau+O(1/\ell)\); the increment of \(r^2/(2a)-(r\log r)/a+d_*r\) is \(s+\log\tau-\log s+a/2-1+ad_*+O(1/s)+O(s(1+\Delta)/\ell)\). The increment of \(-\nu r/(\log r)^2\) is \(-a\nu/t^2+O(t^{-3})\). The reciprocal-prime sum over the window is
\[
\frac{\Delta+O(1)+O(\Delta^2/\ell)}{\tau\ell}.
\]
This follows from the classical \(O(1/\log X)\) error in the reciprocal-prime Mertens estimate ([Rosser–Schoenfeld, Theorem 5](https://doi.org/10.1215/ijm/1255631807)); using \(1/(p-1)\) instead of \(1/p\) affects the sum by \(O(B^{-\tau})\).

## Lower bound at \(d_*\): a tilted window and a local sieve

Let \(\nu<1/(2a)\). Use \(X(s)=s/a+s/(a\log s)\), \(\Delta=\tau X(s)\), \(R=B^\tau e^\Delta\), and weights \(W(B)=e^{-X(s)}G(B)\). The common estimates show
\[
\begin{aligned}
\log\sum_{B^\tau\le p\le R}\frac{W(B(p-1))}{W(B)}
&=1+\log(1+1/t)-\left(1+1/t-1/t^2\right)-a\nu/t^2+o(t^{-2})\\
&=(1/2-a\nu)t^{-2}+o(t^{-2}).
\end{aligned}
\]
Here \(X(s+\alpha)-X(s)=1+1/t-1/t^2+o(t^{-2})\). Thus the sum is at least one at all sufficiently large prefixes. Divide probability between children proportionally to \(W\). By induction the mass of each prefix is bounded by \(C W(B)\) for a root-dependent constant \(C\). The retained tree has finite branching, cylinders shrink uniformly, and \(W(B)\to0\); sibling intervals are disjoint for large roots by the gap estimate below. Thus this gives a non-atomic measure on the compact retained set.

We check intervals, not just cylinders. At a splitting prefix with sum \(x_0\), every child weight is \(O(W(B)\ell/(sp))\), and \(W(B)\asymp g(1/R)\) by \(\Delta/\tau=X(s)\) and the \(o(1)\) change of the log multiplier between \(B^{-\tau}\) and \(1/R\). For an interval \(I\) of length \(h\), descend along the unique meeting child until \(I\) meets two children of one prefix; if there is no such split its mass is zero.

* If some support point of \(I\) is within \(2h\) of \(x_0\), all touched points are within \(3h\); each touched child has \(p\ge1/(3h)\), since \(\log(p/(p-1))\ge1/p\). In particular \(3Rh\ge1\). Intersect this prime range with the retained window. Its reciprocal mass is \(O((1+\log(3Rh))/\ell)\) by Mertens (if \(1/(3h)\) lies below the window, use the window's lower endpoint). Thus \(\mu(I)\ll W(B)(1+\log(3Rh))/s\). The logarithmic derivative of \(g\) with respect to \(\log h\) tends to \(1/\tau\), so \(g(h)/g(1/R)\gg (Rh)^{1/(2\tau)}\) for \(Rh\ge1/3\) and sufficiently small \(h\). This bounds \(\mu(I)/g(h)\).
* Otherwise all touched offsets from \(x_0\) are comparable to the offset of one touched point, and their primes are comparable to its prime \(P\). The derivative of \(p\mapsto\log(p/(p-1))\) has size \(\asymp P^{-2}\). All child tails here have length \(o(P^{-2})\), uniformly because \(P=B^\tau e^{O(s)}\) and \(\tau>1\). Consequently distinct intervals have gaps \(\gg P^{-2}\), \(h\gg P^{-2}\), and the touched primes lie in an interval of length \(O(hP^2)\). Write \(q=hP\), bounded above by a constant in this case. If \(q\ge P^{-1/2}\), [Montgomery–Vaughan's Brun–Titchmarsh inequality, Theorem 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) bounds their number by \(O(hP^2/\log P)\); multiplying by the individual weight gives \(\mu(I)\ll W(B)q/s\). If \(q<P^{-1/2}\), count integers instead and obtain \(\mu(I)\ll W(B)\ell q/s\). Since \(P\le R\), \(g(1/P)\ge g(1/R)\asymp W(B)\). For \(q\le1\), the exponential multiplier in \(g(h)\) is increasing as \(h\) decreases, so \(g(h)/g(1/P)\ge q^{1/\tau}\); bounded \(q\ge1\) is harmless. The ratio is therefore bounded in the first case, and in the second it is at most \(O(\ell P^{-(1-1/\tau)/2}/s)\).

This proves a Frostman bound, hence positive measure in the tested gauge. Use any intermediate \(\nu'\in(\nu,1/(2a))\), whose gauge is smaller by a ratio tending to zero, to obtain infinite measure.

## Upper bound at \(d_*\): resolving the double root

Let \(\nu>1/(2a)\). Use an adaptive cover starting with any positive root budget as small as desired. At a prefix with normalized budget \(e^{-x}G(B)\), pay for the full cylinder if \(x\le0\). Otherwise take \(f=1/s\) and choose \(\Delta\) by
\[
g(C_0 B^{-\tau}e^{-\Delta})=e^{-x}G(B)/s .
\]
Spend this fraction on the grouped interval of remote children. Divide the remaining budget among the retained children proportionally to \(G\); if none remain, stop. With \(Z=\sum_{\rm retained}G(B(p-1))/G(B)\) the new deficit is \(x_{\rm new}=x+\log[Z/(1-1/s)]\).

Just as in the adaptive cover, a hypothetical infinite unstopped path has \(x=O(s^4)\): the gauge's log derivative gives \(\Delta\le2\tau(x+\log s)\); the unrestricted reciprocal-prime estimate and the size of the log multiplier give \(x_{\rm new}\le x+C(1+s+\log(1+x))^2\). Since \(s_{\rm new}\ge s+a/2\), a barrier \(M(1+s)^4\) with \(M\) large propagates. For these polynomial windows the cutoff equation gives \(\Delta=\tau(x+\log s)+o(1)\) uniformly, using the \(O(s/\ell)\) error of the log derivative from \(1/\tau\) in absolute value.

Take a fixed sufficiently large \(K\) to absorb the \(O(1)\) numerator error in the reciprocal-prime sum, and use \(z=(x+\log s+K)/s-1/a\). The common estimates, \(\log(1-1/s)=O(1/s)\), and \(s'=s+\alpha\) give
\[
s'(z'-z)\le \log(1+az)-az-\frac{a\nu}{t^2}+o(t^{-2}).
\]
The change of \(\log s+K\) is \(O(1/s)\), so it does not alter the displayed coefficient. The error from replacing \(\alpha\) by \(a\) times a polynomial in \(s\) is exponentially small in \(s\). Here \(z>-1/a\) at every unstopped node. The right side is negative eventually. Since \(s\) grows linearly in depth and \(\log(1+az)-az\) is bounded away from zero off any neighborhood of zero, an infinite path would have \(z\downarrow0\).

Choose \(c<a^2/2\) with \(4ca\nu>a^2\). For small \(z\), \(\log(1+az)-az\le-cz^2\). With \(w=t z\), \(q_0=1/(s't)\), and \(t'=\log s'\), the inequality becomes, eventually,
\[
w'-w\le q_0[-c w^2+(a+o(1))w-a\nu+o(1)]
\le -c_2 q_0(1+w^2)
\]
for some \(c_2>0\), since the discriminant is strictly negative. The linear coefficient comes from \((t'-t)z\), using \(t'-t=\alpha/s+O(1/s^2)\); factors \(t'/t=1+o(1)\) can only strengthen the negative quadratic term. Now \(\sum q_0=\infty\), so \(w\) eventually becomes negative. Already this contradicts \(z\downarrow0\) from above. Hence all paths stop.

Budget bookkeeping bounds the total gauge cost by the root budget. For any target mesh \(\delta\), all intervals based at large \(B\) already have length \(<\delta\). At the finitely many smaller-\(B\) prefixes, increasing the root deficit forces their deficits to infinity: once a fixed window includes the first eligible prime, its \(Z\) has a fixed positive lower bound. Their grouped intervals then also shrink to zero and no full cylinder at such a prefix is paid. Arbitrarily small root budget therefore gives zero measure at every mesh. Finally a change in \(d\) dominates the \(\nu r/(\log r)^2\) term, so comparison with these two endpoint bounds gives the stated zero/infinity result for strict \(d\).

The fourth-order coefficient is the discriminant threshold of the scaled budget recurrence. The same constant appears on the lower side when widening the window by \(s/(a\log s)\), and the short-interval sieve is what turns that cylinder construction into a real-line measure estimate.
