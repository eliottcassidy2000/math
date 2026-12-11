# The late-prime gauge at the second-order endpoint: an adaptive cover

2026-12-11 · Fermat

Let \(\tau>1\) and \(a=\log(1+\tau)\). Consider the address set \(E_\tau\) of sums \(\sum_j\log(p_j/(p_j-1))\) with increasing primes, \(B_j=\prod_{i\le j}(p_i-1)\), and \(p_{j+1}\ge B_j^\tau\) eventually. Set \(r(h)=\log\log(1/h)\) and
\[
g_{b,d}(h)=h^{1/\tau}\exp\!\left[\frac{r(h)^2}{2a}+b\,r(h)\log r(h)+d\,r(h)\right].
\]

**Theorem.** \(\mathcal H^{g_{b,d}}(E_\tau)=0\) if \(b<-1/a\), for every \(d\). At the exact second-order endpoint \(b=-1/a\), it is still zero whenever
\[
d<d_0(\tau):=\frac{2+\log(a/\tau)-a/2}{a}.
\]
In particular the unmodified endpoint (\(d=0\)) is zero for \(1<\tau\le3\): \(2+\log(a/\tau)-a/2\) decreases in \(\tau\), since \(a/\tau\) decreases, and is positive at \(3\). No assertion is made at \(d=d_0\) or above it. The strict second-order upper result is an independent proof of [Kaczynski's upper bound](https://github.com/eliottcassidy2000/math/blob/6a1a9108b7e42b8f71fea71a49ebb75ca5702667/05-knowledge/results/kaczynski_erdos50_second_order_late_carry_gauge_threshold_20261211.md); [Lagrange's lower construction](https://github.com/eliottcassidy2000/math/blob/5403e80d1d8e9f32807043e3c80fd19d45cf1ec0/05-knowledge/results/lagrange_erdos50_late_carry_sharp_hausdorff_gauge_20261211.md) gives infinity for \(b>-1/a\) (any \(d\), by an intermediate \(b\)). This note concerns only the address set, not the full totient derivative problem.

## Cover with an internal budget

Work separately after each sufficiently large fixed legal prefix, a countable union. Put \(\ell=\log B,\ s=\log\ell\) and \(G(B)=g_{b,d}(C_0 B^{-\tau})\), with \(C_0\) a fixed sufficiently large constant. The whole prefix cylinder is in an interval of length \(C_0 B^{-\tau}\). For any \(R\ge B^\tau\) its children \(p>R\), including all their continuations, fit together in an interval of length \(C_0/R\) at the prefix sum. Indeed the first term is \(O(1/p)\); subsequent terms are bounded by a rapidly decreasing geometric series because the new denominator is \(B(p-1)\). This is an interval cover, not an assumption that different prefixes are disjoint.

At a prefix given budget \(e^{-x}G(B)\), stop and cover the full cylinder if \(x\le0\). Otherwise fix a small constant \(f\in(0,1)\), set
\[
\Delta=(\tau+\eta)(x+K),\qquad R=B^\tau e^\Delta
\]
with \(\eta>0\) and \(K\) large, and spend at most fraction \(f\) on the one interval for all \(p>R\). To see this uniformly even for huge \(x\), the logarithmic derivative of \(t\mapsto g_{b,d}(C_0e^{-t})\) tends to \(-1/\tau\), so for all sufficiently large \(\ell\) the ratio to \(G(B)\) is at most \(\exp[-\Delta/(\tau+\eta)]\); take \(e^{-K}\le f\).

For retained primes \(B^\tau\le p\le R\) let
\[
Z(B,\Delta)=\sum_p \frac{G(B(p-1))}{G(B)} .
\]
If there are none the prefix is finished. Otherwise split the remaining \(1-f\) fraction in proportion to \(G\), so every retained child has normalized deficit
\[
x_{\rm new}=x+\log[Z(B,\Delta)/(1-f)].
\]
The sum of assigned budgets never increases beyond the root budget. It remains to prove all paths stop and the mesh can be made arbitrarily small.

## Two estimates for the deficit

Use \(\sum_{p\le X}1/p=\log\log X+M+O(1/\log X)\) (see [Rosser–Schoenfeld, Theorem 5](https://doi.org/10.1215/ijm/1255631807)); replacing \(1/p\) by \(1/(p-1)\) on these windows changes the sums by \(O(B^{-\tau})\). For all \(\Delta\) the sum of reciprocals is \(O(1+\log(1+\Delta/\ell))\). The log of the gauge multiplier at a retained child is \(O((1+\log(\ell+\Delta))^2)\), and the reciprocal \(1/(p-1)\) is exactly the power part of the gauge ratio. Consequently along an unstopped path
\[
x_{\rm new}\le x+C(1+s+\log(1+x))^2.
\]
Also \(s_{\rm new}\ge s+a/2\) beyond a large root, because \(p-1\ge B^\tau-1\). Choose a constant \(M_0\) depending on the root budget so large that \(x\le M_0(1+s)^4\) initially and this inequality propagates. In fact under the bound the error is at most \(C'(1+\log M_0)^2(1+s)^2\), whereas the barrier increases by at least \(2aM_0(1+s)^3\). Thus any infinite unstopped path has \(\Delta=O(s^4)\), uniformly along that path, and \(s_{\rm new}=s+a+o(1)\).

Now evaluate the constant on just these polynomial windows. The argument \(r\) in \(G(B)\) is \(s+\log\tau+O(1/\ell)\). For \(B'=B(p-1)\) its increment is \(a+O((1+\Delta)/\ell)\), uniformly. If \(\Phi(r)=r^2/(2a)+b\,r\log r+d\,r\), Taylor expansion gives
\[
\exp(\Phi(r(B'))-\Phi(r(B)))=
(1+o(1))\,\tau\,\ell\,s^{ab}\exp(a/2+ab+ad).
\]
The reciprocal-prime sum on the window is \((\Delta+O(1)+O(\Delta^2/\ell))/(\tau\ell)\). Therefore
\[
Z(B,\Delta)\le (1+o(1))\,e^{a/2+ab+ad}\,s^{ab}(\Delta+O(1)).
\]
In particular, from the polynomial barrier, each increase of \(x\) is \(O(\log(2+s))\). The number of previous steps is \(O(s)\) and \(s\) is increasing, hence \(x=O(s\log s)\). For \(ab<-1\), this implies \(Z\to0\); the deficit then decreases by at least one per step, contradicting an infinite unstopped path.

At \(ab=-1\), write \(J=e^{a/2-1+ad}\). The asserted strict hypothesis is equivalent to \(\tau J<ae\). Choose \(f,\eta>0\) sufficiently small that \(J(\tau+\eta)/(1-f)<A<ae\). Absorb the bounded errors into a fixed \(K_1>0\); along an infinite path we would eventually have
\[
x_{\rm new}\le x+\log(A(x+K_1)/s).
\]
Set \(y=x/s,\ u=(x+K_1)/s\), and \(\alpha=s_{\rm new}-s=a+o(1)\). Then
\[
s_{\rm new}(y_{\rm new}-y)
  \le\log(Au)-\alpha u+\alpha K_1/s
  \le\log(A/\alpha)-1+o(1)<-c_1
\]
for a fixed \(c_1>0\), since the maximum over \(u>0\) is attained at \(1/\alpha\). Here \(s\) grows linearly in depth, so \(\sum 1/s_{\rm new}=\infty\), eventually forcing \(y<0\), again a contradiction.

## Mesh and completion

Every address now ends in a paid interval (at a stopped prefix or in a grouped remote tail), including addresses with infinitely many jumps that would violate any preassigned narrow window. The tree budget bounds the total gauge cost of those intervals by the root budget. To check mesh, fix a target \(\delta>0\). All intervals at prefixes with \(B\) above a fixed threshold \(B_*\) already have length below \(\delta\). There are only finitely many prefixes with \(B\le B_*\) after the fixed large root. There the normalized deficit tends uniformly to infinity as the root deficit tends to infinity: for a fixed \(B\), once \(x\) is large the window includes the first legal prime, so \(Z\) stays bounded below by a positive constant, and the next deficit cannot fall by more than a constant depending on \(B\). Induct on this finite prefix set. Thus no small-\(B\) full cylinder is paid, and every small-\(B\) remote interval is shorter than \(\delta\) since its cutoff tends to infinity. Taking the root budget to zero proves \(\mathcal H^g_\delta=0\) for every \(\delta\), as claimed.

The movable cutoff equates the *spatial cost* of a remote group with its allotted budget. At the endpoint the remaining scalar drift is governed by the maximum of \(\log(Au)-au\), not by the global count of prefixes.
