# Exact unrestricted fixed frontier at k=2r

At the first disjoint boundary of the [greedy-forest theorem](https://github.com/eliottcassidy2000/math/commit/9e5b30ad472ef20859d4fcbeffb85eaf4ff9c2cf), [Euler's central-gap construction](https://github.com/eliottcassidy2000/math/commit/7596ec8d1551bb1fa5789206c8a888c7db8bbd08) is in fact optimal once the full grid fits. The argument also prices every earlier horizon, without assuming any gap pattern.

Let \(r\ge2\), \(k=2r\), \(\delta>0\), \(s=e^{-\delta}\), \(h=(r-1)\delta\). For \(L<h\) the coefficient is 0. For \(h\le L<r\delta\) it is \(2s^{r-1}-e^{-L}\). For \(L\ge r\delta\), put
\[
 m=\min(r-1,\lfloor L/\delta\rfloor-r),\quad c_m=m-(m+1)s,\quad Z=L-(r+m)\delta.
\]
The coefficient is
\[
 s^{r-1}\bigl(2+c_m e^{-Z\mathbf 1_{c_m<0}}\bigr).
\]
In particular for \(L\ge(2r-1)\delta\), one should keep the grid when \(s\le1-1/r\), and put every extra unit in the central gap when \(s>1-1/r\). This covers unrestricted placements and arbitrary stretches. It is an exact result for the limiting pulse, not a pointwise theorem about prime blocks.

## Only two kinds of witnesses are needed

Use the first-eligible successor and retain one greedy chain for each inclusion-minimal confirmation window. If the chains pairwise intersect as vertex sets, the forest Helly argument gives one common physical probe. By the common-anchor grid bound, their coefficient is at most \(s^{r-1}[1+j(1-s)]\), \(j=\min(r,\lfloor(L-h)/\delta\rfloor)\), when \(L\ge h\). This upper bound need not be attained in the common-probe case.

Otherwise choose two disjoint greedy chains among these minimal windows. They exhaust the \(2r\) probes. Name them \(A_0,\ldots,A_{r-1}\) and \(B_0,\ldots,B_{r-1}\) in their own chain orders and with \(A_0<B_0\) in physical index order. The first-eligible map is nondecreasing, so \(A_i<B_i\) at all matching positions (disjointness makes the inequality strict). The last physical probe is \(B_{r-1}\). Write \(a_i,b_i\) for the times. If \(A_{r-1}\) has no successor, the only eligible greedy windows start at \(A_0,B_0\). Their union coefficient is at most \(2s^{r-1}-e^{-L}\), whether nested or not; this bound is achieved as a lower bound for the unrestricted problem by taking two tight spans at the two ends of the horizon (coincident times, if permitted, or limits of distinct probes suffice; at \(L=h\) use one span).

If the successor of \(A_{r-1}\) is \(B_j\), let \(m=r-1-j\). The only new minimal windows are
\[
 [a_i,b_{j+i-1}],\quad 1\le i\le m.
\]
Indeed a chain from \(A_i\) follows \(A\), takes the bridge, then follows \(B\); it has enough probes only if \(i\le r-j\). At \(i=r-j\), if present, its end equals \(b_{r-1}\), so it is redundant or contradicts the minimality of the \(B_0\) interval. For \(i\le m\), its end is strictly earlier than \(b_{r-1}\), so its start must be strictly earlier than \(b_0\), or else it would contradict that same minimality. The added windows have strictly ascending starts and ends between the two original windows. Starting later than \(B_0\) on the \(B\) chain cannot give an \(r\)-window.

## Price the bridge, not the accidental placement

Let \(\alpha_\ell=a_\ell-a_{\ell-1}\), \(\beta_\ell=b_\ell-b_{\ell-1}\) and \(\gamma=b_j-a_{r-1}\). All are at least \(\delta\). For these ordered windows the union coefficient is the sum of window exponentials less the sum of adjacent hull exponentials. We optimize this particular expression, without requiring the tightened placement to preserve the greedy successor pattern.

* First reduce the \(\beta_\ell\) for \(\ell\le j\), holding \(b_j\) fixed. This moves \(b_0\) later, shortening the final \(B\) window and leaving all other endpoints and hulls unchanged.
* Reduce each \(\alpha_\ell\), holding \(a_0,\gamma,\beta\) fixed. For \(\ell\le m\), stretching would lengthen a prefix of windows and their adjacent hulls to the right (including the hull crossing out of that prefix). For \(\ell>m\) it lengthens every window except the last and all adjacent hulls. Assign each affected hull to its affected left window; the hull is longer, so its compensating exponential derivative is smaller. Thus shrinking improves the coefficient. The ordering \(b_0>a_m\) persists because after the first step and throughout this one, \(b_0-a_m=\sum_{\ell>m}\alpha_\ell+\gamma-j\delta\ge\gamma>0\).
* Reduce each \(\beta_\ell\) for \(\ell>j\). A stretch affects only the last endpoints of a suffix of windows. Assign each affected hull to its affected right window. The same derivative comparison proves monotonicity.

These changes never increase the full span. At the shortened configuration all \(\alpha,\beta\) equal \(\delta\). Write \(z=\gamma-\delta\ge0\); its full span is \((r+m)\delta+z\). The two exterior windows have length \(h\), the \(m\) bridge windows have length \(h+z\), and all \(m+1\) adjacent hulls have length \(h+\delta+z\). The coefficient is \(s^{r-1}(2+c_m e^{-z})\). The upper bound is attainable as a lower bound: put two \(r\)-point grids at starts 0 and \((m+1)\delta+z\). Their internal \(\delta\)-steps and the bridge provide exactly the specified witnessing chains, whether or not additional chains become eligible. If some physical positions coincide at \(z=0\), keep those positions just once, which costs at most \(2r\) probes and does not impair any witnessing chain. Thus no additional assumptions on stretch locality are needed.

## Compare branches

For fixed \(m\) the best choice is \(z=0\) if \(c_m\ge0\), otherwise take \(z=L-(r+m)\delta\). Among eligible \(m\), the resulting value is increasing in \(m\): positive \(c_m\) increases with \(m\), and in the negative branch \(c_m s^{-m}\) increases since
\[
 c_{m+1}s^{-m-1}-c_m s^{-m}=(m+1)(1-s)^2s^{-m-1}.
\]
A transition from negative to nonnegative only improves the value. The no-bridge bound either is the only two-window branch before \(r\delta\), or is the \(m=0\) value thereafter. The common-anchor grid bound is no larger than the best bridge value, because its grid expression for \(L\ge r\delta\) equals the largest eligible branch evaluated at \(z=0\) (and before \(r\delta\) it is just \(s^{r-1}\)). This proves the stated frontier.

The named paths here use the same **first meeting versus shared read** distinction as the [Collatz first-hit budget](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42). The [wired tensor cut balance](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) suggests assigning each overlap hull to a distinct charged window before stretching a gap, and the [Schläfli page-closure audit](https://github.com/eliottcassidy2000/math/commit/b22348a81224148955dcaf12e535776fbb1dbbd2) suggests identifying the sole remaining bridge after the two paths exhaust the named set.
