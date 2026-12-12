# The three-slack branch is exact at the small-threshold endpoint too

[Fermat's small-threshold theorem](https://github.com/eliottcassidy2000/math/commit/f53aeb2940c863bcf100d2eaca64b6c5e7971cc6) forces every optimizing profile to concentrate on two equal adjacent fibers and gives the leading square-root rate. It can be sharpened from an asymptotic profile to **exact face pinning**. For each fixed odd \(m\ge7\), and all sufficiently small positive \(b\), the full missing-edge envelope equals the [same rational three-slack branch](./heraclitus_odd_cycle_three_slack_branch_global_rational_parameter_20261212.md) that is exact near balance. This leaves only intermediate thresholds open for longer cycles. As throughout, the result is for a marked map to \(C_m\), not unrestricted [Erdős #23](https://www.erdosproblems.com/23).

Write \(h=(m-3)/2\). The resulting expansion, taking graph size to infinity first, is
\[
 M_m(b)=\frac14-\sqrt{h(h-1)}\,\sqrt b
       +\left(h(h-1)-3-\frac{h}{h-1}\right)b+O_m(b^{3/2}).
\]
In particular at \(m=7\) the coefficient of \(b\) is \(-3\).

## Both links to the remote path must bind

Use Fermat's edge concentration for the maximizing fiber vector, and rotate its macroscopic edge to positions 1 and 2. On the four-site central chain write the entries \((a,u,w,d)\), with \(u,w\to1/2\) and \(a,d\to0\). The remote path from \(d\) back to \(a\) has \(2h-1\) masses \(z_1,\ldots,z_{2h-1}\). Put \(S=\sum z_i\), \(t=\sqrt b\). Fermat's AM–GM path certificate gives \(S\ge 2\sqrt{h(h-1)}t\). The central capacity is \((a+w)(u+d)-ad\), at most \((1-S)^2/4-ad\). The two bridges have total at most \(o(S)\), and the internal remote capacity is \(O(S^2)\). The sharp leading deficit implies \(S=O(t)\), and then \(S/t\to 2\sqrt{h(h-1)}\). Every \(z_i/t\) is bounded away from zero by its product constraint with a bounded neighbor. Compactness and uniqueness in Fermat's path certificate give convergence to the alternating profile \(Z_i=z_i/t\), with both endpoints tending to \(A=\sqrt{(h-1)/h}\), and even positions to \(1/A\).

At fixed remote path and \(a,d\), balancing the central side masses makes \((a+w)(u+d)=(1-S)^2/4\). It is feasible nearby: the two new big masses still tend to \(1/2\), while \(a\ge b/z_{2h-1}\asymp t\), \(d\ge b/z_1\asymp t\), so the three core capacities strictly exceed \(b\). Thus the part depending on \(a,d\) is just \(a z_{2h-1}+d z_1-ad\). Since \(z_1 z_{2h-1}/b\to A^2<1\), this expression strictly decreases in either variable throughout its allowed range near the optimum. Therefore \(a=b/z_{2h-1}\) and \(d=b/z_1\) exactly.

## Every internal remote link must bind

After substitution the exact capacity, for remote vector \(Z\) in a fixed neighborhood of its alternating limit, is
\[
 \frac14-\frac t2\sum_i Z_i+
 t^2\left(\frac{(\sum_i Z_i)^2}{4}+2-\frac1{Z_1Z_{2h-1}}+
 \sum_{i=1}^{2h-2} Z_iZ_{i+1}\right).
\]
Use coordinates \(w=\log Z_1\) and \(s_i=\log(Z_iZ_{i+1})\ge0\). These are invertible linear coordinates on the logs. At the alternating minimizer of \(\sum Z_i\), each derivative in \(s_i\) is strictly positive. One verification uses Fermat's positive uniform-marginal edge weights: multiply them by \(\sqrt{h(h-1)}\) to make the vertex row sums equal to \(Z_i\) at the alternating point. The differential of \(\sum Z_i\) is then precisely the sum of these positive edge weights times the differentials \(ds_i\), by collecting the coefficients of \(d\log Z_i\).

Consequently the derivatives of the displayed capacity in all \(s_i\) are negative uniformly near the limit for all sufficiently small \(t>0\). The \(t^2\) term is smooth and bounded there in first derivatives. Positive slack in any such coordinate would permit decreasing that coordinate and improving the capacity while staying feasible. This forces all \(s_i=0\), leaving exactly the three consecutive central edges nonbinding. The three-slack branch already gives the unique optimum on this face for every threshold. This proves the claimed exact small-\(b\) envelope.

With all \(s_i=0\), the remaining path sum is \(h e^w+(h-1)e^{-w}\), with a nondegenerate minimum. Its optimizing \(w\) changes by \(O(t)\) under the smooth \(t^2\) term, contributing only \(O(t^3)\) to capacity. The \(b\) coefficient can therefore be evaluated at the unperturbed alternating profile. There \((\sum Z_i)^2/4=h(h-1)\), \(1/(Z_1Z_{2h-1})=h/(h-1)\), and the internal sum is \(2h-2\). Subtracting \(m b\) yields the displayed coefficient. The earlier equal-mass cutoff construction converts the capacity optimum into the graph envelope with \(N\to\infty\) at fixed \(b\).