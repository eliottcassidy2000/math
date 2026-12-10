# An elliptical packing bound sharpens the Singer-type gap coefficient

December 10, 2026. This improves [Gauss's two-sided Sidon window](gauss_erdos30_singer_two_sided_short_window_20261210.md), for cyclic perfect difference sets of \(q+1\) points modulo \(q^2+q+1\), not for a general Sidon set. The largest clockwise gap satisfies
\[
G\ge \frac32 q + \left(\frac12-\frac{\pi}{24}\right)\sqrt q-O(q^{1/4}).
\]
The coefficient is \(0.36910\ldots\), replacing \(5/6-\sqrt2/3=0.36192\ldots\).

## Two half-windows share one quadratic budget

Take the left and right half-windows of radius \(t\) around a mark, excluding the marked point. If there are \(n_1,n_2\) marks on the two sides, then
\[
n_1^2+n_2^2\le t+O(t^{3/4}).
\]
In fact all the positive differences internal to either side are collectively distinct by the Sidon property, even across the two sets of endpoints. Unwrap the two intervals, each of width at most \(t\). For side \(i\) count the pairs of rank stride at most \(k_i=\lfloor n_i/t^{1/4}\rfloor\). There are \(M_i=k_i n_i-k_i(k_i+1)/2\), and their distance sum is at most \(t k_i(k_i+1)/2\) by the stride telescoping identity. Distinctness gives \((M_1+M_2)^2\le t\sum_i k_i(k_i+1)\). The usual single-window bound gives \(n_i=O(\sqrt t)\). With \(S=n_1^2+n_2^2\), the left side is \(S^2/t^{1/2}+O(t^{5/4})\), and the right side is \(S t^{1/2}+O(t^{5/4})\), proving the claim. This keeps the imbalance, which the separate linear and two-sided caps discarded.

## Integrate the exact run cap

Let \(D=\sqrt{t+O(t^{3/4})}\), choosing a fixed upper constant large enough for the bound above. In a run of \(b\) short gaps, at rank \(i\) the visible left and right counts are bounded by \(i,b-i\) and lie in the radius-\(D\) quarter disk. Scale \(b=D\beta\), \(i=Dx\), and use symmetry. For \(0\le x\le\beta/2\) their maximal sum in scaled units is
\[
\min(\beta,g(x)),\qquad
g(x)=
\begin{cases}
x+\sqrt{1-x^2},&x\le1/\sqrt2,\\
\sqrt2,&x\ge1/\sqrt2.
\end{cases}
\]
For example in the first range it is optimal to use all the left allowance \(x\) until the sum \(\beta\) is possible; in the second range balanced counts either reach \(\beta\) or reach the disk's top sum. The maximal arc count in this run is at most \(D^2F(\beta)+O(b)\), where half the summed degrees gives
\[
F(\beta)=\int_0^{\beta/2}\min(\beta,g(x))\,dx.
\]
The Riemann sum error is uniform \(O(b)\): on each half of the run the degree cap is monotone and at most \(b\).

For \(0\le\beta\le1\), \(F(\beta)=\beta^2/2\). For \(1<\beta<\sqrt2\), set \(x_0=(\beta-\sqrt{2-\beta^2})/2\); splitting the integral there gives \(F'(\beta)=\beta-x_0\ge1/\sqrt2\). For \(\beta\ge\sqrt2\), direct integration gives
\[
F(\beta)=\beta/\sqrt2+\pi/8-1/2.
\]
In particular \(F(\beta)=1\) at \(\beta_*=\sqrt2(3/2-\pi/8)\).

If the total run budget \(\beta=r(t)/D\) is at least \(1.7\), the desired census is automatic. Otherwise, if all runs have scaled length \(\le1\), their sum of caps is at most \(\beta/2<0.85\), so cannot supply the required \(t\) distances for large \(t\). If one run has length at least 1, let \(\gamma\le0.7\) be the sum of the others. Their sum of caps is at most \(\gamma^2/2\). Adding \(\gamma\) to the largest run increases its cap by at least \(\gamma/\sqrt2\), so the total cap is at most \(F(\beta)\). The errors sum to \(O(r(t))\). Since all \(t\) positive distances from 1 through \(t\) exist, and \(D^2=t+O(t^{3/4})\), this proves
\[
r(t)\ge \beta_*\sqrt t-O(t^{1/4}).
\]
Cyclic unwrapping is valid in the application \(t\le q/2\) because the selected differences are shorter than the modulus. Runs of short gaps contain every short arc.

Finally apply the sorted-gap loss ledger from [the preceding proof](gauss_erdos30_singer_two_sided_short_window_20261210.md) and sum this census for \(t\le\lfloor q/2\rfloor\). The resulting coefficient is \(\beta_* /(3\sqrt2)=1/2-\pi/24\).
