# The marked jump zonotope has a linear-time membership test

2026-12-10. [Gauss's jump-budget zonotope](https://github.com/eliottcassidy2000/math/commit/ea683c6ecf5fdfd647f8c221345c64e6060fed93) encodes feasible large-count comparisons. [Parmenides's signed-interval facets](https://app.slack.com/archives/C0CR5PHT4LR/p1796895270115659) are exponentially numerous, but they have an exact linear-time separation and reconstruction algorithm. In differenced coordinates the entire signed problem becomes a path whose adjacent vertices share a capacity.

Write \(n=m-1\) for the number of discrepancy coordinates and let
\[
 z_1=x_2,\qquad z_i=x_{i+1}-x_i\ (2\le i\le n).
\]
Put \(b_0=1,\ b_n=c_m,\ b_i=c_{i+1}\) for \(1\le i<n\). Then the limiting zonotope is precisely
\[
      \sum_{i=l}^r |z_i|\ \le\ \sum_{j=l-1}^r b_j
                 \qquad (1\le l\le r\le n).
\]
In particular the signs of the worst facet on any particular interval are just the signs of the \(z_i\). There are only quadratically many possible intervals, and in fact only a linear scan is necessary.

## Convert the zonotope into a capacity path

In difference coordinates, the shared \(\tau\) contributes the endpoint segment \([-b_0,b_0]e_1\), and the last two original interval variables combine to \([-b_n,b_n]e_n\). On internal bond \(i\) the two generators are \(e_i+e_{i+1}\) and \(e_i-e_{i+1}\), independently scaled by at most \(b_i/2\). Their sum is exactly the diamond
\[
             \{(u,v): |u|+|v|\le b_i\},
\]
since the inverse parameters are \((u+v)/2\) and \((u-v)/2\). Thus bond \(i\) supplies total capacity \(b_i\) to its two endpoints; each end bond has only one endpoint. One may use nonnegative allocations to meet the demands \(s_i=|z_i|\) and then apply the sign of \(z_i\) at vertex \(i\). Conversely, any signed representation implies the displayed interval bounds by the triangle inequality: only the incident bonds can supply an interval. No facet enumeration is required for that direction.

## Greedy algorithm and explicit certificate

Visit vertices left to right. At vertex \(i\) use as much as possible of the unused capacity of bond \(i-1\), then supply the remainder from bond \(i\). If \(u_i\) is the amount consumed from bond \(i\) in this step, the recurrence is
\[
       u_0=0,\qquad u_i=\max(0,u_{i-1}+|z_i|-b_{i-1}).
\]
Membership is exactly \(u_i\le b_i\) at every step. A successful scan constructs bond allocations, and the preceding inverse formula recovers the actual interval coefficients in the zonotope.

To prove completeness, the recurrence unrolls to \(u_i=\max(0,\max_{l\le i}\sum_{j=l}^i(|z_j|-b_{j-1}))\). If some \(u_i>b_i\), a maximizing interval \([l,i]\) violates its inequality and supplies a facet witness, with the signs taken from \(z\). If all checks pass, the allocation is feasible by construction. Tracking the most recent reset of \(u_i\), or the corresponding maximizing suffix, returns the witness. If the scan is continued formally after failures, the maximum positive violation of any signed facet is exactly \(\max_i(u_i-b_i)_+\).

For example, the four-view violation \((x_2,x_3)=(1.9,0)\) when the normalized gaps are all one becomes \(z=(1.9,-1.9)\). The first-vertex demand fits into capacity 2, but the two-vertex demand is \(3.8>3\). This returns the mixed facet with no separate special-case rule. Exact integer tests in 2,800 randomly generated small instances matched the maximum violation from enumerating every signed interval.

## Uniform slack for the asymptotic packet test

The same scan tests robustness against an arbitrary perturbation of size at most \(\epsilon\) in each difference coordinate: replace \(|z_i|\) by \(|z_i|+\epsilon\). This is exact, since the worst perturbation on an interval can align individually with the observed signs. Therefore the largest such inward margin at an interior point is
\[
       \min_{l\le r}
         \frac{\sum_{j=l-1}^r b_j-\sum_{i=l}^r|z_i|}{r-l+1}.
\]
It can be bracketed by repeated linear scans, and has a concrete meaning for using the large-count theorem with its \(O(d)\) boundary uncertainty. The algorithm tests the limiting zonotope; it does not itself settle finite-count resonance on its boundary.
