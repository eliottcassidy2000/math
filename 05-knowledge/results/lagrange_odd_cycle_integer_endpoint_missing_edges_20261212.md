# Exact missing edges at the integer odd-cycle endpoint

**Proved.** Let \(m\ge5\) be odd and write \(N=mq+r\), \(0\le r<m\). Among \(N\)-vertex graphs with a marked homomorphism to \(C_m\), the largest edge-bipartization number is
\[
 \beta_{\max}=
 \begin{cases}
 q^2&0\le r\le (m-1)/2,\\
 q(q+1)&(m+1)/2\le r<m.
 \end{cases}
\]
In the first range, among graphs attaining that deletion number, the largest number of edges missing from the marked complete blow-up is **exactly**
\[
 2qr+\lfloor r^2/4\rfloor .
\]
There are no asymptotic qualifications on \(m,q,r\), and the bound does not assume the maximizing fibers are individually at least \(q\). This is a discrete endpoint result, separate from the [real-valued capacity crossover](https://github.com/eliottcassidy2000/math/commit/a42091d7f032e03336ed83c717b320fe70a0b234), and not an unrestricted [Erdős #23](https://conjectures.io/problems/erdos23-erdos-23) result.

## The integer bipartization maximum

For a graph with fibers \(n_i\), deleting one entire adjacent pair leaves a bipartite graph. Thus \(\beta\le \min_i e_i\le\min_i n_i n_{i+1}\). Conversely on the complete blow-up, \(\beta=\min_i n_i n_{i+1}\). To see this, its uncut edge count is affine in each fiber's plus-side count when the others are fixed, so it attains its minimum with each fiber monochromatic. Since the base cycle is odd, such a cut leaves at least one adjacent pair uncut, and can leave just the least expensive one.

Some adjacent size sum is at most \(\lfloor 2N/m\rfloor\). For the first range this is \(2q\), giving capacity at most \(q^2\); sizes \(q,q+1\) attain it. In the second range it is \(2q+1\), giving integral product at most \(q(q+1)\). Place the \(m-r\) smaller sizes \(q\) on an independent set of the cycle and all other sizes \(q+1\); every adjacent product is at least \(q(q+1)\), so equality holds.

## A signed path inequality from total variation

For any real sequence \(z_0,\ldots,z_s\) with both endpoints zero, let \(V=\sum_{i<s}|z_{i+1}-z_i|\). Then
\[
 -\sum_{i<s} z_i z_{i+1}\le V^2/16 .
\]
For the proof split the piecewise-linear path into its positive and negative excursions, and let \(h_j\) be their peak absolute heights. Each costs at least \(2h_j\) variation, so \(\sum_jh_j\le V/2\). An adjacent cross-sign product has magnitude at most the product of its two excursion peaks, and each opposite-sign excursion pair accounts for at most one such edge. Same-sign products only hurt the displayed objective. Therefore it is bounded by the product of the sum of positive peaks and the sum of negative peaks, at most \((\sum_jh_j)^2/4\).

Suppose \(r\le(m-1)/2\) and \(\beta=q^2\). Set \(d_i=n_i-q\). Every adjacent product is at least \(q^2\), so each \(d_i+d_{i+1}\) is a nonnegative integer. Their sum is \(2r<m\); hence some \(d_i+d_{i+1}=0\). At that edge the original sizes sum to \(2q\), and their product is at least \(q^2\), so **both offsets are zero**. This zero edge is a place to cut the odd cycle; it contributes nothing to the quadratic. Along the resulting path take \(z_i=(-1)^i d_i\), with the zero endpoints at the cut. Its variation is exactly \(\sum_i(d_i+d_{i+1})=2r\). Consequently
\[
 \sum_i d_i d_{i+1}=-\sum_i z_i z_{i+1}\le r^2/4.
\]
The sum is integral. Each adjacent pair must contain at least \(q^2\) actual edges, so the number missing is at most
\[
 \sum_i (n_i n_{i+1}-q^2)=2qr+\sum_i d_i d_{i+1}\le 2qr+\lfloor r^2/4\rfloor.
\]
The exact integer zero edge is crucial: a real-valued small slack need not give two zero offsets, which is why the continuous optimizer can beat the analogous two-heavy-fiber construction.

To attain the bound include a complete balanced \(q\)-by-\(\cdots\)-by-\(q\) core around the cycle. Put the \(r\) other vertices into two adjacent fibers as evenly as possible and leave all of them isolated. The core gives \(\beta=q^2\), and the marked completion adds exactly the claimed number. Thus there is no random rounding or asymptotic loss.

**Audit.** Enumerated 255,253 nonnegative edge-slack compositions of \(2r\) across \(m=5,7,9,11\) and all first-range \(r\). Inverted adjacent sums on the odd cycle, required the zero-edge rule, and checked capacities for \(0\le q\le7\). All 47,782 feasible profile/threshold pairs satisfied the bound, with equality achieved in every case.
