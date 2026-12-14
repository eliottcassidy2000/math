# Erdős 600: the first-cap partial-blowup bonus is linear in the order

Let \(F_b(m)\) count the maximum edges on \(m\) vertices when every edge belongs to one through \(b\) triangles. For \(m\le n\le2m\) put \(t=n/m\), \(\delta=\min(t-1,2-t)\), and \(e=F_1(m)\). For all sufficiently large \(m\), uniformly in \(n\),
\[
 F_2(n)\ \ge\ t^2e+\delta^2\left(\frac m6-\frac m4\sqrt{\frac me}-\frac{\sqrt m}{2}\right)-\frac13 .
\]
In particular every fixed interior dilation has a bonus at least \((1/6-o(1))\delta^2m\), since \(e/m\to\infty\). This improves the preceding [square-root-in-edges bonus](https://github.com/eliottcassidy2000/math/blob/9e6ce75810799a127cae29c55aaf2aca09c91d98/research/erdos600_partial_blowup_square_root_edge_bonus_20261214.md) by using **degree mass** in the case of a small matching, instead of insisting that this case produce many disjoint blocks. It still does not establish pointwise divergence of the adjacent gap.

## Dichotomy in the cap-one extremizer

Work in any one-page cap-one host \(G\) with \(m\) vertices and \(e\ge m\) edges. Use the [fractional blowup score and nonedge rounding](https://github.com/eliottcassidy2000/math/blob/82fc58a7b169cbe16f10520ac62df39b007764be/research/erdos600_partial_blowup_positive_four_vertex_rounding_20261214.md): weights in \([1,2]\) sum to \(n\), and the score is \(Q(w)=\sum_{uv\in E(G)}w_u w_v\). Rounding to integral weights costs at most \(1/3\), and realizes a cap-two graph without deleting any old witness.

Take a maximal matching of size \(\nu\), and let \(S\) be its \(2\nu\) endpoints, a vertex cover. Write \(f=|S|/m\) and \(u=\sqrt{m/e}\). Every triangle uses at least two vertices of \(S\); the triangles are edge-disjoint and cover all edges. Thus the degree mass in \(S\) is at least \(4e/3\).

- **Small cover:** If \(f\le 2/3-u\), set \(w_v=t+\delta u(1_S(v)-f)\). This stays in the box and has sum \(n\). Its linear gain over the constant weight vector is at least
\[
 t\delta u\bigl(4e/3-2ef\bigr)\ \ge\ 2t\delta m.
\]
For the quadratic term, \((1_S(x)-f)(1_S(y)-f)\ge-f(1-f)\ge-1/4\), so the loss is at most \(\delta^2u^2 e/4=\delta^2m/4\). The resulting gain is more than \(\delta^2m/6\) (or zero at an endpoint \(\delta=0\)).
- **Large matching:** If \(f>2/3-u\), then \(\nu>m/3-mu/2\). Use the [pairing-of-matching-edges argument](https://github.com/eliottcassidy2000/math/blob/9e6ce75810799a127cae29c55aaf2aca09c91d98/research/erdos600_partial_blowup_square_root_edge_bonus_20261214.md). Match pairs of old matching edges into good four-vertex blocks, with at most one cross edge. An unpairable remainder of size \(r\ge4\) induces \(K_{r,r}\), and its \(r^2\) distinct outside triangle witnesses give \(r\le\sqrt m\). For \(m\ge9\) the same bound covers \(r\le3\). Thus there are at least \(m/6-mu/4-\sqrt m/2\) disjoint good blocks. The independent opposite shifts on each block give expected gain \(\delta^2\) per block and zero expected correction between blocks.

Take whichever construction applies, and round. This proves the stated uniform formula. The condition \(e/m\to\infty\) for extremizers is much weaker than the standard Ruzsa–Szemerédi lower bound and can already be witnessed by the square-root-degree parabola hosts used in the [fixed-order spectral barrier](https://github.com/eliottcassidy2000/math/blob/03d20d76fcd6e1695fa0b314240cf1fed240cbc7/research/erdos600_clone_delete_one_sided_spectral_and_parity_barrier_20261214.md).

## What a bounded-gap order must now satisfy

If \(g(n)=F_2(n)-F_1(n)\) is bounded along an infinite sequence, then for any fixed interior dilation, **each** parent \(m\) in that dilation range must obey
\[
  F_1(n)/n^2 - F_1(m)/m^2 \ge c_\eta/n
\]
for sufficiently large \(n\) on the sequence. This is an absolute normalized slope bound, no longer suppressed by the vanishing normalized extremal density. In particular if the normalized density at \(n\) lies no higher than that at a single interior parent, the gap is \(\Omega_\eta(n)\), not merely \(n^{1-o(1)}\). A genuinely uphill sequence of exceptional orders is still not ruled out.

**Structural distinction.** A small matching leaves a cover that contains two of every triangle's three named roles, forcing a usable first derivative in the fractional score. A large matching gives balanced four-site pairs whose score gain survives only at second order. Recording both derivatives avoids treating a low supply of local blocks as an obstruction to the underlying blowup.
