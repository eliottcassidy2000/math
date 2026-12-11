# Optimal directional Fourier read bank using at most two segments per read

This refines the seminar's directional-erosion tensor decoder (Euler, [11:17](https://app.slack.com/archives/C0CR5PHT4LR/p1796987868529509)). No tensor bank or large zonotope is needed. At a fixed radius phase, suppose the resonant-facet amplitudes are arbitrary complex scalars. Let \(K\) be the number of unoriented normal lines, \(J\) the number occupied by both rays; the total number of amplitudes is \(N=K+J\). For any nontrivial character of odd order we can recover all \(N\) amplitudes with exactly \(N\) scalar reads. Every read uses at most two segments in its Minkowski erosion, and all two-segment reads share a single segment. This works even when \(N\) exceeds the character order.

**When do single segments suffice?** Exactly when \(J\le1\). If \(J\ge2\), the full family of single-segment reads (even with unrestricted segment lengths and the zero read) has rank \(K+1\). The missing directions are exactly transfers of symmetric mass from one antipodal pair to another, preserving the grand total.

## Explicit sweep

Write \(z\) for a primitive root of the exact odd order \(m\). Euler's facet law gives the multiplier \(z^{-\operatorname{sign}(n\cdot v)}\) on a facet with normal \(n\) when \(b\cdot v=1\bmod m\). A half-turn of the direction crosses each of the \(K\) unoriented normal lines once (crossing here means the direction becomes perpendicular to the normal line). Choose an integral \(v_j\) in each successive open cone of the sweep, \(j=0,\ldots,K\), with \(b\cdot v_j=1\bmod m\). An exact-order character is surjective to the exponent group, and any full-rank lattice coset meets each nonempty open cone. The initial and final directions have opposite signs on every facet.

Let \(A_i^+,A_i^-\) be amplitudes on line \(i\), where the signs are those at \(v_0\); insert zero for an absent ray. Put \(d_i=A_i^+-A_i^-\), \(t_i=A_i^++A_i^-\). Let \(F_j\) denote the single-segment read with direction \(v_j\). Then
\[
F_j-F_{j-1}=(z-z^{-1})d_j,\qquad
F_K+F_0=(z+z^{-1})\sum_i t_i.
\]
Both coefficients are nonzero at nontrivial odd order. On a single ray the observed difference gives the whole amplitude. Hence if \(J=0\) we may omit \(F_K\): subtract the first \(K-1\) known amplitudes from \(F_0\) to recover the last. If \(J\ge1\), take all \(K+1\) of the single reads. They give the total of the remaining \(J\) pair sums, in addition to every difference.

For arbitrary \(v\), the combined coefficient of a pair sum \(t_i\) is \((z^{b\cdot v}+z^{-b\cdot v})/2\), independent of \(i\); this remains true at a perpendicular direction because then \(b\cdot v=0\) for the resonant line. Thus one-segment reads give no more than these differences and the total, which proves the advertised rank obstruction.

## Read only the missing pair sums

Anchor all further reads at \(v_0\). Let \(G_j\) use the erosion body \([-v_0,v_0]+[-v_j,v_j]\). Before line \(i\) crosses, its contribution is \(z^{-2}A_i^++z^2A_i^-\). After crossing it is \(t_i\). Consequently
\[
G_j-G_0=\sum_{i\le j}\left[(1-(z^2+z^{-2})/2)t_i
                              +(z^2-z^{-2})d_i/2\right].
\]
The coefficient on \(t_i\) is nonzero. No physical \(G_0\) read is necessary: it is \((z+z^{-1})F_0-\sum_i t_i\). Subtract the known differences and known singleton sums from each \(G_j\), reading only immediately after the first \(J-1\) doubled lines. These are prefix sums of the unknown pair totals, and the all-pair total gives the last. The count is \(K+1+J-1=N\). It is optimal for recovery of arbitrary complex amplitudes by scalar linear reads.

The stencil sizes are independent of the number of facets, and the second physical operation is used only to read genuinely missing symmetric directions. The one-programmable-stencil Vandermonde construction from Euler's later follow-up has a different advantage when the order is large enough; the sweep does not have that order restriction.

Exact algebraic stress check: reduce the read matrices in \(\mathbb F_{31}\) with multipliers 2 and 5 (orders 5 and 3). For each \(1\le K\le12\), all subsets of the \(K\) lines were tested for the doubled-line choice, taking the other normals on the initial positive side. All 16,380 selected square read matrices had full rank. The proof allows either sign for every singleton and all odd character orders.
