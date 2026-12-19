# Extra stabilizers of successful unequal-precision rank-two boards

A companion to the [unequal column-precision lift test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/34c06265c1079173529f13f2130fb40afe519f48/research/hardy-shared-source-smith-mixed-precision-completion-count.md). The following is an ordinary projective DVR calculation. It neither assumes nor constructs Frobenius descent.

## All individually marked directions

Anchor the named directions 0 and ∞ **pointwise**. Work modulo π^B with B at least every individual direction precision b_j, so the residual projective group is diagonal scaling by the unit u. In the chart of a point write its coordinate as x_j if its first homogeneous coordinate is a unit, and otherwise write its reciprocal-chart coordinate. Scaling acts by u or u^(-1), respectively. A point is fixed precisely when
`(u−1)x_j=0 mod π^(b_j)`
in either chart. Write v_j=min(b_j,vπ(x_j)). All marked points are fixed if and only if u≡1 modulo π^m for
`m=max_j (b_j−v_j)`.
For m>0 the orbit size is (q−1)q^(m−1), and the stabilizer has size q^(B−m). For m=0 the orbit is a singleton with the entire unit group as stabilizer. Neither success nor the count of points enters this formula. Unordered configurations, or anchors that can be swapped, would add permutation stabilizers and are excluded here.

## Conditional census on successful boards

For an exact example of conditioning on gluing, take r≥2 marked column directions (1,π^e z_j), all in the first chart, with b_j=e+D_j and D_j≥1. The anchors describe the chart and are not among these sum generators. The target is O ⊕ π^e O. The marked board fills it precisely when the z_j mod π are not all equal, since the normalized residue columns are (1,z_j). This decision is already fixed by the given markings. Diagonal scaling acts on the z_j through units modulo π^D, where D=max D_j, so use this effective ambient group for sizes. For h≥0 let d(h)=#{j:D_j≤h}. The number N_h of successful marked boards with m≤h is
```
Q_h = q^(sum_j min(D_j,h))
N_h = Q_h (1−q^(−d(h)))   if h < D
N_h = Q_h (1−q^(1−r))     if h ≥ D.
```
To prove it, the cutoff forces z_j to be divisible by π^max(D_j−h,0), leaving exactly Q_h boards. If any coordinates are forced zero in the residue field, failure means every remaining one is also zero, with probability q^(−d(h)). If none is forced zero, failure means all r independent residues agree, with probability q^(1−r). Since N_0=0, there are exactly (N_h−N_(h−1))/((q−1)q^(h−1)) successful projective orbits of exact depth h>0. If the physical chart group has more digits than D, all stabilizers acquire the same invisible congruence kernel.

In particular with r=2 and D_1<D_2, the first possible depth D_1 has q^D_1 successful orbits; each higher depth through D_2 has (q−1)q^(D_1−1). Exactly 1/q of all successful boards have a nontrivial stabilizer in the effective depth-D_2 group. When D_1=D_2, none do. Thus the rank test and the stabilizer distribution really couple to the uneven precision, even though at each individual board the stabilizer is read by one maximum.
