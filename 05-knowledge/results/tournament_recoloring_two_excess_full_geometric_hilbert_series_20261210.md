# Complete geometric kernel at two cycles beyond the color budget

2026-12-10. Extend [the decoded first and next kernel layers](tournament_recoloring_fixed_stratum_first_subdiscriminant_20261210.md) and [Euler's degree-two stable-range calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796912471896769). When k=q+2, **every** geometric kernel degree can be classified. This uses decoded occupancies and does not apply to cancellation after summing ordinary trace channels.

Put \(r=q+1\), \(k=r+1\). Work in the symmetric slot-polynomial ring over Q. Let \(I_s\) be the ideal of symmetric polynomials that vanish whenever the k slots have at most s distinct values. The target is \(I_{r-1}\). On an r-value configuration there is exactly one duplicated value y; the other r−1 values \(z_1,\ldots,z_{r-1}\) occur once. There is an exact sequence of graded vector spaces
\[
 0\longrightarrow \Delta_k^2\operatorname{Sym}_k
 \longrightarrow I_{r-1}
 \xrightarrow{\ \mathcal R\ }
 \mathbb Q[y]\otimes\operatorname{Sym}_{r-1}
       \,[\text{degree shift }r(r-1)]
 \longrightarrow 0,
\]
where \(\mathcal R(f)\) is the restriction to \((y,y,z_1,\ldots,z_{r-1})\) divided by \(2\Delta(y,z)^2\).

Consequently the full geometric kernel has Hilbert series
\[
  \frac{t^{r(r-1)}}{(1-t)\prod_{j=1}^{r-1}(1-t^j)}
      + \frac{t^{r(r+1)}}{\prod_{j=1}^{r+1}(1-t^j)} .
\]
In particular the first three kernel dimensions are 1,2,4 for r≥3, and 1,2,3 for r=2. The second excess is a true exceptional occupancy regime, not the stable range with at least two excess slots *above* the first visible r values.

## Restriction and its kernel

The double-zero argument from the preceding calculation says the restriction is divisible by \(\Delta(y,z)^2\); the residual is symmetric in the r−1 singletons. If it is zero, all r-value patterns vanish because all such patterns have just one doubled value. Thus the kernel of \(\mathcal R\) is \(I_r\). Since k=r+1, vanishing at at most r values is exactly vanishing on all pairwise diagonals. A symmetric polynomial with that property is divisible by \(\Delta_k^2\) (divide once to obtain an alternating polynomial, which also vanishes on the diagonals). This identifies the first term.

## Explicit lift of every residual polynomial

Use the global slot power sums \(P_j=\sum_{i=1}^k x_i^j\), and for each r-subset J the subset power sums \(Q_{J,j}=\sum_{i\in J}x_i^j\). For any polynomial expression A in these two sets of symbols,
\[
             F_A(x)=\sum_{|J|=r}\Delta(x_J)^2\,
                             A\big((P_j)_j,(Q_{J,j})_j\big)
\]
belongs to \(I_{r-1}\). On the one-duplicate pattern, only subsets choosing one of the two copies of y and every singleton survive. Both yield the same symbol values \(P_j=2y^j+\sum z_i^j\) and \(Q_j=y^j+\sum z_i^j\). Hence \(\mathcal R(F_A)=A(P,Q)\). In particular \(y=P_1-Q_1\), and every singleton power sum is \(Q_j-(P_1-Q_1)^j\). Over Q these generate the full symmetric ring in the singletons, so every separately symmetric residual polynomial lifts, respecting degree. The Hilbert series is then the sum of the two shifted polynomial-ring Hilbert series in the exact sequence.

This calculates the decoded geometric subspace, not the extra antisymmetric aliases of the unmarked moment obtained by summing occupancy channels.
