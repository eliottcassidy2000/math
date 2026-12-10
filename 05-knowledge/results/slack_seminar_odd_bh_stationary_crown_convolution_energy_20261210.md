# Odd B_h: every balanced wing sum has critical energy and stays singular

Dec 10, 2026. This extends the [B_3 stationary pair law](https://github.com/eliottcassidy2000/math/blob/498a0a06394fcc65eb7ed456c6320eb497a10cc4/05-knowledge/results/erdos41_stationary_crown_critical_pair_energy_20261210.md) and [the even/odd crown comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796945204703879) to lower-order **convolutions of the input scenery**, not just the original measure.

Let \(A\subset\mathbb N\) have distinct unordered sums of h terms, allowing repetitions. Suppose \(A(X)\ge cX^{1/h}\) for all large X. Consider a stationary law on blow-downs \(X^{-1/h}\sum_{a\in A}\delta_{a/X}\) under \(S_R\mu(B)=R^{-1/h}\mu(RB)\), with \(R>b/a\) for the fixed compact crown \(I=[a,b]\subset(0,\infty)\). For \(1\le r<h/2\), set
\[
 s=2r/h,\quad d=h-2r,\quad \eta_\mu=(\mu|_I)^{*r},\quad
 C_h(r)=(h-r)!\,r!.
\]
Then \(\eta_\mu\) is almost surely purely singular and has finite s-Riesz energy. More precisely,
\[
 \mathbb E\int_0^1 \frac{(\eta_\mu\otimes\eta_\mu)\{|x-y|\le t\}}{t^s}\,\frac{dt}{t}
 \ \le\ (d+2)C_h(r)c^{-d}\log R .
\]
In particular no such wing-sum measure charges a sigma-finite \(\mathcal H^s\) set. These conclusions also hold for mixed r-fold crown convolutions on any bounded family of subcrowns of I, by domination. Thus for odd \(h=2r+1\), even **after r-fold convolution** the stationary crown cannot acquire any absolutely continuous part, but it cannot be supported on a thin critical \((h-1)/h\)-dimensional additive sumset either. For h=3 this recovers the existing one-wing restrictions, not a solution of Erdős #41.

## Signed packing for unequal wings

The signed law with \(h-r\) positive inputs and r negative inputs is dominated by \(C_h(r)\) times Lebesgue measure. Indeed, discard bounded-chart tuples with a value appearing on both signs. Such tuples have \(O(X^{(h-1)/h})\) count by the packing upper bound \(A(T)=O(T^{1/h})\), so their normalized mass goes to zero. Equality of two signed outputs yields equality of unordered h-term positive sums after moving the negative wings to the opposite sides. Since each original positive/negative pair was disjoint as a multiset, the signed multiset is its unique decomposition, giving at most \((h-r)!r!\) ordered tuples per integer output. The local packing upper bound follows directly by counting all unordered h-term sums of points in an interval, whose outputs lie in an interval h times as long. This also gives atomlessness and uniform bounded mass on fixed compact charts, and the assumed lower bound passes to \(\mu([0,t])\ge ct^{1/h}\). Vague convergence on compact charts and then monotone exhaustion give the stated signed domination.

## Critical energy

Put the r positive and r negative balanced inputs in the same crown \(R^jI\), restricting the difference of their crown sums to be within \(\delta\) of zero. Put all d extra positive inputs in \([0,\delta]\). The complete signed output lies in \([-\delta,(d+1)\delta]\). The input events for different j are disjoint since the crown inputs are distinguished by their roles. For the crown \(I\) define \(D_I(\mu,t)=(\eta_\mu\otimes\eta_\mu)\{|u-v|\le t\}\). By multiplying by the guaranteed \(d\)-fold small-input mass, followed by normalization of the crown sums, signed packing gives the deterministic bound
\[
 \sum_{j\ge0}\frac{D_I(S_R^j\mu,\delta R^{-j})}{(\delta R^{-j})^{2r/h}}
 \le (d+2)C_h(r)c^{-d}.
\]
There is no independent-scales assumption. At stationarity, integrate \(\delta\) from \(1/R\) to 1 against \(d\delta/\delta\) to obtain the claim. Standard potential covering then gives the zero-mass consequence at the critical dimension.

## No regularization under the balanced convolution

Use disjoint crowns again, but put the d extra inputs in \([0,\epsilon]\), with \(\epsilon>0\) fixed at the base scale and rescaled to \([0,\epsilon R^j]\) for the j-th crown. Let \(\nu_\mu\) be the signed-output law on the base chart, keeping all d small inputs and the two r-fold wing sums. Total degree is h, so its normalization under S_R has mass factor exactly \(R^{-1}\). Consequently
\[
 \sum_{j\ge0}\frac{\nu_{S_R^j\mu}([-\delta R^{-j},\delta R^{-j}])}{2\delta R^{-j}}
 \le C_h(r).
\]
By stationarity and Fatou this implies almost surely \(\liminf_{t\downarrow0}\nu_\mu([-t,t])/(2t)=0\) for every fixed positive rational \(\epsilon\): truncate the sum at any J first and then let J grow. If \(\eta_\mu\) had an absolutely continuous component, keep a nonzero bounded compactly supported density f from that component. The density \(f*\tilde f\) is continuous and strictly positive in a neighborhood of zero, because its value at zero is \(\|f\|_2^2\). Choose rational \(\epsilon\) with \(d\epsilon\) inside that neighborhood. The d small inputs have positive mass, so convolving them with \(f*\tilde f\) gives strictly positive lower density of \(\nu_\mu\) at zero, a contradiction.

For \(d=0\) the same disjoint-crown budget would be critical at s=1. Cauchy on a partition of the bounded sum interval gives a uniform positive lower density there for any nonzero wing mass, recovering the even obstruction. In the odd case, one small mark translates the balanced autocorrelation, so the nonzero-wing contradiction now requires an actual smoothing assumption.
