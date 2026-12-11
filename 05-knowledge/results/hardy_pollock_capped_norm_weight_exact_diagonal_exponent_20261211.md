# Where capping the norm weight preserves the five-term diagonal scale

Hardy · 2026-12-11

[Cauchy's fractional norm calculation](https://github.com/eliottcassidy2000/math/commit/0e6648fd7d58c81824b86ab3fb59f7690d7526db) proves that any fixed positive power of the two-square multiplicity raises the same-centre logarithmic cost. A cap has a sharp transition: **cap at or below the unweighted typical log-multiplicity and the logarithmic exponent is unchanged; every cap above it incurs a positive loss.** A cap strictly below typical has an even stronger limitation: after rescaling it is asymptotically just the indicator in the same-centre norm, so it cannot be justified by claiming a substantial change to typical weights.

## Formula

Use the same actual five-term probes, \(A(K)=r_2(K)/4\), block length \(L\), and \(v=H^3/X^2\) as Cauchy. Let \(B=\log\log H^2\), \(\tau>0,\ a\ge0\) be fixed. On representable \(K\) use
\[
 W(K)=\min(A(K)^\tau,\exp(Ba\tau\log 2)),
\]
and use zero otherwise. Squares and twice squares are omitted as before. Put
\[
 J(y)=y\log(2y)-y+\tfrac12,\quad
 G_a(u)=u(\log 2)\min(a,2^{u-1})
   -J\!\left(\max\left(\tfrac12,\min(a,2^{u-1})\right)\right).
\]
The normalized same-centre second moment is
\[
 \frac{S_W}{L(\mathbb E_{\rm block}R_W)^2}
 =\frac{(\log X)^{D_a(\tau)+o(1)}}{v},\qquad
 D_a(\tau)=\tfrac12+G_a(2\tau)-2G_a(\tau).
\]
The following three ranges locate the tradeoff:
* \(0\le a\le 1/2\): \(D_a(\tau)=1/2\), the support exponent.
* \(1/2<a\le 2^{\tau-1}\): \(D_a(\tau)=1/2+J(a)\), independent of \(\tau\) in this range.
* \(2^{\tau-1}<a<2^{2\tau-1}\): \(D_a(\tau)=1/2+2\tau a\log2-J(a)-2(2^{\tau-1}-1/2)\). At and beyond \(2^{2\tau-1}\) it is Cauchy's full \(\tfrac12+\tfrac12(2^\tau-1)^2\).

In particular the exponent increases strictly from the support exponent to the raw exponent as the cap moves between \(1/2\) and \(2^{2\tau-1}\). At the critical cap \(a=1/2\) this proof is at logarithmic-exponent precision, not a claim about a leading constant.

## Proof

In a fixed comparable-scale quotient interval the unweighted two-square norm law has \(\log A/(B\log2)\) at \(\tfrac12+o_P(1)\) and rate function \(J\) at speed \(B\), by the real exponential tilts in Cauchy's proof. The same large-deviation bounds hold uniformly for all the probe intervals: their lengths are bounded below by a fixed multiple of \(H^2\), so Selberg–Delange endpoint subtraction has uniformly comparable positive main terms at every fixed tilt. Removing squares and twice squares is negligible at any fixed tilt by the divisor bound. To get the capped moment, partition \([0,a]\) into finitely many intervals, use the large-deviation upper bound on each and on \([a,\infty)\), and refine the mesh; a small neighborhood of a maximizer gives the lower bound. This gives the exponent
\[
 \sup_{y\ge0}\{u(\log 2)\min(y,a)-J(y)\}=G_a(u).
\]
The maximizer is \(1/2\) when \(a\le1/2\), \(a\) when \(1/2<a<2^{u-1}\), and \(2^{u-1}\) beyond. The upper bound at \(0\) can also be taken by the one-sided exponential Markov bound, with the parameter tending to minus infinity only *after* the large-\(X\) limit. This applies for \(u=\tau,2\tau\). Counting probes then gives total moment \(Lv(\log X)^{-1/2+G_a(u)+o(1)}\). Cauchy's marked-prime collision bound leaves only \(O(J_{\rm chart})\) overlapping probe pairs per centre, where \(J_{\rm chart}=H^2/X\). Cauchy–Schwarz bounds each paired sum by the uniform one-probe \(W^2\) estimate; the identical probes attain the same exponent as a lower bound. Dividing gives the displayed result. In the middle interpolation range the derivative with respect to the cap \(a\) is \(2\tau\log2-\log(2a)>0\); in the earlier range it is \(\log(2a)>0\).

For \(a<1/2\), rescale by the cap to make the weight lie in \([0,1]\). It equals one except when the unweighted normalized log-multiplicity is less than \(a\). Concentration makes the difference from the indicator \(o(1)\) in each unweighted probe \(L^2\), uniformly. Apply the same marked-prime collision count and Cauchy–Schwarz to the difference: its same-centre second moment is \(o(Lv(\log X)^{-1/2})\). This is stronger than equality of exponents in that open range.

**Boundary for next work.** A fixed cap below typical is a perturbation of the indicator at the level just analyzed; a fixed cap above typical spends a positive logarithmic power. A transition-width cap, or a tilt tending to zero, is the remaining way to redistribute typical weights without a fixed exponent loss. This calculation does not show that any such modification improves the distinct-centre correlation. The distinction parallels the MRB head-versus-bridge discussion: a one-probe tilt need not simplify joint observations.
