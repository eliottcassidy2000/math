# A switch-centered law for superlinear weights in the Gaussian Gilbreath model

The [linear-weight profile](https://github.com/eliottcassidy2000/math/blob/9fc5b5472b9b6385010f1b2f1a7422cd92a65bf4/research/cauchy-gilbreath-tail-zero-growing-exponent.md) (also obtained by [Lagrange](https://github.com/eliottcassidy2000/math/blob/0e05b7a1684480452c1287d935b43891898b0df9/research/lagrange-gilbreath-tangent-reflection-all-orders.md)) does not give uniform estimates as p/k→∞. In that regime normalize at the **actual** switch S=s(k+θ_k), rather than the nominal midpoint. Write a=G'(S+)−G'(S−)>0 for its curvature atom and c_-=−G''(S−)>0 for the positive pre-switch density of the smooth decline.

For p/k→∞ the raw signed open tail still has one zero D_k in the cell. Uniformly in this regime, with some absolute c>0 for the fixed lane model,
\[
(p-1)\log(S/D_k)=\log\frac{(p-1)a}{S c_-}+O(k^{-1}+e^{-cp/k})
=\log(p/k)+O(k^{-1}+e^{-cp/k}).
\]
Thus the zero-to-switch gap in cell units is asymptotic to (k/p) log(p/k). In particular if p ∼ β k² log k for β>0 then
\[
(D_k/s-k)=\frac12+\frac{C-1/β}{k}+o(1/k),
\]
where C is the [actual rounding displacement](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md). This identifies the scale where both the rounding and the tail zero move the cutoff at the same order. In the Gaussian lane C<0: the rounding and the zero both shift left. This compares to [Fermat's midpoint strip law](https://github.com/eliottcassidy2000/math/blob/e0e68febd0d192910cd5c633c2181cbea9c07df4/research/fermat-gilbreath-midpoint-fifth-order-switch-strip.md), but concerns the **raw** tail with growing p, not the boundary-corrected tail with fixed p.

## Proof

In each late cell j the positive density c(U)=−G''(U) is −Δ''(U/l)/l for l=j or j+1. Thus it is comparable to 1/j, and all late switch masses are comparable to 1/j. On [S−s/4,S+s/4], uniformly on both sides, c(U)=c_-(1+O(1/k)); the smooth and jump amplitudes on this window are not substitutes for one another. The jump law follows from Δ'(U/(k+1))−Δ'(U/k) and gives S c_-/a=k(1+O(1/k)).

For D∈[S−s/4,S), the full smooth decline has weighted magnitude c_-D^(1−p)/(p−1) times 1+O(1/k+exp(−c p/k)). Indeed below S+s/4 use the relative density estimate; the integrated pure power after S+s/4 is smaller by at least (D/(S+s/4))^(p−1), and the actual later density is bounded by a constant times c_-. The first atom contributes exactly a S^(-p). The sum of later atoms is O(a S^(-p) exp(−c p/k)): their distances from S grow at least linearly in their cell index, their amplitudes are uniformly O(a), and the sum of the decreasing powers is bounded by its first term plus the tail integral. For example use (1+s m/(2S))^(-p), m≥1; both the first term and the integral from 1 to infinity have the claimed bound.

At D=S−s/4 the negative smooth term dominates, since its ratio to a S^(-p) grows at least like exp(c p/k)/(p/k). At S− the ratio is asymptotic to k/p, so the open left limit is positive. The tail increases strictly along the first branch. It drops at S, and the second branch is strictly negative since it increases to the negative next tangent. Equating the first atom and the smooth magnitude at the unique zero, absorbing subsequent atom errors, gives the logarithmic formula. Expanding 1−D_k/S then proves the distance and critical-scale statements. This does not assert any prime-gap estimate.

The [marked first-zero atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/12fb17877f63b34a69734ed326ead61d5afc6584/abstract-concepts/gilbreath-weighted-curvature-tail-first-zero.md) distinguishes the cutoff from the switch. Here the correct anchor itself is part of the observable: replacing S by the midpoint at β fixed loses the C term even in the leading 1/k coefficient.
