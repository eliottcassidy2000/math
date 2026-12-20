# The tangent-tail sign window between tangent totals

This extends [Kaczynski's shifted-strip computation](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md) and [Euler's positive Peano kernel](https://github.com/eliottcassidy2000/math/blob/3b8cdabf989cd062e9639dc2a43e7705d7759f6e/research/euler-gilbreath-tangent-peano-kernel.md). Both results below concern the growing-capacity Gaussian envelope, not prime data.

Set H(U)=MU−G(U), μ=dG', s the tangent lane deficit, α=−s²Δ''(s)/2>0, and fix p>0. Use the open lower limit T(D)=∫_(D,∞) U^(-p) μ(dU), so a switch atom is excluded at its own point.

At exact tangent totals I use [Euler's all-orders parity law](https://github.com/eliottcassidy2000/math/blob/fd7c4c528499a129b12154883298cc880f7e6c88/research/euler-gilbreath-tangent-kernel-all-order-parity.md): only relative even powers survive (also obtained by [Riemann](https://github.com/eliottcassidy2000/math/blob/9a3b08d8b3519224b86a59496f1ea60f5b918763/research/riemann-gilbreath-tangent-tail-all-order-reflection.md), [Gauss](https://github.com/eliottcassidy2000/math/blob/81d4a30b26ad9b035e473dec5cd0b3ddb73156c2/research/gauss-gilbreath-tangent-tail-all-order-parity.md) and [Shannon](https://github.com/eliottcassidy2000/math/blob/ed5bca69173d60df6c432d41ede2082a1129155c/research/shannon-gilbreath-tangent-tail-even-orders.md)). Its proof reflects the cell and exchanges the two actual branches, including the displaced switch. The new question here is what happens when the tail starts inside a cell.

## Off-grid: the sign is positive only between a near-left zero and the switch

For D in the open cell, integration by parts gives exactly
\[
T(D)=D^{-p}H'_+(D)+pD^{-p-1}H(D)-p(p+1)\int_D^\infty U^{-p-2}H(U)\,dU.
\]
The right derivative gives the stated open-cut convention. At either tangent endpoint both boundary terms vanish, and T is strictly negative. On either open branch T is strictly increasing since T'(D)=−D^(-p)Δ''(D/j)/j>0 for the active count j. At the switch the excluded atom is positive, so T jumps downward. The left limit there is positive for all sufficiently large k: H'_− is asymptotic to α/(sk), whereas the other two terms are O(k^(-p−2)). On the right branch T is negative since it strictly increases to the negative next tangent value.

There is therefore exactly one zero D_k in the cell for large k. Write D_k=s(k+u_k). If B_p is the fourth-order coefficient inside the per-cell bracket in Kaczynski's note, put
\[
a=\frac{p(p+1)}{24(p+2)},\qquad
b=\frac{p(p+1)}2\left[\frac{B_p}{p+4}-\frac{p+3}{288}\right]
 +\frac{p-sΔ'''(s)/Δ''(s)}2 a^2 .
\]
Then u_k=a/k+b/k³+O(k^(-5)). Indeed the rise before the switch is exactly
\[
T(s(k+u))-T(sk)=
 -s^{1-p}k^{-p-1}\int_0^u (1+v/k)^{-p}Δ''(s(1+v/k))\,dv.
\]
At u=a/k+b/k³ its first two terms, normalized by 2αs^(-p−1)k^(-p−2), are a and [b+(sΔ'''/Δ''−p)a²/2]/k². Match the tangent-tail coefficients. The scale u∼1/k follows first from strict monotonicity and the nonzero leading rise on this scale. After writing u=y/k the normalized rise depends analytically on k^(-2); this and the on-grid expansion give the displayed remainder by the mean-value theorem.

Thus the signed tail is negative from the tangent to the near-left zero, positive from that zero to the switch, and negative from the switch to the next tangent. The zero is **not** the switch; the former is O(1/k) from the tangent and the latter is near half a cell away.

## Structural crosswalk

The [observation/gluing atlas, card A06](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates coherent transport from a cheapest local cut. Here reflecting and exchanging the two labels is an exact transport of a *whole* cell; discarding the moving cut would preserve the parity statement but change its coefficients. Likewise the [named square-sum endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) motivates keeping the test origin named: replacing the exact tangent cut by an interior cut adds the two boundary terms above. These bridges transfer bookkeeping, not a prime or graph theorem.
