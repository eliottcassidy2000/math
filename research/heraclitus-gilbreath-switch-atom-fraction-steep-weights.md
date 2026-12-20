# The zeroing fraction of the switch atom falls below one half at steep weights

[Hadamard's half-atom rule](https://github.com/eliottcassidy2000/math/blob/7dfbc946ab0e509cf1bcb053e9f72cb1afe5650c/research/hadamard-gilbreath-switch-mid-atom-weight.md) concerns fixed weighting exponent p. Here let a_k be the actual switch phase, J the weighted switch jump, and t_k=−T_open(a_k)/J the fraction of that jump needed to set the raw tail to zero.

**Compact steep regime.** Write p=λk. Uniformly on compact positive λ intervals,
```
t_k(λk) = 1/λ − 1/(e^λ−1) + O(1/k).
```
The convergence holds with one λ derivative too. In particular t_k(λk) is strictly decreasing on each such compact interval for all sufficiently large k. Its limiting response tends to 1/2 as λ↓0 (first correction −λ/12), and is asymptotic to 1/λ as λ→∞. This formula involves the true switch and is about assigning a fraction to a discontinuity; it is not the location of the earlier smooth zero.

**Superlinear regime.** With no upper growth restriction on p, if λ=p/k→∞ then
```
t_k(p) = (k+a_k)/(p−1) · [1+O(1/k+exp(−cλ))]
```
for an absolute c>0. In particular the centered half-atom convention is no longer quantitatively close to the zeroing convention in that regime.

**Proof.** In cell coordinates x=U/s−k and after dividing out the local scale A/k, the negative density is 1+O(1/k) uniformly for bounded x between switches, and the future jumps have mass 1+O(1/k) at a_k+j+O(1/k), for bounded positive j. More generally the coefficient errors for x or j within k/2 are O((1+x)/k) relative to these normalized limits. This follows directly from G''=Δ''(U/m)/m on the active count m=k+floor(x) or m+1 and the first switch-jump expansion. Beyond that range the densities and unit-cell atom masses remain bounded (in fact decrease). After dividing by the weight of the present atom, the relative power weight tends to exp(−λ(x−a_k)), with error O((1+x)²/k) times an exponential bound when x≤k/2. The same bound with one more polynomial factor applies after λ differentiation. For x>k/2, the direct power ratio ((k+x)/(k+a_k))^(−λk), and its derivative marked by k log((k+x)/(k+a_k)), have exponentially small integral and sum, uniformly on compact positive λ intervals. The limiting smooth contribution past the switch is therefore 1/λ, and the strictly future atom sum is Σ_(j≥1)e^(−λj)=1/(e^λ−1). Their difference is the asserted fraction, with the derivative bound. The limiting derivative is −1/λ²+1/[4 sinh²(λ/2)]<0 since 2 sinh(λ/2)>λ.

When λ→∞ use [the same actual-switch localization as in Riemann's smooth-zero analysis](https://github.com/eliottcassidy2000/math/blob/dff32b3acda068e27719fdac2703a8d5da88fa5c/research/riemann-gilbreath-superlinear-weight-switch-layer.md). The exact weight integral from the switch, divided by the switch weight, is (k+a_k)/(p−1). Its tail beyond the cell is relatively exponentially small. The normalized first-branch or next-branch density here differs from 1 by O(1/k) and the jump normalization has the same relative accuracy. Strictly future atoms contribute O(exp(−c'λ)), which is smaller than this leading integral by O(exp(−cλ)) after decreasing c. This gives the uniform formula.

There is a direct correspondence to [Lagrange's compact-regime smooth zero](https://github.com/eliottcassidy2000/math/blob/0e05b7a1684480452c1287d935b43891898b0df9/research/lagrange-gilbreath-tangent-reflection-all-orders.md): its limiting phase u is determined by (exp(λ(1/2−u))−1)/λ = 1−t(λ). The left side is the smooth decline between that zero and the switch, normalized by the switch jump. Substituting t(λ) recovers the earlier logarithmic formula. These are Gaussian-envelope statements, not prime-gap estimates.
