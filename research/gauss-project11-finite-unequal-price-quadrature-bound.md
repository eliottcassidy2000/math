# A finite-name quadrature bound for unequal cactus price classes

For a compressed square with m cheapest-edge classes and cross-ratio at most K>1, its common/separate price ratio is at most
```
Q_m(K) = max over 0=t₀≤t₁≤…≤t_m=1 of
         ∑_(k=1)^m (t_k−t_(k−1)) K^(1−t_k).
```
This is a strict finite-size improvement on the [sharp unbounded-size logarithmic mean](project11-cactus-global-distortion-exact-logarithmic-mean.md). It allows arbitrary class weights and price matrices and is an upper bound, not a claim that the matrices attain it. For fixed class weights the maximum is needed only over their permutations as the interval widths.

Use the centered D and class weights ν of the logarithmic-mean proof, including its column reweighting to undo the center. In a fixed row, order the columns j_k by decreasing D and put t_k=∑_(l≤k)ν_(j_l). Retain the discrete correction in the triangle bound at each full prefix:
```
∑_(l≤k) ν_(j_l) D_(i,j_l)
 ≤ t_k − t_k²/2 − (1/2)∑_(l≤k) ν_(j_l)²
 = ∑_(l≤k) ν_(j_l) (1−t_l).
```
The right hand side is exactly a step quantile: mass ν_(j_l) at value 1−t_l. Both integrated quantiles are linear between the *same* breakpoints, so weak majorization holds at every t, not just at these discrete-prefix endpoints. Therefore the weighted exponential moment of the centered row is at most the indicated right Riemann sum. The same column reweighting as before cancels the centering factors, giving the bound on the cheapest column. For equal class weights this recovers the exact rotating sum.

The partition optimization is one-dimensional. Write λ=log K and w_k=t_k−t_(k−1). The maximizing partition has every interval nonempty because splitting an interval strictly improves the right sum for this strictly decreasing integrand. At any interior maximum, differentiation at t_k for k<m gives
```
 1 − λw_k = exp(−λw_(k+1)).
```
Consequently the optimal widths are strictly increasing and uniquely determined by iterating w_(k+1)=−log(1−λw_k)/λ and imposing ∑w_k=1. Uniqueness follows because each iterate is strictly increasing in w_1 wherever defined; existence follows from compactness and the no-empty-interval argument. This yields a finite, reproducible improvement without assuming uniform class weights. A right sum on any finite nondegenerate partition is strictly below its integral; compactness makes the maximizing value strictly below it too.

This is a cactus-selector upper bound. The sharp finite-m value for unrestricted unequal class weights remains open beyond known small cases.
