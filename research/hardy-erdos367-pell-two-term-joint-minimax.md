# One two-term minimax law crosses the entire Pell transition window

For fixed tube power 0<κ<1/2 and phase base B>1, put h=−log r, a=π²/log B and β=κ−3/2. Consider the normalized marked Pell profile convolved with at most M phase atoms, whose weights may be real signed or complex and must sum to one. As M→∞ and hM→0, its optimal sup residual is
```
Θ_{κ,B,P}( M^β [exp(−aM)+h^(κ+1)] ).
```
The same order is attained by the positive uniformly spaced bank. In particular there is **no gap around M=(κ+1)log(1/h)/a**, even if a surviving harmonic there cancels. This joins the [pre-Gamma Toeplitz regime](https://github.com/eliottcassidy2000/math/blob/6b0d716de25cb1e8bf39f46f3c1458835da3a889/research/lagrange-erdos367-pell-joint-limit-and-phase-collisions.md), the [uniform post-Gamma summation](https://github.com/eliottcassidy2000/math/blob/276ba05fc9f6c152d299e4ba7693d62bb3a00922/research/hardy-erdos367-uniform-bank-post-gamma-joint-window.md), and the independent bounded-hole rank arguments of [Riemann](https://github.com/eliottcassidy2000/math/blob/b07fd9fd23b981648c59958910ab1cc3705c886c/research/riemann-pell-post-gamma-signed-bank-minimax.md) and [Euclid](https://github.com/eliottcassidy2000/math/blob/fe1af5535ed63e863e1100552c6e5cc3022f0996/research/euclid-pell-post-gamma-signed-bank-rank-with-holes.md).

## The upper bound is already two-term

For the uniform bank, sum the magnitudes at positive and negative multiples of M. The central Mellin contribution sums to O(M^β exp(−aM)) by exponential decay. The discrete contribution below 1/h sums to O(h^(κ+1) M^β) because β<−1; above 1/h its absolute sum is O(h^(3/2)/M), which is smaller by (hM)^(1/2−κ). These estimates do not assume either term is smaller than the other.

## Two complementary lower bounds

The sampled Mellin proof gives, at large k with hk small, two contributions before the tube factor. Their magnitudes are uniformly comparable to k^(κ+1/2) exp(−ak) and k^(κ+1/2) h^(κ+1). The discrete comparison uses the Euler product in Re s=1+κ, so its lower constant is uniform in k. The finitely many bounded k also have nonzero Gamma limits. Write k_*(h)=(κ+1)log(1/h)/a. There is a constant C₀ such that for k≤k_*−C₀ the Gamma term dominates by a factor at least two, and for k≥k_*+C₀ the discrete term dominates by the same margin, throughout any band of length O(M). Thus the transfer outside the bounded band is at least
```
c k^β max(exp(−ak),h^(κ+1)).
```

* **Discrete lower bound, at every M.** Choose 2M integer indices among 0,…,CM with no pairwise difference in the bounded cancellation strip, by greedy deletion in the graph of forbidden differences. On those indices the bank’s Fourier moment matrix has diagonal one and rank at most M, regardless of complex weights. On its kernel the matrix minus identity acts as minus identity, giving squared Frobenius norm at least M. Each difference occurs at most 2M times, so the Fourier mass on the good nonzero differences is at least 1/2. Since β<0 and hM→0, Parseval and the transfer lower bound give error Ω(h^(κ+1) M^β). This argument does not require M to lie above k_*; if the strip is outside the window there is simply nothing to delete.
* **Gamma lower bound, below the strip.** If M≤k_*−C₀, use all consecutive indices 0,…,M. Rank deficiency and a largest coordinate of a null vector imply 1≤Σ_{1≤|k|≤M}|μ̂(k)|. Each residual coefficient has modulus at most the sup residual E, and the lower transfer magnitude is c k^β exp(−ak) on these modes. The reciprocal transfer sum is O(M^(−β) exp(aM)), so E≥c′ M^β exp(−aM). This uses both signs of k and does not assume real weights. In the remaining range M>k_*−C₀ the Gamma expression is at most the discrete expression times exp(aC₀), so the first lower bound suffices.

Taking the maximum of the two lower scales, equivalent to their sum here, proves the claim. This matches an order, not a leading transition constant, and uses hM→0. It does not place the same M-dependent bank inside the finite Pell-label coupling or establish a bound for unrestricted Erdős #367.
