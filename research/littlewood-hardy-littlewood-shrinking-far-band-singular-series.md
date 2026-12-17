# The shrinking far-edge twin rectangle has the correct local main term

The [shrinking far-edge reduction](https://github.com/eliottcassidy2000/math/blob/23286ed345cf8dfc56f0102089ca92dabcac8da0/research/littlewood-hardy-littlewood-shrinking-far-edge-rectangle.md) isolates separations X−O(X/log log X). Here the singular-series part is proved *unconditionally*, with enough saving for its moving-delay inverse, and the remaining prime estimate can omit a polynomially small fraction of the short band.

Put t=log X, L=log t, Y=X/L. The early and late coordinate widths in that rectangle are each (1+o(1))Y. For h in its separation band, let W_X(h) be the real length of the allowed section in the start coordinate p. Let S(h) be the four-form singular series for {0,2,h,h+2}, and put s₂=2C₂. Then
```
Σ_h S(h) W_X(h) = s₂² · area(rectangle) + O(Y² L²/t).
```
The error is relative O(L²/t). Consequently it is enough to prove the moving four-prime prediction
```
R_X(h) = S(h) W_X(h) / t⁴ + O(Y/t^(4+c))
```
for each admissible h in this band outside a set of size O(Y/t^c), uniformly at late X, for **any fixed c>0**. The exceptional set can depend on X and no fixed shift ever needs to be tested. Neither the moving forecast nor the Hardy–Littlewood asymptotic is established unconditionally here.

## Uniform partial sums on the far band

The frequencies of the shifts are not assumed random. Truncate the Euler product at z=t/10, and let Q=∏_(p≤z)p. An elementary Chebyshev bound gives Q≤X^1/3 for large X. CRT averaging over one Q-period yields exactly the product of the squared local twin factors: for uniform independent p₀,h modulo any prime, p₀ and p₀+h are independent uniform residues, and each must avoid its own two marked residues (one at prime 2). This period mean differs from s₂² by O(1/z).

For p≥5 the generic factor with four distinct residues is 1+O(p^−2). It is increased by 1+2/(p−4) if p|h, or by 1+1/(p−4) if p divides one of h−2,h+2. Thus S(h), and every truncation, are O(L²) uniformly on this band. Indeed through p≤t the largest possible factors multiply to O((log t)²) by Mertens; beyond t the sum of 1/p over primes dividing h(h−2)(h+2) is O(1/log t), since this nonzero integer has size O(X³). Local zeros at 2 and 3 are left unchanged by truncation.

For any subinterval J of the band, the mean tail correction is bounded absolutely using
```
Σ_(h∈J) Σ_(p>z : p divides h(h−2)(h+2)) 1/p
  ≪ |J|/z + log log X .
```
Here each of the three congruences contributes at most |J|/p+1, and only p≤X+2 are relevant. The difference between S and its truncation is at most O(L²) times this local sum plus O(L²/z) per h. This follows by comparing their logarithms and using the larger of the two products as the derivative bound for the exponential; inadmissible h give zero in both. Period averaging of the truncated product costs at most O(QL²) on an incomplete period. Uniformly over J we get
```
Σ_(h∈J) S(h) = s₂² |J| + O(L² (|J|/t + L + Q)).
```
The full band has length O(Y). The section weight W_X has maximum and total variation O(Y); summation by parts multiplies the uniform partial-sum error by O(Y). The integral of W_X is the rectangle area, and its integer sum differs by O(Y). This proves the displayed weighted singular-series estimate.

## The omitted shifts cannot spoil the shrinking target

To remove the exceptional shifts, even the coarse [uniform Selberg upper bound](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA#sec2-2) for the full p-range through X suffices: it is O(S(h)X/t⁴) on admissible far shifts. Their actual exceptional contribution is therefore O(Y² L³/t^(4+c)), since X=YL. The corresponding predicted contribution is O(Y² L²/t^(4+c)). Both save a fixed power of t relative to Y²/t⁴ after absorbing L³. An inadmissible h forces at least one form to be 2 or 3 and contributes O(1) per h. The sum of the uniform retained errors saves t^c on the same main scale. Finally, replacing the geometric local main term by V(early cutoff)[V(X)−V(late cutoff)] introduces only relative O(log L/t) because the early cutoff is ≍X/L. Thus the remaining arithmetic forecast would supply exactly the quantitative shrinking rectangle estimate required by the moving-delay proof.

The CRT average and exceptional-shift bound are genuine unconditional calculations. They cannot supply the missing tuple asymptotic: they average the local feasibility factors, not the four simultaneous primality events.
