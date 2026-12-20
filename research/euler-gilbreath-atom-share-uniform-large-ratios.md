# Uniform atom-share correction for every weight ratio at least one

Use n=k+1/2 and p=λn. In [Weil's compact-ratio expansion](https://github.com/eliottcassidy2000/math/blob/9aedafeca87ad6577ddba837007dd3c8afa0364d/research/weil-gilbreath-switch-atom-growing-weight-law.md), write T(λ)=1/λ−1/(e^λ−1), and B(λ) for the displayed order-1/n coefficient at γ=0. The expansion has the following uniform form, including ratios growing arbitrarily fast:
    
    t_n = T(λ) + B(λ)/n + O(1/(n² λ)),    λ≥1.

In the Gaussian atlas this implies t_n<T(λ) for all λ≥1 and all sufficiently large n, uniformly. It joins the compact-scale and [steep-only sign results](https://github.com/eliottcassidy2000/math/blob/d9db298d58bf43805ebdbc823fb05c0491299c48/research/gauss-gilbreath-steep-atom-share-negative-correction.md). Small ratios below 1 are not covered here.

## Uniform summation

Use distance x in cell units from the actual switch, and d=D_*/s=n+O(1/n). For 0≤x≤n/4 write w(x)=(1+x/d)^(-λn). Taylor's theorem gives
```
|w(x)−e^(−λx)(1+λx²/(2n))|
 ≤ C n^(−2) e^(−cλx) [λx+λx³+λ²x⁴].
```
Indeed −λn log(1+x/d)=−λx+λx²/(2n)+O(λ(x+x³)/n²). Both this exponent and its quadratic truncation are ≤−cλx; applying the mean value bound to exponentials and then the second-order bound to the quadratic change proves the inequality. Integrating the right side gives O(1/(n²λ)) for λ≥1, and summing it at positive integer x gives the same bound. Exponentials beyond n/4 contribute exponentially little in λn: keep half the exact power weight to integrate the remaining tail, and bound the other half at n/4. The normalized curvature densities and jump masses there are bounded.

On the j-th interval the smooth density and next-atom amplitudes have the order-1/n expansions of Weil's note, with pointwise errors O((1+x)²/n²) up to x=n/4. This is uniform by local analyticity of Δ near s and the centered switch expansion. After integrating or summing against e^(-cλx), these errors are O(1/(n²λ)). The product of the first-order density (or amplitude) change and the quadratic weight correction has the same integrated bound. For the smooth integral, replacing exact later switch boundaries by integer boundaries moves j-th boundary by O((j+1)/n²); only the piecewise first-order term changes, contributing at most O(n⁻² Σ_(j≥1) (j+1)² e^(-cλj)) even without using its extra 1/n. For the atoms, moving the j-th site similarly changes the weight by O(λ(j+1)n⁻² e^(-cλj)) for j≥1, by the mean value theorem. Again the sum is O(1/(n²λ)) uniformly for λ≥1. This recovers exactly the constant and first-order integrals in the compact-ratio proof.

Finally −λ B(λ) is positive and continuous for λ≥1, with positive limit (1+3η)/2 as λ→∞, where η=sΔ'''(s)/(3Δ''(s))>0. It therefore has a positive infimum. This proves the uniform sign without any logarithmic gap. Gaussian model only.
