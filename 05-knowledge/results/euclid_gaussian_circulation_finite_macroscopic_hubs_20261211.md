# Gaussian circulation with finitely many macroscopic hubs

Extends [Gauss's divergence budget](https://github.com/eliottcassidy2000/math/commit/186bf94884af8b65c8daadfb2e5f9ecf6373a04d) and the single-star law from the seminar. This is a Gaussian null ensemble, not a claim about the distribution of Rule 30 or prime arrows.

On a complete graph of n vertices, project independent standard Gaussian edge currents to zero divergence. Prescribe m=O(n) distinct oriented edges. Mark a fixed number k of hub vertices, with degrees k_i/n→θ_i<1 and signed imbalances d_i/√n→β_i. Suppose the maximum degree of all other vertices is o(n), and their sum of squared imbalances D_L is O(n). Put c=2/π and let R be the orthant probability divided by 2^(-m). Then
```
log R = c(2m−Σ k_i−D_L)/(2n)
      − 1/2 Σ_i log(1−c θ_i)
      − c/2 Σ_i β_i²/(1−c θ_i) + o(1).
```
Hubs can share arbitrarily many neighbors and may have edges to each other. Hubs are kept away from full degree in this proof.

**Bulk removal.** Write the signed incidence matrix in row blocks H (hubs), L (all others). The prescribed covariance is C=C0−HᵀH/n with C0=I−LᵀL/n. Let X have independent standard half-normal coordinates. The law of C0-normal magnitudes conditional on the positive orthant weights the law of X by exp(−XᵀK0X/2), normalized, where K0=C0⁻¹−I. Because ||K0||=o(1), tr LᵀL=2m−Σ k_i=O(n), and ||L1||²=D_L=O(n), the mean quadratic is
```
EXᵀK0X = [(1−c)tr(LᵀL) + cD_L]/n + o(1).
```
The norm ||K0^(1/2)|G||| of a standard normal G is √||K0||-Lipschitz. Its variance tends to zero, while its second moment stays bounded, so its square concentrates in L¹ on the mean. Consequently the normalized bulk tilt differs in total variation from independent half-normals by o(1); its density factor including det C0 contributes c(tr LᵀL−D_L)/(2n) to log R.

**Hub rank correction.** Put A=I−HC0⁻¹Hᵀ/n. The determinant lemma and Woodbury leave the correction det(A)^(-1/2) times the bulk-tilted expectation of exp(−Zᵀ A⁻¹ Z/2), where Z=HC0⁻¹X/√n. The limiting A is diag(1−θ_i), since HHᵀ has prescribed hub degrees on the diagonal and bounded off-diagonals. In the independent half-normal law Z−HX/√n tends to zero in L². For the centered part this follows from the operator norm ||C0⁻¹−I||=o(1) and the fixed number of rows after multiplying by H/√n. For the mean use ||(LᵀL)1||≤||L||√D_L and the bound ||C0⁻¹||=O(1), giving ||(C0⁻¹−I)1||=o(1). The bounded-coefficient triangular-array CLT makes HX/√n tend to independent coordinates N(√c β_i,(1−c)θ_i), including degenerate ones. Total-variation replacement is valid because the remaining exponential is bounded by one. Integrating these independent Gaussians proves the theorem.

**Equal divergence budget, different bias.** For n divisible by ten, one balanced (4n/5)-star or two disjoint balanced (2n/5)-stars each prescribe exactly 4n/5 arrows and have total squared imbalance 4n/5 (the hubs balance and every leaf contributes one). Their limits are respectively (1−4c/5)^(-1/2) and (1−2c/5)^(-1), different despite identical divergence budgets. With two balanced hubs sharing 2n/5 leaves, opposite spoke signs at each leaf instead give about 1.731, while identical signs at every leaf give about 1.040. The two-hub same-support contrast comes from D_L, not from a change in the hub degrees.

Numerical diagnostic (not a proof): independent half-normal importance sampling of the exact covariance density, 25,000 samples per case, gave at n=800 approximately 1.7320±0.0022 and 1.0398±0.0013 Monte Carlo standard errors in the two shared-leaf cases.
