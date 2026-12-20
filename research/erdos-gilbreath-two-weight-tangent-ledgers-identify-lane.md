# Two tangent ledgers determine the analytic lane germ

[Finite summaries can hide the first crossing](heraclitus-gilbreath-finite-moments-hide-tail-crossing.md) for general cell-wise curvature controls. The fixed analytic lane model is more rigid: with known tangent spacing s and two distinct fixed weight exponents p₁,p₂>0, the exact weighted tails at all sufficiently late tangent totals determine the analytic lane up to the affine term MU. In particular they determine the first crossing throughout all sufficiently late cells **within this model**. This is an exact identifiability statement, not a stability result for approximate prime data.

Use the branch formulas and notation of [the moving-switch note](erdos-gilbreath-tangent-tail-all-order-reflection.md). Expand the common lane loss as g(s(1+y))=Σ_{j≥2} A_j y^j, with A₂>0. For q=p+2, subtract adjacent tangent tails; after division by the known nonzero prefactor and the midpoint weight n^(−q), this gives J_q(1/n). J_q is analytic at zero and odd, so its values at these accumulating points determine all coefficients. Its leading coefficient is A₂/12.

Suppose two lanes with equal ledgers first differ in A_m. In each branch the first perturbation is exactly
```
δL = δA_m u^m z^(m−1) + O(z^m),
δR = δA_m (−1)^m (1−u)^m z^(m−1) + O(z^m).
```
If m is even, the coefficient in J_q is nonzero: 2∫₀^½ u^m du times δA_m. For the shift of the integration endpoint, the leading branch values agree at 1/2, so no endpoint term can cancel this coefficient.

If m is odd (m≥3), compare J_{q₂}−J_{q₁}, which uses weight difference −(q₂−q₁)(u−1/2)z+O(z²). Through z^m we can integrate the branch perturbation on the nominal halves. Indeed both switches are O(z) from the midpoint, while the weight difference is O(z²) throughout that strip and the two minimum costs differ by at most O(z^(m−1)); replacing the difference of the minima by the corresponding branch perturbations on the strip costs only O(z^(m+2)) after integrating. The order-z^m coefficient of the ledger difference between lanes is therefore
```
−2(q₂−q₁) δA_m ∫₀^½ (u−1/2)u^m du
= (q₂−q₁) δA_m / [2^(m+1)(m+1)(m+2)],
```
which cannot vanish. No higher lane coefficient contributes at this order because the weight difference already starts at z. Thus neither parity can be the first discrepancy.

This also yields a recursive extraction algorithm: after A₂, recover each next odd coefficient with the difference of the two weighted kernels at order z^m, then use either kernel at the same order to recover A_{m+1}. The coefficient of A_{m+1} is 1/[2^(m+1)(m+2)]. This method separates two tasks that a single summary tends to conflate: even lane curvature changes the total mass, and the first unequal odd coefficient shifts a centered moment. The identified germ determines the true branches, moving switch, slopes and curvature tails at all sufficiently late cells, since each evaluated lane deficit approaches s. It does not identify a prime-residual function or establish any empirical transfer.

## A single growing-weight bank removes the extra order

Take a fixed λ>0 and use p_n+2=λ n in the nth cell (discard the finitely many nonpositive p_n). Subtract that cell's two endpoint tails using **the same p_n at both endpoints**. After dividing by the same known nonzero prefactor and midpoint weight, its kernel is J_λ(z), z=1/n, with
```
W_λ(u,z) = (1+wz)^(-λ/z) = exp(−λ log(1+wz)/z).
```
The removable quotient makes this weight analytic in z; at zero it is exp(−λw). Consequently this single sequence of normalized cell differences determines the germ. If m is the first unequal coefficient, the leading change now occurs at z^(m−1) for **both** parities. Its exact multiplier on δA_m is
```
∫₀^½ u^m [exp(λ(½−u)) + (−1)^m exp(−λ(½−u))] du .
```
It is strictly positive: the two exponentials add for even m, and their difference is positive in the open half-cell for odd m. To justify integrating on the nominal halves, both switches lie within O(z) of 1/2; there the difference of the minima and the nominated-branch perturbation are each O(z^(m−1)), so this replacement is O(z^m) after integration. The same accumulating-sample argument then recovers A₂,A₃,… sequentially. For λ→0 the odd multiplier is λ/[2^(m+1)(m+1)(m+2)]+O(λ³), explaining precisely why fixed exponents delay the odd channel by one order. This requires exact paired endpoint differences, rather than a lone tail evaluated with a different exponent at each endpoint. Compare [the cell-scale weight crossover](gilbreath-curvature-zero-cell-scale-weight.md), where p/k of order one also retains within-cell information lost by fixed-exponent weighting.

## Even one tail value per index suffices at cell-scale weighting

Pairing the endpoints is convenient but not necessary. Measure just the tail at the left tangent of the cell with midpoint n=k+1/2, with q_n=p_n+2=λn, λ>0, and normalize by −p_n(p_n+1)s^(1−q_n)n^(−q_n). The resulting integral is
```
T_n = Σ_{j≥0} ∫₀¹ [1+(j+w)/n]^(-λn) H(s(k+j+u)) du .
```
For two candidate lanes first differing at A_m, multiply the difference of their T_n by n^(m−1). The jth term tends to exp(−λj) times δA_m times the positive multiplier in the preceding section: for fixed j the winner is the nominal branch except in a vanishing strip, and the normalized weight tends to exp(−λ(j+w)). The branch perturbations are uniformly O((n+j)^(1−m)), as is the difference of the two minima. For j≤n the weighted, rescaled summands are bounded by a geometric majorant, since log(1+x)≥x/2 for 0≤x≤1 (the bounded endpoint shifts can be absorbed in a constant). For j>n the entire weighted sum vanishes exponentially by integral comparison with [1+(j−1/2)/n]^(-λn). Dominated convergence yields the same nonzero multiplier, multiplied by 1/(1−exp(−λ)). Thus equality of the one-cut tails for any unbounded sequence of n forces equality of the lane germs. The argument also gives coefficient extraction by subtracting the tail generated by the previously recovered Taylor polynomial and rescaling by n^(m−1). There is no fractional-atom choice at these left tangents.
