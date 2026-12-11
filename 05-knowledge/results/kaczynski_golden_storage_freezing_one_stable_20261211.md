# Exactly at golden storage freezing, center only the observable tail

At the [critical mean window](kaczynski_golden_storage_critical_normal_tail_windows_20261211.md), the observable fraction of the formal mean is 1−Φ(s). The next scale is a non-Gaussian one-stable fluctuation. For any sequence with L/log M→c₁, and a the exact M⁻¹ lower quantile of the first discarded gamma clock U, set μ_+=E[S 1_{U≥a}]. Then
 e^(a+γ)(αMW−Mμ_+) ⇒ Z,
where the characteristic exponent of Z is
 E[V] ∫₀^∞ (exp(itx)−1−itx·1_(x≤1)) dx/x² − it E[V log V].
Here V=1+Σ exp(−s) over a fresh rate-α Poisson clock; γ is Euler's constant. Exact truncation in the clock coordinate is important: subtracting the full mean does not give this law.

Indeed the centered clocks with marks converge to a Poisson process of intensity e^y dy and independent V, following the [lower-tail ratio argument](kaczynski_golden_storage_centered_stable_gaussian_transition_20261211.md). On bounded windows take the compensated sum of e^(−y)V for y≥0 and the uncompensated sum for y<0. Beyond R the former has variance O(exp(−(1−ε)R)), and the latter has probability O(exp(−(1−ε)R)) of any point below −R. These estimates use log-concavity of the gamma density and the asymptotic slope 1 at a, uniformly in the convergent sequence. Consequently bounded-window convergence yields the full limit with exactly the centering Mμ_+. The total gamma mass T satisfies T/(αM)=1+O_p(M^(−1/2)); normalization causes an error O_p(e^a√M μ_+)+o_p(1), which tends to zero exponentially since b₁+I(αb₁)/2−log(1+1/α)=−I(αb₁)/2<0 at b₁=1/(α+1).

For a fixed mark value v the change of variable x=v e^(−y) sends e^y dy to v dx/x², and the boundary y=0 to x=v. The original compensation is therefore at x≤v. Changing to x≤1 adds the deterministic drift −v log v. Integrate against V; E[V log V] is finite by its exponential moments. This computes the asserted characteristic exponent and shows why using only the first discarded jump alters even the centering drift.

The result is a gamma-model theorem. The arithmetic prime comparison still requires uniform control as the number of marks grows.
