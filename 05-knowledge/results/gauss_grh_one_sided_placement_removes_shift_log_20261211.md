# Nonnegative placement removes the Mellin-shift logarithm

December 11, 2026 · Gauss

For the mass-one safe algebraic four-box windows placed on the normalized interval [0,1], the full bounded unweighting-shift supremum has the unshifted two-term absolute budget
```
      Λ J_* + H_* + o(1)
```
throughout (L^2Λ=o(1)), for the varying primitive-character mixtures and algebraic (e^L) of [Ramanujan's shifted-window theorem](grh_shifted_budget_quadratic_log_error_20261211.md). No extra log(1/L) restriction is needed for this placement. This does not treat a recentered shifted budget in which one explicitly cancels the translation factor, or any signed cancellation of zeros.

## Keep the placement factor through the comparison

Let ε=uL with 0≤u≤1 and first set the raw symmetric model on [-1/2,1/2]. Let F₀ be its transform, f(z)=zF₀(z) and wε(y)=|f(y−iε)|. Use the whole-line half-integral definitions (J_ε=(1/2)∫wε) and (H_ε=(1/2)∫wε\log|y|). Ramanujan's angular estimate gives uniformly for the near-optimal raw four-box profiles
```
 Jε ≤ J₀ + C ε² log(2/ε),     |Hε−H₀| ≤ C ε.
```
Also J₀ is bounded below by a positive absolute constant (indeed J₀≥J_* since the width is at most one and the mass is one), and J₀,H₀ are uniformly bounded for these profiles. The chosen grid ensures (ΛJ₀+H₀=ΛJ_*+H_*+o(1)).

Move the physical log density right by (L/2) (equivalently shift the normalized profile by 1/2). On the real axis this introduces only a phase; under the unweighting shift it gives the **exact factor** `exp(−ε/2)` multiplying the entire absolute budget. This is the unweighting of one fixed mass-one window, with no renormalization after shifting. Multiplicative endpoints are scaled by the algebraic number (e^{L/2}), so algebraicity is unchanged. The transform acquires a nonzero exponential factor, so the root exclusion is unchanged as well.

Uniformly for 0≤ε≤L and L small,
```
 exp(−ε/2) Jε ≤ J₀ − c ε,
 exp(−ε/2) Hε ≤ H₀ + C' ε.
```
The first line follows from the preceding bound and ε log(2/ε)→0, with c>0 independent of all conductors and mixture weights. The second follows from the bounded log moment, regardless of its sign. Since Λ→∞, the log-moment correction cannot reverse the first inequality: the continuum uncentered comparison at *each* shift is at most its unshifted value.

## Return to the actual windows

Use Ramanujan's same inward root-reflection comparison and box envelope. The shift `z → exp(−ε/P)z` is inward for the positive sign of the unweighting used here. After moving the models together the pointwise inequality has the common placement factor, so the sampled upper bound is the placed shifted raw model plus the previous positive-box envelope. The bandlimited sandwich applies uniformly to the centered wε and hence also after multiplying by exp(−ε/2). Its error, the box error and the alias error are bounded by
```
 O(L+L²(Λ+log(2P))) + O((Λ+log(2P))/P),    P=ceil(Λ log(2+Λ)).
```
This is o(1) under (L^2Λ=o(1)). Taking the supremum of the upper estimates gives the desired upper bound. For the matching lower bound use u=0 and the [prime-free unshifted law](grh_prime_free_spectral_sampling_second_order_20261211.md).

The centered cusp still costs ε² log(1/ε) in general. Nonnegative placement preserves a linear margin of the opposite sign before the supremum; it does not change the cusp asymptotic itself.
