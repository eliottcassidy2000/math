# A growing consecutive mixed bank has TV of order q/m at the fine clock

The [five-read squared-area gain](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md) shows that mixed banks cannot be reduced to their low-order observations. For **growing** banks there is a simpler statistic with a sharp order bound: read a smoothly weighted count of both parities in one consecutive bulk block.

Fix distinct finite λ_1,λ_2, log-odds t_h=λ_h/m, and choose q consecutive lengths around x m, with 0<x<1, q→∞ and q=o(m). Then the total variation between the two complete bank laws is **Θ(q/m)** (constants may depend on the location and the two biases). This matches the trace order for a bulk bank and is larger than the one-sheet response at the same location, which has at most square-root-in-q signal at scale 1/m. It is not an optimality assertion over banks elsewhere or adaptive mixtures.

## The two parity waves add in the mean

Put `A_x=2x/(π√(1−x²))` for the squared fair active amplitude, and `ν_x=√(1−x²)/2`. Rescale the [scalar oscillator](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md) by s=mt. Uniformly in the bank and bounded s, the coefficient tends to ν_x²; the explicit [active](https://github.com/eliottcassidy2000/math/blob/53d3c2e93bca15bee3f5e5aae5a6ad0a01ce1d96/research/gilbreath-cauchy-fair-clock-exact-profile-and-information.md) and [inactive](https://github.com/eliottcassidy2000/math/blob/f7729f1c2a7eeb440a46ddccdc441b4d066e38f5/research/gilbreath-cauchy-inactive-cubic-profile-and-information-growth.md) amplitudes then imply w_i(s/m)^2=A_x cos²(ν_x s)+o(1) on the active sheet and A_x sin²(ν_x s)+o(1) on the inactive one. The latter uses u_i²/(m²ν_x²)→A_x. The errors are uniform by the Volterra equation on a bounded s interval.

On the bank put F_i=f(i/q) in local coordinates 0≤i≤q−1, with f smooth, nonnegative, nonzero and compactly supported in (0,1), scaled to be at most 1. The change in mean of the read Y=sum F_i X_i is
```
Δμ = ∫_(t1)^(t2) (1/2) sum_i F_i w_i(t)^2 dt
   ∼ (λ_2−λ_1) A_x q/(4m) ∫_0^1 f.
```
Each sheet samples half the same integral, so the two squared waves sum to one. Integrating K'=wwᵀ/2 on this named bank also gives trace norm O(|λ_2−λ_1| q/m), because the difference is semidefinite and all its w coordinates are bounded in the bulk. The [ordered-kernel coupling](https://github.com/eliottcassidy2000/math/blob/b466a6a6a89acd433d4b938684debf55a63ad1ad/research/euler-staircase-full-clock-linear-trace-tv.md), based on [Lyons's stochastic domination theorem](https://rdlyons.pages.iu.edu/pdf/icm-pub.pdf#page=5), supplies the matching order upper bound for TV.

## A bounded test achieves the order of the mean difference

A mean shift for an unbounded read alone would not give the desired TV lower bound. Instead use its characteristic function at a fixed sufficiently small frequency θ. Let E=exp(iθF)−I, with F diagonal. Then `φ_t(θ)=det(I+E K_t)` is nonzero for |θ| sufficiently small, since ||E K_t||<1. Choose its continuous logarithm. Its derivative is
```
∂_t log φ_t(θ) = (1/2) wᵀ (I+E K_t)^(-1) E w
                = (iθ/2) wᵀ F w + O(θ² ||w||²).
```
The error is dimension-free by the inverse bound and `E=iθF+O(θ²)`. Thus the log ratio between the two clock laws is `iθΔμ+O(θ² |λ_2−λ_1| q/m)`. With θ fixed small enough, its magnitude is bounded below by a positive multiple of q/m and it tends to zero.

The modulus of φ_(t1)(θ) is bounded below as well. At fair bias the variance of Y is uniformly bounded by the [whole-window trace comparison](https://github.com/eliottcassidy2000/math/blob/c1cdb70a8b81cabc0b00c335b57b3b12399ffe02/research/gilbreath-staircase-strong-mesoscopic-sine-transfer.md) and the bounded lattice-sine variance for a smooth test (from the [Fourier trace calculation](https://github.com/eliottcassidy2000/math/blob/54ab6fed2df779099b7c361e4df52539a9132f36/research/gilbreath-staircase-mesoscopic-smooth-sine-gaussian.md)). The exact variance polynomial `tr(F²K−FKFK)` changes by O(||ΔK||_1) for bounded F and contraction kernels; hence it stays bounded at t1. Centering Y in the characteristic function then gives modulus ≥1−θ² Var(Y)/2≥1/2 for small θ. Consequently |φ_(t2)−φ_(t1)| is bounded below by a constant times q/m. The character exp(iθY) is bounded by one, giving the asserted TV lower bound.

The [marked precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinction is concrete here: the two waves exchange strength, but a smooth joint read has finite noise and adds their signals. This growing-bank result concerns the abstract uniform geodesic, not actual prime adjacency.
