# Exact jump density of the ordinary ballot phase prefactor

A periodic exponential sawtooth with summably weighted translates has an explicit **value distribution**, even when the jumps are dense. Let θ>0, c>0, let shifts t_j on the circle be distinct, and let w_j≥0 with 0<Σw_j<∞. Set
```
F(t)=c Σ_j w_j exp(θ {t−t_j}).
```
Write F_j^- and F_j^+ for the left and right limits at t_j. If U is uniform on the circle, F(U) is absolutely continuous with density
```
f(y)= (1/(θ y)) Σ_j 1{F_j^+<y<F_j^-},   y>0.
```
Equivalently log F(U) is a mixture of uniforms on [log F_j^+,log F_j^-] with weights (log F_j^-−log F_j^+)/θ, which sum to one. The density of the logarithm is an integer multiple of 1/θ almost everywhere. For s≠0 its value-law moments obey
```
E[F(U)^s] = Σ_j ((F_j^-)^s−(F_j^+)^s)/(s θ).
```

## Proof

Finite partial sums are positive, smooth between their jumps, and satisfy F'=θF there. For a bounded continuous test function ψ, choose a primitive Φ with Φ'(y)=ψ(y)/(θy), on the compact positive range containing all partial sums from the first positive weight onwards. Between jumps, the derivative of Φ(F(t)) equals ψ(F(t)). Integrate along one circle: summing the smooth changes equals the negative of the sum of downward jumps. Therefore the uniform phase integral of ψ is Σ_j∫_{F_j^+}^{F_j^-} ψ(y)/(θy)dy for each finite partial sum. The partial sum profiles converge uniformly, so left and right endpoints converge at every fixed jump. The lengths of all jump integration intervals are bounded by c(e^θ−1)w_j independently of truncation; since the test integrand is uniformly bounded, dominated convergence passes the identity to infinitely many shifts. This proves the density, normalizes the mixture by taking ψ=1, and gives moments by taking ψ(y)=y^s. The result permits dense jumps and does not infer a density from formal differentiability of a limiting curve.

For the ordinary shortcut ballot phase, the prefactor is of this form with θ=log(p/(1−p)), p=log 2/log 3, shifts {jp}, and the nonnegative summable coefficients of the normalized Sparre Andersen exponential as w_j. The single-sawtooth factor from the tilted binomial tail is proportional to exp(θ{t}). Thus once the phase asymptotic is in hand, the empirical law of normalized dyadic survivor counts has this explicit density by equidistribution (bounded regulated profiles are Riemann integrable; composition with a continuous test function remains so). The [finite physical-to-coefficient cutoff](https://github.com/eliottcassidy2000/math/commit/9194841208abbf3b4674d583521a347d5aadba36) explains why the polynomially many possible affine discrepancies do not affect this limit. This note deduces the value law from the phase profile; it does not derive the ballot asymptotic or establish a law for infinite orbits.

Archive parallels: [shifted-ruler endpoints](https://github.com/eliottcassidy2000/each-problem/commit/9d3d98e685a2e5a601c32030e84f38981b7c0ddb) recover histograms from signed endpoint marks; [histogram envelope](https://github.com/eliottcassidy2000/each-problem/commit/42f32f58cd86a31c424617c4f9ff387f56ed97ee) needs the full low-tail read rather than the mean; [endpoint telescoping](https://github.com/eliottcassidy2000/math/commit/4ae36066631918b74903306237bf2477168aa111) shows the same advantage of integrating the primitive over literal pieces before closing the circle. Here the intervals live in value space, not phase space.
