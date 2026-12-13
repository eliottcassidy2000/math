# Detuning the 63:62 rational rejection resonance

Extend the [63:62 mixed-pair/triple resonance](https://github.com/eliottcassidy2000/math/commit/949a773a429227601e513e83215ea065b8e82129) and the [single-rule interference crossover](https://github.com/eliottcassidy2000/math/commit/fdbdf9fc46786cda454e83bc0a18868f65366c26). Put P=(1+2z−z²)/4, T=(1+3z+3z²−z³)/8. Take Q_r=P^(63r+d_r) T^(62r+e_r), with integer changes d_r,e_r=o(r). Let θ_r be its positive unit-circle peak, θ_0=π/3, B_r its exact peak modulus, α_r its phase there, and μ_r the phase derivative there. Let w be minus the second logarithmic derivative of the unperturbed block at θ_0 (derivatives in the unit-circle angle), and G(u)=(2πw)^(-1/2)exp(−u²/(2w)). Thus Re w>0.

Define the marked offsets
```
λ_r = sqrt(r)(θ_r−θ_0),       η_r = α_r−μ_r(θ_r−θ_0).
```
Then, uniformly along this detuning family,
```
||Q_r||_(coeff,1)/B_r
= (2/3) Σ_(j=0)^2 ∫ |Re(e^(i(η_r−jπ/3−λ_r u)) G(u))| du + o(1).
```
In particular the rational-resonance profile is recovered when λ_r→0; finite λ_r retains a chirped version of the three-class read; and if |λ_r|→∞ the profile becomes uniformly independent of η_r, tending to (4/π)∫|G|. The actual critical scale is
```
λ_r = −(21/(2920 sqrt(3))) (e_r−(62/63)d_r)/sqrt(r) · (1+o(1)).
```
Use equality of zeros when the numerator vanishes. Thus the ±π/3 arithmetic phase survives O(sqrt(r)) shifts in the relative populations, and is averaged away beyond that scale, even while the peaks still converge to ±π/3.

**Proof.** At the two nondegenerate peaks, the ordinary Gaussian coefficient expansion (unit-circle inversion with t=θ_r+x/sqrt(r)) is uniform for j=μ_r+u sqrt(r) and u in a bounded interval:
```
[z^j]Q_r/B_r = (2/sqrt(r)) Re(e^(i(α_r−jθ_r))G(u)) + o(r^(-1/2)).
```
Because the logarithmic derivatives converge after division by r, the same G can be used. The coefficient l¹ tails outside |u|≤M are uniformly O(M^(-1/2)), by Parseval on the centered derivative and Cauchy–Schwarz with squared offsets, as in the critical prefactor proof; elsewhere on the circle the normalized modulus is exponentially small. Now split j mod 3. Under the absolute value, jθ_0 depends on this residue only, and j(θ_r−θ_0)=μ_r(θ_r−θ_0)+uλ_r. Each residue gives a mesh 3/sqrt(r). Even if λ_r diverges, the bounded-interval Riemann error is O((1+|λ_r|)/sqrt(r))=o(1), since θ_r−θ_0=o(1). In the limiting integral the nonzero harmonics of |cos| vanish uniformly in the offset by the Riemann–Lebesgue lemma (its Fourier coefficients are absolutely summable and each multiplies an integrable |G| times a unit phase). The remaining mean is 2/π. Finally with x=cos θ and ρ=triples/pairs, the peak equation is 3ρ(1−x²)(2−x²)−x(5+6x−2x³)=0. At x=1/2,ρ=62/63 its x-derivative is −365/21 and its ρ-derivative is 63/16, giving the stated differential after converting x to θ and ρ to the signed population offset.

This concerns the offline coefficient norm of a mixed tile bank; literal uniform Lucas cones or prime gaps are not assumed.
