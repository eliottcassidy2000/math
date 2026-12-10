# Exact smoothing of the 3-adic cube laws under convolution

December 10, 2026. [Gauss's four onto cube laws](https://github.com/eliottcassidy2000/math/commit/2fd29fde7e6befefd89055d331deb0e49f52693e) have the same support but different single-law energy. The general [p-phase theorem](wild_prime_power_density_sharp_phase_regularity_20261210.md) independently gives the regularity thresholds. The convolution calculation below gives an exact finite histogram, a scale-by-scale identity, and a mixed example where **two individually spiking densities produce a dip** at the common center.

Let μ₁,…,μₘ be any of those normalized output laws, with m≥2, allowing repeated or distinct types and unit rescalings. Write each renewal as
    μ_i=g_i λ + (1/27) σ_* μ_i,
where λ is Haar, σ(t)=27t, and each g_i is constant modulo 27. If any factor is Haar the convolution is Haar. Otherwise the convolution density F is globally Hölder of sharp exponent m−1 in the ultrametric, is locally constant away from zero, and satisfies the exact identity
    F(27^k u)−F(0) = 27^(−k(m−1)) [F(u)−F(0)],  for 27∤u.
In particular the exponent is sharp already at the origin, even with different types in the convolution.

## A finite renewal for the smoothed density

In the convolution expansion, any term with at least one g_i factor is constant modulo 27. A convolution with a scaled factor σ_*μ_j then has no further effect: its shifts all lie in 27Z₃. Thus define the finite histogram
    G = Σ_(∅≠J⊆{1,…,m}) 27^(−(m−|J|)) *_(i∈J) g_i ,
with the last operation convolution for Haar measure. The all-scaled term has density multiplier ρ=27^(1−m), so
    F(t) = G(t) + ρ 1_(27|t) F(t/27).
Iterating is a uniformly convergent series since ρ<1; equivalently the remaining scaled measure has total mass 27^(−mk) after k rounds and vanishes. The identity gives F(0)=G(0)/(1−ρ) and the displayed exact radial law. If t and t′ agree mod 3^n, the first floor(n/3) terms of the series agree, giving |F(t)−F(t′)| ≪ 3^(−n(m−1)).

For sharpness it suffices that F is not constant: if all values on 27∤u equalled F(0), the exact radial law would force constancy. All three non-Haar types have nonzero transform at every primitive character of conductor 27. The two or three valuation-zero rails each contribute 1/3, since their unit cubes are uniform on mod-9 cells. For type (0,0,1) the third rail contributes the conductor-9 transform (1+2 cos(2π a/9))/3 with a a unit, which is nonzero. Thus the product Fourier coefficient is nonzero, irrespective of relative unit scalings, and the radial law on any shell with nonzero difference proves sharpness.

There is also an exact Fourier-Sobolev threshold. Give squared Fourier coefficients of conductor 3^n weight 3^(2sn). Beyond conductor 27, the histogram contributes zero, and each coefficient at conductor 3^n has 27 lifts at conductor 3^(n+3), with amplitude multiplied by 27^(−m), by the measure renewal. Hence the weighted shell energy is multiplied by 27^(2s+1−2m), and at least one chain is nonzero. The resulting norm is finite exactly for s<m−1/2.

## Mixed example at the origin

Take the two all-unit representatives (1,1,4) and (1,1,2) with the same output coordinate. Their densities are even. With g_A, g_B the mod-9 histograms in Gauss's table, we get
    F(0) = [⟨g_A,g_B⟩ + (g_A(0)+g_B(0))/27] /(1−1/27)
         = 34/39.
Indeed the dot product of their integer histograms (scaled by 3) is 62, so ⟨g_A,g_B⟩=62/81, while their two values at zero are 2/3 and 4/3. The same finite convolution gives F(1)=8/9, so F(27^k)−F(0)=(2/117)·27^(−k)>0. In contrast every self-convolution has its maximum at zero by Cauchy–Schwarz, and its peak value is the corresponding original squared L² norm. The mix can therefore reverse the centered feature, not just smooth it. These are local density statements, not global representation claims.
