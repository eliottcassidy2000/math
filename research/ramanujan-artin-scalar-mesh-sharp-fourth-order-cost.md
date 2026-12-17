# The adaptive Artin scalar mesh has a sharp fourth coefficient

The [third-order calculation](https://github.com/eliottcassidy2000/math/blob/291de58eb17edf32ca4f9fb856eb9e65034909a7/research/artin-adaptive-bin-envelope-second-third-order-wall.md) shows that retuning equal-mass bins first saves an integrated variance. The next coefficient is also exact. Furthermore, **the same first-order corrected coordinate attains both the third and fourth terms**; another adjustment cannot improve cost before order R⁻⁵.

Let f be positive, decreasing and C⁴ on [0,X], X>0. Use the mass coordinate s=∫₀ˣ√f, let its inverse be H, and write L=∫₀ˣ√f with the upper limit now X. Put ℓ=L/R, a=(log H′)′, m=(1/L)∫₀ᴸa, and k=a−m. Every integral below is over [0,L]. For the scalar left-bin cost E=Σ(x_(i+1)−x_i)² f(x_i),

```
min E = Lℓ + ℓ² ∫a + ℓ³ C3 + ℓ⁴ C4 + O(ℓ⁵),
C3 = −[a]/6 + (7/12)∫a² − ∫k²,
C4 = [a²]/6 − m[a]/2 + (1/2)∫k³ + (m/4)∫k² + L m³/4,
```

where [g]=g(L)−g(0). The explicit mesh is equally spaced in
`s + ℓ∫₀ˢ k`.
It preserves the endpoints and is increasing for all sufficiently large R.

## Proof

If a cell starts at s and has s-length z, its cost is (∫ₛ^(s+z)H′(u)du/H′(s))². Taylor expansion, followed by integrating cell coefficients instead of sampling them, writes it as the integral over the cell of
`z+a z²+β z³+γ z⁴`
plus O(z⁶), where β=7a²/12−a′/6 and γ=a³/4−aa′/6. For example the pointwise coefficients of z⁴ and z⁵ before integrating are 7a²/12+a′/3 and a³/4+5aa′/12+a″/12; integrating shifts them by a′/2 and a″/6+β′/2, respectively.

Set δ_i=z_i−ℓ, and call δ the corresponding step function. By the [second-order lower bound](https://github.com/eliottcassidy2000/math/blob/a524b07a6098df998c29d1e48fb4d1b4807c4ef3/research/hardy-artin-adaptive-bin-sharp-second-order-cost.md), for grids competing with the equal grid, max z_i=O(ℓ) and Σδ_i²=O(ℓ³). In particular ∫|δ|=O(ℓ²). Expanding the integral cost gives the constant terms Lℓ+ℓ²∫a+ℓ³∫β+ℓ⁴∫γ, and the remainder through fourth order is
```
Σδ_i² + 2ℓΣδ_i A_i + 2mℓΣδ_i² + ∫aδ² + 3ℓ²∫βδ + O(ℓ⁵),
A_i = ∫_(cell i) k.
```
Here Σδ_i=0, and the m part of 2ℓ∫aδ is exactly 2mℓΣδ_i². Complete the first square. Write e_i=δ_i+ℓ A_i and Q=Σe_i². Also
`Σ A_i² = ℓ∫k² + ∫δ k² + O(ℓ³)`,
since z_i∫cell k²−A_i² is bounded by a constant times z_i⁴.

In the remaining fourth-order terms, replace δ_i by −ℓ A_i. The error is bounded by O(ℓ Q + ℓ^(5/2)√Q): linear terms per cell are O(ℓ³)|e_i| and quadratic terms are O(ℓ)e_i². Thus Q absorbs any possible gain, up to O(ℓ⁵). For evaluating these fourth-order terms one may then replace −ℓ A_i by −ℓ² k(s): their difference has sup norm O(ℓ²) and integral norm O(ℓ³), by smoothness and the bound on ∫|δ|. In 2mℓΣδ_i², use Σ(ℓ A_i)²=ℓ³∫k²+O(ℓ⁴). The resulting fourth coefficient is
`∫γ + ∫(2k³+3m k²−3β k)`.
Expand a=k+m, use ∫k=0 and integrate the derivative terms to get C4 above. The quantile mesh has δ_i+ℓ A_i=0 exactly, proving attainment within O(ℓ⁵). All estimates are uniform for the competing grids. Constant f gives the exact quadratic mesh cost.

For calibration take H′(s)=1+s on [0,1], so m=log 2 and ∫a²=1/2, ∫a³=3/8. The formula gives C3=0.355453013918…, C4=0.135594459279…. On corrected meshes with 64, 128, 256 and 512 cells, the normalized excess after subtracting the first three terms is 0.1364732, 0.1360326, 0.1358133 and 0.1357037, respectively. With H′=exp(as), k=0 and the fourth coefficient reduces to La³/4, exactly the expansion of R((exp(aℓ)−1)/a)².

The [original proof's finite-grid inequality](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M53280.lean#L155-L179) relaxes the power of the common uniform width before summing. This result pertains only to the scalar envelope and does not give a nonuniform replacement for the caller's same-integer-part test. It is analogous to [retaining a joint suffix before projecting its probes](https://github.com/eliottcassidy2000/abstract-structures/blob/4f81f2f31a2f82200acdf1d380662eaba16dad12/abstract-concepts/phase-keys-and-common-suffix-masks.md): the envelope may admit a new coordinate without the coordinate preserving the source's arithmetic predicate.
