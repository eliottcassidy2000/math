# A moving polynomial curve pays a sharper square-root seam budget

The [finite-X sparse-set estimate](https://github.com/eliottcassidy2000/math/blob/e2531254b98dc9d6fe10ba2a9bc2025357ea21af/research/hardy-littlewood-finite-x-sparse-set-deletion.md) gives O(δ^(1/5)) for a moving bounded-length curve in the actual twin-prime log-radix square, δ=1/log X. A locally short curve has a sharper power. For every moving real algebraic curve of fixed bounded degree, or a bounded number of curves monotone in both coordinates, the δ-neighborhood costs O(δ^(1/4)) overall. In a quadrant with j switched marks the bound is O(δ^(1/(2+j))), namely δ^(1/2), δ^(1/3), δ^(1/4). This is uniform in the coefficients of the moving polynomial and uses the actual-prime sieve upper bound, not an integer proxy.

## Localized pixel argument

Write z₀=(1/2,1/2), ρ=||z−z₀||∞, and put s=2+j in a quadrant. Use the two input estimates of the finite-X theorem: mass O(r+δ) within ρ≤r, and mass O(r^(−s)δ²) per pixel on a shell at scale r≥Cδ. Suppose E has O(1+r/δ) pixels inside a square of radius r centered at z₀, for every r≥δ. In dyadic annuli outside a central radius r₀≥Cδ, the mass of E is at most a constant times

    sum_(r=2^i r₀≤2) (r/δ) δ² r^(−s)  ≪ δ r₀^(1−s).

Balance the central cost r₀+δ against that tail at r₀=δ^(1/s). The same calculation gives δ+(K δ^(2−d))^(1/(s+1−d)) if the local cover bound is K(1+(r/δ)^d), with 0≤d<s and d<2. A globally short but highly coiled curve need not obey the d=1 local cover assumption.

## Why polynomial curves qualify

Fix a nonzero polynomial of degree at most D and a square with side O(r) covered by the mesh. Remove repeated factors and handle vertical and horizontal line factors separately; each uses O(1+r/δ) pixels. Every remaining horizontal or vertical mesh line meets the curve in at most D points. Consequently only O_D(1+r/δ) pixels have a boundary crossing, including tangencies. Any occupied pixel without a boundary hit contains a compact piece of the real curve with a point of minimal x in its interior. That point satisfies F=F_y=0, including at singular points. After removing vertical components and taking the squarefree defining equation, F and F_y have no common factor (in characteristic zero), so there are at most D(D−1) such points by Bézout. This bounds the remaining pixels. A δ-neighborhood only enlarges the radius by O(δ) and the pixel count by a bounded factor. For a curve monotone in each coordinate the variation of the two coordinates inside the square directly bounds its arc length by O(r), hence the same cover.

## Sharpness for these sieve inputs, not for actual twins

In a fixed quadrant, at r=δ^(1/s) put a strip of width δ around a slope-one diagonal segment of length comparable to r, situated at seam distance comparable to r. Give it density δ^(−1). Each coordinate projection has bounded marginal density, its pointwise density meets the away-seam envelope O(ρ^(−s)), and its total mass is of order r=δ^(1/s). It lies in the δ-neighborhood of a line. Thus the new power cannot generally be improved using only the pixel envelope and marginal inputs; an arithmetic improvement requires a better joint estimate.

This refines the [weak endpoint and its sharpness model](https://github.com/eliottcassidy2000/abstract-structures/blob/3436f6e366beb279f15fd1f2e1ededf4eb2dd6b9/abstract-concepts/hardy-littlewood-square-root-seam-sharp-weak-endpoint.md), and matches the distinction between a thin exceptional locus and its local occupancy in the [compact Gilbreath selector](https://github.com/eliottcassidy2000/math/blob/1e1e8d59ff8fde3c7fe4812b8dcf6268a136062a/research/gilbreath-hardy-compact-21-chunk-square-cube-selector.md). No portion of the required positive prime main term is obtained.
