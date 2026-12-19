# Half-ellipses minimize bounded-shape projective determinant energy

[The half-disk construction](./absolute-shtuka-projective-primitive-disk-second-order-upper.md) gives the coefficient C = log(π/6) − 1 for the normalized logarithm of the product of all pair determinants. The same C is a **lower bound** for every sequence of N distinct primitive lattice directions having representatives of norm at most K√N for some fixed K. Every weak limit achieving C is a filled half-ellipse at maximal primitive density, up to the projective choice of signs. This does not settle unrestricted optimization.

## Radial filling and the chord inequality

Orient vectors in a fixed half-plane and rescale by √N. A subsequential weak limit has planar density 0 ≤ ρ ≤ c = 1/ζ(2), by the local asymptotic for primitive points applied to boxes. Its support is bounded. Write m(θ) = ∫ρ(r,θ)r dr, with θ in [0,π). At fixed m the integral of log r is minimized by putting the available mass as close to r = 0 as the cap allows. The unique filling, for almost every θ of positive mass, is ρ = c on 0 ≤ r ≤ √(2m/c), giving
`
2 ∫ log r dρ ≥ ∫ m log(2m/c) dθ − 1.
`
Indeed, subtract the filled density and multiply by log(r/R(θ)): the integrand has the same sign on both sides of the cutoff.

Push angles to z = exp(2iθ), with probability density F = πm relative to normalized arclength σ. The factor of two is essential: projective angles are taken modulo π, and the chord is exactly |z−w| = 2|sin(θ−φ)|. Thus for the pair energy E = ∬ log|det(x,y)| dρ(x)dρ(y),
`
E ≥ −1 − log(πc) + ∫ F log F dσ + ∬ F(z) F(w) log|z−w| dσ(z)dσ(w).
`
The final two terms are nonnegative by [Carlen–Loss, Theorem 1, n = 1](https://gdz.sub.uni-goettingen.de/download/pdf/PPN359089402_0002/PPN359089402_0002.pdf#page=99); the circle mean of the log chord kernel is zero. This proves C because πc = 6/π.

Equality requires radial filling and an angular Poisson kernel: F = (1−|a|²)/|e^{2iθ}−a|², including a = 0. Its reciprocal is a positive constant plus a cosine and a sine of 2θ, equivalently a positive quadratic form on (cos θ,sin θ). Hence R(θ) is precisely the radial cutoff of a centered ellipse, intersected with the chosen half-plane. Its area is 1/c. Conversely all such ellipses are area-preserving linear images of the half-disk projectively, and preserve the absolute determinant.

## Lattice transfer

Among representatives in the K√N ball the number of ordered distinct pairs with |det(u,v)| ≤ δN is O_K(δN²+N^{3/2}) by the half-disk strip argument, which bounds any subset of that ball. No nonzero pair determinant is below 1. For the rescaled kernel, integrating that tail from L to log N bounds the discarded logarithm by O_K(e^(−L)+log N/√N). Diagonal pairs are omitted and contribute at most O(L/N) to a truncated average. Weak convergence now identifies the off-diagonal energy limit with E; the correction from subtracting log N rather than (1−1/N)log N vanishes. This proves the lattice conclusion and also shows that filling any fixed centered half-ellipse with primitive points realizes C. A uniformly bounded frame is the key hypothesis; the proof does not furnish one for global minimizers.

## Exact price of packing into the 1/8 wedge

Use the saturated circular sector 0 ≤ θ ≤ π/4, adjusting radius to keep mass one. The angular density is F = 4 on a quarter of the doubled circle. Its excess over C, with no radial-filling loss, is
`
log 4 − (16/π²) Σ_{k≥1} sin²(kπ/4)/k³
= log 4 − 35ζ(3)/(4π²)
= 0.3205983641….
`
The Fourier energy uses log|1−e^{it}| = −Σ cos(kt)/k. Odd k carry weight 1/2; k ≡ 2 mod 4 carry weight 1; multiples of 4 vanish. This is the exact price of the **uniform angular** circular wedge, not the best price for all wedge-supported shapes: increasingly eccentric ellipses can concentrate angular mass. It uses the same angle as the [Gauss/chord and Collatz wedge](./fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md), but counts all pair determinants rather than a signed table orbit. No implication for Chan–Pak or Collatz descent is claimed.

## Tightness, not a bound on the worst outlier, is sufficient

This strengthens the bounded-scale criterion in the concurrent [continuum note](https://github.com/eliottcassidy2000/math/blob/b376294ab464faff98a6c11f0321ce984466840a/research/absolute-shtuka-projective-continuum-disk-optimality.md) and complements the independent [fixed-shape proof](https://github.com/eliottcassidy2000/math/blob/f47325d10cac09cf988ec9171794c844c2c2ac2c/research/absolute-shtuka-projective-radial-shape-log-energy-gap.md). Suppose after one integral unimodular change per board the scaled norm distributions are tight: for every ε > 0 some fixed K contains at least (1−ε)N points at scale K√N for all sufficiently large N. Then the same lower bound C follows. A real-coordinate tightness statement on a moving lattice is not being used here.

Write αN points inside the ball and βN outside, β = 1−α. Inside pairs contribute at least α²(C+log α)+o(1) to the normalized pair energy at scale N, by the bounded-shape result applied at their own sample size. Outside pairs contribute at least β²(C_local+log β)+o(1), using the [unrestricted arithmetic lower bound](./absolute-shtuka-balanced-local-product-second-order-constant.md). The error remains o(1) if the outside count stays bounded, by nonzero integral determinants. The convention at β=0 is continuous.

For each outside u, the strip inside the core ball for |det(u,v)| ≤ δN has half-width δN/|u|. Unit-square thickening, with |u| > K√N and 0 ≤ δ ≤ 1, bounds its lattice count by O(δN+K√N+1), with an absolute constant for K≥1. Integrate δ=e^(−s) for 0 ≤ s ≤ log N. The negative part of the cross contribution is at most O(β)+o_K(1), uniformly in how far away the outside points are. Pass first to the limit in N, then in ε. No compactness of a minimizing sequence is assumed or proved.

Conversely a bound on the maximum radius is not necessary even modulo real determinant-one frames. Replace one point of the disk construction by the primitive point (1, ⌈exp(√N)⌉), retaining (1,0). Its O(N) incident terms change the normalized coefficient by O(N^(−1/2)); the determinant of this displayed pair is superlinear in N, so no common O(√N) bound on both norms is possible in any determinant-one frame. The right missing step is tightness of the mass, not a uniform bound on every point.
