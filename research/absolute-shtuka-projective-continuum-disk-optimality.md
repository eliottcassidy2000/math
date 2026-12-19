# The half-disk is optimal in the bounded-scale continuum problem

The [primitive half-disk frame](./absolute-shtuka-projective-primitive-disk-second-order-upper.md) gives coefficient log(π/6)−1 for the second-order global upper bound. In fact **no compactly supported continuum configuration with the primitive-lattice density cap can beat it**. In particular any improving family of integral frames must fail a bounded-scale compactness test: there cannot be one constant C and integral unimodular charts containing all its directions in disks of radius C√N along the improving subsequence. The unrestricted discrete limit remains open.

## A radial fill reduces the problem to one angular entropy

Let ρ=1/ζ(2). Let f be a compactly supported probability density on the upper half-plane with 0≤f≤ρ, integrated against ordinary area. Write h(θ)=∫ f(r,θ)r dr, and g(θ)=πh(θ), a density relative to uniform angle dθ/π on [0,π). For a fixed angular mass, the increasing function log r is minimized by saturating density ρ from the origin to R(θ), where ρR²/2=h. This follows by comparing the mass moved across the threshold R. Consequently
```
2 E log r ≥ log(2/(πρ))−1 + ∫ g log g dθ/π.
```
The angular log-sine energy is
```
E log|sin(θ−φ)| = −log 2 − Σ_(n≥1) |ĝ_n|²/n,
ĝ_n=∫g(θ)e^(−2inθ)dθ/π .
```
One can use Abel summation of the Fourier series; g is bounded by compact support and the density cap, and the logarithmic kernel is integrable. Thus it suffices to prove that angular entropy is at least that Fourier energy.

## The angular inequality, directly from coefficients

This is the circle exponential inequality discussed by [Chang and Gui, A Sharp Inequality on the Exponentiation of Functions on the Sphere](https://web.math.princeton.edu/~chang/19c-gui-Inequality-8-1-2020.pdf), in its elementary Lebedev–Milin form. For a polynomial A(z)=Σ_(n≥1) a_n z^n, write exp(A)=Σ c_m z^m. Expand each c_m by partitions of m and use Cauchy–Schwarz, with reciprocal weights ∏ n^(−k_n)/k_n! for the partition multiplicities. Their sum at fixed m is 1, since their generating function is exp(Σ z^n/n)=1/(1−z). The other squared factor sums over all m to exp(Σ n|a_n|²). Parseval gives
```
log ∫ exp(2 Re A(e^(2iθ))) dθ/π ≤ Σ n|a_n|².
```
The entropy variational inequality against the test 2 Re A now gives ∫ g log g ≥ Σ_(n≤J) |ĝ_n|²/n on choosing a_n=ĝ_n/n for n≤J. Let J increase. This proves the required cancellation between radial cost and negative angular energy, entirely at the same density scale.

Combining the two parts, E log|det(X,Y)| ≥ log(1/(πρ))−1 = log(π/6)−1. The saturated half-disk gives equality. So do its determinant-one linear images, after moving each sign back to the chosen half-plane; radial/angular decomposition is not needed to verify that invariance. No other equality cases are claimed here.

## What this does and does not settle for lattice frames

Suppose a sequence of N-column primitive frames can be put by matrices in GL₂(ℤ) into disks of radii C√N, with C fixed. Normalize each sign to the upper half-plane and rescale by √N. The empirical laws are tight and any weak limit has area density bounded by ρ: the count of available primitive lattice points in a fixed test rectangle has that limiting density, and selected points are a subset. The uniform strip estimate in the [half-disk calculation](./absolute-shtuka-projective-primitive-disk-second-order-upper.md) applies to every such subset, not only saturated disks. It controls the negative logarithmic tail uniformly. Hence along any convergent subsequence,
```
(2/N²) log(product of original determinants) − log N
    → E log|det(X,Y)|
    ≥ log(π/6)−1 .
```
Thus proving uniformly bounded integral charts for some sequence of unrestricted minimizers would identify the global coefficient. Absent that, the continuum argument does not rule out anisotropic escape or a discrete cusp, and is not a global height theorem.

The [balanced first-digit correction](./absolute-shtuka-balanced-local-product-second-order-constant.md) is genuinely primewise, so there is no contradiction with its smaller second coefficient. The [integral product chart](./absolute-shtuka-projective-global-product-hnf-certificate.md) fixes one named determinant for a finite search but does not give the required √N control. The [chord's exact circular 1/8 wedge](./fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md) is a related use of angular separation with a different weight and no such continuum minimization.
