# Smooth sublinear staircase windows have a Gaussian limit

The [whole-window comparison](https://github.com/eliottcassidy2000/math/blob/c1cdb70a8b81cabc0b00c335b57b3b12399ffe02/research/gilbreath-staircase-strong-mesoscopic-sine-transfer.md) transfers the lattice sine law to every sublinear fair bulk window. Together with a no-aliasing comparison in Fourier space, it gives a **bounded-variance Gaussian limit** for smooth tests on every mesoscopic scale, not just a variance calculation. The scale must be sublinear; this does not settle the [macroscopic smooth field](https://github.com/eliottcassidy2000/math/blob/d8e26c931ecb94fbc6eda5a0c47294eba17b251f/research/gilbreath-staircase-smooth-field-reflected-log-energy.md).

Let j_m be an integer site with j_m/m in a fixed compact subset of (0,1). Let L→∞ with L=o(m). For real smooth compactly supported f, form
```
S_m(f)=sum_j f((j−j_m)/L)(X_j−1/2).
```
These statistics for any finite collection of tests converge jointly to centered Gaussians, with covariance
```
(1/(4π²)) ∫_R |ξ| fhat(ξ) conjugate(ghat(ξ)) dξ,
```
using fhat(ξ)=∫exp(−iξx)f(x)dx. Moreover finitely many such families in bulk windows with gaps much larger than their window lengths have independent limiting Gaussian vectors, by the [separated-window TV law](https://github.com/eliottcassidy2000/math/blob/6faf872936fc84dceea04e1f84d9d0063c22270d/research/euler-staircase-separated-growing-windows-tv-independence.md) (for example, use a common scale L and gaps ≫L).

## The lattice and continuum trace words match at every fixed order

By the whole-window total-variation estimate it suffices to establish the lattice result. Center j_m by lattice translation. Both the lattice sine projection on Z and the continuum one on R have the same occupied momentum interval I=[−π/2,π/2], with respective momentum domains the circle of length 2π and the line. Multiplication by f(x/L)^a in position has momentum kernel (with measure dp/(2π))
```
continuous: L · (f^a)hat(L(p−q));
lattice:    sum_(n in Z) f(n/L)^a exp(−in(p−q)).
```
By Poisson summation, their difference on I×I is O_A(L^(−A)) for every fixed A: the nonzero aliases replace p−q by p−q+2πk, which has absolute value at least π for k≠0. This is the precise guard against an extra periodic frequency, not a Riemann-sum claim about the point process.

At fixed cumulant order k, the trace expansion of the log Fredholm determinant uses only words `Tr(P F_L^(a1) P … P F_L^(ar) P)` with positive a_j of sum k. Integrate these traces over I^r. Every momentum kernel is O(L), while changing it between lattice and continuum costs O_A(L^(−A)); the compact integration region thus makes every trace word differ by o(1). The same applies to the centered cumulants, since subtracting the expectation only removes the first cumulant.

The continuum input is [Soshnikov's sine-process cumulant theorem](https://arxiv.org/abs/math/9908063), in the unbounded-window formulation also recorded by [Bufetov and Dymov](https://arxiv.org/abs/1701.00111): for smooth rescaled compact tests the centered limiting cumulants are Gaussian. The variance with our Fourier convention can be read directly as `Tr(P F_L (I−P) F_L P)`. At frequency difference q, the measure of occupied p with p+q outside I is min(|q|,π). Thus the variance is `(2π)^(-2) ∫ |L fhat(Lq)|² min(|q|,π) dq`, which tends to the stated energy. This checks the scaling constant without importing a normalization. The exactly matched finite-order cumulants give convergence of centered moments in the lattice, hence convergence in law by Gaussian moment determinacy; take linear combinations for the joint result. Finally use TV transfer for the staircase. The [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) comparison here is between the same finite Fourier interval with and without aliases. This is the fair uniform-path experiment, not actual prime adjacency.
