# The semicircle is the sharp smooth staircase read in signal-to-noise

Combine [the mixed-bank mean response](https://github.com/eliottcassidy2000/math/blob/034f99a3756b106f27c33393fb04e0341396d7cd/research/gilbreath-staircase-growing-mixed-bulk-bank-linear-tv.md) with [the smooth Gaussian variance](https://github.com/eliottcassidy2000/math/blob/54ab6fed2df779099b7c361e4df52539a9132f36/research/gilbreath-staircase-mesoscopic-smooth-sine-gaussian.md). For a q-site window and real f supported in (0,1), the first-order mean response in units A_x(λ₂−λ₁) q/(4m) is ∫ f. Fair limiting variance is
```
V(f) = (1/(4π²)) ∫ |ξ| |fhat(ξ)|² dξ.
```
The sharp ratio |∫f|/sqrt(V(f)) among smooth compactly supported tests is **π/2**. A maximizing sequence consists of smooth approximations to the semicircle g(u)=sqrt(u(1−u)) on [0,1], zero outside. In the completed energy space it is the unique solution up to scalar. The resulting sharp mean-shift-to-standard-deviation constant is A_x π/8 in units |λ₂−λ₁| q/m. This is not a sharp TV constant; convergence to a Gaussian at `o(1)` does not justify approximating changes of size q/m by a shifted Gaussian density.

## Why the semicircle

Use the energy E(f,h)=∫ f |D|h, where |D| multiplies the Fourier transform by |ξ|; then V(f)=E(f,f)/(2π). On (0,1), |D|g=1. For an elementary verification write h(x)=sqrt(1−x²) on [−1,1] and zero outside. The operator is the Hilbert transform of h', and for |x|<1 this is
```
(1/π) PV ∫_{-1}^1 (-t)/(x−t) dt/sqrt(1−t²)
 = 1 − (x/π) PV ∫_{-1}^1 dt/((x−t)sqrt(1−t²)) = 1.
```
The last principal value vanishes: the Cauchy transform of the arcsine density is 1/sqrt(z²−1) (substitute t=cos θ and then tan(θ/2)), whose boundary value inside the interval is purely imaginary. Scaling h(2u−1)/2 gives g and leaves the value of |D| unchanged.

The function g has finite energy. For example its weak derivative has inverse-square-root endpoints; splitting each endpoint integral at |ξ|⁻¹ and integrating by parts on the complement gives ghat=O(|ξ|⁻³ᐟ²). To approximate within the window, first shrink its support uniformly about 1/2 by a factor tending to 1, then mollify inside (0,1). Both steps converge in energy by continuity of dilations and translations in the Fourier energy norm. It follows that E(g,g)=∫g=π/8, so V(g)=1/16. For every smooth f supported in (0,1), ∫f=E(f,g). Cauchy–Schwarz now gives the claimed ratio and equality condition in the completion. Neither the nonnegativity constraint nor the normalization sup f≤1 costs anything: g and the described approximants satisfy both after scalar adjustment.

There is also a useful stability identity: for fixed mass M,
```
V(f) = (4/π²) M² + V(f−(8M/π)g).
```
The second term is the exact penalty for choosing any other profile, not a bound depending on a derivative norm. It follows by the same orthogonality to g. The supported half-Laplacian is the structural link between the consecutive mixed read and the old Gaussian Fourier-energy formulation. It concerns only the abstract staircase bank, not actual consecutive primes.
