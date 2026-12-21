# Exact phase minimax for uniform finite marks, even with diffuse background

The [exact single-phase bank](https://github.com/eliottcassidy2000/math/commit/b3e1492be5b7e3fab3f2c623ea63c2e248771a16) fixes the concentrated-deficit endpoint. The [atom/no-atom dichotomy](https://github.com/eliottcassidy2000/math/commit/8ad2e1fb1ee7e9241717df7d8ceacdb42788f76a) gives an order but not a constant for an atomic law. Here is an exact benchmark with both atoms and a diffuse part. It is an abstract phase law, not the tube-weighted Pell law at general deficit ratio.

Let Hq=(1/q)Z/Z, let U_q be its uniform probability, and take the phase distribution λ=α U_q+(1−α) Haar with 0<α≤1 and q a positive integer. Let K_M(λ) be the smallest worst-phase error over banks of at most M arms of mass one. Positive, real signed and even complex weights have the same optimum:
```
K_M(λ)=α E_(qM)(0)
     =α pbar [1/(qM I(1/(qM)))−1].
```
Here pbar and I are from the single-phase theorem. All optimal banks have weight 1/M at each arm. Modulo 1/q they form an equally spaced M-gon; a lift within each coset can be chosen independently. The correct effective number of arms is qM, although only M reads are bought. In particular the leading relative constant is α log(b/2) log(2)/(12q²). Thus holding total atomic mass fixed and doubling the number of equally spaced atoms divides the minimax leading constant by four, while adding diffuse Haar background just scales it linearly.

## Proof

For a mass-one bank μ, Haar*μ is Haar, so it contributes exactly the mean. The atomic convolution U_q*μ has at most qM arms. The single-phase minimax lower bound therefore applies with qM. One equally spaced M-point bank in the small arc [0,1/q) of spacing 1/(qM) produces the full uniform qM-grid after convolution and attains the bound. Equality in the strictly concave gap bound forces that full grid uniquely up to rotation. In particular there can be no two arms in the same Hq coset at an optimum, and their masses must be equal. That also shows exactly how the lost Hq marking enters into the degeneracy.

For complex weights, taking the real part gives a real bank of total mass one with no larger error. At an optimum its real part must therefore be an optimal real bank and already uses the full support. Its convolved real error equals +E_(qM)(0) at every grid node before multiplying by α. Equality of the complex absolute-error bound forces the imaginary part to vanish at those grid nodes. Between them it satisfies the same homogeneous second-order ODE as in the single-phase theorem. Zero Dirichlet boundary data force the imaginary profile to vanish on each interval and the nonzero derivative jump of the kernel then forces every imaginary mass to vanish.

The static subgroup average here is not the same as the [named deck support block decomposition](https://github.com/eliottcassidy2000/math/commit/c8dee1dfb81ee7687822ea9d27d10661c29b9387), but in both cases an exact finite symmetry tells us which information can be identified before pricing a read. The minimax result does not assert an unrestricted Erdős #367 bound.
