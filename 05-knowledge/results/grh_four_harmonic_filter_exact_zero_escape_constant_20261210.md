# An exact leading constant for the first off-line filter zero

This sharpens [Euler's inverse-detuning escape scale](https://app.slack.com/archives/C0CR5PHT4LR/p1796908728867549) for a concrete four-frequency family, by replacing the high-ordinate exponential sum with a fixed-degree unit-circle root collision. The objects are filter zeros, not L-function zeros.

Set h=2π/5. For ε>0 small take the centered uniform five-atom filter
`F_ε(z)=[1+2cosh(hz)+2cosh((2h+ε)z)]/5.`
Its first four marked Fourier zeros near 1,2,3,4 are real simple and analytic in ε, and F_ε is their unique shortest positive packet up to translation, by [local retuning](grh_positive_filter_exact_local_deformation_20261210.md): our given nodes and weights solve that same locally unique symmetric moment system.

Let H(ε) be the infimum of positive heights y of zeros x+iy with 0<|x|<1/2 (the actual centered critical strip). Then
`lim_(ε↓0) ε H(ε) = θ_* = π + arcsin(sin(u_*)/2) − 2u_*,`
where u_*=arccos((√10−2)/3). Numerically θ_*≈1.27474143097. The first off-line zero is born at one double unit-circle root in a moving phase polynomial, rather than by a uniform phase-density argument.

## The finite phase test

Translate vertically by integer periods 5iℓ of the harmonic packet. Along ε→0 with 5εℓ→θ, the translates converge on compact sets to
`[1+2cosh(hz)+e^(iθ)e^(2hz)+e^(−iθ)e^(−2hz)]/5.`
In Y=e^(hz) this is a Laurent polynomial with exponents −2,…,2. Its numerator after multiplying by Y² is self-inversive, so a simple root on the unit circle cannot move off it without a collision. On the circle Y=e^(iu), the real equation is
`g(u,θ)=1+2cos u+2cos(2u+θ)=0.`

At θ=0 the four roots are simple and on the unit circle. A multiple root on the circle requires
`cos(2u+θ)=−1/2−cos u,   sin(2u+θ)=−sin u/2.`
Squaring and adding gives 3cos²u+4cos u−2=0. Only c=(√10−2)/3 is in [−1,1], so the only candidate phases modulo 2π are ±θ_*. The smallest positive one is the displayed θ_* (use u=u_*, both sine and cosine negative for 2u+θ). Hence no root leaves the circle for 0≤θ<θ_*. At θ_* the double root is ordinary: g_θ=sin u_*>0 and g_uu=4+6c>0. For θ just above θ_* the local minimum has moved above zero, so the nearby two roots of the degree-four polynomial have left the circle. They are arbitrarily close to it, giving zeros with 0<|Re z|<1/2 in the limit profile.

## Convert the first collision into a true first-height limit

For the lower bound fix a compact phase interval 0≤θ≤T<θ_*. If off-line zeros with ε y≤T existed along a sequence ε→0, translate each by 5iℓ to keep its imaginary coordinate in a bounded period interval. A subsequence of the real coordinates and scaled phases converges. The limiting zero is on the imaginary axis and simple by the finite phase test. Rouché puts exactly one zero of the actual translate in a sufficiently small reflection-symmetric disk about it. But the symmetry z→−conjugate(z) persists after every imaginary translation, so the zero must be on the axis. This contradiction gives liminf εH(ε)≥θ_*.

For the upper bound take θ>θ_* arbitrarily close, so a limit zero is strictly inside the strip and off the axis. For each small ε choose integer ℓ nearest θ/(5ε). Rouché in a small disk off the axis then gives a genuine filter zero at height 5ℓ+O(1). Hence limsup εH(ε)≤θ, and let θ decrease to θ_*.

The same compactness argument yields a general computable sandwich for a symmetric analytic near-harmonic family. With base equally spaced knots T_j and first velocities v_j, the profile numerator, after removing a common exponential, is the degree-m polynomial Σ_j exp(iθ v_j)Y^j (equal base masses). Let θ_simple be the first positive phase where its initial all-simple unit-circle root condition breaks, and θ_off the infimum of positive phases with a root strictly off the unit circle inside the corresponding strip annulus. For the first filter height, liminf is at least θ_simple and limsup at most θ_off after multiplication by ε. When the first collision immediately ejects a pair into the strip these coincide. This statement uses no genericity claim about the first discriminant crossing on arbitrary detuning rays.
