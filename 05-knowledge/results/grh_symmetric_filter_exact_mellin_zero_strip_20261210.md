# The entire projection interval of spurious Mellin zeros

December 10, 2026. The [single-filter width gap](grh_single_filter_exact_rational_pair_and_width_premium_20261210.md) initially excluded all off-line Mellin zeros. One could hope that requiring safety only inside the critical strip would restore the unrestricted shortest window. Generically near at least four harmonics it does not: the shortest filter has zeros with real parts arbitrarily close to every point of a nontrivial interval about 1/2 in the unshifted coordinate, at arbitrarily high ordinates. The claim concerns zeros of the filter, not zeros of an L-function.

## Exact projection theorem

Write the centered transform as F(z)=b₀+Σ_(j=1)^ℓ b_j cosh(r_j z), with 0<r₁<⋯<r_ℓ=R and positive combined pair masses b_j, plus b₀≥0. Normalize Σb=1. Suppose:

* r₁,…,r_ℓ are linearly independent over Q;
* both b₀ and b_ℓ are strictly below 1/2;
* b_ℓ R≥b_j r_j for every j<ℓ.

There is a unique x_*>0 with
    b_ℓ cosh(Rx_*) = b₀+Σ_(j<ℓ)b_j cosh(r_j x_*).
All zeros of F lie in |Re z|≤x_*. Every x∈[−x_*,x_*] is a limit of Re z of zeros with Im z→+∞. The endpoint follows because the right side divided by cosh(Rx) is strictly decreasing from 1−b_ℓ to zero. This is an explicit conjugate-pair case of the phase-torus viewpoint on zero projections: see [Mora, Sepulcre and Vidal](https://doi.org/10.1155/2016/3605690) and [Sepulcre–Vidal's almost-periodic formulation](https://arxiv.org/abs/1805.02041). The exponents here include forced opposite pairs, so one must rotate a pair together rather than treating all individual exponents as independent.

### Proof

Fix x>0 and write A_j=b_j cosh(r_j x), B_j=b_j sinh(r_j x). A phase θ_j lets pair j take the ellipse point (A_j cos θ_j,B_j sin θ_j). In coordinates scaled by cosh(Rx) and sinh(Rx), the outer norm is b_ℓ. An inner norm is at most b_j cosh(r_j x)/cosh(Rx), since tanh(r_j x)≤tanh(Rx). The analogous bound for the constant holds, so the reverse triangle inequality excludes zeros for x>x_*.

For 0<x<x_*, start with the outer pair negative and all inner pairs positive, so the real sum is positive by definition of x_*. If every pair is negative the real sum is negative, since Σ b_j cosh(r_j x)>b₀. Flip the inner signs one by one. If a discrete sum is zero we are done. Otherwise select the flip where the real sum changes sign. The imaginary semiaxis of the outer pair is at least that of the flipping pair, because sinh(rx)/r is increasing in r and b_ℓ R≥b_j r_j. Rotate the flipping pair from 0 to π, continuously compensating its imaginary coordinate with the outer pair on the left half of its ellipse:
    sin θ_ℓ = −(B_j/B_ℓ) sin θ_j,    cos θ_ℓ≤0.
The compensation starts and ends at the negative real outer point. The sum remains on the real axis and changes sign, so it reaches zero. At x=x_* the initial sign assignment is already a zero. Evenness supplies the negative side.

Kronecker's theorem approximates the constructed phases by (r_j y mod 2π) for arbitrarily large y; unbounded recurrence follows for the dense continuous rotation on this compact torus (any late tail is dense). The translates F(z+iy) converge locally uniformly along such a sequence to the corresponding twisted transform, which is not identically zero by its nonzero coefficient at R. The twisted transform has a zero at x, so Hurwitz supplies zeros of F with real parts tending to x and ordinates tending to infinity. Taking a diagonal sequence supplies x=0 as well.

## Consequences for the shortest near-harmonic packet

For m≥4, the shortest packet has m+1 atoms. Near the harmonic point its outer pair mass is close to 2/(m+1)<1/2, its center mass is either zero or close to 1/(m+1), and its largest r_j b_j is strictly the outer one. The analytic chart argument in the [width result](grh_single_filter_exact_rational_pair_and_width_premium_20261210.md) gives rational independence of positive radii for almost every detuning. Hence generic optimum zeros intrude into every narrower open right half-strip 0<Re z<a for any a>0. For the three-frequency region where the outer pair is lighter, the same conclusion holds sufficiently near the regular packet, with generic incommensurability as above.

For every fixed a>0 the exact moment constraints therefore have a strictly larger minimum width if we demand even just absence of zeros from 0<|Re z|<a. The compactness proof is unchanged: centered positive measures on bounded windows are weakly compact, moment cancellation is closed, and Hurwitz preserves absence of zeros on the two open half-strips. This applies in particular to the critical strip 0<Re s<1 with s=z+1/2; no coincidence with an actual L-function zero is asserted.

There is a discontinuity in the unbounded-height geometry. At the exactly harmonic packet every Mellin zero is on the central line. As generic detunings tend to it, x_* instead tends to the positive value from the weight equation at the harmonic parameters. The off-line zeros must drift to unbounded height: on any fixed compact region the transforms converge locally uniformly to the harmonic transform, whose zeros are simple. In disjoint disks centered on those zeros, a single perturbed zero persists and reflection z↦−conj(z) keeps it on the axis; elsewhere a positive minimum excludes zeros.

For n=m+1 equally spaced limiting atoms of gap h=2π/n, the limiting outer endpoint is characterized by t=exp(−h x_*) in (0,1):
    1+t+⋯+t^(n−1)=2(1+t^(n−1)).
As n→∞, t→1/2 (bracket it by two fixed values around 1/2 using the geometric sum), so x_*/n→log(2)/(2π). This is the limit of the strip endpoints calculated from generic detunings, not the projection width at the exactly commensurate harmonic packet.
