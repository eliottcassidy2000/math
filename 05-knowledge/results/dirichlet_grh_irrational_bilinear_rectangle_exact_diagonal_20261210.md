# Irrationally offset bilinear rectangles give an exact fixed-character diagonal

December 10, 2026. The [short prime window hierarchy](dirichlet_grh_short_prime_window_symmetric_product_scales_20261210.md) leaves equal-sum pair blocks at time scale X. A genuinely different local route is to move the two factor windows to nonequal centers. Diophantine separation of their centers can diagonalize an actual bilinear polynomial with arbitrary signed coefficients, at one fixed character, with no conductor average. This is an exact local mean estimate, not a pointwise long-row bound.

Let X,Y be positive integers with X/Y in a fixed compact interval of (0,∞), and take rectangles u∈[0,H], v∈[0,K] of integer offsets. Put M=H+K≥2. Suppose
    |r Δv+Δu|≥η/M
for every not-both-zero integer pair |Δu|≤H, |Δv|≤K, where r=X/Y and 0<η≤1. If Y≥2HK M/η, the products P_(u,v)=(X+u)(Y+v) are all different and
    |log(P_(u,v)/P_(u',v'))| ≫ η/(X M)
with an absolute constant for the fixed compact interval (assuming also H,K≤min(X,Y), as in the short windows of interest).

Indeed their difference is Y(Δu+rΔv)+uv−u'v'. The last difference is at most HK. The displayed hypothesis therefore leaves a gap at least Yη/(2M), and dividing by the largest product gives the log gap. Consequently the [compact-frequency time density](dirichlet_grh_hybrid_3power_prime_moments_parity_and_mobius_rectangle_20261210.md) makes all distinct box points exactly orthogonal as soon as T≥C X M/η. For every fixed character χ of any conductor and every real center τ, this proves
    ∫ |Σ_(u,v) c_(u,v) χ(P_(u,v)) P_(u,v)^(-it)|² K_T(t−τ) dt
         = Σ_(u,v) |c_(u,v) χ(P_(u,v))|².
For factorable weights it is the exact fourth mixed moment of the two factor polynomials, equal to the product of their squared norms. It applies to prime or Möbius coefficients without assuming their signs or a zero theorem.

## The square-root-two spacing and a generic-count version

For r=√2, the integer |Δu²−2Δv²|≥1 yields |Δu+√2 Δv|≥c/M (rational equality is impossible). Taking X the nearest integer to √2Y perturbs the linear form by at most K/(2Y), which is negligible when Y≫M². For H≈K≈L and Y≫L³ this gives an exact fixed-character box diagonal at time T≈XL. A rational check is possible too: take X=(M+1)D, Y=MD. The numerator MΔu+(M+1)Δv cannot vanish in the prescribed range, since any nonzero solution requires |Δv|≥M or |Δu|≥M+1. Thus η=1 works. This rational choice separates adjacent scales rather than relying on an assumed random phase.

More generally, for r in a fixed interval [a,b]⊂(0,∞), the measure of ratios failing the linear condition is O_(a,b)(η). For a fixed nonzero Δv=d, only O_(a,b)(|d|+1) values of Δu yield an intersecting bad interval, each of length 2η/(M|d|). Sum over 1≤|d|≤K. On a discrete grid X/Y with Y fixed, the corresponding fraction of bad centers is O_(a,b)(η + K²/Y): each interval adds at most one grid rounding error and there are O(K²) intervals. Thus most individual short rectangles can be made internally diagonal; no inhomogeneous prime estimate enters this count.

## What it does and does not remove

Compared with the [long-Möbius compact reduction](grh_dyadic_compact_mobius_reduction_20261208.md), this is a square-root-scale mean estimate for one isolated short factor rectangle, preserving the fixed character exactly. It removes the equal-sum degeneracy by a marked linear comparison across two center scales. It does **not** prove cancellation at any one frequency, nor permit summing the [full long bilinear remainder](grh_dyadic_compact_mobius_reduction_20261208.md) by treating different rectangles as orthogonal. Their product images can overlap. A concrete next problem is to control that inter-rectangle Gram matrix without averaging away the prescribed character, or to characterize its collisions before reassembling the signed windows. There is no GRH claim here.
