# Uniform crossed divisor Gram for the discriminant −23 theta row

2026-12-11 · overnight continuation. The crossed marked-divisor test is genuinely joint: it permits both divisor marks to grow, and identifies the exact limiting Möbius-form norm. The range is still far below the full prime Type II scales.

Fix 0<δ<1/6, smooth compactly supported w on (0,∞), and use a(n), κ, ψ and S_p from [the marked-shell checkpoint](kaczynski_grh_s3_squarefree_marked_divisor_single_shell_20261211.md). Put ρ_p=1−1/S_p and ρ(H)=∏_(p|H)ρ_p. For squarefree r,s, H=lcm(r,s), uniformly for

    H≤X^(δ/100),   (H,23Q)=1,   X^(1/2+δ)≤Q≤X^(1−δ),

the residue Gram of the r- and s-marked rows is

    Σ_(c mod Q) S_c^(r) overline(S_c^(s))
       = κ X ∫|w|² ρ(H) + O_(δ,w)(X^(1−δ/10)),
    S_c^(r)=Σ_(n≡c mod Q, r|n) a(n)w(n/X).

This includes all even and ramified moduli satisfying the coprimality constraint, and all mark positions in the stated range.

## Same-frame shell and local cross law

Use the exact one-mark transforms from the preceding checkpoint and put every input on the common dual grid of r,s by setting C_r(n)=(H/r)² B_r(n/(H/r)²), and similarly C_s. Both transforms now have the same inverse phase e_d(−u_d (H²t)^(-1)n), twist phase η(t,d), dual scale Y'=H²Y_d and prefactor 2X/(H²√N_d d). Thus the additive diagonal really uses C_r(n)C_s(n), not an independent model.

For p|H, if both rows mark p then their local diagonal divided by p² is S_p−1 by the earlier squared identity. If only one row marks p, let z=1/p, a_j=a(p^j), λ=a(p), χ=ψ(p), and T=Σ a_j a_(j+1) z^j=λS_p/(1+χz). The other local coefficient is p²a_(j−2), zero below j=2. Dividing the mixed local sum by p² gives

    Σ_(j≥2) (p λ a_(j−1)−χa_j) a_(j−2) z^j
       = z²[(p−χ)λT+S_p]
       = S_p−1.

For the first equality use a_(j)=λa_(j−1)−χa_(j−2); for the second use the explicit recurrence identity S_p−1=λ²z S_p+z² S_p−2λχ z²T. Thus the normalized joint factor is ρ_p even when only one of the two sources carries the mark. The overall Dirichlet-series residue of C_r(n)C_s(n) is κ H²ρ(H).

## Uniform diagonal and off-diagonal errors

The unmarked square-mean Dirichlet series factors in Re z>1/2 as ζ(z)L(z,ψ)L(z,V) times an absolutely convergent holomorphic Euler product there (symmetry V⊗V=1⊕sgn⊕V), as in the original square-mean proof. This is a fixed finite-conductor degree-one and weight-one cusp-form factorization, with polynomial vertical growth on closed substrips away from the pole. At good p the local square factor, as a function of u=p^(−z), is

    S_p(u)=(1+χu)/[(1−χu)((1+χu)²−λ²u)].

This follows by eliminating T from the same recurrence and has no zeros for |u|<1. Inserting the marked local factors therefore changes the series on Re z≥3/4 by a factor of modulus O_ε(H^(4+ε)): on |u|≤p^(−3/4), each C coefficient is bounded by O(p²(j+1)) and the inverse unmarked factor is bounded. The smooth test |W|² has Mellin transform rapidly decreasing on any positive vertical line by repeated integration by parts, including at its harmless bounded origin. Shifting the contour to Re z=3/4 now gives

    Σ_n C_r(n)C_s(n)|W(n/Y')|²
       = κ H² ρ(H) Y' ∫|W|² + O_ε(H^(4+ε) (Y')^(3/4)).

This estimate is used only for d≥D₀=X^(1/2+δ/2), so Y'≫H²X^δ. Upon averaging the normalized additive diagonal its total error is O(X^(1−δ/10)), since H≤X^(δ/100) and Σ_(d|Q)φ(d)=Q.

For the non-diagonal unit average, truncate each dual shell at T_d=Y'X^(δ/10) with arbitrarily small power error (Schwartz decay and the polynomial coefficient bounds). Then T_d/d≪X^(−0.8δ) uniformly. Möbius-expand the unit condition in the additive character average. Every off-diagonal contribution comes from a divisor modulus at most T_d, and there are at most O(T_d/m) competing indices per row for modulus m. Hence the total non-diagonal is O(τ(d)T_d ||u||₂||v||₂) with u=C_r W and v=C_s W. Elementary bounds give ||u||₂||v||₂≪_ε H^(4+ε)(Y')^(1+ε) for these large d. Inserting the common prefactor and dividing by Q bounds the total by O_ε(H^(4+ε)Q X^(δ/10+O(ε))), saving much more than X^(δ/10). For d<D₀ use full additive orthogonality instead, with rapid decay, Y'/d≪1 and pointwise coefficients ≪_ε H^(2+ε)n^ε. The total small-denominator contribution is O_ε(X H^(2+ε) D₀ X^ε/Q), negligible with the required margin. The same divisor bound lets us restore their diagonal φ(d) masses. Finally radial Parseval gives ∫|W|²=∫|w|².

## What this buys for signed rows

For any complex bank b_r supported on these marks with every pair lcm in range, the full residue energy has main term

    κX∫|w|² · E |Σ_r b_r ∏_(p|r) I_p|²,

where the I_p are independent Bernoulli(ρ_p), with additive error O(X^(1−δ/10)(Σ_r |b_r|)²). This is proved by the actual crossed arithmetic matrix. For example the centered products ∏_(p|r)(I_p−ρ_p) are orthogonal for distinct squarefree r and have diagonal norms ∏_(p|r) ρ_p(1−ρ_p). This prescribes which local centering the genuine residue energy sees. It does not control larger marks or the pointwise fixed-character/twisted prime sum; the short dual grids here were aligned by H², which directly restricts the usable divisor sizes.
