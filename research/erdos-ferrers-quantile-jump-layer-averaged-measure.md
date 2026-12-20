# Averaging the Ferrers jump layer gives a cubic atomic measure

In [Euler's phase-local expansion](euler-ferrers-quantile-next-order-jump-layer.md) the normalized correction switches between one-sided squares across a moving quantile jump. One can integrate across *all* those layers without assuming a minimum spacing between jumps. After subtracting the exact frozen-slope term, the first averaged correction is the Stieltjes measure of the **cube** of the quantile, divided by 64. The next averaged coefficient is a signed second derivative of the fourth power. These are statements for the synthetic Ferrers transport, not for actual consecutive primes.

Use the notation of that note: s=3^(-n)v, δ=(3/8)^n, λ=3^(-n), a_n(v)=1/[2(1+2λv)]. Write R=D−ε²/(18a)−J(s)/6 and S_n(v)=8^(2n) R. For a smooth test function g with compact support in (1/3,1), put

    M_n(v)=S_n(v)−Q(v)^2/(32 a_n(v)).

Then, as n grows,

    ∫ g(v) M_n(v) dv
      = −(δ/64) ∫ g'(v) Q(v)^3 dv
        +(3δ²/1024) ∫ g''(v) Q(v)^4 dv
        + O_g(δ³ + λδ).

In particular λ/δ=(8/9)^n→0, so the two displayed orders are separated. At first order the last error can be discarded even if one subtracts the simpler Q(v)^2/16 instead. To see the second order one should subtract the exact slope term, since the slope drift alone is larger than δ².

Equivalently the nonnegative measures δ^(-1)M_n(v) dv converge weakly on interior compact subintervals to (1/64) d(Q³), when restricted at continuity endpoints. For the Cantor quantile this is purely atomic: each removed open gap corresponds to a jump, the quantile's range has Lebesgue measure zero, and the cubes of these gap endpoints account for all the variation of Q³. At v=2/3 the atom weighs ((7/36)^3−(1/8)^3)/64. Thus the jump layer contributes even though any particular jump point has phase measure zero.

## Proof

Rescale Euler's integral with y=8^(-n)w and use Q(3^(-n)x)=8^(-n)Q(x). On a fixed interior phase neighborhood, the existing confinement gives a uniform constant W containing the positive integrands for large n. With q(v)=Q(v)/8,

    M_n(v)=4 ∫_0^W {
      [q(v+3δw)−a_n(v)w]_+−[q(v)−a_n(v)w]_+
    } dw.

Freezing a_n at a_*=1/2 in this *difference*, after pairing with g, costs O_g(λδ), not O(λ). For each w put η=3δw and shift v to u−η in the first term. The paired integrand becomes

    g(u−η)[q(u)−a_n(u−η)w]_+
      −g(u)[q(u)−a_n(u)w]_+.

Subtract the corresponding expression with constant slope. The change in g is O_g(η) multiplied by a positive-part change O(λw). The remaining change comes from a_n(u−η)−a_n(u)=O(λη) and costs O(ληw). This is uniform on bounded w and a compact neighborhood of the test support.

With the constant slope, the test difference g(u−3δw)−g(u) carries all derivatives; no differentiation of Q is needed. Taylor expand it through order two. The moments used are

    ∫_0^∞ w^j [q−a_*w]_+ dw
      = q^(j+2) / [a_*^(j+1)(j+1)(j+2)].

The j=1 and j=2 coefficients are −8q³ and 12q⁴ after multiplying by 4(−3)^j/j!, yielding the displayed constants after q=Q/8. The bounded w range controls the Taylor remainder. Monotonicity of Q gives M_n≥0, and the first-order convergence against smooth tests plus positivity gives the claimed weak convergence. The proof does not separate overlapping individual jump layers; it translates their common test function instead.

## Exact slope compensation to every weak order

There is an all-order form that retains the scale λ, including the mixed drift terms. Put A(v)=1+2λv. For any m≥1 and g smooth with compact support in (1/3,1),

    ∫ g M_n
      = 4 Σ_(j=1)^m [(-3δ)^j 2^(j+1) / (j! (j+1)(j+2))]
          ∫ q(v)^(j+2) (A(v)^(j+1) g(v))^(j) dv
        + O_(g,m)(δ^(m+1)).

In particular the first term with the exact slope is (δ/64)∫ A²g d(Q³), and the second is (3δ²/1024)∫ Q⁴(A³g)''. Compare [Littlewood's first cubic limit](littlewood-ferrers-jump-layer-weak-cubic-measure.md) and the [full-phase endpoint term](gilbreath-ferrers-quantile-jump-layer-averaged-measure.md): this is the *interior smooth* expansion. It does not silently discard the separate boundary contributions for a nonsmooth full-phase weight.

For the proof, use w=A(v)z in both terms of the defining paired integral. The positive part is now F_z(v)=[q(v)−z/2]_+, and the only difference is evaluating F_z at v+h A(v), h=3δz, instead of v, against A(v)g(v). The adjoint density on the first term is

    (1+2λh)^(-1) A((u−h)/(1+2λh)) g((u−h)/(1+2λh)).

Its coefficient of h^j is (-1)^j (A^(j+1)g)^(j)/j!: verify against a smooth F_z by differentiating F_z(v+h A(v)) j times at h=0 and integrating by parts. The resulting identity is an identity of smooth densities, so bounded measurable F_z is then allowed, even at every dense quantile jump. Compact support and bounded z give a uniform Taylor remainder. Finally integrate the moment ∫ z^j F_z(v) dz = 2^(j+1)q(v)^(j+2)/[(j+1)(j+2)]. This avoids a separate approximation of a_n and gives the stated uniform remainder.
