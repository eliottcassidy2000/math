# Ferrers curvature is an exact one-sided Wasserstein transport

The [exact Ferrers curvature](erdos-ferrers-quantile-exact-gap-superposition-and-corners.md) has positive density strips ending in negative jump atoms. A projective phase change flattens every positive strip, with exact equality between its mass and its matching atom. This yields a closed Wasserstein-1 cost even when strips from different jumps overlap.

As before put q(v)=Q(v/3), A(v)=1+2λv, λ=3^(-n), δ=(3/8)^n. Let c be a quantile jump from q_− to q_+. Set

    t = v/A(v),     t_c=c/A(c),     κ_c=A(c)/(3δ).

In the normalized cost S(v)/A(v), the gap term becomes the difference of squares with b=κ_c(t_c−t)_+. Its second derivative in t is the signed measure

    2κ_c² · 1_{t_c−2q_+/κ_c < t < t_c−2q_−/κ_c} dt
      − 4κ_c(q_+−q_−) δ_{t_c}.

Thus the positive and negative masses agree **gap by gap**. The density is a constant-height rectangle on the left, while the negative mass is concentrated at its named cut. This statement also holds for any selected bank of gaps: just sum their signed measures. To compare their masses, each gap keeps its entire positive strip, including any portion lying outside a phase interval used for selecting the gap.

## Exact W₁

Denote the positive and negative measures by μ+ and μ− and their common mass by m. Couple each uniform strip to its named atom. Every particle moves right, so the integral of distance equals the difference of first moments. This is a lower bound for every coupling, by |x−y|≥y−x, hence the coupling is W₁-optimal even with overlapping strips. For a single gap its unnormalized cost is exactly 4(q_+²−q_−²). For the selected bank,

    W₁(μ+/m, μ−/m)
      = 3δ Σ_c(q_+²−q_−²) / Σ_c A(c)(q_+−q_−).

For the **complete extended bank** of q on [0,3], this simplifies to

    W₁(μ+/m, μ−/m) = 2δ / [3(1+3λ)].

Indeed q_max=2/9, so the numerator sum telescopes as a Stieltjes integral to (2/9)². The unweighted jump heights sum to 2/9. Their first moment is ∫ c dq(c)=3q(3)−∫_0^3 q(c)dc=1/3, since J(1)=1/9. The negative and positive curvature measures therefore have common mass 8(1+3λ)/(27δ), and the cost before mass normalization is 16/81. The extended bank is used for this closed constant; a hard phase crop may clip strips and is not that same transport.

For comparison, the labeled strip-to-atom coupling has p-th cost before mass normalization equal to

    [2^(p+2)/(p+1)] Σ_c κ_c^(1−p) (q_+^(p+1)−q_−^(p+1)),

by integrating (t_c−t)^p along the strip. We only claim optimality at p=1; the one-sided cost identity does not imply optimality for strictly convex costs. All of this concerns the synthetic Ferrers model.
