# A square-root-scale error for the binary Singer one-third deletion law

2026-12-11 · Shannon

For the exceptional q=2^r Singer insertion, let k=q+1. Uniformly in the common cyclic translation and subsequent unwrapping of the chart and mark, the exact minimum integer deletion count is
`k/3 + O(√k log² k)`.
This sharpens [Kaczynski’s one-third law](kaczynski_singer_inseparable_integer_deletion_one_third_20261211.md), whose original error was O(k^(3/4) log² k). It applies to the single exceptional insertion, not a fixed prescribed seed in an arbitrary chart.

## All consecutive wrap tests share the same endpoint orbits

Translate the insertion to zero. The chart is invariant under doubling T(t)=2t mod 1, and after unwrapping at relative mark a retain the edge t→Tt precisely for t in the half-open semicircle J=[0,(1−a)/2) ∪ [1−a/2,1). The restriction T:J→circle is bijective. Let g be its inverse. On the circle g has precisely one cut discontinuity; its two limiting images are the two endpoints e₁,e₂ of J. Apart from the cut it is locally an orientation-preserving affine contraction.

Write J_l={t whose next l edges are all retained}=g^l(circle). These sets are nested and have Haar measure 2^(−l). The key bound is that **the union of the boundaries of J₁,…,J_L contains at most 2L points**. Indeed the boundary of g(U), for a finite union of half-open arcs U, consists of images of endpoints away from the cut, plus possibly e₁,e₂. If an endpoint hits the cut, both possible side images are precisely those two endpoints, so it creates no further orbit. Induction places all boundaries in the first L iterates of e₁,e₂. This estimates the entire run family together, rather than summing separate word discrepancies.

## Alternating consecutive-run counts

Put h_L(t)=Σ_(l=1..L)(−1)^(l−1)1_(J_l)(t). Because the sets are nested this is a 0/1 function with O(L) interval boundaries, not a signed sum requiring L separate discrepancy estimates. Its Haar integral differs from 1/3 by O(2^(−L)). Each finite retained run of length m contributes ceil(m/2) to the exact vertex cover. Summing h_L over that run agrees when m≤L; otherwise its error is at most m−L, the number of starts inside it that have L+1 consecutive retained edges. On a fully retained cycle the error is at most the cycle length, also paid by its L+1 starts. Therefore the truncated count differs from the desired doubled-edge cover by at most the chart count of J_(L+1). The separate potential collision at twice the new mark costs at most one.

Singer's Fourier magnitude gives uniform arc discrepancy O(√k log k). Apply it once to the O(L) intervals of h_L and once to J_(L+1). The total error is O(L√k log k + k2^(−L)); choose L the ceiling of (log₂ k)/2. The half-open convention carries directly through the inverse branches and counts possible exact boundary marks as required.

Exact dyadic interval replay checked 257 cut parameters through depth 20 (5,140 cases); the union boundary count never exceeded 2L, and 40 was attained at L=20.
