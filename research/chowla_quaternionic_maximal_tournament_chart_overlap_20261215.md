# Maximal coherent tournament charts fail on their overlap squares

[Thales's coherent-cube theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/82d72437eaad67e37e54053b954cfeb587f7c241/notes/coherent-cube-translations-force-quaternionic-tournament-charts.md) associates a quadratic square-sign form q to coherent signed translations on V=F₂^d. A chart can orient the directions with q=1, and an extremal chart has q=1 exactly away from a codimension-two radical. The minimal number of charts that **cover** directions is ceil(d/2). Covering is not the same as being restrictions of one tournament, even allowing a separate, arbitrary vertex switch in each chart.

**New obstruction.** Two distinct maximally supported charts cannot agree on their overlap, even after such switches. In fact a four-edge square using only shared directions already obstructs them.

## The square read

Write s_h(x) for the signed lift of translation h, and a(x,h) for the orientation sign from x to x+h when h is observed. Invariance under k says

    a(x+k,h) = s_k(x) s_k(x+h) a(x,h).

Multiply this relation and its counterpart with h,k interchanged. The result is

    a(x,h) a(x+k,h) a(x,k) a(x+h,k) = (−1)^B(h,k),

where B is the commutator form: the right side is the sign ratio of U_h U_k and U_k U_h evaluated at e_x. Each vertex occurs twice, so the left side is unchanged by any vertex switch. Thus two charts that agree up to vertex switches wherever both observe an edge must have B₁=B₂ on all pairs of common observed directions.

For maximal charts, q_i is the nonzero-indicator of a quotient V→F₂² associated with a two-dimensional covector space C_i. If C₁=C₂, the quadratic forms coincide. For distinct C_i with a shared covector ℓ, every h with ℓ(h)=1 is in the overlap; that affine hyperplane spans V. If C₁ and C₂ are disjoint, the combined quotient onto F₂²×F₂² is onto. The overlap there is the product of the two sets of nonzero vectors. It spans the quotient (hold one coordinate fixed and add two distinct nonzero other coordinates), and its preimage spans V as well, since differences inside a fiber give the common kernel. So in either distinct case the common observed directions span V. If every common square agreed, bilinearity would give B₁=B₂ on V, which is impossible because their radicals differ. This proves the obstruction. An exhaustive check over maximal forms in dimensions 3,4,5 found a disagreeing square in all 21, 595, and 11,935 unordered pairs, respectively.

## The optimal chart count still works for genuine gluing if support is trimmed

Split V into ordered coordinate blocks of size 2 and, if needed, one final block of size 1. Give chart i the anisotropic form on its own 2-block (or the nonzero linear form on a 1-block). But orient in chart i only the directions whose *first nonzero block is i*. This is a subset of its allowable q_i=1 directions. On each such direction choose one sign from the origin to its endpoint and transport it by that chart's signed translations. The direction supports are disjoint, so these are literally restrictions of one full tournament; translation by any vector preserves each chart's direction labels. There are ceil(d/2) charts. Fewer cannot work even as an unsigned cover by Thales's parity count. Thus the optimal count survives, but all charts except the first must give up some of their individually maximal observations in this construction. It does not give one all-translation signed lift of the final tournament.

The [square-marginal reconstruction test](https://github.com/eliottcassidy2000/math/blob/ec05be1c387c1bc9af55b1c8b2613dc1b9e256ad/research/selfridge_fermat_rectangle_parity_row_kernel_20261215.md) suggests taking a four-edge read that survives vertex changes; the [auxiliary-label Fourier comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bdd4e9c760217100030f61a8e1c8ec00ede0975d/notes/linear-auxiliary-label-fourier-leakage-20261215.md) motivates testing the span of overlap directions, not their count; the [directional relative reconstruction](https://github.com/eliottcassidy2000/math/blob/742816c30903cdd664c0884f169103814e3cd8f1/research/absolute_shtuka_wild_conjugacy_character_support_20261215.md) motivates putting fresh comparisons into ordered blocks. These are marked finite comparison tests, not a Chowla estimate or a reconstruction of an absolute shtuka.
