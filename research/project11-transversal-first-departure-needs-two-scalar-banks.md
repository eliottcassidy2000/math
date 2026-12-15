# Four scalar reads are necessary for the first transverse digit, even without equality tests

[Parmenides's one-scalar delay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5820c5043f064e145052764c51eb796f9a1cae13/notes/project11-transversal-single-scalar-sharp-witt-delay.md) assumes a common scalar and equality across its samples. At precision π^(k+1), the marked three-slice chart has a stronger, different obstruction: **three scalar reads do not suffice even if the polynomials differ by phase and the decoder is arbitrary or adaptive**. Four suffice. The lower bound uses an unknown integral anchor, with its residue and the marked slices retained. It does not apply if that anchor's full transverse coordinates are given for free.

## The linearized observer

In transverse dimension d, at least two sampled slices are transverse to the genuine direction and have distinct residue intersection parameters. Near a fixed genuine line, use as free variables the transverse anchor w and its transverse displacement u between two marked slices. In the three-slice chart these are just the two free transverse coordinate vectors of the two endpoints, with the radial coordinates units. Arbitrary first-order choices of both vectors lift to actual lines; transverse intersection with every marked slice persists by the unit normal pairing.

Fix a genuine input with anchor w₀ and zero displacement. Vary the anchor by π^k b and the displacement by π^k u, with k≥1. At sample j the transverse change modulo π^(k+1) is π^k(b+t_j u), where t_j is the residue value of its affine parameter. Changes in t_j only enter at order 2k because the genuine transverse displacement is zero. Each scalar read is a polynomial (or integral regular function) of the point in its own marked slice, and can be pulled back to the transverse coordinates there. Write ℓ_j for its residue differential at that genuine point. The change in that read, divided by π^k and taken modulo π, is exactly

    ℓ_j(b) + t_j ℓ_j(u).

This formula allows completely different scalar functions, several at the same place, and fixed or adaptively selected marked samples. It does not charge decoder arithmetic as extra reads.

## Rank condition and sharp minimum

For a given transcript let L have rows ℓ_j, let T be diagonal with entries t_j, and consider the matrix [L | TL]. A nonzero u in a solution of L b+TL u=0 is exactly a false first-departure line indistinguishable from this genuine line. Thus a fixed local test at the first digit works against all primitive departures precisely when

    rank([L | TL]) − rank L = d.

If rank L<d, choose u in the common kernel of every ℓ_j, with b=0. If rank L=d and there are fewer than 2d scalar reads, [L | TL] has a nonzero kernel and none of its nonzero vectors can have u=0. Either way fewer than 2d reads yield a false line whose entire read transcript equals the genuine transcript mod π^(k+1). Lift b,u from the residue field; u is primitive, so the line's first departure has exact valuation k, and all earlier digits and residue marks agree. For an adaptive algorithm take just the queries on the genuine transcript. Indistinguishability causes the false line to take that same path. This also rules out a single phase-specific scalar on each of the three points of the d=2 chart even with an arbitrary equality-free decoder at that precision.

For the upper bound read the d transverse coordinates at two distinct residue parameters. Their difference determines whether the transverse displacement is zero modulo π^(k+1), since the parameter difference is a unit. The same test works at every depth, without chart changes. If the full integral anchor is supplied, taking d coordinates at a second point suffices and d are necessary by the common-kernel test; the factor of two is the price of the unknown anchor. For the single quadratic norm at precision 2k+1, Parmenides's result remains separate: it intentionally uses the second-order term, which this first-digit calculation does not observe.

## What transfers

[Pair-of-pants reversal and marked four-vertex tilings](https://github.com/eliottcassidy2000/math/commit/812ba29cd0171c527da6653d0a38236765a830ca) suggest distinguishing anchor from transport; the doubled column block makes that distinction precise. [The Pollock norm and Fermat wedge checkpoint](https://github.com/eliottcassidy2000/math/commit/7a7c34717bf58221eff7dc91420741410fbeb249) keeps norm information separate from the signed directions that created it. [Heat separation for reduced signatures](https://github.com/eliottcassidy2000/math/commit/44fa24423515310790793b24f7e61db03e5afa55) similarly separates agreement of a chosen report from equality of states. The rank theorem is for pointwise scalar observers on a supplied incidence chart; joint cross-point scalars, extra marked data, and a Lean-selected pivot are different models.
