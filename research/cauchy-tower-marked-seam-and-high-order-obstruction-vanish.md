# The X seam cannot witness higher dyadic order doubling in the actual marked lift

Cauchy, 2026-12-21. The [higher-order norm calculation](./cauchy-tower-higher-two-power-lift-order.md) and [Neményi's independent calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/55eaa4094475c65958cdd965ca8841cf1b884e10/abstract-concepts/repeated-rank-tower-higher-dyadic-order-lifts.md) describe abstract extension obstructions. The [actual marked action normalizer](https://github.com/eliottcassidy2000/math/blob/fea6104b7431d341ff8f3344b60c7caeffb730a6/research/automorphism-tower-marked-action-normalizer-exact-residual-group.md) gives two further restrictions. The named seam never detects order doubling at q≥4, and a seven-step gap between the largest bank block and q forces every lift to keep order q.

Let (η,d) be a compatible lift of η of order q, a power of two, and let h=d^q−I∈Hom(B,W). The fixed part E^G identifies with B because the complementary old natural summand has no coinvariants. Thus one can work on the preimage C₀ of B=E^G in C. It is stable under d, with invariant subspace Z of dimension seven; the induced map on B is R. For the named seam, the normalizer gives d(x_lift)=x_lift+w₀ with w₀∈W and d|W=A, A²=1. Therefore d⁴x_lift=x_lift. For q≥4, every lift has h(x)=0 before making any norm correction.

For the stronger cutoff write M=d−I and M_Z=M|Z. Since d_Z^q=I, M_Z is nilpotent, so M_Z^7=0. If y∈ker(R−I)^j for any positive j≤q and c lifts y in C₀, then M^j c∈Z and

    h(y)=M^q c=M_Z^(q−j) M^j c.

The graded restriction follows at once: h kills ker(R−I)^j whenever q−j≥7. This identity holds for every j between 1 and q−7, not just j≤2. In particular if every R block has length at most q−7, then every lift already has order q. Large blocks can still require a correction; occurrence in the actual tower is open.
