# The old Neményi affine transport carries a full-twist clock

The [five-parameter pressure pentagon](https://github.com/eliottcassidy2000/math/blob/d2e9a3d16322a92b20925a93ad63de4401e46233/research/nemenyi-mac-lane-global-pressure-monodromy.md) has upper-triangular linear transport: a scale on the amplitude and a shear into pressure. The [Pythagorean braid archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pythagorean_baxter_tournament_relays_20261208/README.md) keeps labeled factorization, and the [two-tiling product](https://github.com/eliottcassidy2000/math/blob/ab014b69067e413f5c763086cc79a491d05b814c/05-knowledge/results/ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md) retains the middle index when contracting. Put these ingredients in one formal integral affine model. It explains an exact n-strand obstruction invisible to the endpoint tensor. This is not a claim that all these integral tuples arise as physical loop periods of one net.

## A named factorization and its tensor contraction

Write g=(q,u) for the two-register transfer x↦qx+u, with q unit in R=Z_p; the argument works one shear coordinate at a time. Place n named transfers on an ordered path in a marked tournament, and give them all the same scale q. The path can be a directed Hamiltonian path; no over/under choice is inferred from its arc orientation. The contraction of the upper-triangular matrices is the endpoint E=(q^n,T), where T=Σ_(i=1)^n q^(i−1)u_i. The elementary Hurwitz crossing is (g,h)↦(ghg⁻¹,g). On two named shear entries it is the matrix

    [[1−q, q],
     [  1, 0]].

All intermediate factors stay integral. The crossing keeps E, not the individual shear entries. Mac Lane’s pentagon for contracting four consecutive matrices remains strict associativity and supplies no relation asserting that a braid moved the individual entries trivially.

Move the first factor successively to the end and repeat n times. With the induced order convention this full twist simultaneously conjugates all factors by E. One way to see it is instead to move the last to the front with successive inverse crossings: it becomes E⁻¹ g_n E and, after n rounds, all factors have been conjugated by E⁻¹. Inverting gives the stated full twist. On the fixed endpoint fiber it acts by

    u_i ↦ q^n u_i + (1−q)T,
    change at i = (q−1)([n]_q u_i−T),  [n]_q=1+q+⋯+q^(n−1).

Thus marking a factor lets one read a genuine change even though the entire endpoint operator is fixed. The graph of this update is a retained contraction seam, not a new basis-free invariant if one forgets the factor labels.

## Exact prime-power return and fixed-state existence

Assume q=1+p^s with s≥1 for odd p, s≥2 for p=2. Set t=v_p(n); LTE gives v_p([n]_q)=t. For a named tuple put c=min_i v_p([n]_q u_i−T), with c=∞ for a genuinely fixed tuple. Modulo p^N its marked full-twist period is exactly

    p^max(N−s−c,0).

Indeed the change after k turns equals the one-turn change multiplied by 1+q^n+⋯+q^((k−1)n), of valuation v_p(k). One coordinate attaining c suffices to certify the period. This extends the [two-factor registered return](https://github.com/eliottcassidy2000/abstract-structures/blob/f87fa7147d57e55438bf08c863e5f1fedcbbbef8/research/braid-endpoint-fiber-exact-prime-power-return.md); no diagonalization of the affine matrices is used.

The endpoint T admits a fixed integral named section iff **p^t divides T**. Any fixed list must have every u_i=T/[n]_q, and this constant list has the prescribed endpoint. More precisely modulo p^N the condition is p^min(t,max(N−s,0)) divides T. To see sufficiency, solve [n]_q u=T modulo p^max(N−s,0). All allowed u_i are in that same residue class modulo p^max(N−s−t,0); one coefficient of the endpoint sum is 1, so adjust that coordinate by an allowed multiple to make the weighted sum exactly T modulo p^N. The required discrepancy is in that multiple ideal since the reference constant list already solves the weaker congruence.

In particular the obstruction to a fixed factorization is paid by the **strand count**, even with a common scale and a perfectly composed endpoint. For a ternary tower of n=3^r named relays at p=3, a unit T never admits an integral fixed section, although every reduction through precision s does and the endpoint tensor never changes. At deeper precision all those marked factorizations have period 3^(N−s). The same calculation with synchronized versus independent action is not automatic: these are specified full Hurwitz twists, not arbitrary permutations of the marked arcs.

This fits four older archives without identifying their objects: [September Collatz carries](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_pentagon_operator_coherence_20260930.md) depend on the ordered affine frame; [December prime portraits](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/prime_hexagon_integral_square_20261208/README.md) separate coherent exchange from a gcd charge; [the Neményi period signature](https://github.com/eliottcassidy2000/math/blob/e669c43e18f55e50e88f7bf5230c13bd16deaf96/research/nemenyi-complete-descent-signatures-and-pentagon-ports.md) separates bracketings from actual loop monodromy; and [integral orbit-product costs in tournament recursion](https://github.com/eliottcassidy2000/math/blob/2160bd87302fa3e023d94f33cbc95794cc8ba593/research/tournament-recursion-integral-symmetry-price-of-old-cycles.md) have a related valuation of a fiber size at a different comparison map. None constitutes global arithmetic descent.
