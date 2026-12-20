# Exact doubling defects for each translation subgroup of the level-11 point tournament

Use the level-11 curve 11.a1, reduced at 7. Its base-field count is 10, so the trace is −2 and the cubic-extension trace is (−2)^3−3·7·(−2)=34. There are 310 points over F_(7³). The group has squarefree order, hence is cyclic; its odd subgroup G has order 155 and is C5×C31. These actual curve points are the tournament vertices. The number of unordered vertex pairs for which [2] reverses the chosen arrow has the following sharp minima, even if exact Frobenius symmetry is required:

    Required translations H       Minimum disagreements
    trivial                       7
    C5                            35
    C31                           31
    G                             155

A pair is uniquely specified by a midpoint m and an unsigned half-difference {d,−d} with d≠0, since 2 is invertible on G. Preserving translations by H means choosing the sign of the half-difference on each orbit indexed by (m mod H,{d,−d}). Apply doubling to this quotient of pair records. A cycle whose lifted half-difference returns with the same sign admits zero disagreement; a sign-reversed return requires exactly one disagreement in the quotient cycle. Each quotient disagreement represents |H| physical pairs.

A reversed cycle requires d31=0 because 2 has odd order five mod 31. Its two unsigned C5 displacement classes form one two-cycle, returning with reversed sign. If the midpoint quotient contains C5, reversal forces its C5 coordinate to be zero: 2^k=−1 mod 5 at a sign-reversed return. If the midpoint quotient contains C31, its zero midpoint contributes one reversed two-cycle and its 30 nonzero midpoints split into six length-five cycles, each giving one reversed ten-cycle. If the midpoint quotient has no C31, just the zero midpoint case remains. Hence the quotient has seven reversed cycles when H excludes C31, and one when H contains C31. Multiplication by |H| gives the table.

Frobenius commutes with doubling and has order dividing three on all these records. It is trivial on the base C5 subgroup, and has order three on C31 because that subgroup is absent over F7. On reversed cycles it permutes whole cycles; if it stabilizes a two- or ten-cycle its restriction is a rotation of order dividing three and hence trivial. Even a sign flip on a fixed pair record is impossible for an order-three action. So choose one minimal orientation per Frobenius orbit of reversed cycles and transport it. On an ordinary cycle there are exactly two consistent zero-break choices; a stabilizing action of odd order cannot swap them. This attains every bound with Frobenius kept.

In particular, keeping translations by the larger proper subgroup costs fewer doubling disagreements than keeping the smaller one. The decisive feature is whether that subgroup removes the six nonzero midpoint cycles, not merely its order. This is an exact finite-field tournament result on the 155-point odd subgroup, not a claim about rational rank or about the full even-order point group.
