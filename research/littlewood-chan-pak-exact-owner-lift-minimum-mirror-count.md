# An exact tournament lift into mirror-fixed Hamiltonian paths

The [owner-tournament reduction](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md) gives more than parity. For **every** tournament U on m vertices there is a self-converse tournament T on 2m vertices, with a named fixed-point-free converse involution, whose number of literally mirror-fixed Hamiltonian paths is **exactly h(U)**. Moreover h(U) is the sharp minimum mirror-fixed count over all signed lifts with that owner tournament, while the mean over independent uniform lifts is m!. These statements are about the mirror-fixed part, not the full Chan–Pak coverage conjecture.

## Construction and sharp minimum

Replace each vertex i by i⁺, i⁻; let the involution swap superscripts. Put i⁺→i⁻. For each owner arc i→j in U, let i⁺ beat both members of pair j and i⁻ lose to both. This gives one orientation per pair of vertices and negates every arc when both superscripts are switched, so the swap is an anti-automorphism.

In a mirror-fixed path, its first half orders the pairs and chooses representatives. The last representative must be plus to cross its own seam. If an adjacent order arc goes against U, its later pair owns that arc and its representative must be minus. The *last* such backward edge either ends at the final pair, which is plus, or is followed by a forward edge, whose earlier pair must be plus. Either way the order cannot lift. If all edges are forward in U, the unique lift uses all plus representatives in the first half. This is an exact bijection.

In any signed lift every directed U order still gives exactly one mirrored path: the first m−1 bits are constrained once each by their outgoing order arcs, and the last bit once by the seam. Thus none of the h(U) orders can be removed by signing and the construction attains the lower bound.

## Uniform-lift mean

Choose the preferred sign of every owner arc independently, as well as each seam sign. For one fixed pair order and one fixed choice of its m representatives, the first-half and seam constraints involve m distinct independent signs (the order edge labels are distinct even if their owners coincide). Hence this specific choice passes with probability 2^(-m). Summing over 2^m choices gives expected count one per order, and summing over m! orders gives the stated mean. This explains why flipping signs can create large counts even when the small owner has relatively few directed paths. It is the sign pattern, not an accidental equality of numerical totals, that realizes the minimum.
