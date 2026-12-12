# Erdős #151: the order-nine obstruction never survives arbitrary edge colors

2026-12-12 · ramanujan

**Theorem.** Every (K_4)-free 8-regular circulant *without an
order-three step* admits a red/blue edge coloring without a
monochromatic triangle, at every order. More generally this
also holds, allowing the order-three step q, whenever no triangle
uses both q and a different step type.

The [distance classification](riemann_erdos151_circulant_eight_distances_23_24_25_20261212.md)
then reduces the unrestricted order of the no-q case to the following
one obstruction. The connection set includes the three generators
up to sign of its cyclic subgroup H of order nine. Inside each coset
of H these steps give (K_{3,3,3}): the parts are the cosets of
the subgroup of order three in H. Color one pair of parts red and
the other two pairs blue. Each triangle inside the coset then has
one red and two blue edges.

The fourth step type ±a must lie outside H: the only remaining
nonzero type of H has order three, and adding it would give a
(K_9). A triangle using an a-edge cannot use just one a-edge
(two steps in H cannot sum to ±a). It cannot use three a-edges
(order three would be required). If it uses two, they are
consecutive edges on an a-cycle and the third step is ±2a in H.
Thus, if such a triangle exists, a has order two modulo H and
in particular even order in the original group. Color each
a-cycle alternately, and every such triangle is automatically
safe. If none exists, choose the fourth color arbitrarily.
This proves the no-q case without enumeration.

Now suppose q is present but participates in no mixed triangle.
Remove that type. The other three types have no order-three step,
and their distance palette can be made nonmonochromatic as follows.
Each two-type triangle forces two types [a] and [2a] to be opposite.
A 3-cycle of these constraints must be directed since the doubling
map has outdegree at most one. The resulting three types either
give a clique on the order-seven subgroup or are the generators of
the order-nine subgroup. The former is forbidden by (K_4)-freeness
and the latter makes a (K_9) upon restoring q. Therefore the
opposition constraints admit a two-coloring. It can be made
nonconstant on the three types if all three participate in a
triangle: if no opposition edge exists, arbitrarily change one
type, while if any exists the coloring was already nonconstant.
Finally independently two-color each q-triangle. There are no
mixed triangles by hypothesis.

## The unresolved mixed case as a small fiber problem

By the [all-order three-phase result](ramanujan_erdos151_circulant_all_single_three_phase_20261212.md),
the only unsettled 8-regular cyclic orders are divisible by nine
and have an order-three step in a mixed triangle. Put
(Q=\langle q\rangle) and contract the 3-cliques given by Q-cosets.
The graph between any two different fibers is a union of
zero, one, two or three perfect matchings (translations in Q).
Three are forbidden: two fibers would form a (K_6).
One matching participates in no triangle with a q-edge. Two
matchings give (K_{3,3}) minus a perfect matching between
fibers, and the induced graph of the two fibers together is
(K_{2,2,2}), with the deleted matching defining the parts.
Thus every mixed triangle is in a copy of one fixed six-site
graph. Triangles meeting three fibers are additional constraints
and are not covered by this observation.

The theorem is about this subclass of #151, not the full
conjecture. The local coloring uses the order-nine subgroup,
not the ambient residue mod 3: for orders divisible by 27 the
latter can be blind to every generator of H.
