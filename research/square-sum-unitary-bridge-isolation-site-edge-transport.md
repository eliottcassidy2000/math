# Why the degree-25 switch must change from sites to edges

This extends the [physical square-sum edge clock](https://github.com/eliottcassidy2000/math/commit/e2ee47edbbb33ae3dc9b11039c2fa3e0d8723194) and [first marked Q20 linkage](https://github.com/eliottcassidy2000/math/commit/24935272f9a5b9c2c5774beaca3ee3915ab21a74). It explains why a site-unitary model cannot be repaired by better coefficients at a bridge: the graph dictionary genuinely changes.

## A full-rank cut isolates the interface

Let U be unitary with one row and column per vertex of a finite graph. Allow diagonal entries and require each off-diagonal entry to be supported on an edge. Split vertices into A,B. Suppose all cross entries are on ports P_A×P_B in one direction, and the transpose of this rectangle in the other; let both port sets have size m. If one of the cross rectangles has rank m, then so does the other. Moreover U restricts to a unitary operator on the 2m port coordinates and never mixes those ports with the interior coordinates.

Proof: with blocks U_AA,U_AB,U_BA,U_BB, compare

    U_BA* U_BA = I_A - U_AA* U_AA,
    U_AB U_AB* = I_A - U_AA U_AA*.

The right sides have the same eigenvalues because U_AA is square, so the cross ranks agree. Now columns from the interior of B are supported wholly inside B. Their orthogonality with columns from A, whose B-parts span the full coordinate port P_B, makes every such interior column vanish on P_B as well. The same argument holds for the interior of A. Thus the interior coordinates on each side are invariant; their orthogonal complement, the ports, is invariant too. These are exact statements for arbitrary complex phases and arbitrary diagonal choices.

For an isolated bridge that carries a nonzero entry, m=1, and its two endpoints become an isolated two-coordinate unitary block. If the bridge carries zero in one direction it carries zero in both directions; then no unitary transport crosses that cut. In particular, an irreducible site-unitary on a graph with more than two vertices cannot use a bridge. This is not merely an obstruction to one purported 25-cycle.

## Apply both transport models to the same marks

Site 18 is a leaf in Q25, and the bridge 18--7 always lies over square 25. Thus any graph-supported site-unitary either isolates coordinate 18 or isolates the whole pair {18,7}. In contrast, the 24-edge cycle plus the edge 7--18 gives a connected 25-coordinate transport on the line graph for every |t|<1. At t=0 it is a literal 25-cycle, with det(I-zU)=1-z^25, which no Q25-supported site permutation can realize as a *single* cycle. The edge register uses no larger number of states: it changes what a state names. At t=3/5 it still allows the marked 9/16/25 junction with amplitudes 3/5 and 4/5.

The same distinction already holds at the first Q20 port linkage. Even though the three disjoint paths and the exact conductance determinant 8/105 exist on sites, contact 7--18 is still a bridge there. A unitary on individual sites cannot transmit from the source 2 to target 18 through that bridge: when the bridge is active, 7 and 18 are invariant together, outside source 2. If it is inactive, target 18 is isolated. Thus classical network conductance is not a witness for unitary site transport on the same frame. The extra state in the edge model supplies the needed direction without losing the square-sum provenance.

The full-rank-cut phenomenon is a useful adversarial control for tournament spectral encodings. A local coefficient match that keeps only pair data will not say whether the underlying representation uses the vertex frame, where the bridge is necessarily closed to the rest, or the edge-incidence frame, where two ports at a shared site can exchange amplitude.
