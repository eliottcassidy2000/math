# Two pentagon tests for the four-vertex metagraph

Mac Lane's pentagon equates the two composites of reassociation from \((((ab)c)d)\) to \(a(b(cd))\): one route has two edges, the other three. Equivalently the five-edge boundary has identity transport. The shape of a graph alone supplies none of those equalities. See [Etingof's Tensor Categories lectures](https://math.mit.edu/~etingof/tenscat1.pdf#page=24).

## The two native pentagons return a marked slot only after four circuits

Start with the [five central frames](TWO-PENTAGONS.md), represented by Hamilton words of the same strong tournament on named vertices 1,2,3,4. A relocation carries each actual vertex unchanged, sending its old position to its new position. The internal blue edge is a complement of nonspine arcs in a fixed marked path chart, so its native slot transport is the identity, *not* the isomorphism between the two endpoint charts.

Orient both pentagons from blue frame 010 (word 1234) through the internal blue edge to 101 (word 2413). The other four edges are relocations, so their composite is the same in both routes: the vertex in slot i of 2413 moves to the slot with that vertex in 1234. The resulting permutation on slots is

    [2,4,1,3] = (1 2 4 3).

This order-four defect cannot be removed by renaming the five slot coordinate systems: such a change only conjugates the closed transport. It is not merely a sign defect, since the square is an even nonidentity permutation. Orient either pentagon the other way and the permutation inverts. Replacing the literal blue slot transport by the canonical relabeling [3,1,4,2] makes the pentagons commute, but now the edge carries the marks differently. This is a different operation, not a gauge change.

More generally, change each fibre from slot coordinates to actual vertex names using its Hamilton word. Every relocation becomes identity, and the only nonidentity generator is the blue permutation. Thus the holonomy group of the central graph is exactly cyclic of order four; pure relocation cycles contribute nothing, and the signed number of traversals of the internal blue edge computes the return. Marking and transporting **one** slot gives a connected four-sheet lift, 20 states over the five frames, which is the minimum degree of a connected covering on which this transport becomes trivial. It unwinds the loop, rather than making the native pentagon an associator.

The older [ready-return source pentagon](../ready_return_pentagon_20261103/PENTAGON.md) behaves differently: insertion, tail swap, and deletion return the actual persistent vertices already after one tour. That source pentagon and its persistent labels pass this particular test, but this is not a functorial associator on all tournament attachments.

## Neményi: fixed observations yield cuts, not the blue complement

Use the [local five-stress derivation](../five_stress_connection_atlas_20261112/STRESS.md) and [the earlier sign-circuit model](../quintic_det_stress_sign_circuit_20261203/README.md): in a fixed conformal net \(Z\) the complex stress deviator is \(q=(Z')^2\lambda\), where \(\lambda=c+bx+dy+e(x^2+y^2)\) is real. The fifth coordinate is a hydrostatic pressure constant. In the simply connected, body-force-free local model, it does not affect the comparator \(\operatorname{sgn}\operatorname{Im}(\bar q_i q_j)\). With fixed sites and no parallel or zero deviators, changing the stress multiplies the comparator on \(ij\) by \(s_i s_j\). This is a cut; on every triangle the product of its three *edge changes* is \(+1\). This is the relative comparison only, not the directed-triangle indicator of the quartet decoder. The model is scoped to the local conditions in the prior derivation. [Neményi's original paper](https://doi.org/10.1002/zamm.19330130506) is the historical source.

For blue, the three edges reversed are \(13,14,24\), a path, not a cut of the complete graph. The odd triangle syndromes are 123 and 234. Exactly one non-cut comparison must be allowed, and its location is forced: both odd triangles must contain the corrected edge, so it is 23. In fact

    {13,14,24} = cut({1,2}) symmetric difference {23}.

Here is a physical realization of that minimal repair in two stages, keeping the conformal map \(Z(z)=z^2/2\) on the right half-plane:
1. Take sites \(2-i,1,2+i,1+3i\), with \(\lambda=1\). Their comparator is the 010 orientation. Move the third site from \(2+i\) to \(2-i/4\) along the vertical segment, holding every other site fixed. The deviator directions are the respective squares of these sites. Only comparison 23 crosses a zero. In the unscaled coordinates its determinant is \(4y\); the moving determinants 13 and 34 are \(16+12y-4y^2\) and \(24+32y-6y^2\), positive for \(-1/4\le y\le1\).
2. At the new sites set
   \[
   \lambda(x,y)=(-229+202x+106y-24(x^2+y^2))/51.
   \]
   Its evaluations are \((-1,-1,+1,+1)\), so it supplies the exact cut on \(\{1,2\}\). The endpoint tournament is 101. This stage prescribes two stress fields, not a nondegenerate continuous path between them; along a continuous interpolation vanishing amplitudes would have to be allowed.

Thus changing a viewpoint, rather than just changing the member of the stress family at fixed viewpoints, is both necessary and enough for this one blue transition. This realizes the edge in the stress comparator but does not change the native metagraph's slot transport.

## Pressure gluing: a different overlap defect on the same diagram shape

The prior [stress atlas](../five_stress_connection_atlas_20261112/STRESS.md) gives \(dp=-2\operatorname{Re}(F\,dz)\) locally with \(F=(Z')^2(Az+\bar B)\). Transport keeps the four real amplitude parameters and adds that integral to the pressure coordinate. Composition on consecutive arcs is genuinely associative by additivity, with no condition on how four consecutive arcs are parenthesized. The extra path-independence condition for *two* routes between marked sites is
\[
  \Delta_\gamma p=-2\operatorname{Re}\oint_\gamma F\,dz=0
\]
on their closed difference. On a contractible loop this follows from holomorphicity. A five-chart circuit around a hole is not automatically a filled pentagon of reassociation. A nonzero return along it is exactly the obstruction to gluing the local pressures into one single-valued stress, distinct from the further displacement periods in the earlier atlas.

For the inherited example \(Z=z+i/z\), take \(A=1,\ B=0\). On a circular annulus of inner radius greater than 1 enclosing zero, \(Z'\ne0\); local trajectory fields and signed amplitudes agree around a positive loop, while \(F=z-2i/z-1/z^3\) gives \(\Delta p=-8\pi\). Applied to the whole five-parameter fibre the loop is the shear \(p\mapsto p-8\pi A\) with all amplitude coefficients fixed. On \(A\ne0\) no finite number of turns makes the pressure return, unlike the four-slot permutation. Any readout of just local directions, deviators or induced comparison cuts misses this pressure shift. The formula and example are inherited; the comparison with order-four marked transport and the minimal one-comparison stress realization are the new deductions here.

**Design rule.** To test a four-piece construction, freeze the four inputs, compare the two reassociation routes on the *same* marked interface, and retain every coordinate later read by either route. Returning a quartet count, a stress direction, or an unmarked vertex class is weaker than returning the interface. A nontrivial loop in a relation graph need not represent a categorical inconsistency, but it rules out declaring that particular transport to be pure reassociation. This supplies a continuation test for Chan–Pak constructions, not a target selector or a spectrum proof.

Run [stress-pentagon-replay.js](stress-pentagon-replay.js) for the finite checks.
