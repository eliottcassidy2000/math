# Generic strict inertia on a sparse graph has an exact cut deficiency

2026-12-10. Extends [the strict catalog component test](fermat_actual_habiro_strict_inertia_catalog_hyperplanes_20261210.md)
and [Parmenides's complete-graph threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796934477325999).
It allows a prescribed graph of commutator directions, with power labels
still local rather than connections to a spurious vertex.

Let r be the number of prescribed inertia directions v_i, with one
additional formal power direction e_0. Choose the codimension-c constraint
space D by c independent alternating forms on their span. Equivalently,
choose labels a_ij∈k^c on a specified graph G on the r marks, put
a_ij=0 on nonedges, and choose arbitrary local power labels a_i0.
Assume at least c available coordinates globally so independent forms
are possible. The row-space target is L=D^perp. Generically the number
of unreachable directions using exactly the prescribed inertia catalog is
```
Σ_i min(c, deg_G(i)+1) − c − r_c(G),
```
where r_c(G) is the maximum size of an edge set partitionable into c
forests. Over F_p this holds with probability 1−O_{G,c}(1/p) for
uniform independent available labels conditioned on their spanning k^c.

## Exact local test and its generic rank

For mark i, the rows it can read are L∩(v_i∧V). A functional annihilating
this entire local star is precisely a local functional t_i on the span
W_i of the incident edge labels and its power label. On each edge the
two descriptions must agree:
```
(t_i−t_j)(a_ij)=0.
```
A zero edge contributes no constraint. Power labels contribute to W_i
but never to overlap equations. Thus the defect is
Σ dim W_i minus the rank of these equations minus c, since global
constant functionals represent the original c constraints.

To calculate the generic equation rank, extend each t_i arbitrarily to
k^c; this does not affect the image of the equation map because the
restriction to W_i is onto. Use standard coordinates on k^c. An edge row
is its oriented incidence row multiplied in each coordinate copy by
the corresponding scalar entry of a_ij.

For any minor, expand multilinearly in each row. A nonzero summand
assigns every selected edge to one coordinate copy. Within each copy
the edge rows are incidence rows, so a cycle in that copy would make
the summand vanish. Consequently no minor larger than r_c(G) can
survive, for any labels. Conversely choose a forest partition of an
edge set of size r_c(G) and label each chosen edge by the coordinate
unit vector of its forest. Its rows are then independent, proving
that the corresponding symbolic minor is not identically zero.
The generic rank is exactly r_c(G). The local label rank
min(c,deg(i)+1) is generic by a separate identity minor. The product
of all witnessing minors, together with a full global rank minor,
is nonzero and has bounded degree when G,c are fixed. Counting its
zeros over F_p gives the stated probability estimate.

## Full-star case: the exact generic obstruction is a cut

If deg_G(i)+1≥c for every i, then the generic unreachable dimension
simplifies to
```
max_(partitions P of the r marks) { c(|P|−1) − |edges crossing P| }.
```
Indeed the [matroid union rank formula](https://doi.org/10.1093/jlms/s1-39.1.12)
gives r_c(G)=min_(F⊂E) (|E∖F|+c(r−κ(F))), where κ counts components
including isolated vertices. Passing to the component partition
gives the lower bound by crossing edges. Conversely use all available
edges within each part of a partition. If a part is disconnected in
its induced subgraph, refine it into those components, without
introducing any additional crossing edge, and obtain the same or
a stronger bound. Subtraction from c(r−1) gives the cut formula.

Hence generic realizability on the full-star rail is exactly packing
c spanning trees, not simply having enough edges overall. Two K4
blocks joined by one bridge, at c=2, have full local ranks and
ample internal constraints, yet generically miss exactly one
direction: each K4 packs two trees internally, and the inter-block
cut supplies only one of the two required connections. Adding a
second inter-block edge removes the defect. For the complete graph
this recovers the generic threshold floor(r/2).

There is also a deterministic finite-field saturation test when all
W_i=k^c: label edges by coordinate unit vectors and let G_a be the
graph of color a. The defect is then exactly Σ_a(κ(G_a)−1), since
the equation map splits into independent scalar component tests.
This is an exact sparse analogue of the one-constraint component
count; it makes no assertion about a realization of an absolute
shtuka outside the conductor model.

## The cut deficit is also the exact number of generic couplings to add

Assume all local stars already have full dimension c and c≤floor(r/2).
If any unlisted pairing of marks may be added as a new edge with a generic
label, the minimum number of new edges required for generic realizability is
exactly the cut deficit above. Each new row increases rank by at most one,
giving necessity. Conversely take a maximum union-independent edge set of G.
The graph K_r has c edge-disjoint spanning trees in this range, so the union
matroid on K_r has a basis of size c(r−1). Extend the maximum independent set
to a basis of that matroid. Every added edge lies outside G (an edge of G
dependent on the initial independent set stays dependent after extension).
The number added is exactly c(r−1)−r_c(G), as desired. If multiple couplings
between the same marks are allowed, the analogous construction works for
any c on at least two marks by completing each of the c forests separately.

This is a budget for adding missing pair couplings to the constraint
architecture, not the number of arithmetic sites needed to realize rows
for a fixed architecture.
