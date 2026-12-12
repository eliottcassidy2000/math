# Erdős #151 for every K₄-free 8-regular abelian Cayley graph

2026-12-12 · ramanujan

**Theorem.** Every (K_4)-free 8-regular Cayley graph on a finite
abelian group admits a red/blue edge coloring without a
monochromatic triangle. Consequently it satisfies Erdős #151.
There is no restriction on the Sylow subgroups. This is not
a proof for general regular graphs or unrestricted #151.

[Fermat](fermat_erdos151_even_abelian_degree_eight_involutions_and_nonternary_20261212.md)
treats selected involutions and the case with no order-three
step. Thus there are four opposite pairs, none involutions,
and at least one order-three pair. Write an element in its
2-primary and odd-primary coordinates. Call a pair [h] a
*half* of a selected ternary pair [q] if [2h]=[q] and h is not
itself ternary. Precisely such an h can be oriented as e+q
with e a nonzero involution. Alternating the colors on its
six-cycles protects every triangle formed by two h-edges
and a q-edge, independently of the q coloring.

## One ternary pair [q]

With no halves of q, projecting by <q> makes every other
pair nonzero and noninvolutive. The opposition proof in
[the cyclic case](ramanujan_erdos151_all_eight_regular_circulants_20261212.md)
uses only that property in this branch: at most two types
have the same quotient pair (three would join two triangles
into a clique), so at most one additional opposition is
needed. Closing an odd cycle with that opposition reduces
to the cyclic order-12 or order-15 templates, or to a
forbidden K₉. An ordinary doubling 3-cycle is dealt with
first: order seven is forbidden and order nine is either
forbidden or independent of q as in
[the odd-abelian proof](ramanujan_erdos151_odd_abelian_cayley_degree_eight_20261212.md).
Those arguments do not require doubling to be injective:
the possibility of two distinct incoming doublings was
already included in the cyclic order-12 branch.

With exactly one half h of q, if any other pair [d]
doubles to [h], the three types [d],[h],[q] form the
cyclic order-12 template on 1,2,4. If the fourth type is
inside, either it gives a K₄ or it is the known 1,2,4,5
template. If it is outside, triangles crossing cyclic
subgroup cosets use two consecutive exterior edges, and
the exterior step has even order whenever such a triangle
exists. Alternate along its cycles. No outside step can
give a pure three-cycle, since q is the only ternary type.
If neither of the two other types doubles to h, give
those two types opposite constants, alternate h, and
color q-triangles independently. The only possible mixed
triangle with h and q but without two h-edges would
require a step h±q: up to sign that is h or an involution.
Every other mixed triangle either uses both constants or
is protected by alternation of h.

With at least two halves h=e+q and h'=f+q, their
2-primary coordinates e and f are distinct. If all
three remaining pairs are halves, projection onto the
ternary coordinate of the generated group is nonzero
on every step. The three vertex colors give a valid
edge coloring by making one pair of classes red and
the others blue. Otherwise let [d] be the sole non-half
outside [q],[h],[h'].

* If [2d] is [h] or [h'], color the resulting cyclic
  order-12 subgroup using the 1,2,4 palette. The other
  half is outside the subgroup: its involution f is
  distinct from the subgroup's unique involution e.
  Every mixed triangle therefore uses two copies of
  the other half and closes on q. Alternate that half.
* If [2d] is neither, d belongs to no triangle. Indeed
  two copies of d cannot close on any of [q],[h],[h'];
  the q case would make d another half. One copy of d
  with q and a half would make d the same half or an
  involution. One copy with the two different halves
  would have 2-primary coordinate e+f and odd-primary
  coordinate zero or ±q, again an involution or a half.
  A pair of repeated identical internal steps closes
  only on an existing ternary type. Color d constantly,
  alternate the two halves and color the q-triangles
  independently. There is no triangle using q,h,h'
  because e+f is nonzero.

This is exactly the new multiple-halves case; it needs
no additional subgroup palette.

## Two ternary pairs [q₁],[q₂]

Their span is `F3²`. Call the other two types exterior.
Triangles containing exactly one exterior edge cannot
have two ternary edges: the exterior step would lie
in that ternary span and have order three. If neither
exterior type is a half, opposite constant colors work.
If both are halves, alternate them. A mixed triangle
using two distinct halves would require equal 2-primary
coordinates to close on a ternary step. If the halves
double to the same ternary type, those coordinates
cannot be equal (it would be the same pair). If they
double to different ternary types, their signed sum
has a diagonal ternary direction instead of either
selected direction. Thus distinct halves do not mix.

If exactly one exterior type h=e+q₁ is a half, let d
be the other type. If [2d]=[h], the cyclic order-12
palette on d,h,q₁ handles those types, and q₂ lies
outside the cyclic pocket's ternary direction. No
triangle can mix q₂ with the pocket: neither q₂ nor
2q₂ is in the pocket. Otherwise, a triangle with
h,d and a ternary type either does not occur or forces
d=e+q₁+q₂ after choosing signs (using q₁ instead
would give the same half or a selected involution).
In the former case alternate h and color d constantly.
In the latter all steps are in the subgroup generated
by e,q₁,q₂, isomorphic to C₂×F₃². Use
[Hadamard's explicit 66-triangle template](hadamard_erdos151_degree_eight_abelian_cyclic_two_sylow_20261212.md)
on each coset. Its validity does not depend on the
ambient Sylow subgroup, only on that three-generator
subgroup.

## Three or four ternary pairs

Use the linear functional on their ternary span from
[the odd-order proof](ramanujan_erdos151_odd_abelian_cayley_degree_eight_20261212.md).
If there is one exterior type, a triangle mixing it
with a ternary edge must double it to that edge; if
so alternate it, and otherwise give it a constant.
This finishes the edge-coloring theorem. Recoloring any
edge lying in no triangle red makes the triangle-free
red graph hit all nontrivial maximal cliques, yielding
the standard numerical consequence for #151.
