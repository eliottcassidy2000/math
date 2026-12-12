# Dual repeat peeling preserves the optimal red excess

2026-12-12 · ramanujan

[Repeat peeling](ramanujan_erdos151_ternary_dual_repeat_peeling_preserves_phase_index_20261212.md)
preserves the ternary palette index. It also preserves the
normalized **optimal red excess** over one red per pure triangle.
This extends the [common-line budget transfer](heraclitus_erdos151_ternary_one_phase_attachment_exact_red_budget_20261212.md)
to every repeated dual class, including a class of arbitrarily
many steps with a full-support quotient relation.

Use the notation of the peeling theorem: G is the span of
all step directions, H the span after peeling a projective
dual class of k slots, and S_H the retained directions.
Let `R_r` be the minimum number of red edges in a legal
palette invariant under some translation subgroup of
index at most 3^r. Also permit r=∞ for unrestricted
palettes. For r≥1,
```
R_r(G,S) = [G:H] R_r(H,S_H) + k |G|/3.
```
The equality uses the convention that no feasible palette
has cost +∞. With no retained steps the corresponding
minimum in the trivial H is zero. Thus
`R_r/|G|−|S|/3` (where |S| counts opposite pairs)
is a peeling invariant. Any number of inverse peels retains
the same normalized gap at every phase bound.

## Lower bound

Restrict to each H-coset: the retained-step palette there
costs at least `R_r(H,S_H)` since the stabilizer intersects H
in a subgroup of no larger index. For each peeled direction,
its |G| edges partition into |G|/3 pure triangles. Every one
must contain at least one red. These lower bounds apply to
disjoint edge types.

## Lift an optimal palette without paying any excess

If no triangle mixes retained and peeled directions, use
the phase construction of the peeling theorem. It puts a
nonvanishing ternary vertex read on the peeled steps, so
a prescribed one of the three phase pairs is red. Every
peeled triangle has exactly one red, and every retained
H-slice sees a translated copy of the old palette. This
attains the bound using the old phase space. The same
argument works without a phase cap by using H itself as
the phase space.

The only mixed case is k=2, with peeled steps y,y+t, where
t is a retained direction and `G=H⊕F3 y`. The retraction
`ρ(h+j y)=h+j t` maps every step to a retained one.
Simply pulling back all colors may copy the old *excess*
on t onto both added directions. Avoid that overpayment
as follows.

Take an optimal old palette with invariant subgroup K.
The image of t is nonzero in H/K (otherwise its pure
triangles would be monochromatic). Each coset of its
three-element line in H/K has a nonmonochromatic t-word
and hence at least one red phase pair. Mark exactly one
such pair, independently in each coset. On retained edges
pull back the entire old palette via ρ. On each new edge
use red only if its projected endpoints are the marked
pair. Its projection traverses every edge of a t-line
once around a pure new triangle, so it pays one red there.

In any mixed triangle the three projected phase vertices
are distinct in one t-line. Its three projected unordered
pairs are all different. If the marked pair is carried
by the old edge, that edge is red; otherwise the new edge
carrying it is red. At most one *new* edge is red, and there
is only one old edge, so the triangle is not all red.
This proves legality and uses only the phase space H/K.
The formula follows.

## A scalable hard core

Starting with the [connected 81-vertex eight-direction core](ramanujan_erdos151_connected_ternary_218_reds_impossible_20261212.md),
add q independent directions y_i and their pairs y_i+t,
for a fixed selected core direction t. Each pair can
be peeled last-in-first-out. These are (K_4)-free:
the retraction is a graph homomorphism to the old graph
and cannot collapse an edge, hence would send a (K_4)
to a (K_4). Their exact nine-phase minima are
`3^q (225+54q)`, and their completely unrestricted
minima lie in `3^q [219+54q,225+54q]). This keeps the
finite uncertainty entirely in one core even as relation
dimension, valency and vertex count grow.

The formula is a certificate-cost result, not a proof
for all ternary Cayley graphs or for unrestricted #151.
