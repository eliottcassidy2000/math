# Peeling repeated dual columns preserves ternary palette index

2026-12-12 · ramanujan

Let S be a simple set of opposite directions in an elementary
abelian 3-group (simple means nonzero and distinct up to sign).
Its Cayley graph is colored by red/blue edges, forbidding
monochromatic triangles. A phase index is the index of a subgroup
of translations fixing the entire coloring. This refines
[the low-nullity ternary argument](kaczynski_erdos151_ternary_degree_eighteen_dual_relation_rank_20261212.md).

**Peeling theorem.** Take all slots in one repeated projective
direction of a dual relation matrix and delete their primal
steps. The existence of a valid coloring is unchanged. If the
retained set is nonempty, even the *least phase index* is
unchanged. A block removed when the retained set is empty
needs at most one ternary coordinate.

Consequently any (K_4)-free direction set whose dual repeat
peeling reaches at most three independent relations has a
valid two-coordinate palette, regardless of its original
number of relations or directions. The peeled direction
count need not be small. The reduction itself is valid at
arbitrary nullity and does not assume (K_4)-freeness; the
base theorem at nullity at most three does.

## What a repeated dual line means in the primal

Let R be the relation space on the direction vector columns,
write a basis as rows of M, and let B be the slots whose
nonzero columns of M are projectively the same fixed line.
Write `k=|B|≥2`. A relation involving any slot of B involves
every slot, and its coefficient vector upon restriction to B
is a multiple of one vector with all coordinates ±1. Removing
B restricts the old relation space to the hyperplane of
covectors annihilating that line. Thus the new relation
dimension drops by exactly one, and the new dual columns are
the old surviving columns projected modulo that line.

Let H be the span of the retained steps. In G/H the peeled
steps form a single full-support circuit, of rank k−1:
relations among their images are exactly the restriction of
R to B, which is the one line just described. Therefore the
peeled quotient steps admit a linear functional χ nonzero
on all of them. Choose nonzero values for the k circuit
entries with weighted sum zero: after absorbing each
coefficient sign, take equal numbers of +1 and −1 for even
k, or three +1 and equal numbers of the two signs for the
remaining k−3 entries if k is odd. This assignment descends
to a linear functional on the quotient.

## Lift with no extra phase

If k≥3, no triangle uses both a peeled and a retained
direction: a mixed triangle could use at most two slots
from B. This also holds for k=2 unless, after normalizing
signs, the peeled directions are y and y+t with t a selected
direction up to sign in H. This follows since a triangle
supported on two distinct peeled directions and one retained
direction must give their quotient relation; normalize the
two quotient images to agree, so their difference is t.
One peeled direction cannot occur alone in a mixed relation,
even repeated: nonzero quotient directions have order three.

In the no-mixed-triangle case, let the retained palette be
described by the surjective linear phase map π:H→P=H/K,
where K is any translation subgroup fixing it. For nonempty
retained set P is nonzero: an order-three triangle rules out
translation invariance under its selected direction. Split
G as H⊕W, choose v≠0 in P, and use the combined phase
```
Φ(h+w) = π(h) + vχ(w).
```
On old edges use the old palette at phase Φ. An old
triangle stays in one W-slice, and the added phase is the
same on all its vertices, so it is just a translated check
of the old palette. For peeled edges choose any linear
λ:P→F3 with λ(v)=1. Their endpoints differ on the
vertex coordinate λΦ because χ is nonzero on each peeled
direction. Color the three pairs of vertex colors with one
red and two blue. All peeled triangles then pass, and there
are no mixed triangles. The image of Φ is still P. With
empty retained set, simply use χ as the only phase.

For the mixed case k=2 there is a shorter lift. In
`G=H⊕F3 y`, retract linearly onto H by sending y to t.
The steps y and y+t map to t and −t, both allowed, and the
old steps are fixed. This is a graph homomorphism onto the
retained graph. Pull back its whole edge coloring, preserving
its phase index. In particular no independently colored
transversal triangles need to be reconciled. If the ambient
group contains unused dimensions, copy the same construction
in all cosets of the span.

Finally any coloring on the full graph restricts to a
coloring on the H-coset of zero; its invariant subgroup
intersects H and the index cannot increase under that
restriction. Together with the lifts, this proves equality
of the least phase indices for nonempty retained sets.
Slots with zero dual columns are independent axes and may
also be dropped: their pure lines attach by the no-mixed
construction, with one functional nonzero on the independent
axes. Iterate until the residual dual support has no repeats.
