# Shared Catalan charts: flexible widths need only one defective vertex

2026-12-13. This complements the
[two-option bisection obstruction](https://github.com/eliottcassidy2000/math/commit/c35c3442513f629b848578fd4dc0747d0bc742e5)
and the [central period lattice](https://github.com/eliottcassidy2000/math/commit/60e90267072410b1916258a46d1659991e5975db).
It is an exact statement in the unique-page chart model, not an
unrestricted Erdős #600 lower bound.

Let H be the graph of shared shores in that model. Fix k and the page
cap, put C=Catalan(k), p=2k+1, and L=Cp. In the deep central chamber
the local score is γ(b+c) minus the periodic defect. Its exact
zero-defect lattice contains both (L,0) and (0,L).
Let x_v be a real target width with total integer mass M. Suppose
each permitted interval contains its floor and ceiling multiples of L,
and every pair of widths in these boxes for an edge of H stays in the
deep central chamber. This is an explicit flexibility assumption,
not a consequence of being in the chamber pointwise.

## At most one exceptional vertex, preserving total mass

Write x_v=l_v+t_v with l_v=L floor(x_v/L) and 0<=t_v<L.
Fix a total R=sum t_v=M−sum l_v, an integer. Among the vertices with
t_v>0, use a box [0,L] for their residual allocation; vertices with
t_v=0 may be fixed at zero. Maximize the linear objective
sum deg_H(v) r_v under sum r_v=R. Fill boxes in descending degree
order. All entries are then multiples of L except at most one
partial entry r_z=R mod L, and all entries are integers. This has
relaxed chart objective at least the original one, because the
vector (t_v) was feasible. Every edge not incident to z is tight.

For edges incident to z and R mod L nonzero the loss is exactly
d(R mod L,0) per edge, with d the local central defect function:
the periodic lattice permits dropping multiples of L independently,
and symmetry of the two shores identifies the edge orientation.
In particular the achieved score is at least the original relaxed
target minus d(R mod L,0)·deg(z), or at worst D_k Δ(H), independently
of the total number of charts for fixed k and page cap. If the
residue is zero the construction is lossless and nondecreasing
even on irregular H.

If the relaxed objective is constant at fixed mass (e.g. H regular),
the exceptional vertex may be chosen arbitrarily. In fact for
R=qL+δ with 0<δ<L, select q other vertices to round upward and
give z the width l_z+δ; the rest round downward. There are always
enough eligible other vertices: if m initial entries have positive
t, then q<=m−1. To choose z outside those m, allow its next multiple
of L as well; this is an extra box only for a lattice-aligned chosen
vertex. Thus one can spend the entire loss at a vertex of minimum
degree when its upward box is available.

## When the minimum number of loose charts is exact

Assume H has no isolates. If C does not divide M, any integral
allocation has at least one width not divisible by C, and every
edge touching that vertex is necessarily loose. Hence the minimum
number of loose edges is at least δ(H). The construction placing
the exception at a minimum-degree vertex achieves exactly δ(H)
under the flexibility promise just stated. If all components are nonbipartite and L does not divide M, the
signed residue test gives at least one loose edge. It does not in
general give the lower bound δ(H), because a nonzero residue can
spread along a bipartite subgraph with a small boundary.

The two-width examples remain valid: those intervals are not these
flexible boxes and the rounding may be unavailable. In the original
extremal problem neither a unique-page core with compatible chart
sizes nor the necessary flexibility is guaranteed.
