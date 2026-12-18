# Arbitrary fixed pair banks: the exact rook obstruction

This removes the prescribed-reference assumption from the [fixed dark-circle read problem](./dark-circle-anchor-first-reading-budget.md). Work in the reduced model of n distinct labeled points on a circle of known circumference, observing the shorter circular distances only on a fixed graph G. The band-edge and strict-gap jet transforms yield these distances. The criterion below is for universal reconstruction of arbitrary weighted circle inputs, not a statement that every ambiguous instance is realized by the same physical period and masses.

**Exact criterion.** The bank fails universal reconstruction up to rotation and reflection if and only if the vertices admit two partitions P and Q, each with at least two blocks, such that:

* every queried edge has both endpoints in a common block of P or a common block of Q;
* every intersection of a P block with a Q block has at most two vertices.

Equivalently, put each label into a cell of a rectangular board with capacity two per cell and at least two nonempty rows and columns. Queried pairs must share a row or column. Nonqueried pairs are unconstrained.

## Proof

Normalize the circumference to 1. Suppose two embeddings θ_i, θ'_i have the same answers but are not related by a common rotation or reflection. Use the fibers of α_i=θ'_i−θ_i mod 1 and β_i=θ'_i+θ_i mod 1 as the two partitions. For any queried edge, equality of the shorter distances means the two signed differences are equal or negatives modulo 1, so the endpoints share an α or β fiber. Neither partition may be constant because that would give a global isometry. A cell forces 2θ_i=β_i−α_i modulo 1, which has at most two solutions.

Conversely choose generic real constants α_P per row and β_Q per column in a small interval, so all sums and differences for distinct occupied cells are distinct modulo the relevant period (exclude finitely many proper linear hyperplanes). In cell (P,Q), set θ_i=(β_Q−α_P)/2 and θ'_i=(β_Q+α_P)/2 modulo 1, adding 1/2 to both coordinates for the second label if the cell is full. Then each embedding has distinct points, the proposed α and β fibers are realized, and all queried distances agree. Neither a common rotation nor reflection can relate the embeddings because both fiber partitions are nonconstant.

## Exact small budgets and the two six-vertex rivals

For n≥4, a universal bank must have minimum degree at least three: for a vertex with at most two neighbors, place those neighbors on a fixed antipodal diameter and reflect only the chosen vertex. Keep the other points fixed and distinct, with at least one outside the diameter, so this is not a global isometry. Thus the edge lower bound is ceil(3n/2), which matches the wheel upper bound 2n−2 at n=4,5: the exact minima are 6 and 8.

At n=6 a nine-edge candidate would have degree three everywhere. Its complement is 2-regular, hence either a hexagon or two triangles; the candidate is therefore the triangular prism or K_(3,3). Both fail the rook criterion. Put the prism triangles on two rows in the same three columns; vertical matching edges stay in columns. For K_(3,3), put one side of the bipartition in the two diagonal cells of a 2-by-2 board with multiplicities 2,1, and the other side in the off-diagonal cells with multiplicities 2,1. Every queried edge stays in a row or column. Thus the **exact minimum at six labels is ten** by the wheel upper bound, and the former K_(3,3) obstruction now appears as a literal ambiguity of pair readings on a circle, not an analogy to nonplanarity.
