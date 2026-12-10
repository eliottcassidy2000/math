# The 126-edit Moore equality shape contracts to a signed cubic rank problem

**Status update:** the [150-edit theorem](moore57_triple_template_150_replacements_20261210.md) rules out this equality shape. The Schur calculation below remains a contraction identity for weighted two-port networks, not a current candidate for Moore-57.

2026-12-10. Start with [Gauss's 126-edit equality shape](gauss_moore57_triple_template_126_replacements_20261210.md) and [Euler's degree-three junction rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796933297494389), which applies locally to any all-transposition degree-three branch in this marked chart. All conclusions here are conditional on an actual equality witness, not an exclusion of 126.

At equality fourteen high branches have broken degree three and the other 42 are cheap degree-two branches matched in pairs. All broken tables are transpositions. The 21 paths high–cheap–cheap–high contract to a cubic multigraph on fourteen vertices.

## Literal port labels

Along a path A−u−v−B let the literal slots swapped at the cheap branches be pairs X at u and Y at v. Each cheap commutator column cancels at the common reference branch, so the output transposition on the table from u to A also uses Y (the same pair used in v). Similarly the table from v to B uses X. Thus A's port is (source Y, target X) and B's is (source X, target Y). The source is the transposition pair before applying the preserving comparison; the target is its image after applying it.

Each high junction has a fixed pair repeated three times on one side, and three distinct pairs forming a slot triangle on the other. Swapping source and target along each contracted edge gives:
* No contracted loop: the two entries at a loop would have to be equal on both sides, not just the constant side.
* Parallel edges can only join opposite junction kinds, and their constant pairs must coincide. Two parallel edges already force both triangle lists to coincide, since two edges determine a triangle.
* The fixed pair at a junction is disjoint from its three triangle slots. For example, on the triangle-source side a shared slot occurs in two source pairs; its two genuine images into the constant pair must differ by the no-square condition through the reference. One would equal the shared slot, giving a triangle through the reference instead. The converse orientation uses the two inverse tables in the same way.

## Exact Schur transfer

Write p_i(e)=Π_i h_i(e), q_i(e)=(I−Π_i)h_i(e), where h_i(e) is an oriented unit difference on the marked pair. Use the same orientation at a cheap vertex on both edges. Let σ_ij be the ±1 sign of the preserving comparison on these differences. For K=BΠ−ΠB and C=(I−Π)KΠ the block from the reader at j to its complement at i is
```
C_ij=−2σ_ij q_i(e) p_j(e)*.
```
This follows from the reflection I−2h_i h_i* following the preserving table. The angle ρ=||p_i||² is constant along a contracted path since the comparisons preserve the reader and the cheap pairs are fixed.

Drop zero rows and columns at cheap sites, retaining the normalized reader and complement lines. On each matched cheap pair u,v its block is
```
[[0, α], [α,0]],  α=−2σ_uv√(ρ(1−ρ)).
```
The full cheap–cheap block is therefore invertible of rank 42. There are no broken high–high tables. Block elimination leaves a high-to-high Schur block C_core with the following edge contribution along A−u−v−B:
```
(C_core)_AB += 2σ_Au σ_uv σ_vB q_A(e) p_B(e)*.
```
The reciprocal has the corresponding oriented formula. Indeed the two end factors contain √ρ and √(1−ρ), canceled exactly by 1/α in the Schur complement. Thus
```
rank C=42+rank C_core,    rank K=84+2 rank C_core.
```
At most two projected slot directions per high vertex are needed on either side: one for a constant source, two for a triangle source. The high rank problem is at most 28×28.

## A component nullity condition

For a contracted connected component with h high vertices, t of triangle-source kind, the two retained sides each have dimension n=4h+t: there are 3h cheap vertices. Let r be the rank of its high Schur core. On this component K has rank 2(3h+r). Compress the centered adjacency B to the retained two-line or four-line spaces. Its trace is zero because the diagonal branch blocks are zero. It anticommutes with K up to the −K term, so on im K the compression has trace −(3h+r); there the invertible K conjugates it to its negative minus identity. The remaining 2(n−3h−r) dimensions must contribute the opposite trace, each with expectation at most 7. Therefore
```
r ≤ h+t−ceil((4h+t)/15).
```
In particular a full-rank high Schur core is impossible, component by component. This condition and the port constraints are independent of the actual untouched matching tables. The core still has to satisfy the ambient Moore constraints; no extension is asserted.
