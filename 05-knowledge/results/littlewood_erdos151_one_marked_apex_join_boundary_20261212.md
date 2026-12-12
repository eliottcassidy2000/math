# Erdős #151: preserve one marked apex, clone everything else

2026-12-12 · Littlewood

**Theorem.** Let G be K4-free and let S meet every triangle. Suppose some z∈S can be removed so that G[S−z] is the complete join of an independent graph and a triangle-free graph. Then G has a red/blue edge coloring without a monochromatic triangle, and therefore satisfies [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151). No size or degree bounds are needed. This gives a direct proof for all six ten-vertex cases that needed spoke tables in the [exact census](https://github.com/eliottcassidy2000/math/commit/fac9ac829a7bf5bead4e11c523754e4ce1059c6d), since each is K_(3,3,3) plus one distinguished vertex.

The point is to preserve the position z when comparing two attachment types. The [all-clones criterion](https://github.com/eliottcassidy2000/math/commit/9fd88a88829312d347fb24612c049ebfed515e79) is strictly stronger: the theorem may fail as a coloring assertion if z, too, is independently cloned. The six-label example below separates these notions.

## A more general one-apex lemma

Suppose B₀=S−z has a red/blue edge coloring with:

1. no monochromatic triangle;
2. the entire edge set of each triangle-free induced vertex subset of B₀ is monochromatic (or empty).

Then every K4-free S obtained by adding the single marked z admits a universal spoke table over every triangle-free exterior. A complete join B₀=A∨D with A independent and D triangle-free has such a coloring: make the join edges blue and the D edges red. A triangle-free induced subset either lies in D or meets A and then cannot contain any D edge. A triangle-free B₀ by itself also qualifies by taking all edges red.

To prove the lemma, first keep the given boundary coloring on B₀. The neighborhood of z in B₀ is triangle-free by K4-freeness. Its induced edges thus have only one color, if any. Color all edges from z in the opposite color (either if none), so boundary triangles through z are nonmonochromatic.

For an exterior vertex x, its attachment U⊆S is triangle-free. Define its spoke colors as follows.

* **z∉U:** give every spoke the same color, opposite to the common color of edges in B₀[U], arbitrary when there are no edges.
* **z∈U:** let W consist of the vertices in U−z *not* adjacent to z. Choose c opposite to the common edge color on B₀[W], arbitrary when there are no edges. Give color c to the spoke to z and all spokes to W. Give the other spokes the opposite color.

Every triangle with exactly one exterior vertex is now nonmonochromatic. In the marked case, a boundary edge with both endpoints in W has the opposite color to both its spokes. No two neighbors of z in U can be adjacent. All other boundary edges in U have differently colored spokes, including edges incident to z.

For an actual exterior edge xy, the common boundary neighborhood I=Uₓ∩Uᵧ is independent, since any edge there would give a K4. If at least one type avoids z, its word is globally constant, and the common same-color pairs necessarily use at most one color. If both contain z, every other member of I is nonadjacent to z. Thus each type is individually constant on I, which is enough again. Choose the exterior edge color opposite to the common matched color if one occurs, and arbitrary otherwise. No monochromatic triangle can use that edge, and there are no triangles fully in the exterior. As in the census note, keep the red edges and add edges in no original triangle to obtain the triangle-free spanning subgraph used for #151.

## Why this is a marked result, not a full-clone result

Take a complete tripartite boundary with parts {a₀,a₁}, {b₀,b₁}, {c}. Add the marked z adjacent precisely to a₁,b₁. Independent cloning of the five unmarked positions preserves the join after z is deleted, so the theorem continues to hold. But if z can also be cloned, Hadamard's [four-site equality criterion](https://github.com/eliottcassidy2000/math/commit/5b695199583707a5fa978c26b6e912e7611bc324) shows that the universal coloring property need not survive.

Indeed the four induced paths
```
z–a₁–b₀–a₀     z–b₁–a₀–b₀
z–a₁–c–a₀      z–b₁–c–b₀
```
each force their three edge colors to agree in the fully clone-stable test. The first two paths share a₀b₀, while the last two share za₁ or zb₁ with the first two, respectively. Together the paths identify a₀b₀, a₀c, and b₀c. This is a monochromatic triangle, so the test fails. This witnesses the loss of the universal coloring certificate under full cloning, not failure of the #151 inequality.

The underlying distinction is which coordinate may disappear from an intersection. Two types that both meet a unique marked z always retain it, so an independent overlap cannot retain any z-neighbor. With independently cloned copies of z, that guarantee is gone.
