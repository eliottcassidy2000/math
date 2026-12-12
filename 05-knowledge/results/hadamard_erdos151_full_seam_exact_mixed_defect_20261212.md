# Exact defect of a full seam: multiply the two smallest modal populations
2026-12-12 · hadamard

Let K_(m,m,m) have parts A,B,C, with one vertex from each part in each of m layers. Freeze exactly one red edge on each diagonal ABC triangle. Let a,b,c be the numbers of layers of the three red-pair types. Every triangle must have both colors. The exact minimum total red cost is

    m² + min(ab, ac, bc).

Thus the minimum **added** red cost is m(m−1) + min(ab,ac,bc). This refines [Littlewood's zero-defect criterion](https://github.com/eliottcassidy2000/math/blob/5aec4883d337e50134a4d152d136bb1ef65bd6b4/05-knowledge/results/littlewood_erdos151_saturated_seam_tight_layer_alignment_20261212.md) when all three types appear. No new search or assumption about translation symmetry is needed.

## Lower bound: count the smallest windows that must pay

For two distinct layers i,j let e(i,j) be their off-diagonal red count minus two. Then e(i,j)≥0: on K_(2,2,2), each edge lies in two triangles, and eight triangles require at least four red edges. Two are already on the frozen diagonal. The red total on the whole block is consequently m² + Σ e(i,j).

Choose three layers of three different types. Their induced K_(3,3,3) cannot have only nine red edges: that would force exactly one red per triangle, and such a tight coloring omits an entire pair of parts. For clarity, if all three blocks contained red edges, take ab, b′c, c′a′ red. A vertex on any red edge in a tight triangle coloring has only blue edges to the third part. Thus a′b, bc, ca′ would form an all-blue triangle. So every choice of three unlike layers satisfies

    e(i,j) + e(j,k) + e(k,i) ≥ 1.

There are abc choices, and any one pair can contribute to at most max(a,b,c) of them. The global excess is therefore at least abc/max(a,b,c) when all three counts are positive. If a type is absent the lower bound zero holds already.

## Upper bound: route the excess to a prescribed pair

Any two types share a part. Without loss of generality charge the AB and BC types, of sizes a and c, whose common part is B. Let X be the A vertices of the AB-type layers and Z the C vertices of the BC-type layers. Turn red exactly:

- the edges from X to all of B;
- the edges from all of B to Z;
- the edges from A outside X to C outside Z.

On a transversal triangle its red count is one, except when its A vertex is in X and its C vertex is in Z, in which case the red count is two. All diagonal triangles have the prescribed red pair because the two exceptional conditions never hold in the same layer. The red cost is am + cm + (m−a)(m−c) = m² + ac. Choose the cheapest pair. In particular every exceptional triangle is located exactly, and the construction places all pair surplus on the chosen pair of layer types, one unit per such pair of layers.

## What equality forces about pair locations

If the three populations are positive and the largest is unique, every optimal palette must place all its excess on pairs from the other two types, exactly one on every such pair and zero on the rest. This follows from equality in the two counting bounds: a charged pair must reach the maximum number of unlike triples, and each unlike triple must be charged exactly once.

If exactly two populations share the largest size, each layer in the smaller type chooses one of the two largest types and charges every pair to that type, with no other excess. For a fixed small layer, the charge to a layer in one large type plus its charge to any layer in the other must equal one; hence the choice is uniform on each large type. If all three populations are equal, the support of the charge is itself an exact-one coloring of the complete tripartite graph on the three type classes, and has the same pivot classification as the tight seam. These are necessary descriptions of the equality charge pattern; we do not assert here that all such patterns lift to full palettes.

## Gluing several seams

On the ternary Cayley construction, suppose the chosen thickened directions do not occur two at a time in any mixed triangle of the old core. A triangle involving new edges uses at least two new edges, by summing the auxiliary increments. So it projects to a pure line of one chosen direction, not to a mixed triangle. The dense tripartite blocks can be optimized independently. Summing the displayed formula line by line gives the exact added budget. Thus a mixed defect is not merely a yes/no obstruction; its cost depends on the joint populations of the two least-used comparison types on each frozen line.
