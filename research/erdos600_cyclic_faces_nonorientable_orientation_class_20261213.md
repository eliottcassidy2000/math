# The reference T-join equals the full edge chain plus the orientation defect

The [radial-square proof](erdos600_cyclic_faces_same_order_homology_t_join_20261213.md) works on every closed simplicial surface, including nonorientable ones. It can be made completely reference-free. Let E be the primal chain consisting of all edges, and let W be a primal representative of the Poincaré dual of the surface's first Stiefel–Whitney class w_1. Then the marked same-order target is the relative homology class of **E+W**. For orientable surfaces W vanishes in homology, recovering the [full-edge class](https://github.com/eliottcassidy2000/math/blob/7b4dd7c3a4aae767c3bbfc57050592b193beadd1/05-knowledge/results/ramanujan_surface_cyclic_pages_minimum_tjoin_20261213.md). The mod-two boundary of the full edge chain is T (odd valences), so this prescription always makes sense.

Choose any separate cyclic boundary traversal of each triangular face. Let W_e be 1 if the two traversals along e agree, 0 if they are opposite, and take W to be the edge chain of these signs. Around the dual face of each primal vertex the signs add to zero, because the vertex star is a disk and admits coherent face orientations. Reversing a single face traversal toggles W along its boundary. Thus W is a cycle and is precisely the primal representative of the orientation obstruction (Poincaré dual to w_1).

Given an actual orientation of the edges, let a(f,e) record whether it agrees with the chosen traversal, and M_f the majority bit of the three comparisons on f. For a cyclic triangle all three bits agree; for a transitive triangle the minority edge is exactly its source-to-sink edge. Thus the source-to-sink parity chain J has entry

    J_e = a(f,e)+M_f + a(g,e)+M_g
        = 1 + W_e + M_f + M_g    (mod 2).

Consequently J = E+W+boundary(sum of faces with M_f=1). The radial-square theorem gives the converse for the weighted optimum: all T-joins in this affine homology class can be used with the cheapest-face construction. This explains exactly which extra mark needs to be retained on a projective plane, Klein bottle, or any nonorientable triangulation, even though the unmarked double-cover optimum uses no homology marks.
