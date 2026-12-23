# The sharp Helly metagraph under full coordinate symmetry (pass 131)

Directory 000070: operational technology excluded; independent orbit geometry. The [translation count](https://github.com/eliottcassidy2000/math/commit/2e7c1553246edbaff522e44f1d0e0a5098d04d58) retains physical positions; now quotient by the larger product of full symmetric groups on each coordinate alphabet in a single product block. Directions remain labeled. This is the corresponding abstract metagraph of shape types.

By [equality classification](https://github.com/eliottcassidy2000/math/commit/0f75426c5c9b86858c980b204f0df8f703d88ef5), a sharp support has one line of each direction, with h_i+1 occupied sites, h_i=(d_i−1)/2. The line/junction incidence graph is a bipartite tree with k named line vertices and m unlabeled junction vertices of degree >=2; line vertex i has degree <=h_i+1 because each incident junction uses one distinct occupied site. Conversely every such tree is realizable by assigning distinct occupied coordinates at its junctions and adding unused marks to complete the required quota. Rooted placement proves this with no extraneous intersections.

Two supports lie in the same coordinate-permutation orbit iff their incidence trees are isomorphic fixing line names. Necessity obvious. For sufficiency, on coordinate i choose a permutation matching its distinct named junction coordinates and its remaining occupied coordinates to the other support. All other lines' i-coordinate is determined by their attachment to line i (follow the unique incidence path), hence this maps the whole support. All unused values can be permuted arbitrarily. Thus the shape quotient is exactly this class of degree-capped hypertrees.

Let E_h(z)=sum_{j=0}^h z^j/j!. The number of shapes with m junctions is

    (m−1)! * S(k−1,m) * [z^(m−1)] product_i E_(h_i)(z),  1<=m<=k−1.

Proof: temporarily label the m junctions. For left degrees alpha_i and right degrees beta_j the bipartite tree count is (m−1)!(k−1)!/[product (alpha_i−1)! product (beta_j−1)!]; this is the coefficient of the weighted complete-bipartite tree polynomial product_v z_v times (sum_left z)^(m−1)(sum_right z)^(k−1), by the matrix-tree determinant. Impose 1<=alpha_i<=h_i+1 and beta_j>=2. Sum via truncated exponential coefficients on left and (e^z−1)^m on right; divide by m! for unlabeled junctions. This division is exact: fixing all named line vertices fixes every junction, since two distinct junctions cannot have identical adjacent line sets (they would create a 4-cycle). Formula follows.

When all h_i>=m−1, the cap drops out and count is S(k−1,m) k^(m−1). For binary junctions m=k−1, it is the degree-limited Prüfer count, not all k^(k−2) ordinary trees.

Examples of counts by m (full coordinate permutation quotient, not translation):
- orders 3,5,7: m=1,2 ->1,3, total4.
- orders 3,5,7,11: m=1,2,3 ->1,12,15, total28. Tree with 3-line degree3 is excluded.
- orders 3,5,7,11,13: m=1,2,3,4 ->1,35,144,111, total291.

This supplies an exact distinct metagraph from the same object: 4 shapes versus 1680 translation orbits at 3,5,7; physical information has not been destroyed, because each shape's coordinates can be restored by the attachment and marked-subset choices in pass129. No association with A000568 counts is asserted.

## Atlas roots
- [Unique-sink cube repair palettes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-repair-palette-unique-sink-orientation.md): quotient between mixed physical responses and genuine cube structure.
- [Frobenius rank increments as Ferrers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md): short bounded degree profile encoded by a product of truncated columns.
- [Cyclic tournament module orbits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-ternary-nodes-versus-coupled-tournament-orbits.md): independent local actions versus the core retaining all couplings.

The exact four-shape quotient resonates with the tournament four-class microcosm, but the explicit dictionary is direction-labeled junction trees, not literal equality of tournament species. The truncated-exponential cap complements Gauss's restricted set-partition Ferrers coefficients.
