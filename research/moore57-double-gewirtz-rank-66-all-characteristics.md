# The double-Gewirtz rank-66 floor holds in every characteristic

**Conditional on both Gewirtz ends.** This removes the characteristic-two and characteristic-three exception in the [rank-65 packet overlap contradiction](https://github.com/eliottcassidy2000/math/blob/0a464b15993b7515fa103381b9265a26fce201e7/research/moore57-double-gewirtz-rank-65-packet-overlap-obstruction.md). The right condition is not just Boolean support: every actual color is a permutation, so its restriction to any packet is a **partial permutation**.

## A two-color packet cannot provide a fragment of a permutation

The packet is the same set of positions covered by two base permutations P₀,P₁ or by two replacement permutations Q₀,Q₁. They are disjoint within each palette, and all four intersections are nonempty. An element of the rank-three packet span is constant on the four intersections, with values c_ij=u_i+v_j. A Boolean element must have diagonal sums equal in the field. The only possibilities in characteristic other than two are zero, full support, a row, or a column of the 2×2 table. In characteristic two either checkerboard is also allowed.

At each source slot, the packet has exactly two positions, from distinct P labels and distinct Q labels. Both positions lie in the *same* checkerboard of the table: their (P,Q) labels differ in both coordinates. Hence a nonempty checkerboard vector occupies **two entries at some source slot** and is not a partial permutation. The full-support vector also occupies two entries per slot. Thus in every characteristic a nonzero partial permutation in a two-color packet is one of the four full colors. A one-color packet has the same nonfragmentation property trivially.

## The single exceptional step still fits in a three-color packet

In the rank-65 proof, 19 first-palette colors split for ten rank dimensions, leaving exactly one slack unit. The incidence component count is field independent. All components are paired except one balanced triple or one fresh part F meeting two replacement parts Z₁,Z₂. In the latter case the union Z₁∪Z₂ lies in the old span by the rank equality. Since Z₁ and Z₂ are disjoint permutations and F is itself a permutation contained in their union, the outside difference (Z₁∪Z₂) minus F is again a **permutation**: it has exactly one entry at each source slot and at each destination slot.

The outside permutation is supported only on old two-color packets, by the incidence argument in the linked proof. Its restriction to each is a partial permutation, so exactly one old pair packet contains it in full. This gives eight disjoint two-color packets plus one three-color packet, as in the larger-characteristic proof. For a final actual color, any nonzero restriction to a pair or singleton already exhausts its size of 56. If none of those restrictions is nonzero, it lies in the single three-color packet. **No Boolean-support minimum for that triple is needed.**

The overlap arithmetic now applies unchanged: required residual spend 76 units; packets of size at most three can supply at most 72. Thus rank 65 is impossible over every field, while the unrestricted degree-57 existence problem remains open.
