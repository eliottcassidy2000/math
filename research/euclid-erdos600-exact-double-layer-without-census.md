# The exact-double ternary retirement layer, without enumerating cores

This gives a direct proof of [Cauchy's exact-double classification](https://github.com/eliottcassidy2000/math/blob/a55dffbfd5040f6ee54d41e5c95d56364dd15d53/research/cauchy-erdos600-exact-double-ternary-retirement-layer.md), using the earlier first-layer theorem from [Hadamard](https://github.com/eliottcassidy2000/math/blob/bb4b16d8dfd103bfd3f4d0ee7176ee89175fb1f6/research/hadamard-erdos600-all-subdouble-ternary-retirement-layers.md). The operation is the one in the [intrinsic marked-pair archive](https://github.com/eliottcassidy2000/math/blob/43ca3f421599f63a0cd677cde14bb1cdc725e0c4/research/nemenyi-erdos600-ternary-retirement-exact-layer-counts.md): compare two marked slices, then check if the third is a full binary box. The claim only concerns the sparse ternary host, not full Erdős #600.

Strip axes having only two used symbols (their two slices are identical). Work in the resulting full-support core. At any fixed slicing axis write h=2^(d−1) for the minimum slice size. The three slices have sizes h,3h/2,3h/2: the first two available sizes are h,3h/2; two copies of h would require a third size 2h, but that third slice lies in the union of two intersecting binary boxes, so has smaller size. Thus let B be the small binary box and A,C the two large slices. The vertical line condition gives A△C ⊆ B ⊆ A∪C; hence |A∩C|≥h.

Each large slice is one of two known first-layer shapes: type T is one full ternary axis times binary axes, and type S is a 3×3 board with a permutation diagonal omitted, times binary axes. On a coordinate binary for both A and C the two symbol pairs must coincide: different pairs restrict their intersection to at most one of two identical half-slices of A, of size 3h/4<h. Such an axis stays binary for B as well and cannot occur in a full-support core.

## At most two active axes besides the slicing axis

Restriction of a type-S slice to binary pairs on *both* its active axes leaves at most three of the six diagonal-complement cells. Its intersection with the other slice then has size at most 3h/4. Thus a type-S slice cannot have two active axes absent from the other slice.

The only remaining way the union of the large slices' active-axis sets could have size ≥3 is S versus S, sharing exactly one active axis y, with private axes x and z. On x the second slice uses a pair I; on z the first uses a pair J. Restrict both to the common support I×{0,1,2}×J. Each restriction has size exactly h, so the intersection bound forces equality of these restrictions. But for each x,z their omitted y symbol is f(x) in the first slice and g(z) in the second, where f and g are permutations. These cannot agree for every (x,z)∈I×J. This analytically excludes every core of dimension ≥4.

## What remains in dimension three

Write the two remaining axes as x,y; each large slice has six points and B four.

* T versus T on distinct active axes has intersection four, and their symmetric difference meets all three symbols on both axes. So it cannot itself be the four-cell binary box B as required. T versus T on the same active axis leaves the other axis binary if the pairs agree, and otherwise has intersection three.
* T versus S has intersection four. Their symmetric difference has two cells in the omitted T row (from S), and one in each used T row (the forbidden S cell). It meets all three rows, again excluding B.
* S versus S: the omitted permutations have zero, one, or three common cells. Zero gives only three common included cells. Three makes A=C, but every 2×2 binary box meets their common omitted diagonal, so B⊆A is impossible. Exactly one common cell means the two permutations differ by one transposition. Then the two diagonals' symmetric difference is exactly the 2×2 box on those moved positions, giving B. This produces all 54 labeled cores: choose the location of the unique small slice (3), the first large slice's omitted permutation (6), and the transposition (3). They form one orbit by symbol relabeling.

In dimension two the large slices are the two full lines and the small slice has two entries. The only core is a square minus one cell, with nine labelings. Appending inactive binary axes gives exactly the earlier count 9·binom(d,2)·3^(d−2) + 54·binom(d,3)·3^(d−3). The new ingredient is the shared-active-axis mismatch: two named omissions cannot agree on a Cartesian product of independent marks.
