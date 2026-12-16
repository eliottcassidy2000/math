# Every component in the three surviving single-32 deficiency signatures is nonbipartite

For the norm-120 single-32 packet, the three surviving component-size signatures are R_* = 4+24, 12+16, or 28 after the [binary-column and cover exclusions](https://github.com/eliottcassidy2000/math/blob/a8a3e7b4e4045b885d836417c254c3c5fbc42024/research/heraclitus_moore57_norm120_single32_excludes_three_eights.md) and the [split-cover exclusion](https://github.com/eliottcassidy2000/math/blob/997bcda54a450ef35a7138332c2daa17c0486a68/research/moore57-norm120-single32-excludes-4-12-12.md). In *each* signature, every deficiency component on **both** shores is necessarily nonbipartite. Equivalently each contains an odd cycle. This is an additional necessary condition on the conditional chart, not an exclusion of all three signatures.

## The weighted −3 comparison

For a connected cubic graph, adjacency eigenvalue −3 occurs exactly for a bipartite component. It is then simple, with eigenvector the ±1 side sign, and the two parts have the same size. For completeness, (3I+R) has quadratic form Σ_{edges uv}(x_u+x_v)². A kernel vector must alternate sign across every edge, giving the claim by connectedness.

Let W be support incidence and R,S the full cubic deficiency matrices. On the −3 spaces W is an invertible similarity between the two sides and satisfies WWᵗ=10I (the vectors are centered, so J vanishes). Thus the numbers of bipartite components agree. In the natural integer sign bases, write D for the matrix of Wᵗ from the source −3 space to the target −3 space. Its coordinates are integers: an integer vector alternating on a connected component is an integer multiple of its sign. If a_i,b_j are the respective bipartite component sizes, then
```
Dᵗ diag(b_j) D = 10 diag(a_i).
```
In particular, even before checking the integers themselves, 10^r∏a_i/∏b_j must be a rational square for r bipartite components.

## Signature 4+24: the rectangular block overspends the sign norm

Both shores have (4,24,32). Use [Euler's four triangle-factor packet](https://github.com/eliottcassidy2000/math/blob/7dcd02fdac3c948b39f7d5877699be0cfbcff66a/research/moore57-double32-four-plus24-four-triangle-factors.md). The block V from a 24-component to the opposite 32 has row degree four and column degree three. If the source 24 bipartition sign is τ, the nonzero vector Vᵗτ takes odd values (each column sums three ±1s). The intertwiner places it in the −3 space of the connected target 32, so it equals cσ for its bipartition sign and c∈{−3,−1,1,3}. Conversely Vσ=dτ by the same intertwiner in the opposite direction, with integral d. Pairing them gives 32c=24d, hence |c|=3 and |d|=4. But then the single block Vᵗ alone contributes 32·9=288 to squared norm, more than the full allowed 10·24=240. Thus neither 24-component is bipartite.

If a 32-component were bipartite, its sign is centered in each of its four cover fibers: a covering matching between any two fibers exchanges the two bipartition sides, and the three-way consistency forces equal side sizes in every fiber. Its image under W vanishes on the tetrahedron by those within-fiber sums, and on the opposite 24 because it has no −3 space. It must map to an integer multiple of the opposite 32 sign, requiring a squared multiplier of 10. Impossible.

## Signature 28: unequal support sizes

The source components are (4,56), and the target components are (28,32) by the pinned quotient. There can be at most one bipartite source component. If there is one, the norm equation gives respectively 10·56/28=20 or 10·56/32=35/2 for a squared integer multiplier. Both fail.

## Signature 12+16: the only rational square case violates a zero block

The component sizes are (4,8,48) and (12,16,32). With just one bipartite component each, no number 10a/b with a∈{8,48} and b∈{12,16,32} is a rational square. With two on each side, the determinant test leaves only b=12,32 (the other size-product ratios, after dropping the square factor 100, are 2 and 3/4). But the pinned quotient has a zero block between the source 8 and target 12: the 8 row has four neighbors into the 32, and its remaining four must go into the 16, since its row sum into the 12 is divisible by three. Indeed k_12+k_16=4, with k_12 divisible by 3 and k_16 even, so (k_12,k_16)=(0,4). The size-eight sign can therefore only map to the size-32 sign. This would give squared integer multiplier 10·8/32=5/2, another contradiction.

**Archive transfers.** The [dyadic interior handoff](https://github.com/eliottcassidy2000/math/commit/bc4e09acce1e77bea78545c0cfb00b986b77f074) extracts a sign from named physical contacts rather than from pooled parity; the odd-degree columns here likewise force a nonzero actual sign. The [pure quartic local arrow clock](https://github.com/eliottcassidy2000/math/commit/cb5db478fb6cf790b75f951fde3f0ffa8a9594bc) separates a rational or coarse size match from the integral arrow, just as the remaining square determinant fails on one forced zero block. The [short-gap-one width test](https://github.com/eliottcassidy2000/math/commit/3b6aaebdc0aabae8da61bafa994152a0cdd29227) exposes a local obstruction by spending the same positive budget against a test vector; in the 4+24 case one rectangular block already overspends the full squared norm.
