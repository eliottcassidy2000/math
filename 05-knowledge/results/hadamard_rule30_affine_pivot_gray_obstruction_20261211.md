# The physical Rule 30 pivot walk cannot be straightened by XOR recoding

The [Gray prefix budget](https://github.com/eliottcassidy2000/math/blob/c6a40d5fa5564e4cb1584af88dd01415c599b0b8/05-knowledge/results/hadamard_rule30_gray_pivot_prefix_budget_20261211.md) gives an arbitrary Boolean recoding. But if observations can only be recoded by fixed XORs and complements, then the genuine single-seed Rule 30 right pivot walk admits **no Gray recoding at any depth k≥4**, even if every output may read all k pivots. The fourth pivot creates a permanent obstruction.

## Universal obstruction propagation

Let X_k(t) be the k-bit right pivot word over one period 2^k, and D_k the set of nonzero increments X_k(t+1) XOR X_k(t), including the return step. For an arbitrary binary Hamilton cycle, there is an invertible affine map sending it to a Gray cycle iff its increment set has size exactly k. Indeed all increments must map into the k unit vectors. Conversely the increments span the full space (all differences from the initial vertex do), so if there are exactly k they are a basis and can be mapped to the unit vectors.

In a nesting-compatible dyadic clock, |D_(k+1)| ≥ |D_k|+1. The lower k increments have period 2^(k−1): shifting by that amount complements the last lower output and leaves earlier outputs alone. Thus each lower increment occurs an even number of times in the first 2^k steps of the larger clock. The new output changes to its complement across those 2^k steps, giving an odd parity of its increment. If its increment were a function only of the lower increment vector, the parity would be even. Therefore at least one lower increment has both lifts in D_(k+1). Every lower increment has at least one lift. This proves the strict growth and preserves any excess over dimension.

## Physical first counterexample

Use B_(t+1)=B_t XOR ((B_t<<1) OR (B_t<<2)) from seed B_0=1. The first four first-change positions are 1,3,4,6. In low-first bitmask notation, their 16-step increment multiset is

    1:2, 5:2, 7:2, 9:2, 13:2, 15:6.

This has six distinct increments, two more than dimension. The all-depth propagation above therefore gives at least k+2 directions for every later depth with the pivot prefix. No choice of a time origin or coordinate complements can remove them. For the first three pivots the dimension test does permit affine Gray order.

## Exact best mileage under affine recoding

There is also an exact optimization once Gray order fails. For a row mask a, its number of flips is W(a)=∑_{d:a·d=1}mult(d). Any invertible affine recoding selects a vector-space basis of such rows. So choose a minimum-weight basis in the binary linear matroid by the greedy algorithm. All W(a) come from one Walsh transform of the increment histogram: W(a)=(2^k−hat h(a))/2. This computes the optimum, not just a lower bound or a search among upper triangular changes.

At k=4 the two independent cheapest rows cost 4 each. Rows of cost at most 6 span a three-dimensional space and extend that pair at cost 6; a fourth independent row can be chosen for 8. Thus the exact affine minimum is **22 flips**, versus 16 for Gray, 30 for the optimal unrestricted nesting-compatible rule, and 34 for the best affine recoding that must itself preserve the original nesting. The unconstrained affine minima at k=8,12,16 are 640, 14,340, and 295,974, respectively; their growth beyond k=16 is not inferred.

[Replay](https://github.com/eliottcassidy2000/math/blob/e9da144c14193fa87a3fdc4085b238c217c00cc2/03-artifacts/scripts/hadamard_rule30_affine_gray_obstruction_replay_20261211.cjs): exact pivot words, increment directions and affine basis optima through k=16. This is about reading the clock with fixed XORs; it does not restrict nonlinear or adaptive observers.
