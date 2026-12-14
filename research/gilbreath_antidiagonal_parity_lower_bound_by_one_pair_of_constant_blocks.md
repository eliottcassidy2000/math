# Two opposite monochromatic runs force a finite Pascal support budget

This is a finite quantitative companion to the [unknown-rate antidiagonal divergence](https://github.com/eliottcassidy2000/math/blob/34883f3ccd04a9ab1f7975617e852689b7b9403a/research/fermat_gilbreath_actual_antidiagonal_odd_count_diverges_20261214.md) and its [dyadic stride version](https://github.com/eliottcassidy2000/math/blob/0ac4cdbbd5e83ae8fcf9611867207bf58b34ee17/research/gilbreath_prime_antidiagonal_both_parities_on_dyadic_depth_strides.md). It is deterministic and is useful only when its packing hypothesis is available; it is not a proof of Gilbreath.

Let c be the reversed Pascal transform of a binary tape b_0,…,b_n. Fix P=2^j. Partition the reversed input into complete aligned P-blocks, beginning at reversed position zero. In each such block the XOR of the input entries is exactly the coefficient at the top submask P−1 of its low-bit address; more generally, its whole low Pascal vector is

    a_(v,e) = XOR_{u submask of v} c_(Pu+e),   0≤e<P,

where v is the high block index. This is Lucas's product formula and the involution property. For input blocks that are constant, their low Pascal vector is zero (constant zero) or the unit at e=0 (constant one).

Consequently a zero/one distinction between two aligned monochromatic blocks at high indices v,w forces an odd number of occupied columns in the high-index symmetric difference of their two downsets, **in lane e=0**. If one can exhibit a packing of pairwise disjoint such downset differences, the number of pairs is an unconditional lower bound on the parity support of the decimated edge. The same argument bounds its complementary parity support: complementing the entire decimated Pascal vector changes its inverse input only at the first reversed address. Thus use block pairs avoiding that address. No assumption about all other lanes is needed.

## A useful explicit packing

Take any distinct high indices of the form v_i=2^i and pair with the common index w=0, provided the indicated P-blocks are complete. Their downset differences are the disjoint singletons {2^i}. If the block at w is monochromatic and bicolor data at the first point of each block v_i contrast with it, then each such i forces a separate occupied column at P·2^i. For a lower bound on zero columns use the *same-color* comparisons instead: c_(P·2^i)=b_n XOR b_(n−P·2^i) exactly. Here the long run is unnecessary for the singleton case; only the endpoints need marks, which in the binary chart is the four-vertex XOR read. More general v,w can have nontrivial downsets, where disjointness is the actual finite resource.

This isolates the extra information an arithmetic application would need. Existence of many monochromatic runs or nearby faults does not itself produce a packing in the required dyadic addresses. In particular this note gives no unconditional growing rate for the prime antidiagonal beyond the cited results.
