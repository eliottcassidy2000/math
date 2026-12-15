# Twenty normalized integer interval sums are exact on the two-million-prime cap-six chart

[Shannon's cap-six fixture](https://github.com/eliottcassidy2000/math/blob/c66f30aba25e7c073cf33f3c0416ddac2ea12da9/research/gilbreath_cap_six_wall_fixed_coordinates_vs_short_aggregate_20261215.md) gave a fixed bank of 21 signed sums at two million primes. [Cauchy's lower bound for fixed zero tests](https://github.com/eliottcassidy2000/math/blob/89cc48f51f42f4aebec64186e3241460919f6d0e/research/gilbreath-fixed-zero-test-bank-exact-minimal-interval-price.md) does not apply to integer counts. Shannon's [eight-million XOR result](https://github.com/eliottcassidy2000/math/blob/28b3b0ea37816fbf58d56ed13c8a356254654670/research/gilbreath_cap_six_wall_xor_equals_coordinate_and_eight_million_20261215.md) leaves the same distinction. In the intervening natural model of fixed sums of the normalized success bits over contiguous intervals, the two-million sharp price is **20**; eight million is **23–24**.

## An endpoint lower bound for integer interval observations

Take a monotone Boolean predicate requiring at least one 1 in every listed interval, with only inclusion-minimal intervals retained. Initial forced bits are normalized so that success is 1 and can be written as singleton intervals. Query a contiguous interval's integer count of ones; these are signed affine interval sums of the raw high bits with the prescribed orientation fixed by the cap/parity test. This guarantee is for all capped alternatives with that parity, not only a certificate on the actual prime row.

Call a boundary cut between consecutive cells essential if swapping those two bits can change the predicate. Then it must be an endpoint of some query: otherwise every query sees both bits or neither, so the entire bank is blind to the swap. At an exterior cut use flipping the first or last bit if relevant instead. Hence any fixed bank costs at least ceil(number of essential cuts / 2), even with arbitrary decoding of the integer replies.

Here the essential cuts are explicit. The antichain of clauses is intrinsic to the predicate: one takes the complements of the maximal unsafe supports. An adjacent swap changes the predicate iff it changes that antichain. If it cuts a nonsingleton interval at either end, its image has a hole and is not an interval, so the antichain changes. If it cuts only singleton clauses, the change happens exactly when one singleton is present and the other is not. Exterior cuts are marked when the endpoint cell occurs in a clause. Equivalently mark both endpoints of all nonsingleton intervals and of every maximal run of singleton requirements. There is a matching constructive improvement to the old upper bound: each consecutive run of required singleton bits needs just **one** interval sum, equal to the run length. Keep one sum per nonsingleton interval.

## Applying the bounds without recomputing magnitudes

The replay reconstructs the parity at the previously supplied cap-six depth, computes the Pascal diagonal, and enumerates the minimal wall intervals. It does not assert a cap independently; it uses the cap established by the cited magnitude replay. All rows and counts refer to the same original consecutive-prime prefixes.

| Prime count | Supplied cap depth | Essential cuts | Interval-sum lower bound | Merged upper bound | Earlier upper bound |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 56 | 21 | 11 | 14 | 14 |
| 100,000 | 92 | 30 | 15 | 17 | 18 |
| 1,000,000 | 141 | 40 | 20 | 22 | 22 |
| 2,000,000 | 161 | 39 | **20** | **20** | 21 |
| 8,000,000 | 171 | 45 | **23** | **24** | 25 |

In the two-million case the original five forced-zero prefix positions in the high bits are immediately followed by a singleton separator requirement at position five (zero-based). Its parity is odd, so it too requires high bit zero. The requirement is exactly **one sum of the first six high bits equal to zero**, or equivalently one success-bit sum equal to six. The other 19 intervals remain. The old zero-test optimum is not contradicted: one Boolean “is a separator present?” test cannot certify that an entire mixed-count packet satisfies this equality. At eight million the forced-zero prefix and neighboring singleton merge similarly. Output includes the entire interval bank for every prefix and 1,000 independent small-antichain symmetry checks.

## Scope, and how this fits a sparse handoff

The lower bound is for fixed contiguous counts in the normalized success bits. It need not hold for arbitrary signed weights chosen separately for every query, arbitrary subsets, adaptive queries, or prime-realizable alternatives only. The maximum-height global lower bound from [Littlewood's growing hot shoulders](https://github.com/eliottcassidy2000/math/blob/3b3b556977d6330978d444c1f4ca67ac06eb7bc0/research/gilbreath_growing_hot_shoulders_quantitative_cap_entry_obstruction_20261215.md) cannot be replaced by a short sign bank. Nor does [Hadamard's sparse early cap certificate](https://github.com/eliottcassidy2000/math/blob/e559a842dc6ab00ecd9f7e25463b45927bd11ee2/research/gilbreath-cap-six-sparse-fixed-row.md) resolve the cap on larger prefixes. The results compose as a conditional handoff: certify cap on the target row, then test its wall with the shorter bank. Once parity/intervals are fixed, no full integer row is needed by the late decision.

## Archive comparisons

- [Mechanical-word intercept correction](https://github.com/eliottcassidy2000/math/blob/b308b5f5239290dc474eb04a6120daeaaffda59a/05-knowledge/results/mechanical_word_intercept_index_repair_20261019/SCOPED_REPAIR.md): an adjacent swap is a named transition, and the cut that sees it cannot be replaced by a scalar count of possible transitions.
- [Metagraph interval-flux prefix query](https://github.com/eliottcassidy2000/math/blob/3a88cb647008fe34d5515a8f3e0373dcb27b59b6/research/metagraph_signed_interval_flux_prefix_query_obstruction_20261213.md): an integer interval observation depends on its two endpoints; the current result prices a Boolean decision, not recovery of all arcs.
- [Erdős #25 co-live overlap components](https://github.com/eliottcassidy2000/math/blob/5981fdddd51a912a53fa6ded5ccf13b357f12f8e/05-knowledge/results/erdos25_co_live_overlap_block_startup_erdos_20261211.md): local dependencies need only be paid where they can coexist; here a run of singleton requirements pays one query, not a separate charge at every site.

This is a finite supplied-cap certificate/decision theorem. The infinite prime-2 wall remains open.

**Follow-up.** [Cauchy's endpoint-pair test](https://github.com/eliottcassidy2000/math/blob/2d2a541afba5017d20c8f6988d9a79b331213d98/research/gilbreath-eight-million-24-fixed-counts-sharp.md) rules out 23 sums at eight million, closing the table's 23–24 bracket at **24**, in the same normalized contiguous-count model.
