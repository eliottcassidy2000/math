# A ternary endpoint read improves low-height occupancy on both Collatz rails

The [recursive orbit bound](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md) counts forward dyadic words. Here is a complementary exact count on a fixed backward word. It does not claim a better worst-case entropy exponent without control over which words recur.

Fix a shortcut word of length k with o odd steps and fixed rail sign. For its admissible positive seeds, the map x↦T^k(x) is an order-preserving bijection from one arithmetic progression of spacing 2^k to a final one-sided arithmetic progression of spacing 3^o. This follows from the unique dyadic prefix class and the affine formula. Thus for any pair of input/output intervals of lengths L,R, the number of realized routes with this same word is at most
```
1 + min(L/2^k, R/3^o).
```
Importantly the bound is independent of both interval locations. Unlike aggregating all odd-count levels immediately, the named-word bound keeps the endpoint residue class from the [signed ternary code](https://github.com/eliottcassidy2000/math/blob/7c37ec7619fa6a6e2bc037d5e98e0f2e86a4cca7/research/collatz-two-table-overlap-reflected-parity-transport.md).

For a genuinely recurrent short interval I of length L, fix k and mark all starts whose k-th destination is also in I. Each word of odd count o contributes at most 1+L/max(2^k,3^o). On a nonrepeating orbit, both starts and destinations are distinct. At a given word the strongest restriction is therefore the larger of its two spacing costs; the dyadic and ternary costs cannot be multiplied as though the two progressions were independent. A further reduction must use the schedule of return words or identify a shared endpoint residue constraint. This is an exact two-window packing rule, not a descent proof.
