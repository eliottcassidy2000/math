# Three simultaneous address reads for a named Collatz return

The [recursive orbit bound](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md) counts forward dyadic words. Here is a complementary exact count on a fixed backward word. It does not claim a better worst-case entropy exponent without control over which words recur.

Fix a shortcut word of length k with o odd steps and fixed rail sign. For its admissible positive seeds, the map x↦T^k(x) is an order-preserving bijection from one arithmetic progression of spacing 2^k to a final one-sided arithmetic progression of spacing 3^o. This follows from the unique dyadic prefix class and the affine formula. Thus for any pair of input/output intervals of lengths L,R, the number of realized routes with this same word is at most
```
1 + min(L/2^k, R/3^o).
```
Importantly the bound is independent of both interval locations. Unlike aggregating all odd-count levels immediately, the named-word bound keeps the endpoint residue class from the [signed ternary code](https://github.com/eliottcassidy2000/math/blob/7c37ec7619fa6a6e2bc037d5e98e0f2e86a4cca7/research/collatz-two-table-overlap-reflected-parity-transport.md).

For a genuinely recurrent short interval I of length L, fix k and mark all starts whose k-th destination is also in I. Each word of odd count o contributes at most 1+L/max(2^k,3^o). On a nonrepeating orbit, both starts and destinations are distinct. At a given word the strongest restriction is therefore the larger of its two spacing costs; the dyadic and ternary costs cannot be multiplied as though the two progressions were independent. A further reduction must use the schedule of return words or identify a shared endpoint residue constraint. This is an exact two-window packing rule, not a descent proof.

## A third address: the displacement

On a named word, shifting the seed by 2^k shifts its endpoint by 3^o and its displacement by 3^o−2^k. For nonempty words the last difference is nonzero. So if we also know endpoint minus seed lies in an interval of length D, the joint count is at most
```
1 + min(L/2^k, R/3^o, D/abs(3^o−2^k)).
```
This directly limits short returns connecting widely spaced translates: a narrow displacement interval may distinguish two routes even if both coarse height intervals miss the difference. It also makes collisions across *distinct* words the exact missing issue. In the moving table comparison, an orbit returning to one interval must either spend this named displacement budget or use different marked words; a count of returns alone supplies neither word repetition nor a guarantee of return.

## Early short returns require a large near-resonance

The integer affine numerator gives a location-sensitive consequence even without knowing the exact word. For any k≥1, write 2^k T_s^k(x)=3^o x+D_s, with |D_s|≤3^k−2^k. If both x and its k-th image lie in [B,B+L], then
```
B ≤ 2^k L + 3^k − 2^k.
```
Indeed |3^o−2^k|≥1, while |(3^o−2^k)x|≤2^k L+|D_s|. Thus no return is possible at any lag k failing this elementary inequality. On the plus rail and 3^o>2^k the carry cannot cancel the outward motion, so the bound improves to B≤2^k L. On the minus rail it is the 3^o<2^k case that improves this way. These are lag constraints, not an inference that a return must occur.
