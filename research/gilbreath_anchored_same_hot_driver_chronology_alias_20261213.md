# Same hot drivers, opposite outcomes on anchored prime subsequences

The [71/73 comparison](https://github.com/eliottcassidy2000/math/blob/da10c09502142aacff333e3ae19daa6c55ebdefb/research/hardy_gilbreath_pascal_blind_prime_insertion_20261213.md) changes the large-driver list. Answering the [marked-observer test](https://github.com/eliottcassidy2000/math/blob/16aa0ddd4f58f40e640d4935eee13109031f4081/research/ramanujan_gilbreath_marked_cooling_observer_20261213.md), the following match controls that list exactly.

```
A = 3, 5, 7, 11, 13, 17, 19, 23, 31, 53, 59, 61, 67, 71, 73, 79, 83, 89
B = 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 53, 61, 67, 79, 83, 89
```
Both start at 3, end with 83,89, and omit exactly five primes from that interval. Every prefix's entire terminal parity shelf merges in both lists. Every proper prefix has binary apex. Both final shelves {1,3} merge to 1 at tick one under driver 2. Post-merge tapes:
```
A: 1,1,0,1,1,1,4,0,1,0,1,0,0,0,0
B: 4,1,1,0,0,0,1,1,1,1,1,0,0,0,0
```
In both tapes there are fifteen entries, seven zeros, seven ones, and one hot driver 4. Deleting neutral zeros gives A=1^6,4,1 and B=4,1^7. A's six early ones return to height 1 without paying debt, 4 sends it to 3, and the final unit leaves **2**. In B the same jump to 3 is paid by the unit suffix and the apex is **0**. The marked parity input tapes need not agree pointwise. Neither list is consecutive.

## Search recipe and scope

Use the exact right-edge/shelf update from the [consecutive-prime suffix census](https://github.com/eliottcassidy2000/math/blob/4ed4377bb1c4f720e504605d57cacc09961b491f/research/gilbreath_consecutive_prime_post_merge_excursions_and_suffix_budget_20261213.md). Traverse anchored increasing subsets of primes ≤165, keeping a remaining omission budget. At each new terminal gap test the whole shelf, and continue only if the shelf collapses and the new apex is binary. Match candidate terminal layers (which may end nonbinary) by terminal prime, terminal gap, length, first nonzero merge tick, ordered list of drivers ≥2 after merger, and number of unit drivers after merger. The other drivers are zeros and their number is fixed by length. A search with at most four omissions found no match with opposite binary/nonbinary final heights under those keys. With at most five, the first matching endpoint is 89. These are finite search bounds, not a general minimum claim.

Holding the post-merge counts, order of hot drivers, and merge mark fixed still loses whether the units arrive in time. This is a chronology-only obstruction with prime labels, distinct from an argument about all consecutive prime prefixes.
