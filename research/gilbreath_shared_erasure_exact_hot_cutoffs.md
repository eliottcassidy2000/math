# Exact cooling cutoffs when one common offset is unreadable

Keep a gap word unchanged but hide one physical offset from **every** prime test. For normalized gaps g bounded by H and with at most K hot digits (g≥4), the first depth at which that condition forces a binary apex is now exact for the following cases:

| Cap H | Hot quota K | Intact first depth | One hidden offset: first depth | Bad words immediately before the new cutoff |
|---:|---:|---:|---:|---:|
|6|4|36|41|2|
|8|2|38|42|20|
|9|2|38|42|20|

This closes the lower-bound tests in [the shared-slot obstruction](https://github.com/eliottcassidy2000/math/commit/3afd1bcb2b56e3efe93dddde6ff4a0df40b57c74) and is distinct from deleting an entire prime test or one raw gap. The apex is still computed with **every original gap**, including the gaps around the hidden offset. No claim about actual prime realizations or the anchored prime edge is made.

## The same offset really disables every veto

At H=8 or 9, K=2, the 42-gap word
```
021321010123212321070701202122232212310101
```
has apex 2. It exhausts 7 and 11 only. Hiding the unique common singleton at zero-based site 7, physical offset 32, makes every test pass. At H=6, K=4, the 41-gap word
```
12013221232125052123122321010123210161253
```
has apex 2, exhausts 7,11,23, and is made invisible by hiding exactly site 28, physical offset 160. No other prime can exhaust by cardinality once the tests through 43 have been checked. Ordinary direct difference and modular counts verify both literal words, independent of the search.

## Complete census

If a prime exhausts, deletion can remove its veto only at the singleton location of some residue. Thus intersect the singleton site sets of all exhausting primes. If no prime exhausts any single offset may be hidden; if the intersection is empty the word is rejected. This is a common intersection across primes, not separate erasures for different tests.

The condition is hereditary under taking an interval: if the erased site remains, keep it erased; if it does not, the smaller offset set already passes and any additional erasure preserves that. The quota and cap are hereditary as well. Every nonbinary child has a nonbinary parent, since the difference of two binary parent apices is binary. Use depth four as the first nonbinary seed level. Above it use the bad left parent if present; prepend to the bad right parent only when the left parent is binary. This gives each eligible bad child exactly once. Updating the two antidiagonals computes the child and the competing left parent's apex. The replay tracks both residue masks (seen and seen twice), and explicitly intersects the permitted site indices whenever a prime exhausts.

The [standalone C++17 replay](https://github.com/eliottcassidy2000/math/blob/df17b0d67e0aceb06c713b76d35c9799412d8957/04-computation/gilbreath_shared_erasure_exact_cutoffs_20261214.cpp) uses all odd primes through 53 at search depth 51. The prime 2 cannot exhaust, since physical offsets are even. A word through depth 51 has at most 53 offsets, and larger primes cannot exhaust. Conversely tests 47 and above cannot matter at either reported cutoff, by the same slot bound. Complete runs (the budget of 200 million nodes never interrupts) give:

| Depth | H6/K4 | H8/K2 | H9/K2 |
|---:|---:|---:|---:|
|36|476|1312|2174|
|37|232|972|1558|
|38|48|748|918|
|39|2|294|422|
|40|2|106|108|
|41|0|20|20|
|42|0|0|0|

The three completed visit totals including all shallow seeds are 23,953,448; 25,862,362; and 55,074,854. Each reported count is of **words**, not a multiply counted list of erasure positions. As an independent small control, ordinary triangle evaluation and direct testing of every single deletion at six gaps give the depth-five counts 12,596; 23,842; and 37,232, respectively, agreeing with the incremental replay. To reproduce:
```sh
g++ -O3 -std=c++17 gilbreath_shared_erasure_exact_cutoffs_20261214.cpp -o erase
./erase 6 4 51 200000000
./erase 8 2 51 200000000
./erase 9 2 51 200000000
```
Once the indicated complete row is binary every higher row is binary by heredity. The [intact cap-eight/nine wheel classification](https://github.com/eliottcassidy2000/abstract-structures/commit/6a3474e1c3ffd9ca7eae435de9271255dae2dfee) still describes a different information model.
