# The live six-chunk inventory is the whole profile, and six primes veto it

Take the [six-chunk all-195-address live selector](https://github.com/eliottcassidy2000/abstract-structures/blob/e342abb11a2535a8e57becd9a2a63fe59ffa194b/abstract-concepts/gilbreath-cap42-six-chunk-live-carry-full-selector.md), whose marked shifts are (0,2,42,54,68,80,120,144,150,152,194,200,222,228,270,294). Fix only its 32 histogram **values**, allowing arbitrary odd six-chunk words with arbitrary suffix. Then its 10,416-word inventory is already the **entire** profile. Moreover, after the old wheel {3,5,7,13}, exactly six extra primes are necessary and sufficient to veto the remaining 470 words using primes through 53.

One minimum extra bank is **{11,17,19,23,29,53}**. There are **12** minimum banks, all containing **{11,17,53}**. This is a cardinality statement in addition to the earlier result that 53 is the sharp largest prime. It is local to this histogram profile, not all possible live banks.

## Whole-profile equality

Use the [suffix factorization replay](https://github.com/eliottcassidy2000/math/blob/b1874f75f2f459c6e23a481f475b0fdfa5c12b49/research/riemann-gilbreath-six-chunk-full-profile-prime-veto.md) with target n0=33974987789. For each odd suffix below 4096, subtract its padded base-4 and base-8 histogram from the 16 targets, keeping separate upper histograms for carry 0 and carry 1. The only algebraically possible suffixes are 13, 1037, 2061, 3085; no target involves carry past these two chunks for those four suffixes. Their exact upper-word counts are 2184, 4464, 1776, and 1992. The live selector proves containment in the full fiber, and its known cardinality 10,416 equals this sum, giving equality without freezing the low digit for the census.

After the original wheel, the nine mark-address counts in increasing residue order modulo 4095 are 32,112,24,56,44,48,70,44,40. There are 362 distinct masks of prime vetoes up through 53, and 25 inclusion-minimal masks. Testing all 2^11 subsets of the allowable primes {11,17,19,23,29,31,37,41,43,47,53} gives the optimum and its full count.

## Thirteen witness words already rule out five extra primes

For each remaining word in the table, list the extra primes through 53 that divide at least one of its marked sites. No five primes hit every row.
```
33974987789  :53
18966593549  :11,31
19799120909  :17,31
53766624269  :17,23
59794625549  :11,23
33240518669  :17,29
59083703309  :11,43
61531181069  :19,37,47
54376907789  :29,31,47
19522149389  :19,29,37,43
27583783949  :23,29,41,43
33238368269  :23,37,41,47
57899262989  :19,23,31,41
```
These masks can be verified with the literal congruences above; exhaustive testing of the 11-bit masks gives the lower bound independently of the size of the full inventory. To verify the upper bound, evaluate the six displayed primes on each of the 470 old-wheel survivors. Compare the [different six-chunk profile vetoed already at 19](https://github.com/eliottcassidy2000/math/blob/b1874f75f2f459c6e23a481f475b0fdfa5c12b49/research/riemann-gilbreath-six-chunk-full-profile-prime-veto.md): the same minimal length does not determine the required prime certificate.
