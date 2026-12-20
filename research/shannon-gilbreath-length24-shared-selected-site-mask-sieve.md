# Shared selected-site masks for the length-24 cap-nine sieve

In the [length-24 exclusion](https://github.com/eliottcassidy2000/math/blob/0607e2f2d45eb4d8c2e4bf117a3935f379616d65/research/weil-gilbreath-cap-nine-no-length24-through-quadrillion.md), 40 marked words survive prime 13. They use 28 normalized words or 14 up to reversal, but there is a stronger compression that retains their phases exactly.

For a marked word of half-coordinate phase s, choose the unique odd N in [0,2310) with N≡2s mod 1155. Write the variable ordinary prime start N+2310k. Translate the 28 selected offsets by N to get its marked mask M. Join masks when they share ≥26 sites; the connected components have the following inventories. Within each component first sieve the intersection of the masks, then run the exceptional offsets only on the surviving k phases.
```
number of groups | words per group | common sites | core CRT classes | union classes | marked classes
       2                 9                22          2,476,656       1,200,724       4,790,580
       2                 3                26            848,232         798,966       1,788,570
       4                 4                25            401,280         250,104         463,680
```
Counts in the last three columns are *per group*, for k modulo the product of 13,17,19,23,29,31,37,41. Thus across groups there are 4,999,796 union classes versus 15,013,020 word-tagged classes. A union class keeps the bit mask of all its surviving words: for later primes a divisor at a core site rejects the whole group, while a divisor at an exceptional site clears only the affected word bits. This compresses the exact sieve without claiming a new exclusion range.

Replay recipe: obtain the 40 rows with the linked catalog and its mod-13 filter, list the offsets 0 and successive twice-half-gap sums, then put them in the common coordinate via N. For each component enumerate k by CRT, rejecting a residue whenever 2310k+x vanishes modulo the next prime for any common site x. At a surviving residue count the words whose exceptional sites pass all eight primes. Accumulate (1, 1[h>0], h) for core, union and marked counts respectively. No composite hole needs to be tested for selected-site exclusion.
