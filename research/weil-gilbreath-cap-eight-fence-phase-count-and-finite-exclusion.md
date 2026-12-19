# All small-prime fence phases for the cap-eight hot record

**Finite-exact.** For a 27-hot-cell cap-eight extremizer, assume that every skipped odd site already has a prime divisor ≤47, and every marked site is prime. Then **none starts at x≤10²¹** (in the extremal classification's domain x>43). The small-divisor hypothesis is essential: this is not an exclusion of actual extremizers with some skipped site having all prime factors above 47.

The [27-cell complete-wheel profile](https://github.com/eliottcassidy2000/math/blob/a431ef364ddc529dc55487c1fee90422316a7493/research/weil-gilbreath-cap-eight-complete-wheel-hot-budget.md) and [three extremal words and their optimal blockers](https://github.com/eliottcassidy2000/math/blob/1dab9fa6ea80088442c70e75019e91e623d5035a/research/heraclitus-gilbreath-cap-eight-27-hot-composite-fence.md) supply the templates. In their order the three words, before reversing, are
```
33313323313332342424324231333234213
33313323313332342424324231333234231
3331332331333234242432423133323424
```
Each has 94 units of half-span, so offsets are 2h for 0≤h≤94. Put S for the cumulative half-gap offsets and H={0,…,94}\S. For each odd p≤B a legal blocker residue r must avoid S mod p, yields x≡−2r mod p, and covers H∩(r+pZ). A full phase is one such choice at every p: choices covering no holes are included. With p=2 fixed by x odd, CRT identifies each successful choice with a unique phase class. Count classes, not covering subfamilies; the same full phase may have several minimal covers.

| Template | Full phases / endpoint-safe phases at B=43 | Full phases / endpoint-safe phases at B=47 |
|---|---:|---:|
| 1 | 6 / 12,636 | 378 / 189,540 |
| 2 | 14 / 15,444 | 850 / 231,660 |
| 3 | 0 / 20,160 | 106 / 322,560 |

The counts apply separately to each orientation. Reflection sends a phase x to −x−188 modulo the wheel, so it preserves the number of phases but not their first positive representatives. Through 47 there are 1,334 phases counting one orientation per template, and 2,668 oriented phase/template pairs. This is a count of named CRT classes, not prime frequencies.

## Finite exclusion and reproducible sieve

The modulus for B=47 is 614889782588491410. Enumerate the classes with the mask recursion below; for each class x₀ take all t≥0 with x₀+Mt≤10²¹ and sieve the marked sites by primes 53 through 491. Forward / reverse candidate counts are 614,747 / 614,740; 1,382,361 / 1,382,342; and 172,389 / 172,391 respectively. All 4,338,970 oriented starts fail. The only survivor through prime 400 is template 1 reversed with x=370208902366187649461; its marked site at ordinary offset 36 is divisible by 491. The smallest class representative in the whole enumeration is already above 491, so none of these divisibilities is the prime itself. For starts >43 but ≤47, a marked site could in principle be the blocker prime 47 instead of being invertible. They are handled independently: x∈{44,45,46,47}; only 47 is prime, and the ordinary gap word starting at 47 leaves the cap-eight range at the sixteenth gap, from 113 to 127 (direct trial division).

Replay pseudocode (every mask is exact):
```
S := all prefix sums of the half-gap word, including 0
H := {0,…,94} minus S
options[p] := [(r, H intersect (r mod p)) for r in 0,…,p-1
               if no member of S is congruent to r]
visit(p_index, x=1, m=2, uncovered=H):
    if all primes used:
        record x if uncovered empty
    else:
        for (r,C) in options[p]:
            y := unique representative in [0,m*p) of
                 y=x mod m, y=−2r mod p
            visit(next, y, m*p, uncovered minus C)
for each recorded x and its reversed phase:
    for t in [0,floor((10^21-x)/M)]:
        discard t if any p in [53,491] prime satisfies
            (x mod p)+(M mod p)*t+2s = 0 mod p for some s in S
        (use reversed S for the reversed phase)
```
For faster counts, merge options with equal coverage masks and their multiplicities, memoize (prime index, uncovered mask), and prune when the uncovered mask is not contained in the union of future masks. These counts distinguish [shared 46-gap fences](https://github.com/eliottcassidy2000/math/blob/cdff7a35a495fcb5482d96ad7e4781e0b908e07e/research/hadamard-gilbreath-cap-ten-frontier-shared-adjacency-switch.md) and [four-state compositeness prices](https://github.com/eliottcassidy2000/abstract-structures/blob/b21a2bf0fdbba721d6c54aecd18e10d21688ddd2/concepts/local-update-global-read/gilbreath-silent-vertex-four-states-exact-adjacency-price.md) from actual all-endpoint primality. They also make the [named reversal rather than unmarked orbit](https://github.com/eliottcassidy2000/math/blob/9e29d8072660511c16786f7b3f3d72d8f59e4ff2/research/nemenyi-gilbreath-cap-ten-frontier-four-admissible-words.md) relevant to a bounded-height search.
