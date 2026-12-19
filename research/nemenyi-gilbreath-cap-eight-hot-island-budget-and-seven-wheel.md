# A hot-cell budget for whole cap-eight prime triangles

Take N≥1 consecutive ordinary gaps of size at most 8, starting at an actual prime greater than 7. Start the absolute-difference triangle with the half-gaps. Let H count all cells strictly larger than 1, excluding the initial row.

**Result.** H≤N+1. If H=N+1, then N≤13, and there are at most eight possible gap words. The bound N+1 is attained by actual consecutive primes (in particular at N=7). The ceiling 13 is a local bound for the equality case; it is not asserted that the length-13 word occurs on consecutive primes.

## Two types of islands

The [cap-eight wheel](https://github.com/eliottcassidy2000/math/blob/215bf54e0e61f754c4a98819568cc8d9ee833de4/research/cauchy-gilbreath-cap-eight-hot-words-and-width-three-wheel.md) forbids neighboring gaps 2 and 8, as their increments agree and are nonzero mod 3. So the first row is capped at 2. To reach 2 from a row capped at 2, every ancestor on that row must be even: a difference 2 pins a 0 and 2, and 0-or-2 differences then propagate evenness along the row. Iterate to the first row. Thus any hot cell uses only gaps from one parity of half-gap.

In an even half-gap run, ordinary gaps 4 and 8 alternate by mod 3; every adjacent pair has apex 2 and every longer window has apex 0. An even run of length n contributes n−1. An odd run consists of 2s and 6s. Modulo 6 it has at most one 2. Without a 2 it contributes no hot cells. With a 2, denote the word 6^a 2 6^b. Modulo 5 each of a,b is at most 3. For each pair i≤a, j≤b, the apex at 6^i 2 6^j is 2 iff i+j>0 and i&j=0: replace the constant background by zero and propagate the single pulse at scale 2 by Pascal XOR. The excess over run length a+b+1 is therefore:

| a against b | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
|0|−1|−1|−1|−1|
|1|−1|−1|0|0|
|2|−1|0|+1|+1|
|3|−1|0|+1|+1|

Odd and even runs alternate. Every odd run contributes at most length+1, every even run exactly length−1, and no hot cell crosses a parity boundary. Equality H=N+1 holds precisely when the word starts and ends with odd runs and every odd run is one of the four surplus types.

## Joint wheel on equality words

Label the surplus types A=(2,2), B=(2,3), C=(3,2), D=(3,3). Their required starting and ending residues mod 5 are A:2→3, B:2→4, C:1→3, D:1→4 (sum the offsets). Modulo 6 each surplus odd run goes from 5 to 1. An intervening even run must therefore have odd length, begin and end at gap 4, and alternate 4 and 8. If it starts at residue 3 mod 5, its first two steps give 2,0, so the only possible bridge is the single 4 and the next type is A or B. If it starts at residue 4, the first three steps give 3,1,0, so only the single 4 is possible by odd length, but no surplus island starts at residue 3. Thus the only transitions are A→A/B and C→A/B, by a single 4.

Three islands can then only begin as AAA, AAB, CAA or CAB (with the intervening 4s understood). In each case the prefix sums of the concatenated gaps, including zero, cover all seven residues mod 7. Indeed A and B begin with offsets whose support mod 7 includes {0,5,6}, and C includes these as well as 4. With first type A, the first three starting offsets mod 7 are 0,2,4, which suffice. With first type C they are 0,1,3; the extra residue 4 from C completes the cover. Therefore exactly the following candidates survive this necessary test: A, B, C, D, AA, AB, CA, CB. They have lengths 5,6,6,7,11,12,12,13. No three-island string can attain H=N+1 on actual primes above 7. The length-13 CB candidate is not a certified consecutive-prime word; an offset-and-interloper search through starts 2·10^9 found none.

At the consecutive primes 344231,344237,344243,344249,344251,344257,344263,344269, the single D island has H=8. All primes and interlopers in the interval can be checked by trial division through 587. This is a whole-triangle packing restriction even though the sharp depth cutoff remains four positive difference steps. It does not apply to a block with a gap larger than 8 or on the prime-2 wall without further argument.
