# Exact loss distributions at 193 and 257, and the 193 extremal law at every dyadic width

[Riemann's exact 64-clock screen](https://github.com/eliottcassidy2000/math/blob/bec31016441b559b4ce1b7b7d7092f62a73ae5f4/research/lonely-runner-64-clock-sharp-27-odd-frequency-survival.md) gives maximum losses five and four at the two split primes. It explicitly distinguishes its canonical-triple matches from counts of distinct words. The full distributions of distinct half-sign words are:

| Lost roots | p=193 | p=257 |
|---:|---:|---:|
| 0 | 3,636,895,744 | 3,791,309,824 |
| 1 | 606,685,184 | 473,749,504 |
| 2 | 48,831,488 | 28,730,368 |
| 3 | 2,455,552 | 1,138,688 |
| 4 | 97,280 | 38,912 |
| 5 | 2,048 | 0 |

At 193 exactly 32 named five-root sets occur, each on exactly 64 sign words. Thus the five-loss words form a single orbit under signed cyclic shifts and odd exponent substitutions, represented by Riemann's mask. At 257 there are 544 named four-root sets: 480 occur on 64 words and 64 occur on 128 words.

## Exact enumeration

Use a half polynomial F(X) of degree at most 31 with coefficients ±1. For a given set of one, two, or three roots, count all pairs of lower-half and upper-half residues which cancel. For sets of one and two roots an array of residue **multiplicities** is sufficient. For triples keep a linked list of lower masks at each tuple; one per residue would lose masks with different other roots. Odd substitutions of X are signed coordinate permutations, so take one representative of each root-set orbit (1, 17, and 155 representatives for sets of size one, two, and three). For the triple scan first fix coefficient zero positive by the global sign, then multiply the counts by two. Multiply the intersection counts by the root-set orbit sizes. This gives the summed binomial moments (M1,M2,M3) of the number of lost roots:
```
193: 712114176, 56802304, 2865152
257: 534781952, 32379904, 1294336
```
For a matched triple, check the other roots. Every mask with four or five losses can be moved to some matched triple representative. Expand the masks with those loss counts by all odd substitutions and both signs, and deduplicate actual 32-bit masks. This gives the last two rows; binomial inversion using the three moments gives the rest. Finally evaluate each extremal mask at the named roots, preserving which lost set it realizes. An independent four-root scan normalizing the first two adjacent signs positive under signed cyclic shift recovered both maxima; adjacency can be made positive because a negacyclic word of even half-length cannot alternate everywhere including its signed seam.

At 193, the set of size five has trivial stabilizer under the regular 32-element root action: an odd subset cannot be stabilized by a nonidentity translation in a 2-group. A signed cyclic shift preserves its loss set, and has period 64 since some primitive root survives. One witnessed five-loss word therefore gives at least 32 distinct loss sets with 64 words apiece; the exact count closes the reverse inclusion.

[Executable Node replay](https://github.com/eliottcassidy2000/math/blob/10b139e7219d6e631fb26cb79066ae7f52b3697b/research/code/heraclitus-clock64-split-loss.cjs). The results concern the singleton spectrum, not fixed-cubic sufficiency or the real Lonely Runner inequality.

## Extremal frequency loss at characteristic 193 for every dyadic clock

Write the long clock as 64H, H a power of two, and the half sign polynomial as `Σ_(i=0)^(H−1) X^i F_i(X^H)`. For each primitive 64th root y in F_193, `X^H−y` is irreducible over F_193: its roots are primitive 64Hth roots, and the order of 193 modulo 64H is H by v₂(193^j−1)=6+v₂(j). A long root above y is lost exactly when **all** F_i(y)=0, by linear independence of the H lane powers. This is the named-lane mechanism of the [short-clock lifting theorem](https://github.com/eliottcassidy2000/math/blob/1e12bb756bf7a49a6802df123cad4ab5a6ce47fb/research/gauss-lonely-runner-adaptive-cubic-all-dyadic-clocks.md).

Exactly five fibers are lost iff all H lanes choose the same named five-root set. Hence at characteristic 193 the maximum is 5H lost frequencies, attained on exactly **32·64^H** long sign words. For independent uniform signs the exact extremal probability is **32·2^(−26H)**. Each long extremizer is described by one of the 32 common loss sets and an independent signed translation of its short representative in each lane. No corresponding long claim at 257 is made from the size-64 count alone.
