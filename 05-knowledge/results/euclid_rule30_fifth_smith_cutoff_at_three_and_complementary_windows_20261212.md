# The fifth raw Rule 30 Smith pair becomes a 3-unit at 15 anchors

For the deterministic consecutive right-wing chart with the period-jump anchors, the **fifth paired Smith factor is always a 3-adic unit from 15 anchors on**, and 14 do not suffice. This is an exact **prime-three** cutoff, not an all-prime certificate. Two independent modular eliminations agree on the complete lift.

A shortest even witness at 14 anchors is start 2352, right length 1228. A direct integer principal-Pfaffian calculation gives paired Smith factors
```
1, 1, 1, 1, 3, 3, 27167306993257771893.
```
The witness's first 3-adic defect is exactly the fifth pair.

## Exact phase lift

Use the prefix-area chart and border image-membership test from [the all-prime fourth-pair replay](https://github.com/eliottcassidy2000/math/commit/9443c7a24715a7cd33a211dad4213249c29b5715), with target rank ten instead of eight. A constant core of rank at least ten needs no test. A core of rank at most six cannot reach ten with one border, so all residues fail. For rank eight, row elimination plus the two affine border columns finds either zero, one, or all block residues. With pivot depths 1,3,4,6,7,9,15,16,24,25,27,29,34,36,37, the lift starts at all phases t mod 1024 and even remainders r mod 1024. From P to 2P each phase has four lifts (t+eP,r+bP), and old block counter equals 2ℓ+b. Rank monotonicity under retaining the shorter anchor chart proves that the lifted list is complete.

```
anchors     failing (t,r)    failing (t,r,ℓ mod 3)   shortest even n
10               412028                 565580                   2
11               234278                 258850                   2
12                37609                  38799                   4
13                 2002                   2030                   4
14                   40                     40                1228
15                    0                      0                  —
```

One implementation eliminates numerical field rows and affine right-hand sides directly. The independent implementation stores each ternary row as two disjoint bitsets (coordinates +1 and −1), and builds prefix sums and areas directly modulo 3. For example the positive coordinates of a sum of rows a,b are (a_+ & b_0) or (a_0 & b_+) or (a_- & b_-), with the analogous negative mask. Both retain exactly the phase counts above and the same shortest witness. At 15 anchors only 160 phase pairs need checking after the 14-anchor lift. Witness factors were computed separately with integer principal Pfaffians.

## A uniform structural companion

For any available m put P=2^m. Write T for the transitive anchor matrix and C(t,n) for the reduced chart. Split a whole clock block into consecutive windows of even lengths r and P−r. Off the first anchor, both full-block drift and full-block area vanish. The cross term of the two windows is a wedge of their sums; those sums are negatives off the first anchor, so that wedge vanishes there. Therefore the two frozen cores satisfy the exact complement identity
```
C_core(t,r) + C_core(t+r,P−r) = 2 T_core.
```
Adding any whole-clock blocks within either phase does not affect its core. Over odd characteristic their radical intersection has dimension at most (m−1) mod 2, since it lies in the radical of 2T_core. In particular if m≥4k−1, two complementary core charts cannot both have rank below 2k. The complement identity was checked across 43,688 start/remainder pairs for m=2 through 8.

There is also a one-window bound close to complete blocks, at **every prime**. Changing the right length by a consecutive even tail of d vertices changes the area by that tail's own area plus the wedge of its sum with the previous prefix sum. Its image is in the span of the d tail vectors and one prefix vector, hence its alternating rank is at most d (since d is even). The whole-block chart has at least floor((m−1)/2) unit pairs by the [transitive-core formula](https://github.com/eliottcassidy2000/math/commit/0845b9aa63d4a8ff91eae0888c92b0113461017b). Thus every chart has at least
```
max(0, floor(m/2)−n/2, floor((m−1)/2)−dist(n,P Z)/2)
```
unit pairs, and the same bound may be applied to any shorter anchor prefix. The first term after zero uses the initial transitive chart at length zero, the second a nearest whole-block chart. For example at m=14 and n≡±2 mod 16384 there are at least five unit pairs at all primes, without a phase scan. These structural bounds do not prove the prime-three cutoff at other primes.
