# The first prime-admissible three-sign cubic packet has span 602

At width eight, the [zero-mixed sign floor](https://github.com/eliottcassidy2000/math/blob/6afdd3ebde70bd5fde1a9b2f3dc9e59223da0641/research/gilbreath-zero-mixed-rank-exact-sign-cost.md) is three signs at single-edit rank two. The [minimum-price moment filters](https://github.com/eliottcassidy2000/math/blob/8e9a090d3c2072c59a59bc016ef8cc3842ce5eb9/research/gilbreath-minimum-sign-quadratic-cubic-probe-transition.md) show these references cancel through degree three. Does the full prime wheel forbid this? **No**: the exact minimum prime-admissible span is **602**, unique up to reversing the gaps. The gaps (prime units) and marked offsets are
```
8, 10, 14, 24, 42, 78, 154, 272
0, 8, 18, 32, 56, 98, 176, 330, 602
```
Each row of the half-gap triangle is strictly compared. The three negative right-minus-left signs are (4,0),(4,3),(6,0), and the integer probe row is (−1,3,−3,1,1,−3,3,−1). Its polynomial is −(1−z)^3(1−z^4), so the first four ordinary moments vanish, but the quartic response is −96. This isolates the three-sign, full-single-rank cubic test, not the much wider four-hole higher-degree constructions.

## Exact finite span certificate

Up to reversing the tape, take the three minority signs as negative: reversing the tape reverses every comparison and reflects its address. Zero mixed rank requires opposite signs at height 6; exactly two negatives at height 4 make the signed downstream entries there alternate. Since that spends the budget, all other comparison rows are increasing; the height-two signs then give single rank two. These are also sufficient by the [strict zero-mixed replay](https://github.com/eliottcassidy2000/math/blob/6467d6efe52a1fdbb11a7dbb3bc1a23afdc4041c/research/gilbreath-mixed-cancellation-real-strict-prime-windows.md).

Write a,b,c,d,e for the positive entries of row 3, with the source numbered 0. To reconstruct the three lower rows, prefix-sum three times, starting the rows at 1+l, 1+y, and 1+x, respectively. Here x,y,l are nonnegative. The starting half-span is exactly
```
92 + 35a+20b+10c+4d+e + 8x+28y+56l.
```
The weights are successive prefix-column sums, and the three constants add to 92 with unit starting entries. Loop over the positive interior parameters and nonnegative slack parameters under half-span cap 301. On (a,b,c,d,e) apply absolute differences forward through height 7, rejecting ties and any sign not prescribed above. There are exactly 68 strict tapes in the budget: 53 fail mod 3, 14 more fail mod 5, and the displayed tape passes. Its permitted start residues are 2 mod 3, 1 mod 5, and 1,2,4,5 mod 7; all offsets are even and nine offsets cannot exhaust a larger prime.

## No consecutive-prime realization from this sieve

Scanning the shortest template and its reflection for starts from 11 with all endpoints below 10^8 gives 14 and 8 all-prime endpoint matches, respectively. Every one contains extra primes; even the cleanest has 24 extra primes (at start 44,694,701 for the written orientation). For a replay enumerate the four start classes 11,71,131,191 modulo 210, or 17,47,107,167 for the reflection, and sieve endpoint and interior primality up to the cutoff. The earlier [all-width-eight alphabet scan](https://github.com/eliottcassidy2000/math/blob/ce16d07753699f69897b8716aa094c4eb5ae0d35/research/littlewood-gilbreath-zero-mixed-complete-prime-alphabet.md) also reports that no strict width-eight zero-mixed row reaches its frozen sign minimum through 10^9. Local admissibility removes one obstruction; it does not supply consecutive-prime occurrence.
