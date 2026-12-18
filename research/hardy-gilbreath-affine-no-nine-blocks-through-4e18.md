# Nine full affine blocks are impossible below 4×10^18

The [80-gap exclusion](https://github.com/eliottcassidy2000/math/blob/2f9ad6146acc9b4921400bfbab04612b19b3b3d6/research/hardy-gilbreath-affine-cap1476-no-80-gaps-through-4e18.md) and the [76-gap exclusion](https://github.com/eliottcassidy2000/abstract-structures/blob/8cf486feb5c2caf321d1d5228495921e0c3ef5ad/abstract-concepts/gilbreath-affine-cap1476-no-76-gaps-through-4e18.md) can be tightened without rounding a partial block. **No 72 consecutive gaps below 4×10^18 form a block-aligned depth-six affine tape.** Thus the actual maximum in this range is at most 71, not claimed attained.

Here the full gaps are g_j=u+(v−u)b_(j mod 8)+a floor(j/8), with u<v positive even, a nonzero even, and the eight-bit mask b having XOR one on both parity quartets. Both signs of a are allowed. As before the [published exhaustive gap table](https://sweet.ua.pt/tos/gaps.html) caps the physical gaps at 1,476.

## Nine full blocks and 16 local words

Above the small wheel primes, 72 gaps force 30|a by the mod 3/5 bounds. Let d=|a|. Nine full blocks use both heights in all nine blocks, so enumerate positive even x<y≤1476−8d. For a>0 take (u,v)=(x,y); for a<0 take (u,v)=(x+8d,y+8d). Test the two quartet parity conditions, then the 3-, 5-, and 7-wheels through index 8p−1 exactly as before. Exactly 5,452 tuples pass those three screens. Among these only the following 16 tuples pass all p≤73 on the first 72 gaps. They form eight reversal pairs. The wheel counts at lengths 73 through 79 were 15,15,15,7,6,6,6, but those counts alone are not the actual-start result.

| a | u | v | b | CRT seed classes | last veto prime in the replay's order |
|---:|---:|---:|---:|---:|---:|
| -30 | 252 | 1158 | 23 | 146,016 | 151 |
| -30 | 282 | 1188 | 23 | 15,360 | 2 |
| -30 | 318 | 762 | 23 | 5,000 | 109 |
| -30 | 492 | 1398 | 23 | 4,200 | 131 |
| -30 | 648 | 1092 | 23 | 960 | 109 |
| -30 | 264 | 996 | 232 | 4,032 | 2 |
| -60 | 498 | 882 | 23 | 5,376 | 149 |
| -60 | 972 | 1398 | 23 | 1,764 | 107 |
| 30 | 24 | 756 | 23 | 4,032 | 131 |
| 30 | 12 | 918 | 232 | 146,016 | 149 |
| 30 | 42 | 948 | 232 | 15,360 | 137 |
| 30 | 78 | 522 | 232 | 5,000 | 109 |
| 30 | 252 | 1158 | 232 | 4,200 | 127 |
| 30 | 408 | 852 | 232 | 960 | 2 |
| 60 | 18 | 402 | 232 | 5,376 | 107 |
| 60 | 492 | 918 | 232 | 1,764 | 137 |

## One common start, not an independent residue choice at each prime

For each word let S be its set of 73 offsets, including zero. Let R_p be the residues not in −S modulo p. Sort the primes p≤350 by increasing |R_p|/p, using the prime itself as a tie-breaker. CRT the longest initial segment whose product M is ≤2^53−1. The table records its number of seed residues c mod M.

For every candidate start use A=c+Mt. The next wheel prime p₀ restricts t to the residues (r−c)M^(-1) mod p₀, r∈R_(p₀), so iterate just those t classes. Every remaining prime is tested with the small integer
```
(c mod p + (M mod p)t) mod p.
```
This lets us traverse a 4×10^18 height range without rounding an actual start. The replay included all 0≤t≤ceil(4×10^18/M)+2, which is a superset of the requested height range. Each local row becomes empty even in this slightly enlarged t range, using only primes at most 151. The last veto is in the order specified above, and need not be the numerical maximum of the tested primes. No probabilistic prime test or unverified endpoint is used.

For starts ≤71, the 72nd consecutive successor is below 700 (elementary sieve), while nine full blocks have span at least 8Σ_(j=0)^8(2+2j)=720 in either drift direction. For starts in (71,350] the shape census is valid (the primes checked for 72 gaps are ≤73; the first possible prime start above 71 is 73, which is excluded separately below). Each of the 16 shapes spans at least 30,240 whereas the 72nd consecutive successor of a prime ≤350 is below 1,000. For the exceptional start 73, directly test the unique 72-gap word of actual consecutive primes after 73 against the affine condition g_(j+8)−g_j=a; its first two such differences already disagree. For starts above 350 every tested wheel prime is strictly smaller than all endpoints, so a zero residue certifies a composite. This completes the consecutive-prime exclusion throughout the stated range.

This uses the exact periodic mask and a common signed drift. It does not exclude arbitrary near-range runs and does not resolve the leading wall.
