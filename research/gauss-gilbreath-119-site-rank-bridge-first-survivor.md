# The coarse parity filter has a 119-site survivor

[Littlewood's 120-site paired-bridge exclusion](https://github.com/eliottcassidy2000/math/blob/0b04caccfa5915e69a804cbd10ecf62b1d9d5426/research/littlewood-gilbreath-cap-six-binary-cooling-depth118.md) does not extend one site lower by running the same predicate on the wheel through 61. At 119 sites, the first dominating wheel component with a nonflipping rank-64 path has **32** such paths; **zero** pass the exact depth-51 parity check. The exhaustion here is of that one component. Other components remain to be checked, so there is no new binary cooling cutoff.

## Wheel replay

In the pinned Littlewood script set K=119, extend the prime loop through 61 and remove the original final assertion. The before/after counts for primes 19,23,29,31,37,41,43,47,53,59,61 are:
```
[148,12,48,8,42,4,46,10,122,18,170,14,154,48,564,140,2354,524,9704,3692,81898,24112]
```
These are counts of retained components, not unique admissible words. The following retained component is encoded by its successive gaps in half-gap units:
```
2154546621231351561212433261653426436231632345165121245123456363343564326432661261564321534321653331632435156631321545634321632454332315121
```
One explicitly selected 119-site coarse survivor, in half-gap offsets, is
```
0,2,8,12,17,21,27,33,35,36,38,41,42,45,51,56,62,63,65,66,72,75,80,86,87,93,98,101,105,107,113,117,120,126,131,132,138,141,143,146,150,155,156,162,167,171,177,182,188,192,197,203,206,212,215,218,222,225,230,236,240,245,251,255,258,260,266,272,275,281,287,293,297,300,302,303,308,311,315,318,320,321,327,332,338,341,342,348,351,357,360,365,371,377,383,387,390,392,393,398,402,407,413,416,420,423,426,432,435,437,441,446,450,456,461,467,468,470,471
```

## Test for the stronger condition

An apex of 2 after the ternary cutoff requires the entire depth-51 parity segment in its cone to vanish. If c denotes prime-color bits, the initial half-gap parity is Dc, so the stronger check is D^52 c=0 on every available position, not just D^64 c=0. Its offsets are the eight subsets of the bits of 52: {0,4,16,20,32,36,48,52}. For the displayed component, replace the memoized true/false match at the bridge endpoint by enumerating matches. At each completed pair of 55-site arms, enumerate the nine interior bridge sites with gaps ≤6 in their rank order. Test the eight offsets above along every resulting path. This gives `period=32, strong=0`. To avoid pruning a potentially different color history at the same endpoint, do not memoize the path-enumerating version by endpoints alone.

Archive motifs: [rooted observations](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), [first-hit cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536), and [guarded addresses](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) explain why keeping the bridge and comparison labels matters. The certificate is a wheel relaxation, not realization by consecutive primes.
