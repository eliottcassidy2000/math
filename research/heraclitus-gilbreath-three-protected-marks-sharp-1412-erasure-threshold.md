# Three protected Gilbreath marks can survive exactly 1,412 further losses

On the first 16,777,216 genuine prime half-gap parities, retain the cap-three synthetic model. A shield fixes heights in a prefix and allows every parity-compatible completion beyond it. An interior mark is a 1 or 2; a protected mark cannot be erased, whereas any e other fixed interior marks may be converted to extremes. Extend the [two-protected-mark width table](https://github.com/eliottcassidy2000/math/blob/6bc1b8f3998737e76989aed4181d878432469e51/research/gilbreath-cap-three-fixed-parity-exact-shield-widths.md) using the [sixteen-million parity certificate](https://github.com/eliottcassidy2000/math/blob/84d74a78bd38abd37d4fe15b208bbdfe86aaaddc/research/heraclitus-gilbreath-four-mark-shield-on-16-million-prime-parities.md). At three protected marks, the exact erasure ceiling jumps from **7 to 1,412**. It becomes unlimited at four protected marks.

| Protected interior marks allowed | Erasure budget e | Minimum fixed width |
|---:|---:|---:|
| 2 | 0–7 | 25+e |
| 2 | ≥8 | impossible |
| 3 | 0–7 | 25 |
| 3 | 8–1,412 | 25+e |
| 3 | ≥1,413 | impossible |
| 4 | any | 25 |

Only synthetic heights are fixed; every parity bit is taken from the actual gaps. This does not model random prime heights or assume that the true half-gaps are cap three.

## Why the jump is exact

For each left endpoint a only its shortest required interval [a,R_a] matters. In order a=0,…,24 the endpoints are
```
0,1,9,10,11,12,13,334,986,1421,1422,1423,2888,2889,46791,46792,
95163,95164,584684,895513,895514,895515,1451860,1451861,1451862.
```
These are already present through 2²²; since the larger scan gives the same maximum left endpoint 24, none can change. The intervals come from the [whole-wall interval predicate](https://github.com/eliottcassidy2000/math/blob/1edf2eda1e8947a9145d1996a75b63de32395f19/research/gilbreath-cap-three-full-wall-minimum-parity-preserving-edits.md). A protected mark inside an interval satisfies it; otherwise it needs e+1 unprotected fixed interiors. The singleton constraints force 0 and 1 to be protected whenever e≥1. The left endpoint 24 forces width at least 25 for every budget.

With two protected marks, [2,9] blocks e≥8, and the final interval beginning at 24 requires width at least 25+e. Filling all other fixed positions with parity-matching interiors attains this width through seven. With three protected marks and e≤7, protect {0,1,24} at width 25. Every residual interval that reaches 24 is then protected; all others have at least eight positions. For e≥8 the third protected mark must instead belong to [2,9]. That leaves [10,1422] unprotected, so e≤1412, and the interval beginning at 24 again forces width at least 25+e. Protect {0,1,9} and fill the remaining fixed positions at that width: every residual interval starts at 10 or later and has at least 1413 positions before clipping. After clipping, it has at least e+1. Finally {0,1,9,24} hits all intervals directly and hence survives arbitrary losses elsewhere.

At the last feasible three-protected budget e=1412, the same width 1437 also has an exact unprotected mark count of **1427**. The intervals [10,1422] and [24,1451862] demand all their positions after clipping, forcing the complete union [10,1436]. Filling exactly that union satisfies all residual intervals; any third protected choice lies inside [2,9] and cannot reduce this union.

This separates width, permanently protected marks, and deletable marks for a genuine parity tape. The stability over these finite prefixes does not give a uniform bound on the infinite prime-parity tape.
