# Rule 30 width 29: the conditional three-zero gap share is at most 1/6

For width 29 under the alternating-center assumption, with arbitrary starting state and free exterior, every complete gap interval satisfies **6K−m≤35**. The asymptotic upper share **1/6** improves [14/81](https://github.com/eliottcassidy2000/math/blob/3be786544d4f038585598319f2b1265dbdfe63ba/research/hadamard-rule30-width29-fourteen-over-eighty-one-gap-bound.md) and [16/93](https://github.com/eliottcassidy2000/math/blob/1f3dc3ac5659c35981d231ca10000b6ce4a3ef51/research/hadamard-rule30-width29-sixteen-over-ninety-three.md). This is only a ceiling: the next equality word is not yet shown to occur in the strip.

Start with the [width-28 11/63 graph](https://github.com/eliottcassidy2000/math/blob/8ee09f5cfd83307c7c9ab76e96d0a4e0d9a1880a/research/rule30-width28-eleven-over-sixty-three-gap-ceiling.md), and intersect [Euler's rotated 66-sample cut](https://github.com/eliottcassidy2000/math/blob/658783bb1eb602ceccf37384b49d6fb64bfba015/research/euler-rule30-width29-66-sample-relative-cut.md) `1341113414111341134113`. The next eight independent width-29 cuts were obtained by lifting the maximizing words. Then intersect Hadamard's six listed factors (two seed factors and four new ones) from the linked 14/81 note, giving 28,518 states, 49,837 edges and product ceiling 7/41. Four more cuts reach 1/6. One early 1/6 maximizing word then fails at sample 119; removing it leaves another equality candidate with the same upper bound.

| Phase | Witness word (periodic) | First failure | Complete forbidden factor |
|---|---|---:|---|
| before merge | `341411134111341413411134244141341134111341411134111341411134111` | 106 | `3414111341113414134111342441413` |
| before merge | `1113414134111342441413411341113414111341113414` | 95 | `1113414134111342441413411341` |
| before merge | `111341411134141341134113424414134111342441413411341113414111341113414` | 62 | `11134141113414134113` |
| before merge | `24414134113411134141113411134` | 103 | `2441413411341113414111341113424` |
| before merge | `34244141341113424414134113411` | 82 | `3424414134111342441413` |
| before merge | `4111341134111341411134111342441413411341113414111341113414111341` | 92 | `41113411341113414111341113424` |
| before merge | `3424414111341413411341113414111341113424414134113411134141113411` | 69 | `34244141113414134113` |
| before merge | `11134141113411341113414111341113414` | 68 | `1113414111341134111341` |
| after merge | `11134111342441413411341113414111341113414` | 77 | `11134111342441413411341` |
| after merge | `11134141113411341134244141113411342441413411341113414111341113414` | 158 | `11134141113411341134244141113411342441413411341` |
| after merge | `11134141113411341134244141113411341134244141113411342441413411341113414111341113414` | 116 | `111341411134113411342441411134113411` |
| after merge | `11134111341411134111341411134111341411134111341413411134244141113411341113414111341113414` | 155 | `11134111341411134111341411134111341411134111341413` |
| equality test | `424414111341134113` | 119 | `42441411134113411342441411134113411` |

Use the [exact hybrid](https://github.com/eliottcassidy2000/math/blob/bc79377d5a96efded25add9a9d30fd813d352d3c/research/hadamard-rule30-width26-unrestricted-79-sample-cut.md) with width 29 and a 32-sample width-24 prefix. Restore all 32 assignments on the five outer sites before applying real width-29 transitions. Each table entry, read as a finite prefix through its terminal mark, excludes that factor from arbitrary starts, not only the periodic repetition. The first failed sample sometimes occurs just before the terminal mark; the rounded factor remains a valid cut. The last eight bank sizes for replay are:
```
106: 1243,1334,1405,1504,1645,1836,2105,0
95: 2432,2844,3273,3831,4463,5150,6062,0
62: 1335,1525,1733,1922,2171,1549,1755,0
103: 7054,8038,9248,6289,4457,5126,5938,0
82: 1243,1334,1405,1504,1645,1836,2105,0
92: 8170,9141,10464,7373,5076,5884,6838,0
69: 793,912,1048,1151,1270,1430,1659,0
68: 2099,2398,2714,3074,3399,3764,4321,0
77: 3583,4029,4594,5263,6017,6817,7842,0
158: 1652,1972,2336,2788,3303,3823,4541,0
116: 4021,4680,5394,6190,7275,2442,2759,0
155: 7769,8818,10071,3746,4395,2778,3188,0
119: 4021,4680,5394,6190,7275,2442,2759,0
```

Final graph: 28650 vertices and 50070 edges. The nonnegative potential for weight `6·[gap=3]−1` converges with maximum 35; the integer edge inequalities telescope to the claimed finite bound. A remaining maximizing word is `111341111341134111341411134111`, with five marked gaps in thirty. This is an implication under center alternation, not an exclusion of alternating or other eventually periodic singleton centers.
