# Rule 30 width 28: conditional gap ceiling 11/63

For the alternating-center Rule 30 strip of width 28 with arbitrary starting state and freely supplied exterior, let K count complete gaps of size three and m count all complete gaps. The new bound is
```
63K−11m ≤ 364.
```
The asymptotic gap fraction is at most 11/63, below [the previous 8/45 ceiling](https://github.com/eliottcassidy2000/math/blob/4073ff3a15465db9a8382d59647052b29c9d2344/research/hadamard-rule30-width28-seven-over-thirty-nine.md#follow-up-gap-ceiling-845). The last graph still has a critical cycle, not claimed to lift to the real width-28 strip. No singleton alternation or aperiodicity claim follows.

## Ten raw exclusions after Hadamard's 134-sample cut

Start with the 30,000-state product from the previous ceiling. Intersect the [134-sample width-28 cut](https://github.com/eliottcassidy2000/math/blob/8eaa22cbc3710871aef1203e4982a13b90db3111/research/hadamard-rule30-width28-134-sample-equality-cut.md), then the following ten complete-gap forbidden factors in order. Each was certified in a real width-28 free-exterior strip, not only from a stabilized branch. The witness word is periodically read from its initial mark, stopping at the first failure. A complete forbidden factor includes its final mark, so when the first failure lands within a gap that factor is rounded out to the next mark.

| Graph rate before cut | Witness cycle word | First failing sample | Forbidden factor |
|---|---|---:|---|
| 8/45 | `341411134141341134111341411134111341411134111` | 80 | `341411134141341134111341` |
| 3/17 | `3411342441411134113411134141113411` | 77 | `34113424414111341134111` |
| 3/17 | `411341113414111341113414111341113414134111342441413` | 121 | `41134111341411134111341411134111341413` |
| 13/74 | `41134111341411134111341411134111341411134141341134113424414134111342441413` | 143 | `411341113414111341113414111341113414111341413` |
| 10/57 | `411341113414111341113414111341134113424414134111342441413` | 171 | `4113411134141113411134141113411341134244141341113424` |
| 10/57 | `411341113414111341134113424414111341113414134111342441413` | 145 | `41134111341411134113411342441411134111341413` |
| 7/40 | `3424414134113424414134113411134141113411` | 60 | `3424414134113424` |
| 7/40 | `1341411134113424414134113411134141113411` | 93 | `134141113411342441413411341` |
| 7/40 | `11134111341411134141341134113424414134111342441413411341113414111341134113424414` | 77 | `1113411134141113414134113` |
| 11/63 | `111341134113424414134111342441413411341113414111341134113424414` | 94 | `1113411341134244141341113424` |

Replay via the earlier [width-24 projection and exact lift](https://github.com/eliottcassidy2000/math/blob/bc79377d5a96efded25add9a9d30fd813d352d3c/research/hadamard-rule30-width26-unrestricted-79-sample-cut.md): project exactly the first 32 samples, restore all 16 outer assignments, then apply the exact width-28 two-tick update. The last eight bank sizes are recorded below. The suffix-tracker intersections give 30,178 reachable states, 52,585 edges; auditing integer weight `63·[gap=3]−11` gives maximum potential 364. To replay, use the previous graph's `cut` and `audit` and the ten factors as listed; check no positive cycle, then confirm potential by testing every edge. The width-25 source graph and marked branch condition are unchanged.

```
80: 1506,1735,1972,2188,2428,2697,3099,0
77: 5911,6786,7875,2739,3173,1066,1247,0
121: 6172,6997,7990,2926,3369,2017,2304,0
143: 8748,10066,11762,3931,4466,5055,5750,0
171: 3085,3449,3977,4625,3814,4463,5210,0
145: 6172,6997,7990,2926,3369,2017,2304,0
60: 7086,8085,9296,7158,8032,9233,10477,0
93: 2367,2665,3077,3535,4068,4713,5507,0
77: 521,613,688,759,829,982,1138,0
94: 3085,3449,3977,4625,3814,4463,5210,0
```

A maximizing cycle of the final product has labeled word `134141113411134141113411134141341113424414134113411134141113411`, with 11 marked gaps in 63. It supplies the next exact lift test, not a lower bound for the genuine strip. The bound only excludes traces under the stipulated alternating-center hypothesis and therefore does not settle a Rule 30 prize.
