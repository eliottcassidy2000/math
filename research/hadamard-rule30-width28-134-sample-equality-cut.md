# A 134-sample width-28 Rule 30 equality cut

The periodic word `411341113414111341134113424414134111342441413` attains 8/45 in the [previous product graph](https://github.com/eliottcassidy2000/math/blob/4073ff3a15465db9a8382d59647052b29c9d2344/research/hadamard-rule30-width28-seven-over-thirty-nine.md#follow-up-gap-ceiling-845), but the actual width-28 strip forbids its finite prefix `4113411134141113411341134244141341113424`. Including the final mark, that prefix fixes 136 samples; its first 134 already fail. The strip assumes center alternation but has arbitrary initial states and arbitrary exterior inputs.

Replay with [hybrid](https://github.com/eliottcassidy2000/math/blob/bc79377d5a96efded25add9a9d30fd813d352d3c/research/hadamard-rule30-width26-unrestricted-79-sample-cut.md): project the first 32 samples to width 24, then lift all 2,470 retained states by all 16 outer assignments. All actual trajectories survive the projection since it allows all exterior choices. The last nine bank sizes are 2761, 3085, 3449, 3977, 4625, 3814, 4463, 5210, 0.

```js
const w="411341113414111341134113424414134111342441413";
const r=hybrid(28,w,0,32,134);
if(r.n!==134||r.C[0]!==39520||r.C.slice(-9).join()!=="2761,3085,3449,3977,4625,3814,4463,5210,0")throw Error("cut");
```

This cuts the displayed equality word, not necessarily every equality route. The finite check does not settle any singleton prize.
