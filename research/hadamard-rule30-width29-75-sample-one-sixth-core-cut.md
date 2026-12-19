# A new 75-sample exclusion within the width-29 one-sixth core

Merge the [one-sixth graph](https://github.com/eliottcassidy2000/math/blob/22fd6362360081d741b452f9170cd7520f71c247/research/rule30-width29-one-sixth-gap-ceiling.md) with all cuts through [the six-over-thirty-five checkpoint](https://github.com/eliottcassidy2000/math/blob/df130351b81ff03125455c3c3f6ea04af991e881/research/hadamard-rule30-width29-six-over-thirty-five.md), taking the latter graph first and then applying the 66-sample relative cut and the 13 tabulated one-sixth cuts in order. The resulting graph has 28,599 states, 49,983 edges, and a 406-edge tight core at weight 6·[g=3]−1. The chosen maximizing word is `411341134244141113411342441413`.

No existing listed one-sixth forbidden factor occurs in the periodic repetition of that word. The unrestricted hybrid test rejects it by sample 126. Starting over after fourteen gaps exposes a shorter factor:

    1113411342441413411341

The shifted factor includes its terminal mark at sample 75. Replay with the usual hybrid function, but project only the first 24 samples, then restore all 32 outer choices. The initial width-29 bank size is 48,832 and the final eight sizes are 3583, 4029, 4594, 5263, 6017, 6817, 7842, 0.

```js
const w="411341134244141113411342441413", u=w.slice(14)+w.slice(0,14);
const r=hybrid(29,u,0,24,75);
if(r.n!==75||r.C[0]!==48832||r.C.slice(-8).join()!=="3583,4029,4594,5263,6017,6817,7842,0")throw Error("relative cut");
```

Adding just this shorter factor yields 28,623 states and 50,024 edges. The maximum potential stays 35 and the tight core drops to 268 edges. The one-sixth ceiling remains unchanged, but the test removes that cycle from the finite-width relaxation. This is conditional on center alternation.

Skipping eighteen gaps gives a 65-sample exclusion, `411342441413411341`, with the same unrestricted `hybrid(29,w.slice(18)+w.slice(0,18),0,24,65)` replay. The lifted bank starts with 215,392 states and ends 3599, 4033, 4596, 5263, 6017, 6817, 7842, 0. Add this factor and the already-certified [width-26 factor](https://github.com/eliottcassidy2000/math/blob/d2429c58ef1388a0fab5156b448392b8c4d8fb32/research/rule30-width26-time-upper-twenty-four-over-109.md) `111341111341134111341` in that order after the 75-sample cut. The final graph has 28,662 states, 50,091 edges, peak 35 and 203 tight recurrent edges.
