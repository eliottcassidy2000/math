# The last width-29 equality route at 16/93 does not lift

The unique remaining critical cycle in [Hadamard's 16/93 certificate](https://github.com/eliottcassidy2000/math/blob/1f3dc3ac5659c35981d231ca10000b6ce4a3ef51/research/hadamard-rule30-width29-sixteen-over-ninety-three.md) is rejected by the actual width-29 strip at sample 184, despite allowing every initial strip state and all free exterior choices. Thus the complete gap factor `41134111341411134111341411134111341411134111341411134113411`, including its terminal mark, is forbidden.

Start with every width-24 state, read 26 samples, extend every survivor by all 32 outer assignments, then continue at width 29. All actual trajectories survive the projection, so emptiness proves the exclusion without any entrance assumption. Replay with the [hybrid routine](https://github.com/eliottcassidy2000/math/blob/d2429c58ef1388a0fab5156b448392b8c4d8fb32/research/rule30-width26-time-upper-twenty-four-over-109.md):

```js
const w="411341113414111341113414111341113414111341113414111341134113424414111341113414134111342441413";
const f="41134111341411134111341411134111341411134111341411134113411";
const z=hyb(w,29,26,184);
if(z.length!==184||z.slice(-6).join()!=="7215,8219,9551,2442,2759,0")throw Error("bank");
const tape=w=>[...w].map(g=>"1"+"0".repeat(+g)).join("");
if((tape(f)+"1").slice(0,184)!==tape(w).slice(0,184))throw Error("factor");
```

No graph rebuild is needed to conclude the new product's maximum mean is strictly smaller than 16/93. The previous tight recurrent core consists of a single cycle, so every walk repeating at that rate would have to repeat it and eventually hit the forbidden factor. This does not give the exact improved rate or settle an alternating-center or singleton prize question.

## Shorter entrance

Rotating the equality word forward by 36 complete gaps gives a 70-sample exclusion. This restarts with every width-24 state at the rotated phase, not the bank left over from the original entrance. The complete factor is `11134111341411134113411`. The final six bank sizes are unchanged.

```js
const u=w.slice(36)+w.slice(0,36), g="11134111341411134113411";
const y=hyb(u,29,26,70);
if(y.length!==70||y.slice(-6).join()!=="7215,8219,9551,2442,2759,0")throw Error("rotated bank");
if((tape(g)+"1").slice(0,70)!==tape(u).slice(0,70))throw Error("rotated factor");
```
