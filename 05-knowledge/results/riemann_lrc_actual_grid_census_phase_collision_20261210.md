# Two actual thirteen-speed Lonely Runner sets have the same entire grid census

December 10, 2026. The [grid reconstruction theorem](riemann_lrc_grid_census_interval_tomography_20261210.md) recovers the positive-length good intervals and the denominator counts of isolated good times. For arbitrary rational symmetric sets it cannot locate all isolated phases. Here is a collision **between two actual primitive Lonely Runner speed sets**, at threshold 1/14:

    V = {4,8,12,…,48} ∪ {13},
    W = {4,8,12,…,48} ∪ {39}.

Both have the same 36 positive-length components on the full circle. Their isolated points in the first half-circle, in units of 1/56, are

    V: 3, 5, 9, 11,     19, 23, 25
    W: 3, 5, 9, 11, 17, 19,     25.

Reflect them about 1/2 for the remaining seven points per set. In particular V has ±23/56 instead of the ±17/56 in W; all other good times agree. All four swapped points are reduced fractions of denominator 56. Therefore every rational grid (1/q)Z/Z counts exactly the same number of good times for V and W: it includes both swapped pairs when 56|q, and neither otherwise. No loss of precision in the counts, or increase of the grid bank, removes this ambiguity.

This also gives an exact control for the [closed phase gate](riemann_lonely_runner_closed_phase_gate_inversion_20261210.md). On the 56-grid add the gate ||t−1/4||≥1/14. It keeps both V-only points and only one W-only point; the two gated counts differ by one.

## Exact finite certificate

The common denominator below is 14 times the lcm of every speed in both sets. Each closed good window is precisely an integer-endpoint interval on this scale. Intersecting such intervals recovers the full real good set, not just the sampled lattice points. Everything is computed on the half-circle, and the half-circle endpoints themselves fail a common-speed constraint, so reflection simply doubles the component counts.

```js
const Q=20180160;
const base=Array.from({length:12},(_,i)=>4*(i+1));
function good(w){
  let U=[[0,Q/2]];
  for (const v of [...base,w]) {
    const step=Q/(14*v);
    if(!Number.isSafeInteger(step))throw Error("not a common denominator");
    const out=[];
    for (let j=0;j<v;j++) {
      const lo=(14*j+1)*step,hi=(14*j+13)*step;
      for(const [a,b] of U){
        const l=Math.max(a,lo),r=Math.min(b,hi);
        if(l<=r)out.push([l,r]);
      }
    }
    U=out;
  }
  return U;
}
const V=good(13), W=good(39);
const positive=U=>U.filter(([a,b])=>a<b);
const isolated=U=>U.filter(([a,b])=>a===b).map(([a])=>a/(Q/56));
if(positive(V).length!==18 ||
   JSON.stringify(positive(V))!==JSON.stringify(positive(W)) ||
   isolated(V).join()!=="3,5,9,11,19,23,25" ||
   isolated(W).join()!=="3,5,9,11,17,19,25")throw Error("census collision");
```

One quick explanation of the swap: at denominator 56 a speed passes precisely when its numerator product reduced modulo 56 lies in [4,52]. Multiplication by 13 sends 17 to 53 and 23 to 19; multiplication by 39 sends them to 47 and 1 respectively. The common-speed bank is already tight at these times, so neither change alters an interval.

Commonly scaling both speed sets gives further (imprimitive) examples with identical ordinary censuses, by pulling the good-time sets back under the same multiplication on the circle. The displayed pair needs no scaling or extra convention, and is not a counterexample to the loneliness bound.
