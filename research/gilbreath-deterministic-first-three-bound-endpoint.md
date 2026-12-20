# Exact endpoint of the deterministic first-three bound from 00

[Euler's deterministic middle-band construction](https://github.com/eliottcassidy2000/math/blob/808082598343e0d775703bd5d7a010552f6648a5/research/euler-gilbreath-two-bit-deterministic-middle-band.md) gives 5/8−q³ for two shared bits and either entrance through q=.65. From entrance 00 this formula remains exact through **q₀≈.755052399966**, the root of
```
(1−q)(q⁴+q⁶)=1/8.
```
It is strictly too low for q₀<q≤.77. At entrance 01 a different tape retains exact attainment through the root of q⁶/(1+q)=1/8, which is above 7/9. This latter endpoint is a proved attainment range, **not** a saturation claim for 01.

## Explicit longer attaining walks

Encode each triple by its binary integer. From 00 take the walk 1,3,7,6,5,2,5,2,4,0,0,… . The initial distinct triples 1,3,7 each carry at least 1/8 throughout [1/2,q₀]. Each unused-once edge at position t≥3 has mass ≤max_{0≤q≤1}(1−q)q³=27/256<1/8. Of the repeated edges 5 and 2, the larger mass is (1−q)(q⁴+q⁶), increasing up to at least .756 and at most 1/8 on the interval. The terminal loop has mass q⁹<1/8. Therefore no excess lies outside the first three and no later contribution enters them. This attains the elementary lower bound 5/8−q³.

From 01 take the prefix 3,7,6,4,0,1 followed by the alternating cycle 2,5,2,5,… . This is a valid overlapping walk, and the largest cycle-edge mass is q⁶/(1+q), increasing in q. The same first-three comparison applies up to its crossing of 1/8 (which lies below .78, where the first three individual weights still exceed 1/8).

## Why 00 cannot retain equality above q₀

Equality in the first-three bound forces the first three triples to be distinct, no subsequent return to any of them, and every other edge to have total discounted mass at most 1/8. For a finite prefix, test those necessary constraints using **lower** weights valid uniformly over [.755,.77]: for time t use the minimum of (1−q)q^t at those two rational endpoints. This is a lower bound across the interval because the weight is unimodal in q (or decreasing at t=0). At depth 22 the following exhaustive integer check leaves only 1376525240000000000000. It already uses edge 5 at times 4 and 6; for q>q₀ its actual two-use mass is above 1/8. Thus there is no equality path on (q₀,.77]. As deterministic paths form a compact space and discounted edge masses are continuous in a path, the optimum is strictly larger than the bound there.

```js
const den=200n**22n, depth=22;
const lower=Array.from({length:depth},(_,j)=>{
  const k=BigInt(j), a=151n, b=154n;
  const x=(200n-a)*a**k, y=(200n-b)*b**k;
  return (x<y?x:y)*200n**BigInt(21-j);
});
const leaves=[], path=[], mass=Array(8).fill(0n);
function visit(v,t,used){
  if(t===depth){leaves.push(path.join(""));return;}
  for(let bit=0;bit<2;bit++){
    const e=2*v+bit;
    if(used&(1<<e))continue;
    if(t>=3 && 8n*(mass[e]+lower[t])>den)continue;
    if(t>=3)mass[e]+=lower[t];
    path.push(e);
    visit(e%4,t+1,t<3?used|(1<<e):used);
    path.pop();
    if(t>=3)mass[e]-=lower[t];
  }
}
visit(0,0,0);
if(leaves.join(",")!=="1376525240000000000000")throw Error(leaves);
```

[Shannon's Euler-tour branch](https://github.com/eliottcassidy2000/abstract-structures/blob/4834735ee9477895a98fe665adc7adb84309f3c4/abstract-concepts/shannon-gilbreath-deterministic-overlap-atom-regime.md) establishes an exact range through the single-tour loop capacity. Beyond it the 00 witness trades two revisits for a later terminal loop. The [convex mixture curve](https://github.com/eliottcassidy2000/abstract-structures/blob/58046c75b1205a5f9cd3351e1a3f49d8449cf6e6/abstract-concepts/shannon-gilbreath-two-shared-bits-exact-discounted-curve.md) does not enforce this itinerary. A [named boundary-source certificate](https://github.com/eliottcassidy2000/math/blob/29b23a0df5eea11b6f070ad3a0d82c418d4ed15/05-knowledge/hypotheses/HYP-2960-lrc14-skeleton-gate-missing-picture.md) is the relevant archive parallel: prune only after charging the exact named edge. These are arbitrary deterministic binary tapes, not prime attainment.
