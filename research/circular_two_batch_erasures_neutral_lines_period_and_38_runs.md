# The optimal opening ray gives an explicit rounding period

Use the [integer arc envelope for two-batch pure report erasures](https://github.com/eliottcassidy2000/each-problem/blob/84394a1b27a550246d697ae40ff3196765262bd6/research/euclid-circular-two-batch-pure-erasures-all-orders-20261215.md), on 2r circular alternating runs with D=s+1. Let y=m r/P be any rational minimizing normalized opening of its continuous envelope, with m,P positive integers, 0<y<r, and coefficient C. Then **P is an eventual period of the integer rounding correction**, not just a bound from generic crossing denominators. Moreover the eventual correction on any residue class is obtained by dropping every line not tight at y. This refines the [generic affine-line periodicity argument](https://github.com/eliottcassidy2000/math/commit/174398004afe0a0d805d0ad5b6ad5bb04929ec7c).

## Exact translation and the reduced envelope

Write the integer objective as the max of
```
t,
rD−(r−1)t,
t + j(D−floor(l t/r)),      j=floor((l+1)/2), 1≤l<r.
```
The maximum already accounts for positive parts because it includes t. Substitute `(D,t)→(D+P,t+m r)`. All floors translate *exactly*. Every line increases by at most CP, and a line active at y increases by exactly CP. In particular T_r(D+P)≤T_r(D)+CP for every D≥1. Since T_r(D)≥CD and CP is integral (an active line gives it), the rounding sequence along every progression of step P is nonnegative, discrete and nonincreasing.

For the exact stabilized value, fix d in {1,…,P}. Minimize the max of just the active lines at D=d over **all integer t**, without the usual bounds on t. This is a lower bound at any D=d+nP, after subtracting nCP, since the active lines translate identically. Its finite infimum is attained: the active slopes bracket zero, and the objective is integer-valued and bounded below. If t₀ attains it, the translated opening t₀+nmr is legal for all sufficiently large n. Every inactive line has strict per-step slack and eventually drops below the proposed total. Thus the reduced-envelope optimum is the exact stabilized value. This also gives a finite certification method: compare once on every residue to the reduced optimum; a match then remains a match forever. For a flat optimum, choose an interior rational y or use either endpoint; the proof still works.

For the [closed leading optimizer](https://github.com/eliottcassidy2000/math/blob/5b5f71fe4a268cea2d819b407dd9fe7a3f7c7810/research/circular-two-batch-erasure-envelope-closed-form.md), this specifies period P=4h−3 with h least satisfying h(2h−1)≥r, outside r=2,3,7. Those exceptions have periods 3,4,43 respectively. The result recovers the 14-run progression, but also handles a nonconstant persistent defect, where matching the ceiling of the continuous line cannot certify a residue.

## Exact 38-run budgets

For r=19, y=19/13 and C=43/13. The active lines use gap counts 5 and 7; their coefficients j are 3 and 4. Write D mod 13 for the least nonnegative residue. For every D≥3:
```
T_19(D) = ceil(43D/13) + δ(D mod 13),
δ(3)=2;
δ(2)=δ(4)=δ(5)=δ(6)=δ(8)=δ(9)=1;
all other δ=0.
```
The exceptions are T_19(1)=6 and T_19(2)=9. Thus the eventual defect has least period 13, and can be two reports, not just one. A short exact replay checks D=3…15 against the translated active lower bound. The active integer envelope need only be minimized within 30 of 19D/13: evaluating at the ceiling of that opening is at most CD+5, whereas the unfloored active lines rise with absolute slope at least 4/19 away from the crossing. This bounds all minimizers (including before stabilization).

```js
function full(r,D){
 let out=r*D;
 for(let t=0;t<=r*D;t++){
  let f=Math.max(t,r*D-(r-1)*t);
  for(let l=1;l<r;l++)f=Math.max(f,t+Math.floor((l+1)/2)*(D-Math.floor(t*l/r)));
  out=Math.min(out,f);
 }
 return out;
}
const defect=[0,0,1,2,1,1,1,0,1,1,0,0,0];
for(let D=3;D<=15;D++){
 const z=Math.floor(19*D/13);let lo=Infinity;
 for(let t=z-30;t<=z+30;t++)lo=Math.min(lo,Math.max(t+3*(D-Math.floor(5*t/19)),t+4*(D-Math.floor(7*t/19))));
 if(lo!==Math.ceil(43*D/13)+defect[D%13]||lo!==full(19,D))throw Error('38 runs '+D);
}
if(full(19,1)!==6||full(19,2)!==9)throw Error('early values');
```

**Archive routes.** The [Newton-polytope tournament note](https://github.com/eliottcassidy2000/math/commit/c002fb256450e8d1f65ded285f614e227d120adc) motivates distinguishing a tight face from a generic supporting inequality. The [Project 04 prefix-trie budget](https://github.com/eliottcassidy2000/math/blob/39a6e3a8681dbfc3a87bb95b6f84ca854968ee82/research/project04_rank_two_prefix_trie_precision_schedule.md) gives a different example where exact residue bookkeeping replaces a dense minimization. The [frieze wedge atlas](https://github.com/eliottcassidy2000/math/commit/6a171d4d8f50a4ee9f331c19e69eb652eaee34c3) suggests picking a translation that keeps the floor coordinates intact. These are analogies only. Pure returned-report erasures throughout.
