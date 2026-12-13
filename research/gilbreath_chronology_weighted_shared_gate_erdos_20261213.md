# Weighted chronology budgets have gapless shelves only with a shared center

**PROVED** weighted/windowed extension of the chronology shelf; exact counterexamples to two natural strengthenings. This is a hypothetical schedule model, not a legal operation on primes.

Start from [Shannon's unit-cost chronology balls](https://github.com/eliottcassidy2000/math/blob/c685e6b44a0baf2a1e983244470cd0278adacde7/research/shannon_gilbreath_chronology_edit_balls_20261213.md) and [Hadamard's independent derivation](https://github.com/eliottcassidy2000/math/blob/daaac00321b7b012efc346bb55e9633d86ff6983/research/hadamard_gilbreath_chronology_balls_20261213.md). The close archive mechanism is the [marked parity toll as signed Young area](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-marked-toll-young-cut.md): an elementary diamond exchange changes what can be read, and the mark fixes the comparison.

## Several weighted accounts and windows

Keep the order of h hot drivers fixed and record y_i, the number of unit drivers preceding hot tick i. The y_i are weakly increasing in [0,R]. Fix one observed schedule s. Each crossing of hot tick i past unit j, in either direction, can receive a different vector of nonnegative weights. Charge a move from s to y by the sums of the weights of exactly those crossings required by the change of order, in the appropriate directions. Put separate upper budgets on any number of accounts, and impose any hard windows L_i≤y_i≤U_i. Then the possible terminal heights form one parity shelf, possibly empty. This holds also at every prefix with fixed used counts of hot drivers and units.

Proof: changing any inversion requires that it be crossed at least once; a coordinate-monotone path via the coordinatewise minimum changes only the required inversions, exactly once. For windows, replace L_i by its running prefix maximum, and U_i by its suffix minimum. These monotone bounds describe the same feasible schedules; inconsistent bounds mean the feasible set is empty. Clamp each s_i to the tightened interval to get a weakly increasing t. Any feasible y can slide to t by first decreasing the first coordinate still above target, then increasing the last coordinate still below target. Each step stays in the windows and removes an inversion difference relative to s; therefore no nonnegative account increases. In particular each nonempty intersection of the budget balls and windows is connected. The prefix with j units simply clips upper bounds at j and retains the first i coordinates and account contributions. Swapping a hot tick and a unit changes the height by at most two and preserves parity. The suffix cannot amplify it because each absolute-distance operation is 1-Lipschitz. A path between extremal heights therefore visits every same-parity height in between.

An exact endpoint DP follows. A state gives used counts and a vector of **remaining upper budgets**, not exact spent amounts. When appending hot tick i after j units, look up and deduct its vector charge relative to s_i, and check its window. Units charge zero. Fold each predecessor shelf about the driver and retain extremal endpoints over the images; the connectivity proof ensures the union has no holes. For integer budgets, the number of states is at most (h+1)(R+1) times the product of (budget+1) over the accounts, with linear-in-accounts arithmetic per state after tabulating charges. Zero costs are allowed.

## Sharp failure boundaries

* **Exact budget is not an upper budget:** from height 2, use driver 4 and two units, with the observed hot tick between the units. At most one swap gives {0,2,4}, but exactly one swap gives only {0,4}. An endpoint DP at exact spent cost can invent the middle height.
* **Different centers do not share a gate:** with hot drivers (3,4), R=2 and entrance height 1, take unit-cost radius one about both (0,1) and (1,2). The intersection consists exactly of schedules (0,2) and (1,1), ending at 4 and 0. Neither schedule ending at 2 is allowed, even though each separate ball has a gapless parity shelf.
* For the common example from height 1 with actual order (1,4,1,1), moving 4 left once, not moving it, or moving it right once yields endpoints 0,2,2. Apex 4 first occurs after two swaps. This matches Shannon's corrected computation; it does not affect the ball theorem.

This isolates a plausible interface for the separate arithmetic problem: hard prime-side timing windows and several one-sided chronology costs may be compatible with the same anchor. Imposing several different reference chronologies can instead erase intermediate heights.

## Exact replay

```js
const F=(x,H,R,y)=>{let b=0;for(let i=0;i<H.length;i++){
  while(b<y[i]){x=Math.abs(x-1);b++}
  x=Math.abs(x-H[i])
}while(b<R){x=Math.abs(x-1);b++}return x}
const dist=(a,b)=>a.reduce((c,v,i)=>c+Math.abs(v-b[i]),0)
function all(h,R,j=0,p=[]){
  if(!h)return [p]
  let z=[];for(let x=j;x<=R;x++)z.push(...all(h-1,R,x,[...p,x]))
  return z
}
const vals=(S,x,H,R)=>[...new Set(S.map(y=>F(x,H,R,y)))].sort((a,b)=>a-b).join()
const X=all(1,2)
if(vals(X.filter(y=>dist(y,[1])===1),2,[4],2)!=='0,4')throw Error('shell')
const Y=all(2,2).filter(y=>dist(y,[0,1])<=1&&dist(y,[1,2])<=1)
if(Y.length!==2||vals(Y,1,[3,4],2)!=='0,4')throw Error('two centers')
let seed=104729,checked=0
const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>12)%n}
for(let q=0;q<2500;q++){
  const h=1+rnd(4),R=2+rnd(5),S=all(h,R),s=S[rnd(S.length)]
  const H=Array.from({length:h},()=>2+rnd(8)),x=rnd(9)
  const W=Array.from({length:2},()=>Array.from({length:h},()=>
    Array.from({length:2},()=>Array.from({length:R},()=>rnd(4)))))
  const L=Array.from({length:h},()=>rnd(R+1)),U=L.map(z=>z+rnd(R-z+1))
  const C=[rnd(h*R+1),rnd(h*R+1)]
  const cost=(y,a)=>y.reduce((p,v,i)=>{
    for(let j=Math.min(v,s[i]);j<Math.max(v,s[i]);j++)p+=W[a][i][+(v>s[i])][j]
    return p
  },0)
  const B=S.filter(y=>y.every((v,i)=>L[i]<=v&&v<=U[i])&&C.every((c,a)=>cost(y,a)<=c))
  if(!B.length)continue
  checked++
  const V=[...new Set(B.map(y=>F(x,H,R,y)))].sort((a,b)=>a-b)
  if(V.some((v,i)=>i&&v-V[i-1]!==2))throw Error('weighted gap')
}
console.log({checked})
```
