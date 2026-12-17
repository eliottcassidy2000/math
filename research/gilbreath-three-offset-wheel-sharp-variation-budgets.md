# The three-offset prime wheel forces large drift jumps

Suppose each successive marked boundary has an actual prime >7 of the form a+jS+e_j, where e_j∈{0,2,4}, and gcd(S,105)=1. This need not be a periodic tape, nor are the marked primes assumed consecutive.

The 3/5/7 wheel already limits the run to **84 boundaries**. At that length it forces at least **48 switches**, total variation at least **128** in the original offsets, and at least **six direct 0↔4 jumps**. These are separately sharp for the wheel. If the drift can change only by 0 or ±2, the ceiling drops to **35 boundaries**. The sharp wheel ceilings with at most 0,1,…,6 direct jumps are 35,41,76,76,80,80,84.

The bounds are conditional actual-prime bounds, not claims that wheel-extremal tapes occur among primes, nor that Gilbreath forces a three-valued palette. This builds on the [finite drift lemma](https://github.com/eliottcassidy2000/math/blob/9878f0ac45f55f514328e21c72c58979c74d96bf/research/littlewood-gilbreath-finite-drift-palette-prime-wall.md) and [two-offset switch test](https://github.com/eliottcassidy2000/math/blob/24c87d67649a0800d4c92dbd7fc1bc645e2f74d0/research/gilbreath-two-offset-wheel-sharp-switch-budgets.md). For a future Gilbreath application, the new sufficient condition to exclude a 36-boundary strip is not a periodic gap tape: it is a three-valued accumulated drift with no full-width jump and a coprime stride.

## Exact recurrence and replay

Since S is invertible, absorb a into the starting index i mod 105. At time l allow label k in {0,1,2} iff gcd((i+l)S+2k,105)=1. Legal prime addresses obey the filter as they exceed 7. For each cost, keep the cheapest prefix ending at each legal label, and extend by taking the minimum over all three predecessors. This is exact by induction on prefix length. A dead slot recurs every 105 steps, since we can assign one of the three moduli to kill each offset and use CRT. Hence checking all 48 strides, 105 starts and up to 105 consecutive boundaries is exhaustive. Unlike singleton extraction, the recurrence detects the required switch for availability lists {0,2},{2,4},{0,4}; these really occur on this wheel at stride 1 from starting index 41.

```js
const Q=105, gcd=(a,b)=>b?gcd(b,a%b):a, best=[[],[],[]], longest=[];
const costs=[(k,j)=>+(k!==j),(k,j)=>Math.abs(k-j),(k,j)=>+(Math.abs(k-j)===2)];
for(let S=1;S<Q;S++)if(gcd(S,Q)===1)for(let i=0;i<Q;i++){
 let V=costs.map(()=>[0,0,0]);
 for(let l=0;l<Q;l++){
  const valid=[0,1,2].map(k=>gcd((i+l)*S+2*k,Q)===1);
  if(!valid.some(Boolean))break;
  V=V.map((w,c)=>valid.map((ok,k)=>ok?
   Math.min(...w.map((v,j)=>v+(l?costs[c](k,j):0))):Infinity));
  for(let c=0;c<3;c++)best[c][l+1]=Math.min(best[c][l+1]??Infinity,...V[c]);
  if(l===83)longest.push([S,i]);
 }
}
if(best[0].length-1!==84||best.map(x=>x[84]).join()!=="48,64,6"
  ||JSON.stringify(longest)!=="[[31,99],[74,28]]")throw Error("extremal windows");
const budget=Array.from({length:7},(_,b)=>best[2].findLastIndex(x=>x<=b));
if(budget.join()!=="35,41,76,76,80,80,84")throw Error("jump budgets");
```

The middle cost is measured in half-offset units. The two extremal windows are reflections of the same wheel pattern. None of the three costs alone retains the entire marked drift path. A weighted dynamic program is needed when switches of different sizes face different restrictions.
