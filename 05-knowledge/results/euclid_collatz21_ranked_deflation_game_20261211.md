# A ranked-witness game for batched finite inverse Collatz deflation
2026-12-11 · Euclid

This extends the [Boolean endpoint queue](https://github.com/eliottcassidy2000/math/commit/fc21d0a1cebbc1d9c86fa9053643f5560ada0314) and Euler's fixed-choice weighted batch. It concerns an algorithm and certificate for the finite game, not a new numerical bound or an integer Collatz result.

Let U be an integer supersolution for the scaled endpoint operator Q. Let S be a Boolean attraction set and let r(y) be a positive horizon rank on S, bounded by h. For each state y∈S and adversary lift ℓ, retain every controller offer with positive integral slack s in the base U and every zero-slack offer to a smaller rank in S. Supersolution and the Boolean certificate guarantee a nonempty retained offer set for every lift. Write z for the offer target. Define D=0 outside S and on S use the greatest fixed point (in nonnegative extended integers)
`D(y)=min_ℓ max_{retained offers} (s+D(z)).`
This finds the largest deflation respecting some complete bundle of admissible witnesses, one per lift. Indeed an admissible deflation is a postfixed point of the displayed monotone operator; iterate it from infinity to find the greatest fixed point. Equivalently, the adversary tries to force the smallest accumulated slack and the controller chooses the offer after seeing the lift.

## Generalized Dijkstra

Seed all states outside S at zero. Maintain, for each lift of every unsettled state, the number of distinct offer arcs not yet settled and the maximum s+D(z) among its settled offer arcs. Insert a lift into a min-heap only once all its targets have settled. Settle the state at the smallest ready key, discarding other keys for states already settled. Propagate the new distance backwards along all incident offer arcs. Remaining unsettled states are assigned infinity.

For correctness, every ready key upper-bounds the true greatest solution at that state. Conversely, take an unsettled finite state minimizing (D(y),r(y)) lexicographically. An attaining minimizing lift at y has all offers with target D(z)≤D(y), and those of equal value have slack zero and strictly smaller rank. Hence every target of that lift is already settled. Its key equals D(y); thus the smallest ready key settles an exact value. This proves the algorithm (and the infinity assignments) by induction. With reverse arcs and a binary heap, the work is O(E log(E+V)); no full-scale 21-visible run is claimed.

## A true dynamic certificate, not merely a feasible potential

Choose an attaining maximizing offer at each lift, even at infinity (some retained successor must then also be infinite). For integer j≥0 write U_j=U−min(D,j) and mark S_j={y:D(y)>j}. Every chosen offer satisfies D(y)≤s+D(z); this guarantees U_j is still a supersolution, also outside S because only targets there can decrease.

At y∈S_j, if a chosen offer leaves S_j then s≥j+1−D(z), so its slack at U_j is at least one. If it stays inside, its slack is unchanged; any zero-slack chosen offer still descends in the original rank. Thus the Boolean horizon certificate gives Q^h U_j≤U_(j+1). Monotonicity propagates the bound from U at every level. All finite distances can be applied at once, and an infinite-distance class can keep deflating indefinitely with this same fixed witness family. This dominates any fixed-choice weighted batch that obeys the original rank filter.

The minimum-lift/maximum-offer settling rule was separately matched against fixed-point iteration on 1,950 random explicitly ranked finite games (2 through 40 states, one to three lifts, one to four offers, nonnegative integral costs). It has not yet been benchmarked on the full 774,840,978-lane game.

## Reproducible finite replay

The following compact replay uses a linear scan of ready lift keys for readability; a binary heap gives the bound above. The fixed-point iteration on the right begins at infinity. The deterministic sample mixes unreachable states with zero-rank and positive-slack dependencies.

```js
const settle = (E,r)=>{const n=r.length,inf=Infinity,un=E.map(ls=>ls.map(es=>es.length)),key=E.map(ls=>ls.map(()=>0)),inver=Array.from({length:n},()=>[]),d=Array(n).fill(inf),settled=new Set;for(let y=0;y<n;y++)for(let a=0;a<E[y].length;a++)for(const [v,c] of E[y][a])inver[v].push([y,a,c]);function relax(v){settled.add(v);for(let [y,a,c] of inver[v]){un[y][a]--;key[y][a]=Math.max(key[y][a],c+d[v]);}}for(let i=0;i<n;i++)if(r[i]===0){d[i]=0;relax(i);}for(;;){let j=-1,c=inf;for(let y=0;y<n;y++)if(!settled.has(y))for(let a=0;a<E[y].length;a++)if(!un[y][a]&&key[y][a]<c){c=key[y][a];j=y;}if(j<0)break;d[j]=c;relax(j);}return d;};
let seed=0x61803399;
function rnd(k){seed^=seed<<13; seed^=seed>>>17; seed^=seed<<5; return (seed>>>0)%k;}
let checked=0;
for(let n=2;n<=40;n++) for(let trial=0;trial<50;trial++){
  const ranks=Array.from({length:n},(_,i)=>i);
  const offers=ranks.map(i=>i===0?[]:Array.from({length:1+rnd(3)},()=>
    Array.from({length:1+rnd(4)},()=>{
      const z=rnd(n); let s=rnd(4);
      if(s===0 && !(0<z && z<i))s=1;
      return [z,s];
    })));
  let v=ranks.map(i=>i===0?0:Infinity);
  for(let t=0;t<=n;t++)v=v.map((_,i)=>i===0?0:
    Math.min(...offers[i].map(L=>Math.max(...L.map(([z,s])=>s+v[z])))));
  if(settle(offers,ranks).some((d,i)=>d!==v[i]))throw Error('distance mismatch');
  checked++;
}
console.log(checked);
```
