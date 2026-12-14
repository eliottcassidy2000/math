# A cap on the fold drivers gives an exact two-stage reset cost

[Matched suffix reset and prefix charge](https://github.com/eliottcassidy2000/abstract-structures/commit/68d3aa20da2ceb4329323fbdf82e0caf42173752) · [Nonlinear sorting law](https://github.com/eliottcassidy2000/math/commit/b8e519d34976c7d3b8487864be9f4e258a8013f6).

For deficit d≥0 the universal possible height set is I_d={d mod 2,d mod 2+2,…,d}. One shared driver e acts as h↦|h−e|. Suppose the drivers are selectable nonnegative integers but each is at most C, with C≥1. Define
```
q = max(0,ceil((d−2C)/C)),    D=d−qC.
```
The exact shortest reset word, measured in folds, has length
```
q + ceil(log₂(floor(D/2)+1)).
```
The first stage uses q copies of C. The second chooses the midpoint of the current interval endpoints until a singleton remains. If C=0, no non-singleton resets.

## Why no other initial folds can save a step

The set at every stage is a step-two interval. If it starts at 0 or 1 and ends at b>2C, applying any allowed driver preserves its property of starting at 0 or 1. Indeed an allowed driver lies between the endpoints, except for the identity driver e=0 below a lower endpoint of 1. When it lies inside, the new lowest height is the resulting parity. The upper endpoint falls by at most C, since the old upper endpoint b itself maps to b−e≥b−C. Therefore during the first q folds no prefix can reset: before each of those folds its upper endpoint exceeds 2C and its lower endpoint is at most one. After q folds its number of points is at least floor(D/2)+1, since the upper endpoint is at least D and the lower endpoint equals its parity. Every later fold has at most two preimages per point. These facts give the displayed lower bound.

Conversely applying C during the initial stage gives upper endpoint exactly b−C whenever b>2C. After q folds the upper endpoint is D≤2C, and the lower endpoint is D mod 2. Their midpoint is an integer at most C, since an odd D is at most 2C−1. Every midpoint fold keeps the next upper endpoint no larger than C, so remains legal. Each uses exactly the optimal halving of the current number of points. This proves the upper bound, including q=0 and singleton inputs.

## An additional obstruction for a fixed physical suffix

For an actual step-two interval I and a driver e, the exact number of lost distinct heights is
```
min(number of h in I with h<e, number of h in I with h>e).
```
The reason is exact pairing by h↦2e−h on the shorter side: the nearest entries to e on both sides have the same distance, and each side then advances in steps of two. Any entry equal to e stays unpaired. Thus a nonnegative physical suffix e₁,…,e_r cannot erase I_d unless
```
sum_i ceil(e_i/2) ≥ floor(d/2).
```
Each lower side has at most ceil(e_i/2) nonnegative integers of its single parity. This can reject a long suffix built mostly from zero and small drivers even if its length passes the unconstrained logarithmic bound. The exact loss can be calculated from the current endpoints; summing the coarse caps is only a necessary condition. Neither result assumes drivers can be selected in an actual prime difference array, nor that every entrance height is realized by the two given prefixes.

Replay: breadth-first search for 360 pairs (deficit, cap) independently checks the reset cost and the exact loss at explored transitions.
```js
let checks=0;
for(let d=0;d<=35;d++)for(let C=1;C<=10;C++){
 const start=Array.from({length:Math.floor(d/2)+1},(_,i)=>d%2+2*i);
 const queue=[[start,0]],seen=new Set([start.join(',')]);let opt=-1;
 for(let j=0;j<queue.length;j++){
   const [s,len]=queue[j];if(s.length===1){opt=len;break;}
   for(let e=0;e<=C;e++){
     const t=[...new Set(s.map(x=>Math.abs(x-e)))].sort((a,b)=>a-b),key=t.join(',');
     const loss=Math.min(s.filter(x=>x<e).length,s.filter(x=>x>e).length);
     if(s.length-t.length!==loss||loss>Math.ceil(e/2))throw Error('loss');
     if(!seen.has(key)){seen.add(key);queue.push([t,len+1]);}
   }
 }
 const q=Math.max(0,Math.ceil((d-2*C)/C)),D=d-q*C;
 if(opt!==q+Math.ceil(Math.log2(Math.floor(D/2)+1)))throw Error('reset');
 checks++;
}
console.log(checks);
```
