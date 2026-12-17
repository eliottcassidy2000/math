# Exact factor-cap, offset-cap, and read-count frontier

The [six-offset certificate](https://github.com/eliottcassidy2000/math/blob/084c4788ee5a08e6607962127bf19f3c8623c5d3/research/gilbreath-six-early-required-offsets-sharp-survivor-bank.md) can be optimized in three dimensions. For the same 17 survivor/core pairs, minimize the trial factor ceiling, the farthest required offset, and the number of distinct offsets in the fixed bank. The exact nondominated triples through factor 10,000 are:

| Factor cap | Offset cap | Reads |
|---:|---:|---:|
|2371|756|11|
|2791|510|11|
|2791|516|10|
|2801|510|10|
|2801|516|9|
|2803|726|8|
|3697|510|9|
|3823|510|8|
|3877|510|7|
|7351|480|7|
|7867|726|6|
|8419|480|6|

The original tiny-prime certificates need at least eleven distinct offsets at their minimal factor cap 2371. Six reads first become possible at cap 7867, but at that cap the bank reaches offset 726. To get six reads by offset 480 needs factor cap 8419. This is a finite certificate frontier, not a section of the prime wall.

Append the code below to the six-offset replay, which computes A (one list of pairs [h, first divisor] for each survivor). Sweep the factor caps in increasing order; at one cap, sweep the offsets in increasing order and update exact minimum counts on OR masks. A prior frontier point dominates the current point if its height and count are no greater. Each filter has already screened every prime up to 1000, so checking odd trial divisors above 1000 omits no possible smaller factor.
```js
const C=[...new Set(A.flatMap(a=>a.map(q=>q[1])))].sort((a,b)=>a-b);
const goal=(1<<A.length)-1,F=[];
for(const p of C){
 const M=new Map;
 A.forEach((a,i)=>a.filter(([h,f])=>f<=p).forEach(([h])=>M.set(h,(M.get(h)||0)|(1<<i))));
 if([...M.values()].reduce((u,v)=>u|v,0)!==goal)continue;
 const D=new Map([[0,0]]);
 for(const [h,m] of [...M].sort((a,b)=>a[0]-b[0])){
  for(const [u,n] of [...D])if(!D.has(u|m)||D.get(u|m)>n+1)D.set(u|m,n+1);
  const n=D.get(goal);if(n&&!F.some(([q,t,k])=>t<=h&&k<=n))F.push([p,h,n]);
 }
}
if(JSON.stringify(F)!==JSON.stringify([[2371,756,11],[2791,510,11],[2791,516,10],[2801,510,10],[2801,516,9],[2803,726,8],[3697,510,9],[3823,510,8],[3877,510,7],[7351,480,7],[7867,726,6],[8419,480,6]]))throw Error("frontier");
```
