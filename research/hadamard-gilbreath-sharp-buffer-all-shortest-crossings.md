# All shortest 17-slot bridges across the hard Gilbreath island

[Littlewood's 17-slot bridge](https://github.com/eliottcassidy2000/math/blob/4d8e7c625e631e66548dd3eed061425203b84c34/research/littlewood-gilbreath-optimal-pin-bank-reconfiguration-cubes.md) uses six additions/deletions to move between the 11-bank island and the 16-bank cube with last swap 38↔39. The minimum is six operations at cap 17. There are exactly **six endpoint pairs** at this distance and **16 schedules per pair**, hence 96 directed bridges from the island to this cube. All use the same three additions {25,28,37} and deletions {27,30,31}.

Once those six endpoints are marked, the complete legality rule for a shortest schedule is:

- add both 25 and 28 before dropping either 27 or 30;
- add 37 before dropping 31;
- never hold more than 17 reads, and do not return to 15 reads before the destination.

The early-return clause is necessary: precedence and the cap alone admit 24 schedules per pair, eight of which complete the entire singleton swap first or last and encounter an invalid 15-read bank. [Independent check](https://github.com/eliottcassidy2000/math/blob/c8c4ae32586a4c16e9b75e3a6c8ebb78eef553ec/research/gilbreath-bridge-precedence-needs-no-early-return.md).

In particular the intermediate in the first bridge is not compulsory. Across the six pairs there are 24 legal middle banks of size 16 on the shortest routes, four per pair (a middle bank is at replacement distance one from both endpoints).

## Proof and replay

Use the complete ordered list B and the checked wheel-seven inverse walk linked in the source. The gap between the two components is three replacements, so any length-six add/drop path cannot move an address common to the endpoints or add anything outside their union. All six endpoint pairs, indexed from zero in B, are (2,28),(5,33),(6,34),(8,40),(9,31),(10,37). The exact legal middle banks are obtained by adding {25,28} and dropping one of {27,30}, or adding {25,37} or {28,37} and dropping 31. The four choices are independent of which of the six shared endpoint cores is present. These generate all schedules under the two precedence rules and the cap: the first two steps must be additions; the third must be one of the allowed deletions; the fourth must be the last addition; the final two deletions may be swapped.

For an independent replay, load B from Littlewood's graph check and `walk` from the linked exact fifteen-pin inverse. Test all short schedules by the recursion below. Adding preserves validity, so only deletion steps require calling the inverse walk. A returned nonzero mismatch support is a rival.
```js
const D=(a,b)=>a.filter(x=>!b.includes(x));
const counts=[], mid=new Set(), cache=new Map();
function ok(v){
 const key=v.slice().sort((a,b)=>a-b).join();
 if(!cache.has(key)){
  const w=walk({pins:Array.from({length:43},(_,i)=>v.includes(i))},43,2e7,true);
  if(w.capped)throw Error("incomplete inverse");
  cache.set(key,w.S.length===0);
 }
 return cache.get(key);
}
for(let i=0;i<11;i++)for(let j=27;j<43;j++){
 const A=B[i], Z=B[j];
 if(D(A,Z).length!==3)continue;
 let n=0;
 function step(V,plus,minus,trace){
  if(!plus.length&&!minus.length){
   n++;
   for(const w of trace)if(w.length===16&&D(A,w).length===1&&D(Z,w).length===1)
      mid.add(w.slice().sort((a,b)=>a-b).join());
   return;
  }
  if(V.length<17)for(const x of plus){
   const w=[...V,x];step(w,plus.filter(y=>y!==x),minus,[...trace,w]);
  }
  if(V.length>15)for(const x of minus){
   const w=V.filter(y=>y!==x);
   if(ok(w))step(w,plus,minus.filter(y=>y!==x),[...trace,w]);
  }
 }
 step(A,D(Z,A),D(A,Z),[]);
 counts.push([i,j,n]);
}
if(JSON.stringify(counts)!=="[[2,28,16],[5,33,16],[6,34,16],[8,40,16],[9,31,16],[10,37,16]]"
 || mid.size!==24)throw Error("bridge census");
```

The path preserves the named test at every step and makes no use of a consecutive-prime realization. As with the outer Gaussian odd graph, the fixed-cardinality disconnect and the existence of a legal expanded route are different measurements.
