# Exact-span bridges: schedules, not just existence

Use the [eight 12-read optima and capacity 14](https://github.com/eliottcassidy2000/math/blob/d24163840b996b6e94503253fc2007ba1c626e18/research/weil-gilbreath-trusted-span-reconfiguration-two-spares.md) in the trusted-span 292, cap-ten, 7-wheel model. For the two closest cross-component pairs, (1,4) and (3,5), the same eight shortest schedules work. Their two patterns are (the two initial additions may be swapped, and so may the two final deletions):
```
+18 +23 −16 +29 −14 −26
+23 +29 −26 +18 −14 −16
```
All have profile 12,13,14,13,14,13,12. This is an exact-span counterpart to the [span-free checked bridge rule](https://github.com/eliottcassidy2000/math/blob/c8c4ae32586a4c16e9b75e3a6c8ebb78eef553ec/research/gilbreath-bridge-precedence-needs-no-early-return.md), with **8** schedules per closest pair rather than 16. Abstract precedence alone is not the test here: every intermediate set must replay.

Across all 28 unordered endpoint pairs, taking the direction from the lower label to the higher, there are **6,446** shortest schedules at capacity 14. For 12 pairs a shortest schedule needs no visit to size 14; for 14 pairs the minimum is two visits; for the remaining pairs (6,7) and (6,8) it is three. The latter pairs have 20 and 140 shortest schedules respectively. This count is for shortest schedules only.

If length is unrestricted, exactly two full-capacity visits suffice and are necessary for *every* cross-component pair. Sufficiency: walk within each one-spare component to the closest bridge, cross by either displayed schedule, and continue in the second component. Necessity: a single visit to a size-14 bank would have a last size-12 bank before and a first size-12 bank after it, in different components. With no other size-14 visit and no intervening size-12 bank, these two are each contained in that same size-14 bank. But cross-component banks differ in at least six coordinates, so their union has size at least 15. Thus (6,7) and (6,8) can trade distance for one fewer visit to full capacity.

The [span-window calculation](https://github.com/eliottcassidy2000/math/blob/d8899fb891b860a0f524138c96a2a61b2d005a0c/research/erdos-gilbreath-optimal-twelve-banks-span-windows.md) supplies a distinct restriction: a true membership bit for spans 285 through 293 retains only banks 1 and 3. These are joined by one replacement, hence one spare suffices there, by monotonicity under adding reads. Enlarging the input class in this particular way removes the disconnected component of optimal banks rather than making a bridge between components. As with [the projected finite erasure hypergraph](https://github.com/eliottcassidy2000/abstract-structures/blob/0bbb217449d9d2d9efc1a210d47257c568e6ffa4/concepts/local-update-global-read/gilbreath-cap-ten-erasure-hypergraph-through-seven.md), counting surviving objects and preserving transitions between them are different questions. All conclusions are wheel-model results.

```js
const B=[[1,10,12,14,15,16,26,28,31,34,38,42],[1,10,12,14,15,16,26,30,31,34,38,42],[1,10,12,14,16,19,26,28,31,34,38,42],[1,10,12,15,18,23,28,29,31,34,38,42],[1,10,12,18,19,23,28,29,31,34,38,42],[2,10,12,14,15,16,26,30,31,34,38,42],[2,10,12,15,18,23,28,29,31,34,38,42],[2,10,12,18,19,23,28,29,31,34,38,42]], W=[3,3,3,2,1,1,0,0,0,0,1,1,2,1,0,0,0,0,1,0,0,0,0,3,3,3,3,3,3,0,0,3,3,3,3,0,3,3,0,0,0,0,3];
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const T=Array.from({length:216},(_,t)=>Array.from({length:6},(_,x)=>D(D(D([t/36|0,(t/6|0)%6,t%6,x])))[0]));
const bit=i=>1n<<BigInt(i),mask=h=>h.reduce((m,x)=>m|bit(x),0n);
const arr=M=>W.flatMap((_,i)=>M&bit(i)?[i]:[]), cache=new Map();
function valid(M){
 if(cache.has(M))return cache.get(M);
 const Q=W.map((_,i)=>!!(M&bit(i))), dead=Array.from({length:47},()=>new Set);
 function bad(l,s,t,a,b,c,e){
  if(l===46)return e;
  const key=((((s*216+t)*8+a)*32+b)*128+c)*2+(+e);
  if(dead[l].has(key))return false;
  for(let x=1;x<=5;x++){
   const m=l>=3&&T[t][x]!==W[l-3];if(m&&Q[l-3])continue;
   const z=s+2*x,r=45-l;
   if(z+10*r<292||z+2*r>292)continue;
   const u=a|1<<(z%3),v=b|1<<(z%5),w=c|1<<(z%7);
   if(u===7||v===31||w===127)continue;
   if(bad(l+1,z,(6*t+x)%216,u,v,w,e||m))return true;
  }
  dead[l].add(key);return false;
 }
 const ok=!bad(0,0,0,1,1,1,false);cache.set(M,ok);return ok;
}

const A=B.map(mask), out=[];
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const dd=arr(A[i]^A[j]);let ct=0,min=Infinity,profiles={};
 function go(M,visits,sz){
  if(M===A[j]){ct++;min=Math.min(min,visits);profiles[sz]=(profiles[sz]??0)+1;return;}
  for(const x of dd){
   const b=bit(x),N=M^b,n=arr(N).length;
   if(((N^A[j])&b)||n<12||n>14||!valid(N))continue;
   go(N,visits+ +(n===14),sz+String.fromCharCode(65+n-12));
  }
 }
 go(A[i],0,"A");out.push([i+1,j+1,ct,min,profiles]);
}
const h=[0,0,0,0];for(const x of out)h[x[3]]++;
const bridge=out.filter(([i,j])=>i===1&&j===4||i===3&&j===5);
if(out.reduce((s,x)=>s+x[2],0)!==6446||String(h)!=="12,0,14,2"||
 bridge.some(x=>x[2]!==8||x[4].ABCBCBA!==8))throw Error("schedule census");
```
