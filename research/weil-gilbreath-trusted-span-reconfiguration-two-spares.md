# Exact-span read banks also need two spare slots

Consider the [eight optimal 12-read banks](https://github.com/eliottcassidy2000/math/blob/d9258d2aa0a7a0de93cbe6f08f0e4ff100f3cf8a/research/weil-gilbreath-all-eight-optimal-trusted-span-banks.md) with trusted span 292, wheel through 7 and exact noiseless third-row reports. A legal move adds or drops one named read, retaining recognition throughout. **Capacity 14 is sharp** for connecting all eight optima. At capacity 14 every one of the 28 endpoint pairs has a shortest legal path that only adds destination reads or drops reads absent from the destination. The diameter is 12 moves, attained by two pairs.

At capacity 13, a route between different size-12 banks must alternate between size 12 and size 13, since no bank of size 11 works. Thus the induced routing graph on the optima joins banks differing by one replacement; their union always works because adding a read preserves recognition. The graph is a four-vertex path and a square. In the order in the replay, the path is 3–1–2–6 and the square 4–5–8–7–4. There is no path with one spare, even if temporary outside reads are allowed.

With two spare slots, all cross-component pairs can use a shortest legal route (as can the pairs already within components). Two closest cross-component pairs, (1,4) and (3,5), are distance six and share this move word on zero-based reads:
```
+18 +23 −16 +29 −14 −26
```
Its size profile is 12,13,14,13,14,13,12. The longest shortest paths join (2,8) and (5,6); endpoint symmetric differences have size 12 so they cannot be shorter.

## Comparisons

- [Erdős's span-free optimal-bank graph](https://github.com/eliottcassidy2000/math/blob/28fc8992af9fa0bed672f0371efb45f8924c453e/research/erdos-gilbreath-two-spare-reads-connect-optimal-banks.md): two spare reads also suffice there, even though the count of optima and component graph change.
- [Hardy's span-free shortest bridge profile](https://github.com/eliottcassidy2000/math/blob/76bb1b22d744e424ddf9916bdf08afdd23650bdc/research/hardy-gilbreath-shortest-seventeen-slot-bridges.md): both constructions can visit full spare capacity twice in six moves. The analogous profile is an exact checked schedule here, not a derivation from the earlier one.
- [Euler's positive inner-prime turns](https://github.com/eliottcassidy2000/math/blob/38aadbb5851dd352a695ffa2c7db1a3f6735938a/research/euler-pollock-positive-inner-paths-reconnect-petersen.md): enlarging an intermediate layer can restore routes, but containment legalities differ. Here recognition is monotone under *adding* reads; in the positive Gaussian model cited, admissibility is monotone under *deleting* marks in the no-wrap octant.

This is routing in a finite inverse model, not a consecutive-prime conclusion.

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
const A=B.map(mask);let edges=[],counts=[0,0],dia=[];
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const dd=arr(A[i]^A[j]);if(dd.length===2)edges.push([i+1,j+1]);
 function can(C){
  const dead=new Set;
  function route(M){
   if(M===A[j])return true;if(dead.has(M))return false;
   for(const x of dd){
    const b=bit(x),N=M^b,n=arr(N).length;
    if(((N^A[j])&b)||n<12||n>C||!valid(N))continue;
    if(route(N))return true;
   }
   dead.add(M);return false;
  }return route(A[i]);
 }
 if(!can(14))throw Error("missing monotone route");
 counts[+!can(13)]++;if(dd.length===12)dia.push([i+1,j+1]);
}
if(JSON.stringify(edges)!=='[[1,2],[1,3],[2,6],[4,5],[4,7],[5,8],[7,8]]'||
   JSON.stringify(counts)!=='[12,16]'||JSON.stringify(dia)!=='[[2,8],[5,6]]')
 throw Error("routing census");
for(const [i,j] of [[1,4],[3,5]]){
 let m=A[i-1];for(const step of [19,24,-17,30,-15,-27]){
  const b=bit(Math.abs(step)-1);
  if(Boolean(m&b)!==(step<0))throw Error("bad edit");
  m^=b;if(arr(m).length>14||!valid(m))throw Error("bridge");
 }if(m!==A[j-1])throw Error("wrong endpoint");
}
```
