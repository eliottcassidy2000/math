# Exact two-sided Rule 30 odd clocks through 13

This extends [Gauss's powers-of-two two-sided census](https://github.com/eliottcassidy2000/math/blob/acf078f0bf69d4d792eb942d90df9b78edab2951/05-knowledge/results/gauss_rule30_two_sided_periodic_tapes_and_walls_20261211.md) in the other direction. On the whole spatial line use the moving-frame map F(x)_i=x_i XOR (x_(i-1) OR x_(i-2)). The following are the complete lists fixed by F^d, up to spatial translation, for odd d<=13. There are no walls or other aperiodic tapes in these seven cases.

| d | Allowed windows before pruning | Surviving windows of length 2d-1 (each with one edge) | Nonzero wave: least spatial period q; left shift per F |
|---:|---:|---:|---|
|1|1|1|none|
|3|24|1|none|
|5|472|6|5; 2|
|7|7628|15|14; 4|
|9|124526|46|45; 10|
|11|2053634|1|none|
|13|33437124|144|143; 33|

The one-site zero tape is always present. The other wave in any nonempty row has exact temporal period d. The shortest lexicographic words at d=5,7,9 are respectively `00111`, `00001100101111`, and `000000100011000011101011001001010011111110111`. At d=13 the word is

`00000011100110001111101101110101011000010011101101000010010001010100110011110010010110011111101101011101110001111111001110000010010100010001101`.

Here left shift by r means x_i goes to x_(i+r). As a corollary, on a spatial ring of width W, the number fixed by a listed d is 1 if the row has no nonzero wave, and otherwise 1+q[ q divides W ]. These odd clocks do not refer to the backward spatial period of the one-sided seed.

## Exhaustive spatial graph and replay

For the first 2d bits of a window (oldest at low bit), append an extra high zero at the output address. The output bit after d steps is exactly the defect F^d(x)_i XOR x_i, since the original bit x_i would toggle this output bijectively. This depends on no outside bits. Keep the windows whose defect is zero. Each gives an edge between its 2d-1-bit prefix and suffix. Bi-infinite fixed tapes are exactly the bi-infinite paths.

Delete vertices of indegree or outdegree zero until no more remain. This loses no bi-infinite path; conversely each surviving vertex can extend forever to both sides. The reported equality between surviving edge and vertex counts forces every surviving indegree and outdegree to be one. Thus the core is a disjoint union of simple cycles, without corridors or walls. Read the least spatial words on these cycles, then compare one time update with each spatial rotation. The calculation is exact even for d=13: one packed byte per vertex holds both degrees, the original two outgoing edge flags, and the pruning/visited flags. A typed queue avoids materializing edges.

```js
function small(d){
const L=2*d-1,V=1<<L,M=V-1,N=V<<1,zmask=(N<<1)-1,H=V>>1;
const a=new Uint8Array(V),q=new Uint32Array(V);let e=0,hi=0,lo=0;
for(let w=0;w<N;w++){let x=w;for(let j=0;j<d;j++)x=(x^((x<<1)|(x<<2)))&zmask;if(x&N)continue;const u=w&M,v=w>>1,b=w>>L;a[u]=(a[u]+4)|(16<<b);a[v]++;e++;}
for(let u=0;u<V;u++)if(!(a[u]&3)||!(a[u]&12))a[u]|=64,q[hi++]=u;
while(lo<hi){const u=q[lo++],x=a[u],u0=u>>1;for(let b=0;b<2;b++){
 let v=u0|(b?H:0);
 if((x&(16<<b))&&!(a[v]&64)){--a[v];if(!(a[v]&3))a[v]|=64,q[hi++]=v;}
 v=((u<<1)&M)|b;
 if((a[v]&(16<<(u>>(L-1))))&&!(a[v]&64)){a[v]-=4;if(!(a[v]&12))a[v]|=64,q[hi++]=v;}
}}
let live=[],edges=0;for(let v=0;v<V;v++)if(!(a[v]&64)){live.push(v);edges+=(a[v]>>2)&3;}const cyc=[];
if(live.length===edges){
 for(const w of live){if(a[w]&128)continue;let s="",u=w;do{a[u]|=128;s+=(u&1);const lo=u>>1;u=((a[u]&16)&&!(a[lo]&64))?lo:lo|H;}while(u!==w);
 cyc.push([...s].map((_,i)=>s.slice(i)+s.slice(0,i)).sort()[0]);}}
return {d,e,live:live.length,edges,cyc};}
for(const d of [1,3,5,7,9,11,13]){
 const r=small(d);
 const slides=r.cyc.map(s=>{
  const q=s.length;
  const z=[...s].map((b,i)=>Number(b)^(Number(s[(i+q-1)%q])|Number(s[(i+2*q-2)%q]))).join("");
  const k=[...s].findIndex((_,i)=>z===s.slice(i)+s.slice(0,i));
  if(k<0)throw Error("non-traveling orbit");
  return [q,k,s];
 });
 console.log({...r,slides});
}
```
