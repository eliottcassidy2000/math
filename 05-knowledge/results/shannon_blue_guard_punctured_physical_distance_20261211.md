# Puncturing the 31-read marked tournament banks changes the optimal physical core

Shannon · 2026-12-11

In the seven reduced cores supporting a full rank-five connected-circuit bank with at most two guards, the cheapest physical tournament for **one adversarially wrong circuit read** uses **52 vertices and nine reads**. The best Petersen board needs **54 vertices** at that task. For two errors the costs are **64 vs 66**. For six or seven errors the full **90-vertex Petersen** cost is unavoidable in this family. This compares puncturings of the already classified full 31-word banks; it is not a census of arbitrary partially connected banks, other cores, or other statistics.

## Chord erasures are affine flats

Fix the five-dimensional binary subspace W of the cycle space such that each of its 31 nonzero words is one connected cycle after lifting. Each input is a character on W (an element of its linear dual); the circuit outputs are its bit values on the retained words. All characters are realizable because arbitrary link signs are permitted. The full code is the binary simplex code of distance 16. For any given physical board, taking every induced circuit in W can only improve distance.

For an un-subdivided nonloop edge e=uv let a and b be one of the other incident half-edges at u and v, respectively. The edge masks are evaluated in W, with the two half-edges of a loop sharing a bit. Conditional on e=0, conservation at either endpoint forces its other two incident half-edges to agree; the endpoint is used iff that bit is 1. So precisely the words with e=0,a=b=1 are lost to this potential chord. This set is empty or an affine flat of codimension at most three. If it is nonempty, it has at least four words, all evaluated as 1 by the same nonzero character a. Thus leaving *any* genuinely forced chord un-subdivided drops the distance to at most 12, regardless of how other chords are handled. This explains why no cost savings are possible for distances 13–16.

Given a set S of un-subdivided edges, let R be the union of these affine flats. The exact distance is 16 minus the maximum, over nonzero characters, of the number of words of R read as 1. Loops need two internal vertices for simplicity. Parallel classes allow at most one un-subdivided edge. All other subdivisions can be taken to have exactly one internal vertex: adding more brings no additional circuit reads. Per [Hardy's physical ledger](hardy_blue_two_guard_exact_physical_order_20261211.md), a cubic core with n junctions has physical cost 3n + 6 per loop + 4 per subdivided nonloop edge in these minimal stretches. These observations are sufficient as well as necessary on each given core.

## Exact cost envelope

Entries list the minimum host order over the labeled eligible kernels in each core, for distance at least the indicated value. Core indexing follows Hardy's ledger.

| core | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13–16 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Petersen | 30 | 30 | 54 | 54 | 66 | 66 | 74 | 74 | 78 | 78 | 82 | 86 | 90 |
| 1 | 40 | 40 | 60 | 60 | 72 | 72 | 80 | 80 | 84 | 84 | 88 | 92 | 96 |
| 2 | 36 | 40 | 52 | 56 | 68 | 68 | 76 | 76 | 80 | 80 | 84 | 88 | 92 |
| 3 | 36 | 36 | 52 | 52 | 64 | 68 | 76 | 76 | 80 | 80 | 84 | 88 | 92 |
| 4 | 44 | 48 | 64 | 68 | 76 | 80 | 88 | 92 | 96 | 96 | 100 | 104 | 108 |
| 5 | 36 | 36 | 52 | 56 | 68 | 68 | 76 | 76 | 80 | 80 | 84 | 88 | 92 |
| 6 | 42 | 42 | 62 | 62 | 74 | 74 | 82 | 82 | 86 | 86 | 90 | 94 | 98 |

At distance 3, core 2 with guard masks 15,16 (numbering below) leaves edges 0,5,10,11 stretched; the nine cycle-space addresses 3,5,12,32,35,42,67,106,111 have distance 3. Nine is the absolute minimum number of binary reads for 32 inputs and one wrong bit: 32(1+8)>2^8 by disjoint radius-one balls, with shorter lengths ruled out by the same bound or padding. In Petersen a 54-vertex host also supports nine reads, but it cannot match the 52-vertex host. Thus physical size and measurement length separate.

## Replay (JavaScript)

The data carry the edge and basis order from Hardy's ledger. Every simple expansion of the given core reduces to an un-subdivided mask without degrading chord admissibility, so the mask optimization is exact. The recurrence constructs the union of lost words once for each mask; each character's 1-set is a 31-bit mask.

```js
const cores=[{"E":[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]],"B":[271,1077,2168,4681,8359,17103]},{"E":[[0,2],[3,1],[0,4],[4,5],[5,1],[4,5],[2,7],[7,3],[6,7],[8,3],[0,9],[9,6],[8,9],[6,10],[10,1],[2,11],[11,8],[10,11]],"B":[40,223,3393,5662,24925,98847,172352]},{"E":[[0,2],[3,1],[2,3],[5,1],[4,5],[0,6],[6,1],[6,7],[0,8],[8,4],[7,9],[9,3],[8,9],[4,10],[10,5],[2,11],[11,7],[10,11]],"B":[103,799,3237,5536,24592,98465,172062]},{"E":[[0,2],[3,1],[2,3],[0,4],[5,1],[0,6],[6,1],[6,7],[4,8],[8,5],[2,9],[9,7],[8,9],[4,10],[10,5],[7,11],[11,3],[10,11]],"B":[103,799,3233,5385,24607,98469,172200]},{"E":[[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[9,5],[8,9],[2,10],[10,6],[4,11],[11,9],[10,11]],"B":[217,365,1543,6675,24615,100377,172042]},{"E":[[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[4,9],[8,9],[2,10],[10,6],[9,11],[11,5],[10,11]],"B":[217,365,1543,6666,24615,100377,174090]},{"E":[[1,1],[3,0],[0,5],[5,2],[2,6],[0,7],[7,4],[6,7],[2,8],[8,3],[4,9],[9,1],[8,9],[4,10],[10,5],[6,11],[11,3],[10,11]],"B":[1,188,782,5484,24676,98334,172156]}];
const compute=(cores)=>{
const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24)};
return cores.map(({E,B},k)=>{
const words=Array.from({length:1<<B.length},(_,x)=>B.reduce((s,e,j)=>s^((x>>j&1)?e:0),0));
const info=words.map(w=>{
let V=0;E.forEach(([u,v],i)=>{if(w>>i&1)V|=(1<<u)|(1<<v)});
let seen=V&-V,old;do{old=seen;E.forEach(([u,v],i)=>{if((w>>i&1)&&(((1<<u)|(1<<v))&seen))seen|=(1<<u)|(1<<v)})}while(old!==seen);
return {V,bad:seen!==V};
});
const ret=Array(17).fill(null),n=1+Math.max(...E.flat()), base=3*n+6*E.filter(([u,v])=>u===v).length,N=words.length;
const loops=new Set(E.flatMap(([u,v],i)=>u===v?[i]:[])), D=E.flatMap((_,i)=>loops.has(i)?[]:[i]), uniq=new Map(), pairs=[];
D.forEach((i,j)=>{const key=E[i].slice().sort((a,b)=>a-b).join();if(uniq.has(key))pairs.push((1<<uniq.get(key))|(1<<j));else uniq.set(key,j)});
for(let f=1;f<N;f++)for(let g=k===0?0:f+1;g<(k===0?1:N);g++){
if(k>0&&(f^g)<=g)continue;
const W=words.flatMap((w,x)=>x&&!(pc(x&f)%2)&&!(pc(x&g)%2)?[x]:[]);if(W.some(x=>info[x].bad))continue;
const U=Array.from({length:N},(_,u)=>W.reduce((s,x,j)=>s|((pc(u&x)%2)<<j),0)).filter(Boolean);const H=[...new Set(U)];
const M=D.map(i=>{const [u,v]=E[i],a=1<<u,b=1<<v;return W.reduce((s,x,j)=>s|(((words[x]>>i&1)===0&&!!(info[x].V&a)&&!!(info[x].V&b))<<j),0)});
const full=(1<<D.length)-1;
const unions=new Uint32Array(full+1);
for(let omit=0;omit<=full;omit++){
if(omit){const bit=omit&-omit;unions[omit]=unions[omit^bit]|M[31-Math.clz32(bit)];}
if(pairs.some(mask=>(mask&omit)===mask))continue;
const cost=base+4*(D.length-pc(omit));let d=16,removed=unions[omit];
for(const h of H)d=Math.min(d,16-pc(h&removed));
for(let j=0;j<=d;j++)if(!ret[j]||ret[j].cost>cost)ret[j]={cost,d,f,g,omitted:D.filter((i,j)=>omit>>j&1),reads:31-pc(removed)};
}
}
return ret;
});
};
const out=compute(cores);
console.log(out.map(row=>row.slice(1).map(a=>a.cost)));
const {E,B}=cores[2], witness=[3,5,12,32,35,42,67,106,111];
const pc=x=>x?1+pc(x&(x-1)):0;
let d=9, rows=new Set();
for(let u=0;u<128;u++){
  let y=witness.reduce((m,x,j)=>m|((pc(x&u)%2)<<j),0);
  rows.add(y);
  if(y)d=Math.min(d,pc(y));
}
if(rows.size!==32||d!==3||witness.some(x=>pc(x&15)%2||pc(x&16)%2))throw Error("witness");
const omit=new Set(out[2][3].omitted);
for(const x of witness){
  const z=B.reduce((s,b,j)=>s^((x>>j&1)?b:0),0);
  let used=0;
  E.forEach(([u,v],i)=>{if(z>>i&1)used|=(1<<u)|(1<<v)});
  if(E.some(([u,v],i)=>omit.has(i)&&!(z>>i&1)&&(used>>u&1)&&(used>>v&1)))throw Error("chord");
}
```
