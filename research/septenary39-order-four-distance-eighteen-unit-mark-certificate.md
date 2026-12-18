# A 32-cell unit-demand certificate forces nine order-four exits

The previous [four-exit trade and cover result](https://github.com/eliottcassidy2000/math/blob/d01473caf5cd65dc0c88d1d7f5d6328900735ea3/research/septenary39-four-exit-trades-and-order-four-cover.md) gives distance at least 16 for order-four relabelings of a putative balanced 39-row Fano bank B. Here that distance rises to **18**. Rather than enlarging the weighted cover search, remove four of the 36 marked cells and give all remaining cells unit weight. A compatible run then hits at most four of them. Eight exits could cover the 32 cells only by eight exact four-hit runs. That equality case has 1,288 candidates and closes in 4,313 nodes.

## Certificate

Start from the [36 cells missed by every capacity-compatible complete orbit](https://github.com/eliottcassidy2000/math/blob/93c00a4531176891a5a02fbc5bacd8c98b9be38a/research/septenary39-twelve-unmatched-at-order-four.md), with the same order-four representative, and remove zero-based cell numbers **9, 27, 335, 508**. Every remaining cell still has demand one and receives nothing from complete orbits. The maximum of four comes from enumerating individual consecutive runs compatible with the full transport matrix. Every incomplete orbit is exactly a disjoint union of such maximal runs, one per exit. Hence eight exits force an exact 32-cell partition into four-hit candidates. The replay enforces all 1,225 capacities while trying those partitions. It relaxes spacing constraints between different runs in the same orbit, so its infeasibility is sufficient.

## Replay

Use `V,desired,perms,cells` from the sevenfold setup, and `move4,I` from the earlier 36-cell certificate. Here the record array `I` in that note is the actual list of 36 cell indices, not the transport object in some later replays.

```js
const J=I.filter(k=>![9,27,335,508].includes(k));
const ix=new Map(perms.map((p,i)=>[p.join(),i]));
const g=perms.map(p=>ix.get(move4(p).join()));
const C=perms.map(cells),seen=new Set(),A=[];
for(let i=0;i<g.length;i++)if(!seen.has(i)){
 const O=[];let j=i;
 do{O.push(j);seen.add(j);j=g[j];}while(j!==i);
 for(let j=0;j<O.length;j++)for(let n=1;n<O.length;n++){
  const Y=[];for(let k=0;k<n;k++)Y.push(...C[O[(j+k)%O.length]]);
  const cap=new Uint8Array(1225);for(const k of Y)cap[k]++;
  if(cap.some((v,k)=>v>desired[k]))continue;
  const hit=J.flatMap((k,r)=>cap[k]?[r]:[]);
  if(hit.length>4)throw Error("local capacity");
  if(hit.length===4)A.push([hit.reduce((b,r)=>b|(1n<<BigInt(r)),0n),Y]);
 }
}
if(J.length!==32||A.length!==1288)throw Error("four-hit census");
const H=J.map((_,i)=>A.filter(([s])=>s>>BigInt(i)&1n));
const F=(1n<<32n)-1n,used=new Uint8Array(1225);let nodes=0;
function f(m){
 nodes++;if(m===F)throw Error("eight exits feasible");
 const R=H.filter((_,i)=>!(m>>BigInt(i)&1n)).map(a=>a.filter(([s,Y])=>
  !(s&m)&&Y.every(k=>used[k]<desired[k]))).sort((a,b)=>a.length-b.length)[0];
 for(const [s,Y] of R){
  let ok=true;for(const k of Y)if(++used[k]>desired[k])ok=false;
  if(ok)f(m|s);
  for(const k of Y)used[k]--;
 }
}
f(0n);
if(nodes!==4313)throw Error("node census "+nodes);
```

The uniform relabeling bound across orders remains ten, since the order-three and order-seven bounds are unchanged. This is a necessary condition for an unweighted balanced width-39 realization, not an existence or impossibility result for that width.
