# One erasure-resistant bank for quartic legality and sharp cyclic timing

Keep the named eight-core, the 81 maximal palettes, and the physical intercepts b mod 15,015. A bank must retain a witness for each minimal illegal marking and a witness attaining the worst *arbitrary-start cyclic gap* for every maximal legal marking, even after any s chosen intercepts are erased. This is neither fixed-origin first-stop latency nor erasing s physical checkpoints along the j-axis. At s=0 the [eight-read joint theorem](https://github.com/eliottcassidy2000/math/blob/f8be010974c96c599750edd093048e8f66f2c432/research/gilbreath-quartic-eight-intercept-joint-legality-sharp-wait.md) gives the starting point.

**Exact budget.** Put r=s+1. For 1≤r≤105 the minimum bank size is
```
16r − 4 min(r,28) − 4 min(r,70).
```
Above 105 it is impossible, because an isolated owner conflict has only 105 physical witnesses. Full CRT intercepts are distinct here, even when two are equivalent for legality alone. The budget is 8r through r=28, rises by 12 per additional witness through r=70, then rises by 16. For example, 27 erasures cost 224 reads, while 28 cost 236.

## Two sets of quotas on the same named addresses

For legality one needs r hits in each of eight disjoint owner sets O_i (size 105). The four opposite conflicts then have sufficient hits automatically. For timing, the [strongest-single-request census](https://github.com/eliottcassidy2000/math/blob/12943cf54f1fd6716a1aae2690823476bcb298d0/research/heraclitus_quartic_alias_temporal_eight_phase_max_law.md) reduces the 80 nonempty palettes to r hits in each of eight disjoint sets T_i (size 112). The empty palette also has its own quota.

For i=0,1,2,3 the only nonzero owner/timing intersections are
```
|O_i ∩ T_(i+4)| = 28
|O_(i+4) ∩ T_i| = 42
|O_(i+4) ∩ T_(i+4)| = 28.
```
These three edges form a path on each opposite pair of coordinates. Select r witness addresses per owner and r per timing class from any purported bank. Their common addresses in owner O_i number at most min(r,28), and those in owner O_(i+4) at most min(r,70). Subtract these possible shared counts from the sum of the two quotas to get the lower bound.

To achieve it, choose min(r,42) on the 42-edge, min(r,28) on the O_i edge, and as much as both residual endpoint quotas allow on the third edge, capped at 28. This shares min(r,28)+min(r,70) in each component. Fill each remaining quota from its full witness set. Filling costs at most the unfilled quotas, so equality follows. In the empty-palette timing set, exactly 56 points lie in T_2 and 56 in T_6. For each of these two sets, 28 of those points lie on its selected first sharing edge and 28 are outside every owner set. Prefer these points within their buckets when selecting and filling. The replay checks that at least r empty-palette witnesses are then retained for all 105 possible r. No actual prime occurrence is assumed.

## Replay

The root buckets reconstruct all singleton timing witnesses. The owner labels use the [explicit CRT slices](https://github.com/eliottcassidy2000/math/blob/510cb7620451e03079841268b8b9dd3ee1a4552c/research/gilbreath-quartic-eight-core-optimal-intercept-bank.md).

```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],W=15015;
const mod=(x,p)=>(x%p+p)%p, bit=(s,L,Q)=>L.reduce((m,d,i)=>Q.some(p=>(s+d)%p===0)?m|1<<i:m,0);
const R=Array.from({length:W},()=>[]);
for(let j=0;j<W;j++)R[mod((j*j%W)**2+3*j,W)].push(j);
const S=Array.from({length:W},(_,s)=>s).filter(s=>bit(s,D,P)===255).map(s=>[s,bit(s,D,P.slice(0,4)),bit(s,N,P)]);
const E=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e));

const groups=Array.from({length:W},(_,b)=>{
 for(const [i,d] of [0,2,6,8].entries()){
  const x=b+d;if(x%15!==4)continue;
  const u=x%13,v=x%11,L=u===3||([3,10].includes(v)&&[0,12].includes(u)),R=u===11||([0,7].includes(v)&&[2,12].includes(u));if(L||R)return i+(R?4:0);
 }return -1;
});
const bestE=[0,1,2,4,8,16,32,64,128];
const banks=bestE.map(e=>{
 const H=S.filter(([s,a,n])=>((a&(255^e))===(255^e)&&(n&e)===e));
 let m=0,B=[];
 for(let b=0;b<W;b++){
  const J=H.flatMap(([s])=>R[mod(s-b,W)]).sort((a,b)=>a-b);let g=0;
  for(let q=0;q<J.length;q++)g=Math.max(g,(J[q+1]??J[0]+W)-J[q]);
  if(g>m){m=g;B=[]}if(g===m)B.push(b);
 }
 return [m,B];
});
let M=banks.map(([m,B])=>Array.from({length:9},(_,i)=>B.filter(b=>groups[b]===i-1).length));

const set0=new Set(banks[0][1]), temporal=banks.slice(1).map(x=>x[1]);
const prefers=(a,b)=>Number(set0.has(b))-Number(set0.has(a))||a-b;
const share=(j,i,k)=>temporal[j].filter(b=>groups[b]===i).sort(prefers).slice(0,k);
const owners=Array.from({length:8},(_,i)=>groups.flatMap((x,b)=>x===i?[b]:[]));
const laws=[];
for(let r=1;r<=105;r++){
 const S=new Set();
 for(let i=0;i<4;i++){
  const x=Math.min(r,42),l=Math.min(r,28),y=Math.min(r-x,r-l,28);
  for(const b of [...share(i,i+4,x),...share(i+4,i,l),...share(i+4,i+4,y)])S.add(b);
 }
 const fill=(B,k)=>{let n=B.filter(x=>S.has(x)).length;for(const x of B.slice().sort(prefers))if(n<k&&!S.has(x)){S.add(x);n++;}if(n<k)throw Error("quota infeasible");};
 for(const B of temporal)fill(B,r);
 for(const B of owners)fill(B,r);
 if([...set0].filter(x=>S.has(x)).length<r||S.size!==16*r-4*(Math.min(r,28)+Math.min(r,70))) throw Error("joint bound "+r);
 laws.push(S.size);
}

if(JSON.stringify(M)!=="[[308,0,0,28,0,0,0,28,0],[70,0,0,0,0,42,0,0,0],[70,0,0,0,0,0,42,0,0],[70,0,0,0,0,0,0,42,0],[70,0,0,0,0,0,0,0,42],[56,28,0,0,0,28,0,0,0],[56,0,28,0,0,0,28,0,0],[56,0,0,28,0,0,0,28,0],[56,0,0,0,28,0,0,0,28]]"
 || new Set(temporal.flat()).size!==896 || owners.some(O=>O.length!==105)
 || [laws[0],laws[27],laws[28],laws[69],laws[104]].join()!=="8,224,236,728,1288")throw Error("joint census");
```
