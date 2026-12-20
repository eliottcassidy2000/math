# Nineteen separated Pascal pools buy eight units of distance

In the original twelve-input Pascal plateau require every pool to lie entirely inside raw positions 1–4 or 9–12, with rereads allowed. Let B(d) be the fewest fixed pools giving every lower-weight alternative at least d disagreements with the four-toggle reference.

**B(8k)=19k for every positive k.** For all d, B(d) lies between ceil(19d/8) and that bound plus one. Equality with the lower bound holds when d mod 8 is 0, 3, 4, 6 or 7. The displayed banks give upper bounds 4, 6, 8, 10, 13, 15, 17, 19 at d=1 through 8.

The lower bound is a weighted count. Nine projected bad signatures have total weight 19. Every legal pool detects weight at most 8. To give every bad signature distance d therefore costs at least ceil(19d/8). A nineteen-pool bank hits every bad signature at least eight times. Concatenate copies of this bank and append the one for the residual distance. The replay verifies both certificates against the original lower-triangular Pascal map applied to the displacement, then takes the parity against the raw query. The mask 2048 is raw site 12.

The [feedback lemma](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md) gives adaptive cost B(t+1)+t+e with t wrong reports, e erasures, and rereads allowed. For instance the separated-window budget is **13+e** at three lies and **26+e** at seven lies. The limiting cost per lie is **27/8**. This result neither requires nor establishes distinct-mask strategies, prime adjacency, or the infinite conjecture.

```js
const w=x=>x?1+w(x&(x-1)):0,g=2062;
const P=x=>{let y=0;for(let i=0;i<12;i++)for(let j=0;j<=i;j++)if((i&j)===j&&(x>>j&1))y^=1<<i;return y;};
const d=[...new Set(Array.from({length:4096},(_,x)=>x).filter(x=>w(x)<=3).map(x=>P(x^g)&3855))].sort((a,b)=>a-b);
const Q=Array.from({length:15},(_,i)=>i+1).flatMap(x=>[x,x<<8]);

const W=[[2,2],[3078,2],[4,2],[1036,2],[8,2],[522,1],[2570,1],[14,2],[2048,5]];
const weight=q=>W.reduce((s,[x,v])=>s+v*(w(q&x)&1),0);
if(d.length!==93||d.includes(0)||P(2048)!==2048||
 W.some(([x])=>!d.includes(x))||W.reduce((a,[x,v])=>a+v,0)!==19||
 Q.some(q=>weight(q)>8))throw Error("dual");
const B=[[],[768,11,3584,5],[3584,10,2048,5,768,14],[2,5,8,14,15,2048,2816,3328],[2,4,8,14,15,15,2048,2816,3328,3584],[14,3,3584,11,15,9,2816,6,2048,2816,3328,4,12],[3,11,2048,2560,2816,6,3328,14,15,12,8,3840,5,15,2816],[9,2560,14,15,3328,14,11,3840,3,4,3584,2816,2048,3072,6,12,15],[2,5,7,2048,2048,9,11,2816,2816,12,3072,3072,14,15,15,15,15,3840,3840]];
for(let k=1;k<=8;k++)
 if(B[k].length!==[0,4,6,8,10,13,15,17,19][k]||
    B[k].some(q=>!Q.includes(q))||
    d.some(x=>B[k].reduce((s,q)=>s+(w(q&x)&1),0)<k))throw Error(k);
```

## Exact fixed budgets without rereads

If every pool must be distinct, the fixed minimum for distance 1 through 8 is **4, 6, 8, 10, 13, 16, 19, 22**. Greater distance is impossible. These are fixed-bank numbers, not adaptive no-reread numbers.

Four actual bad signatures are left-only, with raw masks 2, 4, 8, 14. Each is detected by exactly eight left masks, for 32 total detections if all are used. Only left mask 1 misses all four. Any other left mask detects at least two (the four signatures XOR to zero). Thus if a bank uses L left pools, at least 14−L detecting left masks were omitted, leaving at most 32−2(14−L) total detections of those four. Distance d therefore requires L≥2d−2. The right-only bad signature 2048 forces at least d right pools and at most distance 8, since only eight right masks detect it. Together these give 3d−2, sharp for d=6,7,8. For d=3,4 the earlier weighted bound suffices; for d=1,2,5 the small increasing-mask census below excludes 3,5,12. The lower bounds and constructions use the same lower-triangular orientation as the earlier replay.

Append to the preceding code:

```js
const Bdist=[[6,15,12,2560],[8,3328,2048,13,6,3],[8,2048,11,5,3328,15,2560,6],[3328,2048,13,6,2816,8,3584,3,15,14],[15,14,13,2560,3,3328,3840,2048,10,7,8,5,2304],[10,4,12,3328,3584,8,14,2,2816,3840,7,15,2560,13,3072,3],[4,12,11,3328,8,3840,2048,3584,7,2816,14,15,2,3072,6,2560,13,3,9],[6,8,3328,7,9,3,2304,5,2816,2560,15,10,13,2,3072,3584,2048,14,4,3840,11,12]];
const lengths=[4,6,8,10,13,16,19,22];
for(const z of [2,4,8,14,2048])if(!d.includes(z))throw Error(z);
for(const [i,b] of Bdist.entries())if(b.length!==lengths[i]||new Set(b).size!==b.length||
 b.some(q=>!Q.includes(q))||d.some(x=>b.reduce((v,q)=>v+(w(x&q)&1),0)<i+1))throw Error(i);
const wtq=weight;
function excludes(D,n){
 const A=Q.map(q=>({q,s:8-wtq(q),h:d.map(x=>w(q&x)&1)})).sort((a,b)=>a.s-b.s||a.q-b.q);
 const C=new Uint8Array(d.length), ids=W.map(([x,v])=>[d.indexOf(x),v]);
 let nodes=0;
 function f(k,start,slack){
  nodes++;
  let need=0;for(const [i,v] of ids)need+=Math.max(0,D-C[i])*v;if(need>8*k)return false;
  let missing=false;
  for(let j=0;j<C.length;j++)if(C[j]<D){missing=true;if(C[j]+k<D)return false;}
  if(!missing)return true;if(A.length-start<k)return false;
  for(let i=start;i<A.length&&A[i].s<=slack;i++){
   const h=A[i].h;for(let j=0;j<C.length;j++)C[j]+=h[j];
   if(f(k-1,i+1,slack-A[i].s))return true;
   for(let j=0;j<C.length;j++)C[j]-=h[j];
  }
  return false;
 }
 return [!f(n,0,8*n-19*D),nodes];
}

for(const [D,n] of [[1,3],[2,5],[5,12]])if(!excludes(D,n)[0])throw Error([D,n]);
```
