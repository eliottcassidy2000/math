# Four sharp sheets on the photograph; two strict unit sheets in the infinite model

[The disjoint obstruction](https://github.com/eliottcassidy2000/math/blob/bddfb991ce3f386b1e2ae1feed662ce5d347a113/research/gilbreath_disjoint_triangle_wedge_obstruction_marked_colors_20261213.md) shows why one sheet of full top triangles does not work under the sharp triple wedge. A **sheet** is a family of full tiles with pairwise disjoint top bases. Distinct sheets may overlap, but within each sheet the tiles share no cells. This is a precise fallback model, not a way to claim one-sheet disjointness.

## Sharp finite repair: exactly four sheets, with no extra area

In the 505-orange-cell rectangle and under the **weak** wedge x≥3t, x>0, the four actual witnesses
```
(21,7), (22,7), (23,7), (24,8)
```
all use top column 24. A tile covering any two would have to contain their hull. Adjacent pairs already fail the wedge: their hull corners are (21,8), (22,8), and (23,9). Any farther pair has at least as strong an obstruction. Thus the witnesses need four distinct tiles on four different sheets. The two-cell strict-interior obstruction also cannot be removed by saying only binary cells can overlap: its shared base column 23 itself has half-height 2.

For the upper bound, the [original interval-cover dynamic program](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-NESTED-STAIRCASES.md) gives a minimum-area cover of 1,273 using 38 tiles. A prime-based replay below finds such a cover with maximum base multiplicity exactly four. Sort tiles by left endpoint and reuse any sheet whose current base has ended. At a left endpoint fewer than four earlier bases can still be active, so this assigns the whole cover to four sheets. Hence paying the minimum possible overlap depth does not increase the best total area in this rectangle. With a **strict** triple wedge no number of sheets covers the boundary orange cells themselves, so the weak/strict distinction cannot be hidden.

## Infinite theorem: a sharp orange bound yields two disjoint strict unit sheets

Assume any infinite target set satisfies x≥3t and x>0, as the proposed sharp orange bound would give. No regularity or density is required. Partition the positive start indices, for each even power-of-two scale N=2^k, k≥1, into
```
[N, 3N/2) and [3N/2, 2N),
```
and put x=1 alone. To a bucket [a,b) assign the triangle on
```
[a, b + floor((b-1)/3)).
```
For every x in that bucket, the right endpoint x+t+1 is bounded by the chosen right endpoint. Hence these triangles cover every target.

Use one sheet for the first buckets (also put the singleton there), and another for the second buckets. In the first bucket the right endpoint is exactly 2N−1, strictly before the next first bucket at 2N, and the deepest cell has depth N−2<x=N. In the second bucket the right endpoint is at most 8N/3<3N, strictly before the next second bucket at 3N, and its deepest cell has depth smaller than its start 3N/2. Both sheets therefore stay strictly off the unit boundary x=t. Their bases are even separated within a sheet, not merely disjoint as sets of cells.

This is an infinite conversion, with **no** limiting extraction from the photograph. It preserves full tiles in each sheet and buys the separation by spending slope slack, from three to one. It is conditional in the prime problem: the sharp bound for actual primes is not proved.

A single strict unit sheet cannot be guaranteed by the pointwise sharp hypothesis alone, even for a finite abstract target set. For t=1,…,T, take the three interior families (3t,t), (3t+1,t), and (3t+2,t) except omit contacts if desired. The intervals from (3t+1,t) and (3(t+1)+1,t+1) overlap for t≥3. Their connected spans then grow with T from a fixed left start, defeating any fixed positive unit slope by the hull criterion. This is a geometric obstruction for abstract targets, not a claim that the chosen family is an actual prime-difference pattern.

## Replay

```js
function primes(n){
 let sieve=Array(n+1).fill(true);for(let p=2;p*p<=n;p++)if(sieve[p])for(let i=p*p;i<=n;i+=p)sieve[i]=false;
 return Array.from({length:n-2},(_,i)=>i+3).filter(i=>sieve[i]);
}
function cells(P){
 const G=P.slice(1).map((p,i)=>(p-P[i])/2);
 let a=G.map((h,s)=>({h,s,toll:[]}));
 const out=[];
 for(let t=0;a.length&&a.some(o=>o.h>=2);t++){
  a.forEach((o,x)=>{if(o.h>=2)out.push({...o,x,t,a:x,b:x+t+1})});
  a=a.slice(1).map((v,i)=>{const u=a[i],big=u.h>=v.h?u:v,small=big===u?v:u;return {h:big.h-small.h,s:big.s,toll:[...big.toll,small.h]}});
 }
 return out;
}
function merge(A,closed=false){
 const B=[];
 for(const o of A.slice().sort((u,v)=>u.a-v.a||v.b-u.b)){
  let r=B.at(-1);
  if(r&&(o.a<r.b||closed&&o.a===r.b)){r.b=Math.max(r.b,o.b);r.n++;}else B.push({a:o.a,b:o.b,n:1});
 }
 return B;
}
const P=primes(1800),out=cells(P), A=out.filter(o=>o.x<159&&o.t<50),C=merge(A);
const ratio=(a,b)=>b>a+1?a/(b-a-1):Infinity;
const badPair=(s,strict)=>{const U=A.filter(o=>strict?o.x>s*o.t:o.x>=s*o.t);let best=null;for(let u of U)for(let v of U){
 if(u.x>=v.x || u.b<=v.a || u.b>=v.b)continue;
 let t=v.b-u.a-1;
 if(!(strict?u.a<=s*t:u.a<s*t))continue;
 if(!best||v.b<best.v.b||v.b===best.v.b&&t<best.t)best={u,v,t};
 }return best;};

let end=0,T=[];
for(const o of A.slice().sort((u,v)=>u.a-v.a||v.b-u.b))if(o.b>end){T.push(o);end=o.b;}
const D=[{cost:0,bases:[]}];
for(let j=0;j<T.length;j++){
 let best={cost:Infinity};
 for(let i=0;i<=j;i++){
  const a=T[i].a,b=T[j].b,w=b-a;if(a<3*(w-1))continue;
  const cost=D[i].cost+w*(w+1)/2;
  if(cost<best.cost)best={cost,bases:D[i].bases.concat([[a,b]])};
 }
 D.push(best);
}
const O=D.at(-1), sheetEnds=Array(4).fill(0), sheets=Array.from({length:4},()=>[]);
for(const [a,b] of O.bases){
 const k=sheetEnds.findIndex(z=>z<=a);if(k<0)throw Error("need a fifth sheet");
 sheetEnds[k]=b;sheets[k].push([a,b]);
}
const peaks=Array.from({length:166},(_,i)=>O.bases.filter(([a,b])=>a<=i&&i<b).length);
const witness=[[21,7],[22,7],[23,7],[24,8]];
for(const [x,t] of witness)if(!A.some(o=>o.x===x&&o.t===t))throw Error([x,t]);
if(A.length!==505||O.cost!==1273||O.bases.length!==38||Math.max(...peaks)!==4)throw Error(O);
console.log({prime:P[31],orange:A.length,minArea:O.cost,sheets});

```
