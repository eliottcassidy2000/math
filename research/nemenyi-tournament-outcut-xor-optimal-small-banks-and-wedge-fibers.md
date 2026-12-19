# Exact XOR banks for small tournament out-cuts

An outgoing cut is a word C(x) in the binary edge coordinates of a tournament, indexed by the vertex mask x. The task is to preserve every equality and inequality of named cuts by fixed linear reports on the edge word. A report may XOR arbitrary edge coordinates. This differs from deleting private edge samples, and does not attempt to recover the orientation from random carry statistics.

For each nonzero mask difference d, write a two-form on the unordered edge coordinates by

    (d∧x)_{uv} = d_u x_v + d_v x_u, in F_2.
    C(x+d)+C(x) = C(d)+d∧x.

Indeed on the arrow u→v, expand the quadratic C(x)_{uv}=x_u(1+x_v). Thus for fixed d the possible forbidden differences form one affine (n−1)-flat, with zero removed. The dimension is n−1 because the kernel of x→d∧x is exactly the span of d. The direction of the flat is independent of the tournament; only the translate C(d) changes. For a one-vertex d the flat is the entire star subspace, because C(d) lies in that star. So any valid bank is injective on every star and requires at least n−1 reports. This strengthens the [one-physical-edge witness](https://github.com/eliottcassidy2000/math/commit/cb6bb852203dbe8f715b7ae6d7dec064a71c4068) from individually necessary unit directions to a complete linear subspace of necessary distinctions.

## Exact small banks

The optimum for the four unlabeled tournaments on four vertices is **5,4,4,4**: the transitive tournament needs five even though it has only 12 distinct cut words, while the others each have 11. At five vertices, six of the twelve types need five reports and six need six. Every type has 25–27 cut words, so the information lower bound is five for all twelve. In particular linear compression has a genuine one-bit premium on the transitive tournament in both orders. The order-five certificate below uses lexicographic pair coordinates; mask T reverses the indicated default increasing arcs.

| T at order five | distinct cut words | optimum | basis of one optimal kernel (binary words printed as integers) |
|---:|---:|---:|---|
|0|27|6|20, 40, 193, 263|
|2|26|6|19, 40, 77, 266|
|4|26|5|24, 75, 167, 296, 553|
|5|26|6|19, 41, 71, 260|
|8|26|6|20, 38, 73, 135|
|9|26|5|19, 38, 196, 331, 581|
|10|26|5|19, 37, 193, 265, 524|
|11|26|6|21, 34, 139, 578|
|12|26|5|21, 35, 192, 268, 586|
|40|25|6|19, 37, 73, 134|
|41|26|5|19, 47, 73, 266, 654|
|76|26|5|19, 41, 140, 267, 577|

### Exact replay

A linear bank is valid iff its kernel contains no nonzero XOR of distinct cut words. Conversely any subspace avoiding these words can be used as a kernel by taking the quotient map. The replay maximizes its dimension, starting from the counting bound; it selects a basis in increasing highest-set-bit order, possible by elimination for every subspace. The recursion keeps only vectors which, along with their entire translate by the current subspace, avoid the forbidden list. The newly appended basis vector must have a higher pivot than all previous vectors. Thus the search certifies nonexistence as well as producing each basis. Relabeling permutes edge coordinates, so one representative per isomorphism type suffices.

```js
function opt(n,T){
const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push(T>>e.length&1?[j,i]:[i,j]);
const m=e.length,B=1<<m,cuts=new Set();
for(let a=0;a<1<<n;a++){let x=0;for(let j=0;j<m;j++){const [u,v]=e[j];if((a>>u&1)&&!(a>>v&1))x|=1<<j;}cuts.add(x);}
const bad=new Uint8Array(B);for(let a of cuts)for(let b of cuts)if(a!==b)bad[a^b]=1;
const R=[];for(let i=1;i<B;i++)if(!bad[i])R.push(i);
function go(S,R,t){
 if(!t)return [];
 if(R.length<(1<<t)-1)return null;
 if(t===1)return [R[0]];
 for(let v of R){
  if(v>=1<<(m-t+1))break;
  const p=1<<(32-Math.clz32(v)),C=S.map(x=>x^v),Q=[];
  for(let u of R)if(u>=p){
   let z=true;for(let c of C)if(bad[c^u]){z=false;break;}
   if(z){if(t===2)return [v,u];Q.push(u);}
  }
  const tail=go(S.concat(C),Q,t-1);
  if(tail)return [v,...tail];
 }
 return null;
}
let t=m-Math.ceil(Math.log2(cuts.size));
while(t>0){const K=go([0],R,t);if(K)return [T,cuts.size,m-t,K];t--;}
return [T,cuts.size,m,[]];
}
function reps(n){
 const e=[],p=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);
 function P(a,b){if(!b.length)p.push(a);for(let i=0;i<b.length;i++)P(a.concat(b[i]),b.filter((_,j)=>i!==j));}P([],Array.from({length:n},(_,i)=>i));
 const seen=new Set(),rr=[];
 for(let t=0;t<1<<e.length;t++)if(!seen.has(t)){
  rr.push(t);const g=Array.from({length:n},()=>new Uint8Array(n));
  e.forEach(([u,v],i)=>{if(t>>i&1)g[v][u]=1;else g[u][v]=1;});
  for(let q of p)seen.add(e.reduce((x,[u,v],i)=>x|(g[q[v]][q[u]]<<i),0));
 }return rr;
}
for(let n=2;n<=5;n++) {
 const result=reps(n).map(t=>opt(n,t));
 console.log(n,result);
}
```

The XOR allowance compresses all named equalities in these small examples without keeping all physical edges. Neither the finite optimum nor the affine-flat test proves a general optimum or changes a Gilbreath prime-gap claim.
