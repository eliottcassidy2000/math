# Named path-layer savings from reflexive and perpendicular seams

Use the [named path-packing sign theorem](https://github.com/eliottcassidy2000/math/commit/82ed7e8ae5740fd34278112a440cf15153430bff): the full marked comparison algebra on a support graph uses as many path layers as its linear arboricity (the minimum number of edge-disjoint forests of paths partitioning the support). This note counts layers after deleting shared/free data from a literal cross-block graph. It does not change the Smith depth of a coordinate that remains present, identify an unmarked Hamilton total, or treat two different registrations as the same contraction.

For an n×n block let D be its diagonal (i,i) and P its perpendicular diagonal (i,n−1−i), on zero-based indices. The exact counts, for n≥3, are:

| Free comparisons | n even, n≥4 | n odd, n≥3 |
|---|---:|---:|
| All entries | n/2+1 | (n+1)/2 |
| Omit just D or just P | n/2 | (n+1)/2 |
| Omit both D and P | n/2 | (n−1)/2 |

Omitting both leaves no edges for n=1 or 2. Any proper a×b rectangle, 1≤a<b, needs exactly ceil(b/2) layers. The rectangle and optimal even-square deletion count also appear in [Euler's independent proof](https://github.com/eliottcassidy2000/math/commit/14ff195fb02db0175f487052fa7d5e6ff28b75ed). The double-seam row above compares the registrations **simultaneously**; reversing columns alone only relabels a single seam.

## Proofs

Write M_s={(i,i+s)} for the cyclic matchings modulo n. Each pair M_(2j),M_(2j+1) forms one Hamilton cycle. Cutting e_j=(-j,j) in that cycle gives a spanning path. All cut edges form a matching. In even order n=2r this makes r paths and the leftover r-edge matching. A path forest on the 2n vertices contains at most 2n−1 edges. Thus to attain r layers one must delete at least r comparisons, whatever their positions. Because the r cut edges form a matching, **any** prescribed matching of r or more deleted comparisons suffices by independent row and column relabeling. This proves the stronger exact partial-diagonal threshold: deleting t cells of one seam saves a layer precisely when t≥r, for even n. For odd n=2r+1, deleting at most n cells cannot save a layer: at t=n, still n²−n>r(2n−1), and less deletion only adds edges. A proper rectangle follows by deleting rows from the square: in even order, restore the cut edges and drop a row from each Hamilton cycle; in odd order, restrict the usual r+1 layers. A row still has b neighbors, giving the proper-rectangle lower bound.

For **both** seams in even order, take the n/2-layer decomposition for a single deleted seam, and then delete the other. For the lower bound there are n(n−2) remaining edges, and n(n−2)−(n/2−1)(2n−1)=n/2−1>0.

In odd order n=2r+1, there are r cut paths and the spare matching M_(n−1) plus the cuts. Rename each column c by c+1; the spare matching is now the identity, and each cut is the directed comparison from row −j to column j+1. The r source indices and r target indices are disjoint in the shared name set. Simultaneously rename rows and columns so that each ordered pair (−j,j+1) becomes (j,n−1−j): the remaining single index is sent to the center. Then the discarded spare matching lies on D, and every cut lies on P. The r paths left cover all of the double-deleted support, possibly with extra P edges that can also be dropped. The central row has degree exactly n−1=2r, so r layers are necessary.

The same odd-order construction works for a second registered matching P_π={(i,π(i))} whenever π has exactly one odd cycle (including fixed points as cycles). In each cycle of length ℓ select floor(ℓ/2) directed comparisons with disjoint underlying endpoints. They give r disjoint pairs overall, allowing the same marking of the cut edges. This is a sufficient condition on a general relative permutation, not a converse. A cycle-type formula for the full two-matching problem would require another argument.

## Exact replay

The code below verifies cover, absence of duplicates, maximum degree two and absence of cycles in 990 marked constructions through width 30. Lower bounds are the degree and edge counts above.

```js
const assert=(c,m)=>{if(!c)throw Error(m)};
const mod=(x,n)=>(x%n+n)%n;
function square(n){
 const r=n>>1,L=[],last=[];
 for(let j=0;j<r;j++){
  const a=[];
  for(let i=0;i<n;i++)for(const s of [2*j,2*j+1]){
   const e=[i,(i+s)%n]; (i===mod(-j,n)&&e[1]===j?last:a).push(e);
  }
  L.push(a);
 }
 if(n%2)for(let i=0;i<n;i++)last.push([i,mod(i-1,n)]);
 return [...L,last];
}
function verify(a,b,layers,keep){
 const seen=new Set();
 for(const L of layers){
  const p=Array.from({length:a+b},(_,i)=>i),D=new Array(a+b).fill(0);
  const find=x=>p[x]===x?x:p[x]=find(p[x]);
  for(let [u,v] of L){
   assert(0<=u&&u<a&&0<=v&&v<b&&keep(u,v),'unexpected edge');
   const k=u*b+v;assert(!seen.has(k),'duplicate edge');seen.add(k);
   v+=a; assert(++D[u]<=2&&++D[v]<=2,'degree');
   const x=find(u),y=find(v);assert(x!==y,'cycle');p[x]=y;
  }
 }
 for(let i=0;i<a;i++)for(let j=0;j<b;j++)assert(seen.has(i*b+j)===keep(i,j),'missing edge');
}
const filt=(layers,K)=>layers.map(L=>L.filter(([u,v])=>K(u,v)));
let tests=0;
for(let b=1;b<=30;b++){
 const Q=square(b),r=b>>1;
 for(let a=1;a<=b;a++){
  const C=(u,v)=>u<a, L=a<b&&!(b%2)?Q.slice(0,r).map((X,j)=>X.concat([Q[r][j]])):Q;
  // Moving the deleted row to -j is unnecessary: put original cycle edges back,
  // then deleting any one whole row breaks each Hamilton cycle.
  verify(a,b,filt(L,C),()=>true);tests++;
 }
 for(let t=0;t<=b;t++){
  const K=(u,v)=>u!==v||u>=t;
  const L=b%2===0&&t>=r?Q.slice(0,r).map(X=>X.map(([u,v])=>[mod(-u,b),v])):Q;
  verify(b,b,filt(L,K),K);tests++;
 }
 const K=(u,v)=>u!==v&&u+v!==b-1;
 if(b<=2){verify(b,b,[],K);tests++;continue;}
 let L;
 if(b%2===0)L=Q.slice(0,r).map(X=>X.map(([u,v])=>[mod(-u,b),v]));
 else {
  const f=new Array(b);
  for(let j=0;j<r;j++){f[mod(-j,b)]=j;f[j+1]=b-1-j;}
  f[f.findIndex(x=>x===undefined)]=r;
  L=Q.slice(0,r).map(X=>X.map(([u,v])=>[f[u],f[(v+1)%b]]));
 }
 verify(b,b,filt(L,K),K);tests++;
}
assert(tests===990,'test count');console.log({tests});
```
