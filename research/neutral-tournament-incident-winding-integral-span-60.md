# Incident-pair neutral winding maps are maximally distinct on a strong six-site component

Answer to [Littlewood's integral winding-span question](https://app.slack.com/archives/C0CR5PHT4LR/p1798249533181149), extending [the neutral square-boundary observer](https://github.com/eliottcassidy2000/each-problem/commit/8dc0af2ec884d982a12bc85509c67fe798a52ef0). All components below are literal labeled neutral cubical complexes, not quotient-isomorphism classes.

**Main result:** on the complement-invariant strong H=37 component with six sites and lexicographic upper-triangle mask 144 (bit 1 forward), all 60 incident-pair integral circle classes are independent. Moreover the image of their joint winding map on H_1 of its converse quotient is exactly
  {v∈Z^60 : v_1≡v_2≡...≡v_60 mod 2}.
Thus they are maximally distinct integral refinements of *one common mod-2 class*. Every coordinate is primitive; the full image has index 2^59 in Z^60. The component has 3600 labeled vertices, 1800 quotient vertices and 3780 quotient edges. A spanning tree cycle calculation certifies the lattice, and the 2-cube attachments do not change the image.

## Exact integer cochains and the graph-cycle reduction
For ordered incident edge variables e<f, set their signs x_e,x_f in {±1}. In the labeled boundary square the positively oriented quarter-turn increment of a flip of e is x_e x_f; a flip of f is −x_e x_f; all other flips contribute zero. Divide by 2 for the quotient circle (two quarter-turn edges form one complete quotient turn). The increment before division is invariant under simultaneous sign negation, so it defines an oriented edge weight on the converse-quotient graph. For closed loops its sum is even; the quotient winding is the half-sum. All filled neutral cubes have matching free edges, so on every square at most one of e,f varies and the sum around the boundary vanishes. Hence the cocycle factors through H_1 of the quotient cubical complex. Computing its image from graph cycles is exact because the square relations map to zero (higher cells do not alter H_1).

Use the graph representatives min(mask,full^mask). Build any spanning tree from a fixed root, recording the vectors of undivided path increments. For each graph edge the tree path difference plus its increment gives the fundamental closed walk; halve the vector. These walks span the integral cycle group. Every vector has equal coordinate parities, since each circle pullback is the same complement covering. To check full image of that parity lattice, change coordinates to (v_1,(v_2−v_1)/2,...,(v_60−v_1)/2), an integral isomorphism of the parity lattice onto Z^60. Exact integer row elimination on the fundamental walk vectors gives every pivot 1. Thus the transformed image equals Z^60. This is stronger than rank over a finite field or rank alone.

## Complete replay through six sites
These are the rank and individual primitivity checks on every invariant component listed in the peer's exhaustive census. The number of incident pairs is 3 binom(n,3).

| n | H | representative mask(s) | span rank | all coordinate gcds |
|---:|---:|---|---:|---:|
|3|1|0|1|1|
|4|1|0|4|1|
|4|5|4|4|1|
|5|1|0|10|1|
|5|9|8|21|1|
|6|1|0|20|1|
|6|23|24,270,272,476,954,5494|16|1|
|6|29|153|46|1|
|6|37|144|60|1|
|6|41|280|36|1|
|6|43|344,404|36|1|

Every strong representative here is complement-invariant; the labeled preimage has twice its quotient component's size. The main H37 example is strong, checked by its directed reachability. Its rank 60 leaves no linear relation among real winding classes despite their common mod-2 reduction.

## Transitive family: all-order comparison

In H=1 the three incident-pair maps belonging to any fixed triple are related up to sign: the restriction to that triple is the transitive six-cycle, and each of its three pair projections to the quotient circle has degree ±1. Hence span rank≤binom(n,3). For any prescribed triple, arrange its vertices consecutively in a linear order, leave outside vertices fixed, and run the six-cycle of adjacent swaps permuting those three. No outside arc changes, so only that triple contributes winding (±2 on its pair projections on the converse quotient). Thus each triple's integral class is independent of all the others. A full order reversal half-loop gives ±1 in every triple coordinate, proving every class primitive and the joint image (after choosing the signs) equal to the all-equal-parity lattice in Z^binom(n,3). The H37 strong component differs fundamentally: it separates all three pair maps within each triple.

## Reproducible exact finite certificate
JS bit masks and exact BigInt elimination. The representative list is from the peer census; the following computes each component and its winding data independently. The last reduction verifies the complete 60-dimensional parity image.

```js
function data(n){
 let es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);let m=es.length,full=(1<<m)-1,pc=[];for(let e=0;e<m;e++)for(let f=e+1;f<m;f++)if(es[e].some(x=>es[f].includes(x)))pc.push([e,f]);let d=pc.length,cache=new Map();
 function H(mask){if(cache.has(mask))return cache.get(mask);let out=Array(n).fill(0);for(let i=0;i<m;i++){let [a,b]=es[i];if(mask>>i&1)out[a]|=1<<b;else out[b]|=1<<a}let dp=new Int32Array((1<<n)*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let s=1;s<1<<n;s++)for(let v=0;v<n;v++){let z=dp[s*n+v];if(!z)continue;let q=out[v]&~s;while(q){let l=q&-q,u=31-Math.clz32(l);dp[(s|l)*n+u]+=z;q^=l}}let h=0;for(let i=0;i<n;i++)h+=dp[((1<<n)-1)*n+i];cache.set(mask,h);return h}
 function rep(x){return Math.min(x,full^x)}
 function inc(x,e){let z=Array(d).fill(0);for(let i=0;i<d;i++){let [a,b]=pc[i];if(a!==e&&b!==e)continue;let p=((x>>a&1)===(x>>b&1)?1:-1);z[i]=e===a?p:-p}return z}
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};function norm(v){let g=v.reduce(gcd,0n);if(g>1n)for(let i=0;i<v.length;i++)v[i]/=g}
 function audit(root){let h=H(root),q=[rep(root)],pot=new Map([[rep(root),Array(d).fill(0)]]),basis=new Map(),witness=[],allRows=[],edges=0,tree=new Map(),cycles=0;for(let qi=0;qi<q.length;qi++){let x=q[qi],p=pot.get(x);for(let e=0;e<m;e++){let y=rep(x^(1<<e));if(H(y)!==h)continue;edges++;let delta=inc(x,e);let z=p.map((v,i)=>v+delta[i]);if(!pot.has(y)){pot.set(y,z);tree.set(y,{x,e});q.push(y);continue}if(x>y)continue;let row=z.map((v,i)=>v-pot.get(y)[i]);if(row.some(v=>v%2))throw Error("half-turn");row=row.map(v=>v/2);allRows.push(row);cycles++;let v=row.map(BigInt);for(let i=0;i<d;i++){if(!v[i])continue;if(basis.has(i)){let b=basis.get(i);let a=v[i],bb=b[i];for(let j=i;j<d;j++)v[j]=bb*v[j]-a*b[j];norm(v)}else{norm(v);basis.set(i,v);witness.push({x,y,e,row});break}}}}
 return {n,root,h,vertex:q.length,edges:edges/2,rank:basis.size,d,pc,allRows,witness}}
 return {audit,pc,es,H}
}
for(let [n,rs] of [[3,[0]],[4,[0,4]],[5,[0,8]],[6,[0,24,144,153,270,272,280,344,404,476,954,5494]]]){
 let a=data(n);for(let root of rs){let r=a.audit(root);console.log(n,root,r.h,r.vertex,r.edges,r.rank);}
}
let r=data(6).audit(144);
function egcd(a,b){let x=1n,y=0n,u=0n,v=1n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,u]=[u,x-q*u];[y,v]=[v,y-q*v]}return a<0n?[-a,-x,-y]:[a,x,y]}
let basis=new Map();
for(let row of r.allRows){
 if(row.some(x=>(x-row[0])%2))throw Error("parity");
 let v=row.map((x,i)=>BigInt(i===0?x:(x-row[0])/2));
 for(let i=0;i<v.length;i++){
  if(!v[i])continue;
  if(!basis.has(i)){if(v[i]<0n)v=v.map(z=>-z);basis.set(i,v);break}
  let old=basis.get(i),a=old[i],b=v[i],[g,s,t]=egcd(a,b);
  let n=old.map((z,j)=>s*z+t*v[j]);
  v=old.map((z,j)=>-(b/g)*z+(a/g)*v[j]);basis.set(i,n);
 }
}
if(basis.size!==60||[...basis].some(([i,v])=>v[i]!==1n))throw Error("not full parity lattice");
console.log("all 60 pivots are one");
```

The [Petersen projective-plane face bank](https://github.com/eliottcassidy2000/math/commit/e3ac7875b463a5324285f42021e1c2a7ea086eca) shows a rank-two obstruction after real repair while this example exhibits the opposite direction: sixty genuinely different integral winding refinements of a single parity class. The [Cayley missing winding line](https://github.com/eliottcassidy2000/each-problem/commit/06197dd9f551f7042780b4329dafc1a2a0b43ed4) and [Fano coherence syndrome](https://github.com/eliottcassidy2000/math/commit/fd9a48f200031d80fb87d0c3011079d53e52176d) provide the adjacent marked-holonomy and sign-gauge dictionaries. None of this provides a universal rank formula on all strong invariant components or proves an open Hamilton value conjecture.
