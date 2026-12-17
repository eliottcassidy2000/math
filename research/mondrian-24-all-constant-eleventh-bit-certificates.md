# The eight fixed eleventh-bit certificates, and the unique shortest one

Hardy's [filtered-cycle decomposition](https://github.com/eliottcassidy2000/math/blob/4c942afd9ed5833f5ced034c7524e7048f5bb862/research/mondrian-24-eight-tile-witness-filtered-cycles.md) explains why a selected tile set can be insensitive to any next-bit move. Shannon's [four-tile obstruction](https://github.com/eliottcassidy2000/math/blob/211431ac07f1cd60ff1af36d1c3b4f3970787ee5/research/mondrian-24-eleventh-bit-four-tile-obstruction.md) is one such witness, and Littlewood's [contact paths](https://github.com/eliottcassidy2000/math/blob/7d4c572c92b344ac0ff3b53c8c89c38aa6b7c481/research/littlewood-mondrian-eleventh-bit-four-tile-contact-path-proof.md) explain its evaluation. Here are **all** supports whose fixed GF(2) sum of bit-11 normalized area equations is the constant contradiction, uniformly over the mod-1024 rival chart. Arbitrary nonlinear or branch-dependent certificates are not covered by this minimality claim.

## A geometric space, then an arithmetic projection

The simultaneous filtered cycle space has dimension **nine**. It is spanned by the indicators of nine disjoint blocks:

    {4,5}, {6,7}, {8,9,11,13}, {10,12}, {14,18},
    {15,19}, {16,21}, {17,22}, {1,2,3,20,23,24}.

To get this space build, for each valuation on each potential graph, the boundary-identified contraction by higher-valued edges. At that level the selected edges must have even incidence in this quotient. The replay computes the rank of these binary conditions and checks the disjoint-block description. This recovers the whole search space from contact graphs and the valuation word. No choice based on the unfiltered drawing alone can select the contradiction.

Map a filtered cycle to its normalized area polynomial on the affine tenth-bit chart (use the exact borrow formulas in Shannon's derivation). Bit-11 moves cancel, but older free variables can still appear. The image has dimension six, and the zero-polynomial kernel has the disjoint basis:

    K4  = {15,16,19,21}
    K8  = {1,2,3,4,5,20,23,24}
    K12 = {6,7,8,9,10,11,12,13,14,17,18,22}.

The desired constant-1 fiber is the coset of that kernel based at **{14,17,18,22}**. Hence there are exactly eight certificates, with support enumerator

    (z^4 + z^8)(1 + z^4)(1 + z^8).

The two earlier witnesses differ by K12. The four-tile witness is uniquely shortest, though geometry alone leaves seven candidate pairs and twenty-two candidate four-sets: at size four one gives zero, one gives the contradiction, and twenty still depend on the chart variables. This answers the shortest-cycle question by adding an exact residual map to the filtered cycle space, rather than treating cyclicity as a certificate.

## Replay
The two contact arrays, valuation words and polynomial parameterization are the pinned inputs above. The second half performs the filtered contraction and exact image computation. No numerical real optimization is used.

```js
const G=[[[0,1],[1,2],[2,13],[2,4],[4,13],[4,5],[5,13],[5,7],[7,12],[12,13],[7,11],[11,12],[7,10],[10,11],[1,3],[3,9],[9,10],[11,13],[3,6],[6,8],[8,9],[10,13],[0,6],[8,13]],[[0,10],[0,6],[0,1],[1,6],[1,2],[2,6],[2,3],[3,6],[3,4],[3,7],[4,5],[4,7],[5,6],[5,9],[6,10],[6,8],[6,11],[7,9],[8,10],[8,12],[8,11],[9,11],[10,12],[11,12]]];
const word=[[8,8,8,7,7,1,1,0,0,1,0,1,0,3,7,6,4,3,7,8,6,4,8,8],[8,8,8,7,7,4,4,3,2,2,0,0,3,0,7,6,4,0,7,8,6,4,8,8]];
function equations(w){
 let n=0;
 const maps=[14,13].map((s,j)=>Array.from({length:s},(_,v)=>
  Array.from({length:11},(_,b)=>v===0?0n:v===s-1?BigInt(([16128,6600][j]>>b)&1):1n<<BigInt(++n))));
 const base=new Map;
 function insert(x){
  while(x>1n){const j=x.toString(2).length-1;
   if(!base.has(j)){base.set(j,x);return;}
   x^=base.get(j);
  }
  if(x)throw Error("mod-1024 inconsistency");
 }
 function normal(x){
  for(let i=n;i>=1;i--)if(base.has(i)&&((x>>BigInt(i))&1n))x^=base.get(i);
  return x;
 }
 const f=w.map((k,e)=>{
  let q=0n,terms=[];
  for(let s=0;s<2;s++){
   const [u,v]=G[s][e],[a,b]=[maps[s][u],maps[s][v]],d=s===0?k:8-k;
   for(let j=0;j<=d;j++)insert(a[j]^b[j]^BigInt(j===d));
   q^=a[d+1]^b[d+1]^a[d];terms.push([a[d+2]^b[d+2],a[d+1],b[d+1],a[d]]);
  }
  insert(q);return terms;
 });
 const bit=(x,i)=>Boolean(x>>BigInt(i)&1n);
 const support=x=>Array.from({length:n+1},(_,i)=>i).filter(i=>bit(x,i));
 const mon=(i,j)=>{if(i<j)[i,j]=[j,i];return !j||i===j?i:n+1+i*(i-1)/2+j-1;};
 function mul(a,b){
  let x=0n;for(const i of support(a))for(const j of support(b))x^=1n<<BigInt(mon(i,j));return x;
 }
 const pol=f.map(t=>t.reduce((P,values)=>{
  const [d,a,b,z]=values.map(normal);return P^d^mul(a,1n^b)^mul(1n^a^b,z);
 },1n));
 return {n,base,mon,pol,bit};
}
const v=word[0], R=equations(v), req=[];
for(let a=0;a<2;a++) {
 const n=[14,13][a],g=G[a],w=a?v.map(x=>8-x):v;
 for(let k=0;k<=8;k++){
  const p=Array.from({length:n},(_,i)=>i);
  const root=i=>i===p[i]?i:(p[i]=root(p[i]));
  const merge=(i,j)=>p[root(i)]=root(j);
  merge(0,n-1);
  for(let i=0;i<24;i++)if(w[i]>k)merge(...g[i]);
  const r=Array(n).fill(0);
  for(let i=0;i<24;i++)if(w[i]===k){
    const [u,v]=g[i];r[root(u)]^=1<<i;r[root(v)]^=1<<i;
  }
  req.push(...r.filter(Boolean));
 }
}
const cols=Array.from({length:24},(_,i)=>req.reduce((s,r,j)=>s|((r>>i&1)?1n<<BigInt(j):0n),0n));
let bas=new Map,K=[0];
for(let i=0;i<24;i++){
 let x=cols[i],bit=1<<i;
 while(x&&bas.has(x&-x)){const [y,m]=bas.get(x&-x);x^=y;bit^=m;}
 if(x)bas.set(x&-x,[x,bit]);else K=K.concat(K.map(y=>y^bit));
}
const pop=x=>x.toString(2).replace(/0/g,"").length, to=x=>Array.from({length:24},(_,i)=>i+1).filter(i=>x>>(i-1)&1);
let H={},C=new Set,F=[];
for(let z of K){
 const p=R.pol.reduce((s,x,i)=>s^((z>>i&1)?x:0n),0n), tag=p===0n?0:p===1n?1:2,k=pop(z);
 H[k]??=[0,0,0];H[k][tag]++;C.add(p.toString());
 if(k<=4&&z)F.push([to(z),tag,p.toString(2).replace(/0/g,"").length]);
}
console.log({geometricDim:Math.log2(K.length),polynomialRank:Math.log2(C.size),hist:H,small:F});
```
