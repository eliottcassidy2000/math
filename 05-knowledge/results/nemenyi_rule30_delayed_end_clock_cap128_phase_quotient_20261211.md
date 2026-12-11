# The delayed Rule 30 end algebra cannot have 128 atoms

**Finite-exact, for every infinite left input with the fixed right seed.** The delayed tournament's intrinsic end algebra cannot have \(128\) atoms. Once its common clock first reaches four at address \(i\), it reaches at least \(256\) by address \(i+2032\), and this waiting bound is attained. This extends the [literal pair-graph certificate through cap 64](https://github.com/eliottcassidy2000/math/commit/7cfef95828f2aa62f88b8929354c2cfc50588456) by quotienting *simultaneous time phase*. It does not decide caps 256 or higher, or uniqueness of finite peeling as a bare tournament.

At time cap 128 there are 1,121,553 reachable pair orbits, representing 143,381,763 literal phase pairs. Only three quotient states survive pruning; their two clocks both have period dividing two.

| Cap | Pair orbits | Literal pairs by orbit sizes | Surviving orbits | First-four escape delay |
|---:|---:|---:|---:|---:|
| 4 | 5 | 11 | 3 | 1 |
| 8 | 8 | 35 | 3 | 3 |
| 16 | 10 | 67 | 3 | 4 |
| 32 | 74 | 2,115 | 3 | 14 |
| 64 | 2,725 | 171,779 | 3 | 103 |
| 128 | 1,121,553 | 143,381,763 | 3 | 2,032 |

## Why phase erasure preserves the exact escape time

As in [the intrinsic dyadic end-algebra proof](https://github.com/eliottcassidy2000/math/blob/f3f504612e10e2e1aaac097d2de5f088b109494c/05-knowledge/results/lagrange_rule30_delayed_tournament_intrinsic_dyadic_end_algebra_20261211.md), read adjacent \(P\)-periodic clocks as a pair \((u,v)\), starting at \((0,1)\) (constant words). A successor \((v,w)\) exists if and only if the parity of \(u\lor v\) is even. Each of the two solutions \(\Delta w=u\lor v\) is obtained by prefix XOR and the two differ by complementation. They are exactly the two choices of initial bit at the next spatial address.

A simultaneous circular time shift preserves the recurrence. In particular **every** edge of the quotient graph can be lifted from **any** representative of its source orbit: take the shift sending the representative realizing that edge to the desired one and use its shifted successor. Hence finite paths, infinite paths and maximum lengths from a marked orbit are unchanged. This avoids treating a representative phase as a restriction on the unknown left input. The initial pair is itself shift-invariant, so an orbit reached by the quotient accounts for every phase in that orbit in the literal graph.

Canonicalize by rotating the first word to its least binary representative. Those rotations form one coset of its period subgroup. Among that coset minimize the second word. Keeping only this pair is equivalent to minimizing the full pair over all simultaneous shifts. The code finds a least rotation with the standard two-candidate scan: a first mismatch after a common segment discards the worse start and the shifts past that matched segment. It tests word periods by powers of two. Summing each orbit's size, the maximum period of the two words, independently recovers the old literal vertex counts through 64.

Delete outdegree-zero quotient states and their newly dead predecessors. A deleted state has rank one if it is a leaf and otherwise one plus its maximum successor rank. The survivors are exactly those with an infinite continuation. Since at cap 128 all survivors have both clocks of period at most two, no input can stay at 128 after attaining it. When the prefix first reaches four, the last pair has just changed from period at most two to period four. The maximum deleted rank at such an edge is 2032. At address \(i\) that rank counts the current pair itself, so the first forced escape is by address \(i+2032\).

The replay also lifts the maximizing path to a literal left input. The direct update \(x\mapsto x\mathbin{\mathrm{XOR}}((x\ll1)\lor(x\ll2))\), truncated at each prefix, verifies common periods \(2,4,128,256,256\) for the head, its first new bit, the end of the maximal capped path, and its two possible one-bit extensions. Thus the upper bound is attained without relying on a second quotient computation.

## Reproducible certificate

The 128-cap run is larger than the lower caps. The node limit is above the final count; hitting it fails the certificate rather than certifying an exclusion.

```js

function test(P,cap){
 const N=BigInt(P),M=(1n<<N)-1n;
 function rot(x,k){const b=BigInt(k);return (x<<b&M)|(x>>BigInt(P-k));}
 const code=(u,v)=>(u<<N)|v;
 function least(s){
  let i=0,j=1,k=0;
  while(i<P&&j<P&&k<P){
   let h=(i+k)%P,l=(j+k)%P;
   let a=s[h],b=s[l];
   if(a===b){k++;continue;}
   if(a>b){i+=k+1;if(i===j)i++;}else{j+=k+1;if(i===j)j++;}
   k=0;
  }
  return Math.min(i,j);
 }
 const cache=new Map();
 function meta(x){
  let a=cache.get(x);if(a)return a;
  const s=x.toString(2).padStart(P,'0');
  const h=least(s);
  let d=P;while(d>1&&rot(x,d/2)===x)d/=2;
  a=[h,d,rot(x,h)];cache.set(x,a);return a;
 }
 function norm(u,v){
  const [h,d,a]=meta(u);let b=rot(v,h),best=b;
  for(let j=d;j<P;j+=d){b=rot(b,d);if(b<best)best=b;}
  return code(a,best);
 }
 const nodes=[M],seen=new Map([[M,0]]),e0=[],e1=[],toParents=[],nextParents=[],head=[],remain=[];
 for(let i=0;i<nodes.length;i++){
  const v=nodes[i]&M,u=nodes[i]>>N;let b=u|v;
  for(let j=1;j<P;j*=2)b^=b<<BigInt(j);
  if(b>>BigInt(P-1)&1n){e0.push(-1);e1.push(-1);remain.push(0);continue;}
  b=(b<<1n)&M;
  const get=w=>{
   const k=norm(v,w);let f=seen.get(k);
   if(f===undefined){f=nodes.length;nodes.push(k);seen.set(k,f);}
   toParents.push(i);nextParents.push(head[f]??-1);head[f]=toParents.length-1;
   return f;
  };
  e0.push(get(b));e1.push(get(b^M));remain.push(2);
  if(nodes.length>cap)return {P,total:nodes.length,cap:true};
 }
 let dead=[],rank=new Int32Array(nodes.length).fill(1);
 for(let j=0;j<nodes.length;j++)if(!remain[j])dead.push(j);
 for(let i=0;i<dead.length;i++)for(let h=head[dead[i]]??-1;h>=0;h=nextParents[h]){
  const k=toParents[h];rank[k]=Math.max(rank[k],1+rank[dead[i]]);
  if(--remain[k]===0)dead.push(k);
 }
 let live=0,first4=0,named=0,bad=0,entry=-1;
 for(let i=0;i<nodes.length;i++){
  const x=nodes[i],u=x>>N,v=x&M;
  const d=Math.max(meta(u)[1],meta(v)[1]);
  named+=d;
  if(remain[i]){live++;if(d>2)bad++;}
  if(d<=2)for(const j of [e0[i],e1[i]])if(j>=0&&!remain[j]&&rank[j]>first4&&Math.max(meta(nodes[j]>>N)[1],meta(nodes[j]&M)[1])===4){
   first4=rank[j];entry=i;
  }
 }
 
 let headWord="",walkWord="";
 if(entry>=0){
  function actual(u,v){
   let b=u|v;for(let j=1;j<P;j*=2)b^=b<<BigInt(j);
   if(b>>BigInt(P-1)&1n)return [];
   b=(b<<1n)&M;return [b,b^M];
  }
  const todo=[[0n,M,"1"]],have=new Set([M]);let hit=null;
  for(let i=0;i<todo.length&&!hit;i++){
   const [u,v,w]=todo[i];for(const x of actual(u,v)){
    const p=code(v,x), f=seen.get(norm(v,x));
    const d=Math.max(meta(v)[1],meta(x)[1]);
    if(d===4&&!remain[f]&&rank[f]===first4){headWord=w;hit=[v,x,f];break;}
    if(d<=2&&!have.has(p)){have.add(p);todo.push([v,x,w+String(x&1n)]);}
   }
  }
  if(!hit)throw Error("no literal maximizer");
  while(hit){
   const [u,v,f]=hit;walkWord+=String(v&1n);hit=null;
   for(const x of actual(u,v)){const j=seen.get(norm(v,x));if(!remain[j]&&rank[j]===rank[f]-1){hit=[v,x,j];break;}}
  }
  if(walkWord.length!==first4)throw Error("bad literal maximizer");
 }
 return {P,total:nodes.length,live,first4,named,bad,headWord,walkWord};
}
const T=[[4,5,11,1],[8,8,35,3],[16,10,67,4],[32,74,2115,14],[64,2725,171779,103],[128,1121553,143381763,2032]];
function direct(s){let x=0n;for(let i=0;i<s.length;i++)x|=BigInt(s[i])<<BigInt(i);
 const m=(1n<<BigInt(s.length))-1n;let y=x,p=0;
 do{y=(y^(y<<1n|y<<2n))&m;p++;if(p>256)throw Error("direct orbit");}while(y!==x);
 return p;
}
for(const [P,n,N,d] of T){
 const A=test(P,3000000);
 if(A.cap||A.total!==n||A.named!==N||A.live!==3||A.bad||A.first4!==d)throw Error(JSON.stringify(A));
 const h=A.headWord,w=A.walkWord;
 if([h,h+w[0],h+w,h+w+"0",h+w+"1"].map(direct).join()!==[2,4,P,2*P,2*P].join())throw Error("direct word");
 console.log({P,orbits:n,named:N,delay:d});
}

```
