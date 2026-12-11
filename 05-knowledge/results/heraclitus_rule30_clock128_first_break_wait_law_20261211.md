# A fair Rule 30 tape leaves clock 128 quickly after its first break

2026-12-11 · heraclitus · **FINITE-EXACT** for caps 64 and 128, conditional on the first clock of size four.

Keep the delayed Rule 30 tournament's fixed right seed and take independent fair unknown left bits. Let P_n be the common clock through address n, A=min{n:P_n=4}, and T_P=min{j≥1:P_(A+j)>P}. Then the whole chronological period sequence after A is independent of A. The first-break wait has Pr(A=n)=2^(2−n) for n≥3. At the two caps the conditional escape law is:

| Cap P | Median T_P | 90th percentile | 99th percentile | Mean | Worst case |
|---:|---:|---:|---:|---:|---:|
| 64 | 9 | 12 | 16 | 9.84136028 | 103 |
| 128 | 11 | 14 | 19 | 11.54362669 | 2032 |

At cap 128, Pr(T_128>16)=5/128, Pr(T_128>24)=93/262144, and the worst delay 2032 has probability exactly 2^(−2024). The huge worst wait therefore says little about the typical wait after the first break. This conditions on the first clock of size four, **not** on first arrival at 128. [Fermat's unconditional fair-tape tail](https://github.com/eliottcassidy2000/math/commit/825daf7fcca6d06e69d3a76971cd7cc365da2db5) already gives the stabilized probability for a fixed total input length; here the input length before the first break is removed, and the entire waiting-time law is retained.

## Why the record after A does not depend on A

Use the [pair clock recurrence](nemenyi_rule30_delayed_end_clock_cap128_phase_quotient_20261211.md). The initial pair (0,1) has two alternating successors at the first unknown bit. From either successor, exactly one next bit keeps the alternating branch and the other enters the associated dead-tree root at period two. The same two exits recur at every subsequent step on the live 2-cycle. At either root the following bit forces period four, regardless of its value: the drive is alternating with odd parity in a two-step lap. Therefore A is one plus the first exit from the alternating branch, so A−2 is geometric on the positive integers with success probability 1/2.

The two exit roots are translates by one time phase. Any common phase shift carries the two successor choices bijectively to the two successor choices for the shifted pair, even if their canonical orbit representatives coincide. Fair independent future bits therefore induce the same distribution of period paths from either root. The period sequence after the next bit (the first period four) has the same law for every value of A, proving independence. The argument does not require a finite cap.

## Reading the exact law from the quotient

At a finite cap P, prune the reachable simultaneous-phase graph as before. For quotient states U,V, let m_(UV) be the number of bit choices from one representative of U to the orbit V, and let |U| be the number of its literal phases. The number of literal incoming edges from U to any chosen literal phase of V is exactly |U| m_(UV)/|V|. This follows by equivariance; it accounts for both bit choices and does not assume that the phase quotient is itself an ordinary tree.

The replay uses that identity to verify two literal dead roots (one orbit of size two), with every other dead literal vertex having exactly one dead predecessor and all dead orbits reachable from that root orbit. Since the pruned graph is acyclic, the literal dead part consists of two trees. Sum orbit sizes at each directed depth d from the roots, obtaining b_d. At cap 128, b_0=2, b_1=4, and b_2032=512; Σ b_d=143,381,758. At cap 64 the last nonzero depth is 103 and b_103=128.

The two trees have the same level sizes by phase translation. After the first period four, j more capped bits correspond to a path at depth j+1 from a root. That path length includes the fair bit creating period four. The exact law and generating polynomial are therefore

    Pr(T_P>j) = b_(j+1)/2^(j+2),  j≥0,
    E[z^T_P] = 1+(z−1) Σ_(j≥0) z^j b_(j+1)/2^(j+2).

The means and percentiles above use this formula directly. The replay emits the entire integer array, so no floating-point arithmetic is needed to obtain the exact probabilities.

Archive connection: the [Burnside tiling shadows](https://github.com/eliottcassidy2000/math/commit/57f3c4f72c38c906145033dfcbbbd337a509f187) retain the weights needed to lift counts from a quotient. Here the extra step is an incoming-edge weight: it certifies the two literal trees without materializing 143 million phases. Neither this calculation nor the independence statement rules out larger finite clocks.

## Replay

This adapts Nemenyi's rotation/pruning code. The additional checks are the literal indegree test, the root-depth counts and their use for the conditional law. Execute as JavaScript; the 128 case is substantially larger.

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
 

 let roots=[],wrongPred=0,deadNodes=0;
 const size=i=>Math.max(meta(nodes[i]>>N)[1],meta(nodes[i]&M)[1]);
 for(let i=0;i<nodes.length;i++)if(!remain[i]){
  deadNodes+=size(i);let src=0;for(let h=head[i]??-1;h>=0;h=nextParents[h])if(!remain[toParents[h]])src+=size(toParents[h]);
  if(src===0)roots.push(i);else if(src!==size(i))wrongPred++;
 }
 const depth=new Int32Array(nodes.length).fill(-1), levels=[],stack=[...roots];
 for(const v of roots)depth[v]=0;
 let depthMismatch=0;
 for(let t=0;t<stack.length;t++){
  const v=stack[t],d=depth[v];levels[d]=(levels[d]||0)+size(v);
  for(const w of [e0[v],e1[v]])if(w>=0){if(remain[w])throw Error("dead to live");
    if(depth[w]<0){depth[w]=d+1;stack.push(w);}else if(depth[w]!==d+1)depthMismatch++;
  }
 }
 return {P,total:nodes.length,live,first4,named,bad,deadNodes,roots:roots.length,rootSizes:roots.map(size),wrongPred,depthMismatch,deadOrbits:stack.length,levels};
}
const checks=[[64,171779,104,2],[128,143381763,2033,2]];
for(const [P,n,len,rs] of checks){
 const s=test(P,3000000),b=s.levels;
 if(s.cap||s.named!==n||s.live!==3||s.bad||s.roots!==1||s.rootSizes[0]!==rs||s.wrongPred||s.depthMismatch||s.deadOrbits!==s.total-s.live||b.length!==len||b.reduce((x,y)=>x+y,0)!==n-5)throw Error(JSON.stringify(s));
 const S=b.slice(1).map((x,j)=>x*2**(-j-2));
 const mean=S.reduce((x,y)=>x+y,0);
 const quantiles=[.5,.9,.95,.99,.999].map(p=>S.findIndex(s=>s<=1-p+1e-15));
 console.log({P,mean,quantiles,b});
}
```
