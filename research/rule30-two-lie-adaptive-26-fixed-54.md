# Rule 30: exact 26 adaptive probes for two wrong replies

The folded Rule 30 pivot −41 of [Euclid's one-lie tree](https://github.com/eliottcassidy2000/abstract-structures/blob/1304aa6d6f062fdff8c179d86911d660289235f0/abstract-concepts/rule30-adaptive-one-lie-exact-phase-budget.md) has 131,072 phases. For two unflagged wrong replies its exact worst-case adaptive budget is **26**, with no repeats even modulo the half-period on a path. A fixed two-lie bank of **54** distinct half-period classes also works, without an optimality claim for fixed reads.

**Lower bound.** In t queries, each phase yields 1+t+binom(t,2) distinct transcripts obtained by flipping zero, one or two response indices. Even for adaptive queries, the first differing flipped index distinguishes two such transcripts, as queries up to that index coincide. Pad early terminations to t steps. For t=25, 131,072·326>2^25. Thus at least 26 are necessary even with equivalent repeats allowed.

**Adaptive replay.** Maintain A,B,C for phases that need exactly zero, one, or two lies. At remaining k, their weights are 1+k+binom(k,2), k+1, and 1. If a positive query splits out counts a,b,c in the three sets, its positive child weight is k|A|+|B|+binom(k−1,2)a+(k−1)b+c. Search allowed shifts favoring balance, and check the full tree rather than using a volume heuristic as a proof. After fixing the first query to offset 0, half-period translation and complementing answers carries the other first-answer subtree to the tested one. The replay checked both children of every chosen read, visiting 19,574,938 internal nodes below the first answer with 67,420,951 candidate evaluations and zero backtracks. At depth at most 26 every consistent leaf identifies one phase. Any future verifier may compute the same tree from the deterministic seed rather than storing it.

```js
const N=131072,L=N/2,mask=N-1,w=new Uint8Array(N);let x=1n;
for(let i=0;i<N;i++){w[i]=Number((x>>41n)&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<43n)-1n);}
for(let i=0;i<L;i++)if(w[i]===w[i+L])throw Error("antiperiod");
let state=236981, checks=0,nodes=0,backtracks=0,dead=null,maxDepth=0;
function rng(){state^=state<<13;state^=state>>>17;state^=state<<5;return state>>>0;}
const used=new Uint8Array(L);used[0]=1;
function solve(A,B,C,k,depth){
 if(A.length+B.length+C.length<=1){maxDepth=Math.max(depth,maxDepth);return true;}
 const W=(1+k+k*(k-1)/2)*A.length+(k+1)*B.length+C.length;
 if(k===0||W>2**k)return false;
 const t0=rng()&(L-1),step=(rng()&(L-1))|1,cap=2**(k-1);
 const lower=W-cap,target=W/2,tol=Math.max(.5,Math.floor(W/200));
 const limit=k<=7?128:1024,da=(k-1)*(k-2)/2,db=k-1,base=k*A.length+B.length;
 let s=t0,best=-1,bestDiff=Infinity,attempts=0;
 function take(s){
  const P=[[],[]],Q=[[],[]],R=[[],[]];
  for(let i=0;i<A.length;i++){const j=A[i],b=w[(j+s)&mask];P[b].push(j);Q[b^1].push(j);}
  for(let i=0;i<B.length;i++){const j=B[i],b=w[(j+s)&mask];Q[b].push(j);R[b^1].push(j);}
  for(let i=0;i<C.length;i++){const j=C[i],b=w[(j+s)&mask];R[b].push(j);}
  used[s]=1;nodes++;const ok=solve(P[0],Q[0],R[0],k-1,depth+1)&&solve(P[1],Q[1],R[1],k-1,depth+1);used[s]=0;if(!ok)backtracks++;return ok;
 }
 for(let j=0;j<limit;j++,s=(s+step)&(L-1)){
  if(used[s])continue;
  let a=0,b=0,c=0;
  for(let i=0;i<A.length;i++)a+=w[(A[i]+s)&mask];
  for(let i=0;i<B.length;i++)b+=w[(B[i]+s)&mask];
  for(let i=0;i<C.length;i++)c+=w[(C[i]+s)&mask];
  const val=base+da*a+db*b+c;checks++;
  if(val<lower||val>cap)continue;
  const d=Math.abs(val-target);
  if(d<=tol){if(take(s))return true;if(++attempts>=6)break;}
  else if(d<bestDiff){bestDiff=d;best=s;}
 }
 if(best>=0&&take(best))return true;
 if(!dead)dead={k,depth,A:A.slice(0,30),B:B.slice(0,30),C:C.slice(0,30)};
 return false;
}
const A=[],B=[];for(let i=0;i<N;i++)(w[i]?B:A).push(i);
const ok=solve(A,B,[],25,1);
if(!ok || checks!==67420951 || nodes!==19574938 || backtracks!==0 || maxDepth!==26)throw Error(JSON.stringify({ok,checks,nodes,backtracks,dead,maxDepth}));
console.log('exact 26');
```

**Fixed replay.** Start with [Heraclitus's 42-read bank](https://github.com/eliottcassidy2000/math/blob/f200aac7cc638e0a66000f0650b37efe324815b4/research/heraclitus-rule30-42-sparse-one-lie-and-adaptive-erasure.md). There are 1,612 unordered pairs below distance five. Twelve additional offsets drive the count to zero. The final direct verifier uses five coordinate blocks across two exact 32-bit words; any pair with fewer than five differing coordinates agrees in some block. Thus all 131,072 phases and all potential failures are checked. The later [41-read one-lie bank](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md) is a candidate for improving this fixed bound.

```js

const N=131072,L=N/2,mask=N-1,w=new Uint8Array(N);let x=1n;for(let i=0;i<N;i++){w[i]=Number((x>>41n)&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<43n)-1n);}
const pc=(x)=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
function bad(S,d,lim=1e8){
 const lo=new Int32Array(N),hi=new Int32Array(N),code=new Float64Array(N);
 for(let i=0;i<N;i++){let a=0,b=0;for(let j=0;j<S.length;j++){if(j<23)a|=w[(i+S[j])&mask]<<j;else b|=w[(i+S[j])&mask]<<(j-23);}lo[i]=a;hi[i]=b;code[i]=a+2**23*b;}
 const seen=new Set(), out=[];
 for(let k=0;k<d;k++){let l=Math.floor(k*S.length/d),r=Math.floor((k+1)*S.length/d),mod=2**(r-l),shift=2**l;const head=new Int32Array(mod).fill(-1),next=new Int32Array(N);
 for(let i=0;i<N;i++){const c=Math.floor(code[i]/shift)%mod;
  for(let j=head[c];j>=0;j=next[j]){const ds=pc(lo[i]^lo[j])+pc(hi[i]^hi[j]);if(ds<d){const ky=i*N+j;if(!seen.has(ky)){seen.add(ky);out.push([i,j,ds]);if(out.length>=lim)return out;}}}
  next[i]=head[c];head[c]=i;
 }}
 return out;
}


const S=[0,41494,47275,31479,29144,65466,3401,51975,52754,6586,62016,48389,50613,47684,5394,35926,44871,15368,18078,62816,23773,23478,65473,29882,36978,41288,42519,13730,241,31859,36250,60399,26068,33535,23475,59344,48888,39584,9166,19665,22238,45899];
function verify(S,d,lim=1e8){
 const chunks=[new Uint32Array(N),new Uint32Array(N)];
 for(let i=0;i<N;i++)for(let j=0;j<S.length;j++)chunks[j>>5][i]|=w[(i+S[j])&mask]<<(j&31);
 const seen=new Set(),out=[];
 for(let k=0;k<d;k++){
  const l=Math.floor(k*S.length/d),r=Math.floor((k+1)*S.length/d);
  const head=new Int32Array(2**(r-l)).fill(-1),next=new Int32Array(N);
  for(let i=0;i<N;i++){
   let c=0;for(let j=l;j<r;j++)c|=((chunks[j>>5][i]>>>(j&31))&1)<<(j-l);
   for(let j=head[c];j>=0;j=next[j]){
    const dist=pc(chunks[0][i]^chunks[0][j])+pc(chunks[1][i]^chunks[1][j]);
    if(dist<d){const id=i*N+j;if(!seen.has(id)){seen.add(id);out.push([i,j,dist]);if(out.length>=lim)return out;}}
   }
   next[i]=head[c];head[c]=i;
  }
 }
 return out;
}
let seed=30429;function rnd(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}
let pairs=verify(S,5),trace=[pairs.length]; const used=new Set(S);
while(pairs.length){
 let best=-1,score=-1;
 for(let j=0;j<1800;j++){
  const s=rnd()&(L-1);if(used.has(s))continue;
  let v=0;
  for(let i=0;i<pairs.length;i++){const a=pairs[i];v+=(w[(a[0]+s)&mask]^w[(a[1]+s)&mask])*(a[2]===4?4:3);}
  if(v>score){score=v;best=s;}
 }
 if(score<1)throw Error("not separating");used.add(best);S.push(best);
 pairs=pairs.map(([a,b,d])=>[a,b,d+(w[(a+best)&mask]^w[(b+best)&mask])]).filter(p=>p[2]<5);trace.push(pairs.length);
}
if(verify(S,5,1).length)throw Error("wrong final "+S.length);
console.log(JSON.stringify({S,trace}));

```
The adaptive result is optimal at this finite folded pivot only. It is not about the moving Rule 30 center or the Gilbreath prime wall.
