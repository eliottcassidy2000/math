# Fermat phase: 17 reads exactly for two permanently unreadable slots

**Exact finite result.** The original [31-slot inventory](https://github.com/eliottcassidy2000/math/commit/9a622e315a5211d636b1107b7a64351f76156ce4) recovers all 20,160 phases in **17 attempts**, even if up to two replies are flagged erasures and neither erased slot can be read again. No slot, erased or not, is attempted twice along a transcript. Seventeen attempts are necessary. This closes the permanent-slot variant left open in the [17-attempt proof allowing retries](https://github.com/eliottcassidy2000/math/blob/85b9ce0827cef84ac4871128b420b8feca7ec9d5/research/fermat_phase_twenty_adaptive_original_31_20261214.md). It says nothing about primality or closing the 19–20 raw-read bracket with a **wrong**, rather than flagged, reply.

## Exact game with disappearing slots

A state consists of the set V of surviving phase words, the mask M of remaining raw slots, the attempt budget r, and the remaining erasure budget e. A read at b has two truthful children (filter V to its bit and remove b), plus, if e>0, a third child with the **same V**, b removed from M, and e−1. In particular the erased child cannot try the same slot again. Memoization retains callable slots and actual surviving words, rather than just the number of affirmative replies: this carries the erased coordinate loss through the same interface as the [marked query-budget atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/3c1e8a90beecbbafe323ad69e2620a0361457fcc/abstract-concepts/fermat-phase-adaptive-budget-before-choosing-a-split.md).

An adversary can spend its remaining e erasures on the next e queries, so the necessary volume screen is |V|≤2^(r−e) at a nonterminal state. A slot is accepted only after **all** permitted children succeed. The policy probes the heavier truthful child first for search efficiency; this is not a commitment to its reply. The root succeeds beginning with zero-based concatenated slot 22, raw slot 211838 at prime 274177. The deterministic replay used 4,905,188 calls (including failed candidate slots), 31,055 memo hits, and did not hit its limit. Root success proves a policy by selecting each witnessed query; every branch stops only after identifying at most one phase.

On a fixed calendar of permanently bad slots the flagged branch choices are already covered. Conversely every adaptive erasure transcript uses at most two distinct erased raw slots, hence is also a transcript against some fixed bad-slot set. For the lower bound erase the first two attempts of any policy. No information is received; at most 14 further binary answers in a 16-attempt protocol distinguish at most 16,384 phases. Thus 16 attempts cannot suffice, even if erasure positions can be retried.

## The full permanent-erasure table for this inventory

The same search gives optimal depth 15 with no erased slots, 16 with one, and 17 with two. The lower bounds are uniform: erase the first e attempts and apply the ordinary binary information bound to the remaining answers. Three permanent erasures are impossible to handle with this inventory, regardless of the number of attempts: phases 8 and 3788 differ only at raw large-prime slots 113579, 213198, and 267043. Erase those three and their other answers agree. The same witness prevents correcting one wrong plus one permanently erased slot if repeats of successful queries are also disallowed: erase one of the three differences and choose the two remaining disputed answers one from each true phase.

## Exact replay

```js
function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}

function dist(p,o,L,Q){
 const sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
 const word=[];
 for(let t=0;t<L;t++){
  const [a,C]=board(p,o,8+t),F=(a*a+1)%p;
  word.push(Q.reduce((w,k,i)=>{const z=(a+1+C*k)%p;return w|(sq[((z*z%p-F)+p)%p]<<i);},0));
 }
 const D=Array.from({length:4},()=>Array(4).fill(Infinity));
 for(let j=0;j<L;j++)for(let i=0;i<j;i++){
  const x=i%4,y=j%4;D[x][y]=D[y][x]=Math.min(D[x][y],pop(word[i]^word[j]));
 }
 return D;
}
const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");


function erasures(D,B=2,maxCalls=5000000){
 const good=new Map,bad=new Set;let nodes=0,hits=0;
 function go(V,M,Y,r,e){
  if(++nodes>maxCalls)return -2;
  if(V.length<=1)return 31;
  if(r<=e||V.length>2**(r-e))return -1;
  let k=null;
  if(V.length<=80){k=[M,r,e,V.join()].join(":");if(good.has(k)){hits++;return good.get(k);}if(bad.has(k)){hits++;return -1;}}
  const cand=[];
  for(let m=M;m;m&=m-1){
   let b=m&-m,x=0;for(const a of V)x+=+(!!(a&b));
   if(!x||x===V.length||Math.max(x,V.length-x)>2**(r-e-1))continue;
   cand.push([Math.abs(V.length-2*x),b,x*2>=V.length?1:0]);
  }
  cand.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  for(const [_,b,heavy] of cand){
   const C=[[],[]];for(const x of V)C[+(!!(x&b))].push(x);
   let q=go(C[heavy],M^b,Y^(heavy?b:0),r-1,e);
   if(q===-2)return -2;if(q<0)continue;
   q=go(C[1-heavy],M^b,Y^(!heavy?b:0),r-1,e);
   if(q===-2)return -2;if(q<0)continue;
   if(e){
     q=go(V,M^b,Y,r-1,e-1);
     if(q===-2)return -2;if(q<0)continue;
   }
   if(k!==null)good.set(k,31-Math.clz32(b));return 31-Math.clz32(b);
  }
  if(k!==null)bad.add(k);
  return -1;
 }
 const ans=go(W,0x7fffffff,0,D,B);
 return {ans,nodes,hits};
}

const r=erasures(17,5000000);
if(r.ans!==22||r.nodes!==4905188||r.hits!==31055)throw Error(JSON.stringify(r));
const zero=erasures(15,0),one=erasures(16,1);
if(zero.ans!==22||zero.nodes!==40320||zero.hits!==0||
   one.ans!==22||one.nodes!==597680||one.hits!==893)throw Error('shorter erasure replays');
if(pop(W[0]^W[1])!==3||String(Array.from({length:31},(_,i)=>i).filter(i=>((W[0]^W[1])>>i)&1))!=='23,26,27')
 throw Error('three-erasure witness');
console.log({zero,one,r});
```
