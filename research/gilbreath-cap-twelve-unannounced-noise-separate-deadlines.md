# A decoder that does not know which raw-noise model is in force

Work on the usual 32 [maximal cap-twelve templates](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md). Before querying, promise **either** at most one unflagged wrong source bit, **or** at most two flagged erased source bits. Do not tell the decoder which promise applies. These are alternatives, not simultaneous faults. On a clean transcript both promises are still possible.

In the [specified optimal thirty-site pool](https://github.com/eliottcassidy2000/math/blob/e4a195260120776e7ed0394a4e6268df72aa974f/research/gilbreath-cap-twelve-exact-thirty-raw-source-reads.md), with one tree for both promises, the exact pairs of worst-case deadlines (wrong bit, erasures) are **(9,8)** with phase known and **(10,9)** with phase unknown, when the wrong-bit deadline is kept optimal. The wrong-bit deadlines are sharp by [the transcript count](https://github.com/eliottcassidy2000/math/blob/15574153fa48b82cc5e763354e52e25a074228f8/research/gilbreath-cap-twelve-optimal-adaptive-nine-ten.md). The erasure deadlines are one larger than the optima when told to use the [pure-erasure decoder](https://github.com/eliottcassidy2000/math/blob/d0adf5e09d4b999e94bf9bddf0531098dc847688/research/euler-cap-twelve-adaptive-two-erasure-seven-eight.md). On the known-phase problem the (9,7) pair is impossible even allowing **all 165** sites. **Allowing all 165 sites, (10,8) is achievable in the unknown-phase problem.** Thus, without the pool restriction, both pure-mode deadlines can be met by the same tree when the starting phase is unknown (not when it is known, at the respective optimal deadlines).

The lower bounds on the unknown-phase problem apply even to a shape-only decoder. On an unerased transcript of depth at least three, opposite phases cannot both lie within one error. At depth at most two, each shape still has at least one compatible phase under the one-error promise (the two phase words are complementary). On a transcript with an erasure, there can be no erroneous bit, so one nonerased bit excludes one phase of each shape; without any nonerased bits all shapes are possible.

## Why the modes matter

Before the first erasure carry the candidate sets A and B with zero and one mismatches. A bit answer has the usual one-error transition. An erasure switches permanently to the pure-erasure mode, retaining only A and allowing one more erasure. A nonterminal state may be forbidden solely because it could still be on the erasure promise when that deadline runs out. This is different from solving the two promise problems separately, and from combined one-lie-plus-one-erasure correction. The latter is impossible for the full tapes: an adversary can hide one of the three differing positions of a nearest pair and split the other two between them. That common transcript argument also applies to adaptive querying.

## Exact replay and completeness of the exclusion

Use the previous wheel replay through prime 163, leaving its final map A. In pure erasure mode with k reads and d erasures remaining, reject a candidate set bigger than 2^(k−d). It is enough to consider tests splitting the current set: a constant test cannot help against the branch that reports its constant without spending an erasure. For a mixed-mode candidate set use the usual one-error transcript weight plus the pure-erasure capacity on A. When two available tests agree or complement on all live candidates, exchanging their position names and, if needed, the bit branches exchanges the remaining games. It is therefore safe to keep one of them as the next test. The search enumerates every unpruned possibility, and a second pass checks that an upper-bound tree has neither ambiguous leaves nor repeated positions.

~~~js

function dual(W,ph,L,E,pool){
 const n=W.length,full=(1n<<BigInt(ph*n))-1n,U=pool.map((_,i)=>1n<<BigInt(i));
 const M=pool.map(j=>W.reduce((s,w,i)=>{
 const b=w[j]>>1&1;return s|(BigInt(b)<<BigInt(i))|(ph===2?BigInt(1^b)<<BigInt(i+n):0n);
 },0n));
 const pc=x=>{let c=0;for(;x;x&=x-1n)c++;return c;};
 let calls=0;const no=new Set(), er=new Set();
 function et(a,u,d,k){
  calls++;const nn=pc(a);if(nn<=1)return -1;
  if(k<=d||nn>2**(k-d))return false;
  const tag=[a,u,d,k].join();if(er.has(tag))return false;
  const Q=[],seen=new Set();
  for(let j=0;j<M.length;j++)if(!(u&U[j])){
   const x=a&M[j],y=a^x,s=x<y?x:y;if(seen.has(s))continue;seen.add(s);
   const z=Math.max(pc(x),pc(y));
   if(x&&y&&z<=2**(k-1-d))Q.push([j,x,y,z]);
  }
  Q.sort((x,y)=>x[3]-y[3]);
  for(const [j,x,y] of Q){
   const v=u|U[j],a=et(x,v,d,k-1);if(a===false)continue;
   const b=et(y,v,d,k-1);if(b===false)continue;
   const c=d?et(x|y,v,d-1,k-1):-1;
   if(c!==false)return [j,b,a,c];
  }
  er.add(tag);return false;
 }
 function dt(a,b,u,t){
  calls++;if(pc(a|b)<=1)return -1;
  const k=L-t, r=E-t;
  if(k<=0||(k+1)*pc(a)+pc(b)>2**k||a&&(r<=0||pc(a)>2**Math.max(0,r-2)))return false;
  const tag=[a,b,u,t].join();if(no.has(tag))return false;
  const Q=[],seen=new Set(),s=a|b;
  for(let j=0;j<M.length;j++)if(!(u&U[j])){
   const x=M[j],y=full^x,m=s&x,n=s&y,z=m<n?m:n;
   if(seen.has(z))continue;seen.add(z);
   const a1=a&x,a0=a&y,b1=(b&x)|a0,b0=(b&y)|a1;
   const p=k*pc(a0)+pc(b0), q=k*pc(a1)+pc(b1);
   if(Math.max(p,q)<=2**(k-1))Q.push([j,a0,b0,a1,b1,p,q]);
  }
  Q.sort((x,y)=>Math.max(x[5],x[6])-Math.max(y[5],y[6]));
  for(const [j,a0,b0,a1,b1,p,q] of Q){
   const v=u|U[j];
   const s=et(a,v,1,r-1);if(s===false)continue;
   const x=dt(a0,b0,v,t+1);if(x===false)continue;
   const y=dt(a1,b1,v,t+1);if(y!==false)return [j,x,y,s];
  }
  no.add(tag);return false;
 }
 const T=dt(full,0n,0n,0);if(T===false)return {ok:false,calls};
 const count={leaves:0,maxL:0,maxE:0};
 function check(T,a,b,u,t,e){
  if(T===-1){if(pc(a|b)>1)throw Error("bad leaf");
   if(a|b){
    count.leaves++;
    if(e===null){count.maxL=Math.max(count.maxL,t);if(a)count.maxE=Math.max(count.maxE,t);}
    else count.maxE=Math.max(count.maxE,t);
   }
   return;
  }
  const [j,z,o,h]=T,bm=M[j],cm=full^bm,v=u|U[j];
  if(u&U[j])throw Error("reread");
  if(e===null){
   check(z,a&cm,(b&cm)|(a&bm),v,t+1,null);
   check(o,a&bm,(b&bm)|(a&cm),v,t+1,null);
   if(a)check(h,a,0n,v,t+1,1);
  }else{
   check(z,a&cm,0n,v,t+1,e);check(o,a&bm,0n,v,t+1,e);
   if(e)check(h,a,0n,v,t+1,e-1);
  }
 }
 check(T,full,0n,0n,0,null);
 if(count.maxL>L||count.maxE>E)throw Error(JSON.stringify(count));
 return {ok:true,calls,...count};
}
const p=[132,133,134,30,31,32,78,104,86,95,65,125,49,69,23,148,57,116,158,149,17,16,107,8,6,141,50,11,153,156];
const W=[...A.values()], full=Array.from({length:165},(_,i)=>i);
const X=dual(W,1,9,8,p), Y=dual(W,2,10,9,p);
if(!X.ok||!Y.ok||X.maxL!==9||X.maxE!==8||Y.maxL!==10||Y.maxE!==9)
 throw Error("failed upper certificate");
if(dual(W,1,9,7,p).ok||dual(W,2,10,8,p).ok||dual(W,1,9,7,full).ok)
 throw Error("unexpected tighter deadline");
const Z=dual(W,2,10,8,full);
if(!Z.ok||Z.maxL!==10||Z.maxE!==8||Z.leaves!==2432)
 throw Error("all-site unknown-phase certificate failed");
~~~

All claims are about the certified finite template family and the named source probes, not about a full prime-gap or Rule 30 conjecture.
