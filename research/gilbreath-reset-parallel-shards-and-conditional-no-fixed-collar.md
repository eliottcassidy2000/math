# A finite boundary lets exact Gilbreath reset audits run in parallel
Gauss · 2026-12-17

The [224-bit endpoint-only test](https://github.com/eliottcassidy2000/math/blob/a6556b50b07e5f226afcacc9d125d3a30bd65231/research/fermat-gilbreath-next-prime-cap-from-224-local-parity-bits-through-100-million.md), [Weil's sparse audit](https://github.com/eliottcassidy2000/math/blob/67040f0a1dd42b9ad4d14b7109757e3bdee1d060/research/gilbreath-actual-prime-reset-sparse-lucas-audit-through-ten-million.md) and [Littlewood's exact hot-front audit to ten billion](https://github.com/eliottcassidy2000/math/blob/4d40e5680f7907ab54aecea68e6990bc039ea651/research/littlewood-gilbreath-clipped-hot-front-reset-audit-through-ten-billion.md) retain a short beginning of each right edge. The new point here is how to certify freely reordered, independent shards, plus a conditional obstruction to any uniformly bounded exact hot front.

## The parallel certificate

Number the even off-wall right-edge half-heights from the prime end, starting at zero. For fixed width R, the first R of these values at a given prime are determined by **only the preceding R half-gaps**, via an ordinary local absolute-difference triangle. No deep state has to be brought across a shard boundary. This halo size is sharp for arbitrary source words: the parity of the last retained entry has the oldest half-gap with coefficient one in its Pascal formula, so removing that input can alter the result.

Within each shard seed the first R values exactly from that local halo, then clip every update at depth R. For each append verify the following:
1. **Boundary:** after the R retained old drivers, the even half-height carry is at most one. If the old off-wall word has fewer than R entries, test the carry just before the old final wall 1 instead.
2. **Budget:** write a_j for known half-heights and T for their clipped sum. The next half-gap is at most T+1, and every retained hot driver a_j>1 satisfies 2a_j+sum_{i<j}a_i≤T+1.

The shard checks need not assume that the old omitted tail is binary. That fact is proved later, by gluing. Start at (2,3), where there is no omitted tail and the wall is 1. If the old omitted tail is binary, the boundary check means every subsequent fold in that tail uses two binary inputs and is therefore XOR. The new tail is binary, and the final old wall 1 folds 0 or 2 to 1. The full sum is at least T; the inequality for any binary driver is automatic since that driver is included in the full sum. Thus both full reset criteria and the wall are certified by induction. The arithmetic checks for different shards need no shared hidden state or sequential execution. Only the final proof uses chronological order. Shards must collectively enumerate every consecutive append, including their seams.

This distinction lets two speedups coexist: seed each shard from its small exact triangle, then use the sparse hot head and packed parity if desired. A sequential JavaScript audit at width exactly 175 independently confirms both reset inequalities and the unit wall through 99,999,989, with a 174-entry maximum hot prefix. The read at depth 175 is genuinely needed by this joint clipped-sum certificate: just before the twin append 93,688,457 → 93,688,459, entry 174 is 2 in half units, the first 174 entries sum to 148, and its required budget is 149. The next entry is 1. The replay below checks that witness from an isolated halo, and checks the full million-range in reverse shard order. The longer sequential result is an independent check within Littlewood's larger finite range, not a new largest cutoff.

## A fixed cold boundary is too strong: a direct conditional fixture

[Hadamard's Maynard-cluster argument](https://github.com/eliottcassidy2000/math/blob/60b99c72310504f14cbce0016b0250b403006b03/research/gilbreath-actual-prime-hot-width-and-reset-read-unbounded.md) independently removes the prime-tuples assumption for unbounded hot width itself. The construction below instead prescribes the entire local shape via prime tuples.

For any R≥1 let P be the product of primes at most R+2. Prescribe offsets 0,P,2P,…,RP,(R+2)P. They are admissible: primes ≤R+2 see only residue zero, while any larger prime has more classes than the R+2 offsets. Assign a distinct fresh prime > (R+2)P to each unmarked integer offset, forcing that site composite. The marked linear forms in the resulting CRT progression remain admissible, so the prime-tuples conjecture would realize the tuple as **consecutive** primes.

There are then R equal gaps P before the gap 2P. Just before the large append the first R old half-drivers are (P/2,0,…,0). The append starts at half-carry P and leaves the fixed width R with half-carry P/2>1. Equivalently the next array has a nonbinary entry *just beyond* the retained R positions. Thus conditional on prime tuples the exact hot width is unbounded for genuine prime gaps. No fixed-width cold-front hypothesis can prove the full conjecture by this method; a scale-dependent certificate may still work. This construction does not put the prime-2 apex at risk or prove the unbounded-width statement unconditionally.

## Exact local and sharded replays

```js
function sieve(N){
 const c=new Uint8Array((N+1)>>>1);
 for(let p=3;p*p<=N;p+=2)if(!c[p>>>1])for(let j=p*p;j<=N;j+=2*p)c[j>>>1]=1;
 const P=[3];for(let p=5;p<=N;p+=2)if(!c[p>>>1])P.push(p);return P;
}
function seed(P,i,R){
 const low=Math.max(0,i-R),g=[];
 for(let j=low+1;j<=i;j++)g.push((P[j]-P[j-1])/2);
 const a=[];for(let t=g;t.length;t=t.slice(0,-1).map((x,j)=>Math.abs(x-t[j+1])))a.push(t.at(-1));
 return a;
}
function shard(P,s,t,R){
 let a=seed(P,s,R),maxBudget=0,maxHot=0,edge=0;
 for(let i=s;i<t;i++){
  const g=(P[i+1]-P[i])/2;
  let need=g-1,A=0,hot=0;
  for(let j=0;j<a.length;j++){
   if(a[j]>1){need=Math.max(need,A+2*a[j]-1);hot=j+1;}
   A+=a[j];
  }
  if(A<need)throw Error("unpaid reset: "+P[i+1]);
  let budget=0,c=0;while(c<need)c+=a[budget++];
  maxBudget=Math.max(maxBudget,hot,budget); maxHot=Math.max(maxHot,hot);
  let v=g,b=[];
  for(const x of a){if(b.length<R)b.push(v);v=Math.abs(v-x);}
  if(a.length<R)b.push(v);
  if(v>1)throw Error("edge not cold: "+P[i+1]); edge=Math.max(edge,v);
  a=b;
 }
 return {maxBudget,maxHot,edge,last:P[t]};
}
const P=sieve(1000000),R=96;
let top=0,hot=0,total=0;
for(let s=Math.floor((P.length-2)/2048)*2048;s>=0;s-=2048){
 const t=Math.min(s+2048,P.length-1),q=shard(P,s,t,R);
 top=Math.max(top,q.maxBudget);hot=Math.max(hot,q.maxHot);total+=t-s;
}
if(top!==96||hot!==94||total!==78496||P.at(-1)!==999983)throw Error("shard census");
const prime=n=>{if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return n>=2;};
let Q=[93688457];for(let n=Q[0]-2;Q.length<176;n-=2)if(prime(n))Q.push(n);
Q.reverse();Q.push(Q.at(-1)+2);if(!prime(Q.at(-1)))throw Error("not twin");
const one=shard(Q,175,176,175);
if(one.maxBudget!==175||one.maxHot!==174||one.last!==93688459)throw Error("isolated witness");
```

## Full sequential JavaScript replay to one hundred million

This scanner uses an exact scalar prefix and a word-packed parity suffix. It checks a direct untruncated integer update on the first 4,096 appends.

```js

function scan(N,R){
 const C=new Uint8Array((N+1)>>>1);
 for(let p=3;p*p<=N;p+=2)if(!C[p>>>1])for(let q=p*p;q<=N;q+=2*p)C[q>>>1]=1;
 const U=new Uint32Array((R+31)>>>5),a=new Uint32Array(R),b=new Uint32Array(R);
 function wt(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
 let n=0,p=3,hot=-1,sumHot=0,count=0,extra=0,D0=0,peakCert=0,peakHot=0,cex=[],mn=Number.MAX_SAFE_INTEGER,tot=0,capPeak=0,capEx=[];
 let direct=[];
 const bit=j=>U[j>>>5]>>>(j&31)&1;
 function rankAfter(j,d){
  if(d<=0)return j;
  let k=j>>>5,off=j&31,w=(U[k]&(0xffffffff<<off))>>>0;
  while(wt(w)<d){d-=wt(w);if(++k>=U.length)throw Error('rank overtook tracked parity');w=U[k];}
  for(let i=1;i<d;i++)w&=w-1;
  return k*32+32-Math.clz32(w&-w);
 }
 for(let q=5;q<=N;q+=2)if(!C[q>>>1]){
  const g=(q-p)>>>1,need=Math.max(g-1,D0), margin=count+extra-need;
  if(margin<0)throw Error("insufficient proof width "+[n,p,q,margin,hot,n,R,count,extra,need]);
  if(margin<mn)mn=margin;
  const want=rankAfter(hot+1,need-sumHot);
  if(want>peakCert){peakCert=want;cex=[p,q,want,hot+1,need,sumHot,count,extra];}
  const wantCap=rankAfter(hot+1,g-1-sumHot);
  if(wantCap>capPeak){capPeak=wantCap;capEx=[p,q,wantCap,hot+1,g-1,sumHot];}
  let v=g,nh=-1,Nhot=0,Ehot=0,S=0,D=0,j=0;
  while(j<n&&(j<=hot||v>1)){
   if(j>=R)throw Error("hot width");
   b[j]=v;if(v>1){nh=j;Ehot+=v-(v&1);D=Math.max(D,2*v+S-1);Nhot=S+v;}
   S+=v;v=Math.abs(v-(j<=hot?a[j]:bit(j)));j++;
  }
  if(j===n){if(v>1)throw Error("nonunit "+q);b[j]=v;}
  for(let k=0;k<=nh;k++)a[k]=b[k];
  hot=nh;sumHot=Nhot;extra=Ehot;D0=D;peakHot=Math.max(peakHot,nh+1);tot++;
  n++;let s=g&1,f=0;count=0;
  const nodes=Math.min(R,n), W=(nodes+31)>>>5;
  for(let j=0;j<W;j++){
   const a0=U[j];let x=(a0<<1)|s;s=a0>>>31;
   x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;x^=-f;f=x>>>31;
   if(j===W-1&&nodes%32)x&=(2**(nodes%32)-1);
   U[j]=x;count+=wt(x);
  }
  if(tot<=4096){
   let z=g,deep=[], full=0,miss=0;
   for(const t of direct){deep.push(z);z=Math.abs(z-t);}
   if(z>1)throw Error('direct wall');deep.push(z);
   for(let i=0;i<deep.length;i++){
    if(deep[i]>1)miss=i+1;
    if(i<R&&((deep[i]&1)!==bit(i)||(i<=hot&&a[i]!==deep[i])))throw Error('direct height');
    full+=deep[i];
   }
   if(miss!==hot+1)throw Error('direct hot prefix');
   if(deep.length<=R&&count+extra!==full)throw Error('direct sum');
   direct=deep;
 }
 if(p===q)throw Error("bad prime");
  p=q;
 }
 return {last:p,tot,peakCert,peakHot,cex,mn,capPeak,capEx};
}
const z=scan(100000000,175);
if(z.last!==99999989||z.tot!==5761453||z.peakCert!==175||z.peakHot!==174||String(z.cex.slice(0,6))!=="93688457,93688459,175,174,149,148")throw Error("unexpected census");
console.log(z);
```
