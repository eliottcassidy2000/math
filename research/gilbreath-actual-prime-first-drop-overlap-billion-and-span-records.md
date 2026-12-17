# First-drop collisions on actual consecutive primes: overlap exclusion and span records

The [locally admissible shortest-span classification](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md) does not require its sites to be consecutive primes. Here are two finite checks which impose actual consecutiveness. The marked control is the first two and last half-gaps, sum, all triangle valuations including zeros, and the top row modulo 2^s. The two first strict drops must be distinct, at depths at least two, and to nonzero values. These are internal prime-gap windows, not the leading wall of Gilbreath's conjecture.

## Two shared gaps: no collision through one billion

Among nine consecutive odd primes up to 10^9, there are 2,912 tapes whose two windows at separation three have equal first two and last gaps with b≥2a. Of those, 113 have the same sum and nonzero transfer, and 49 have even transfer. **None of the 49 has the same full valuation triangle**, even without requiring different drops. Thus the exclusion applies simultaneously to all s≥1. The two-shared-gap reduction comes from the [maximal overlap proof](https://github.com/eliottcassidy2000/math/blob/4aae3828dd828b30e397e149210be68c5b35006b/research/gilbreath-maximal-overlap-five-gap-first-drop-controls.md). The bound is on the last prime, not on the start.

## Unrestricted separation: exact finite physical span

For all pairs of five-gap windows ending at or below 50,000,000, regardless of the number of intervening primes, the minimum measured from the first prime of the earlier window to the last prime of the later window is as follows. For comparison, the last column uses only the locally admissible sieve, without imposing actual primality or consecutiveness.

| Bits | Actual finite minimum | Starts of the witnesses | Sieve minimum |
|---:|---:|---|---:|
| 1–3 | 2,808 | 19,320,493 and 19,323,223 | 106, 106, 116 |
| 4 | 3,462 | 11,074,907 and 11,078,297 | 132 |
| 5 | 311,004 | 29,660,339 and 29,971,241 | 180 |
| ≥6 | no pair in this census | — | — |

The half-gap rows are respectively (5,10,20,3,1) vs (5,10,12,11,1); (3,7,18,3,5) vs (3,7,2,19,5); and (1,8,36,4,2) vs (1,8,4,36,2). All three witnesses have first-drop depths 3 and 2 in chronological order. Trial division independently checks the prime endpoints and every intervening integer within each five-gap window.

For the unrestricted scan, for each signature and first-drop depth retain only the latest start. For any fixed later window and rival depth this minimizes the physical span among all earlier representatives. The marked sum and the other three fixed top entries make one middle-entry residue enough. The absence at six bits implies absence at higher precision. Neither census gives an infinite exclusion.

## Replay, JavaScript

The counters on the first scan include the count of odd primes, then endpoint match with b≥2a, exact and nonzero transfer, even transfer, equality of valuation tapes, and positive distinct drops. The second census prints one finite minimizer per precision.
```js
function scanOverlap(N){
 const block=1<<20,root=Math.floor(Math.sqrt(N)),ps=[];
 for(let p=3;p<=root;p+=2)if(ps.every(q=>q*q>p||p%q))ps.push(p);
 function* primes(){for(let z=3;z<=N;z+=2*block){
  const m=Math.min(block,1+Math.floor((N-z)/2)),A=new Uint8Array(m), hi=z+2*(m-1);
  for(const p of ps){if(p*p>hi)break;let x=Math.max(p*p,Math.ceil(z/p)*p);if(x%2===0)x+=p;for(let i=(x-z)/2;i<m;i+=p)A[i]=1;}
  for(let i=0;i<m;i++)if(!A[i])yield z+2*i;
 }}
 let P=[],counts=[0,0,0,0,0,0], best={},hits=[];
 const val=n=>n===0?99:31-Math.clz32(n&-n);
 function tri(A){let vals=[],left=[],d=0;while(A.length){if(left.length&&!d&&A[0]<left.at(-1))d=left.length;left.push(A[0]);vals.push(...A.map(val));A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));}return {vals:vals.join(),left,d};}
 for(const p of primes()){
  counts[0]++;P.push(p); if(P.length<9)continue;
  const u=P[0],a=(P[1]-u)/2,b=(P[2]-P[1])/2,c=(P[3]-P[2])/2; 
  if(b>=2*a && P[4]-P[3]===2*a&&P[5]-P[4]===2*b&&P[8]-P[7]===2*b){
   counts[1]++;const e=(P[6]-P[5])/2,d=e-c,f=(P[7]-P[6])/2;
   if(d&&f===a-d){counts[2]++;
    if(d%2===0){counts[3]++;
     const A=tri([a,b,c,a,b]),B=tri([a,b,e,f,b]);
     if(A.vals===B.vals){counts[4]++;
      if(A.d>=2&&B.d>=2&&A.d!==B.d&&A.left[A.d]&&B.left[B.d]){
       counts[5]++;const v=val(d), span=p-u;
       if(!best[v]||span<best[v].span)best[v]={P:P.slice(),v,span,a,b,c,d,A:A.left,B:B.left};
       if(hits.length<20)hits.push({u,v,span,a,b,c,d});
      }
     }
    }
   }
  } P.shift();
 }return {N,counts,best,hits};
}
function scanSpan(N){
 const block=1<<20,root=Math.floor(Math.sqrt(N)),ps=[];
 for(let p=3;p<=root;p+=2)if(ps.every(q=>q*q>p||p%q))ps.push(p);
 function* primes(){for(let z=3;z<=N;z+=2*block){
  const m=Math.min(block,1+Math.floor((N-z)/2)),A=new Uint8Array(m), hi=z+2*(m-1);
  for(const p of ps){if(p*p>hi)break;let x=Math.max(p*p,Math.ceil(z/p)*p);if(x%2===0)x+=p;for(let i=(x-z)/2;i<m;i+=p)A[i]=1;}
  for(let i=0;i<m;i++)if(!A[i])yield z+2*i;
 }}

 let P=[], maps=Array.from({length:8},()=>new Map()),best=Array(8).fill(null),near=0;
 const val=n=>n===0?99:31-Math.clz32(n&-n);
 function tri(A){let vals=[],left=[],d=0;while(A.length){if(left.length&&!d&&A[0]<left.at(-1))d=left.length;left.push(A[0]);vals.push(...A.map(val));A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));}return {vals:vals.join(),left,d};}
 for(const p of primes()){
  P.push(p);if(P.length<6)continue;
  let W=P.slice(1).map((x,i)=>(x-P[i])/2),T=tri(W),u=P[0];
  if(T.d>=2&&T.left[T.d]>0){
   near++;
   const key=[W[0],W[1],W[4],p-u,T.vals].join(":");
   for(let s=1;s<=8;s++){
    const k=key+":"+W[2]%(2**s),M=maps[s-1],entry=M.get(k)??[];
    for(let d=2;d<=4;d++)if(d!==T.d&&entry[d]&&(!best[s-1]||p-entry[d][0]<best[s-1].span)){
     const Q=entry[d]; best[s-1]={p0:Q[0],p1:u,span:p-Q[0],first:Q.slice(1).map((x,i)=>(x-Q[i])/2),second:W,depths:[d,T.d]};
    }
    entry[T.d]=P.slice();M.set(k,entry);
   }
  }
  P.shift();
 }return {N,near,best};}
const x=scanOverlap(1000000000), y=scanSpan(50000000);
if(JSON.stringify(x.counts)!=="[50847533,2912,113,49,0,0]")throw Error("overlap");
if(y.near!==825712 || JSON.stringify(y.best.map(h=>h?.span??null))!=="[2808,2808,2808,3462,311004,null,null,null]")throw Error("span");
```
