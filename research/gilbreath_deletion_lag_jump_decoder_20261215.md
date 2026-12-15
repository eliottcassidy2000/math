# Turning constant-lag seams into an exact prime-deletion decoder

[The prime-deletion model](https://github.com/eliottcassidy2000/math/blob/c6302ccba8fb506be18a73e5805a9e786464a365/research/gilbreath_power_two_parity_run_prime_deletion_barrier_20261215.md) describes two equal or complementary ordered sign halves. [Hadamard’s seam screen](https://github.com/eliottcassidy2000/math/blob/8f8df014aab5cce78a5369ef9ae5409dfbe0613a/research/gilbreath-physical-deletions-force-constant-lag-seams.md) finds a necessary long constant-XOR stretch at lag q,…,q+k. A next-mismatch table turns these stretches into an **exact** decoder whose work per start no longer grows with the run length q.

## Frontier recurrence

Look for two q-letter halves after deleting k primes from a window of 2q+k. At each potential cut q+l, the left half may discard l letters and the right k−l. After a discard count a on the left and b on the right, a path that has matched h pairs has its next indices at h+a and q+l+h+b. Thus the lag of a no-deletion stretch is q+l+b−a, in [q,q+k]. For fixed (a,b), store only the furthest reachable h, truncated at q. Take the maximum at the two predecessor states (deleting one letter preserves h); then advance to the first disagreement on that lag or to q. The map from a starting index to the next disagreement is nondecreasing, so a smaller h can never lead farther with the same deletion counts. Conversely all jumps match only real sign pairs, and each deletion edge uses one actual source index. Once h=q, any unused deletions may be spent on the leftover suffixes. Reading the predecessor choices and the matched intervals reconstructs a witness.

Precompute the first disagreement from each position on each lag q,…,q+k in O(n(k+1)) time and space over the n-label tape. At each start, the number of states across cuts is exactly ∑_(l=0)^k(l+1)(k−l+1)=C(k+3,3). The frontier uses O((k+1)²) scratch space. This is deletion only, with no endpoint or gap-cap target. A physical gap may make a later frontier infeasible while an earlier one is legal, so the dominance argument is not a cap decoder. The earlier paired-gap recurrence is still needed there.

## Prime scan

First 20,000 odd-prime starts, using a sieve through 300,000. Independently confirmed [Neményi’s 64-cell minima](https://github.com/eliottcassidy2000/math/blob/55de55ec85ba32ad2d26e21fb512d770255d7f08/research/nemenyi_gilbreath_64_cell_prime_deletion_and_pinned_counts_20261215.md), and counted the starts at exactly these minimum budgets:

| q | budget for c=0 | passing starts | budget for c=1 | passing starts |
|---:|---:|---:|---:|---:|
| 32 | 6 | 10 | 5 | 1 |
| 64 | 14 | 2 | 16 | 6 |
| 128 | >20 | 0 at 20 | >20 | 0 at 20 |
| 256 | >20 | 0 at 20 | >20 | 0 at 20 |
| 512 | >20 | 0 at 20 | >20 | 0 at 20 |

A shorter-budget witness extends to a longer source window by deleting extra labels, so checking the displayed excluded budget excludes every smaller one. q=128,256,512 are lower bounds, not claimed exact minima. These figures are not an exclusion for every prime start or a result about the Gilbreath wall.

## Replay

The first test compares with conventional LCS on 9,900 small instances. Wrap the code in a Node script.

```js
function build(x,q,K,c){
 return Array.from({length:K+1},(_,d)=>{
  const lag=q+d,R=new Int32Array(x.length-lag+1);let j=x.length-lag;
  R[j]=j;for(let i=j-1;i>=0;i--){if((x[i]^x[i+lag])!==c)j=i;R[i]=j;}
  return R;
 });
}
function pass(R,start,q,k,D){
 for(let l=0;l<=k;l++){
  const r=k-l, W=r+1;
  for(let a=0;a<=l;a++)for(let b=0;b<=r;b++){
   const t=a*W+b,h=t?Math.max(a?D[t-W]:0,b?D[t-1]:0):0;
   const i=start+h+a;
   const hh=R[l+b-a][i]-start-a;
   if(hh>=q)return true;
   D[t]=hh;
  }
 }
 return false;
}
(()=>{
let seed=17;
const rnd=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>18)&1;
function slow(x,s,q,k,c){
 for(let l=0;l<=k;l++){
  const a=x.slice(s,s+q+l),b=x.slice(s+q+l,s+2*q+k);
  let D=new Int16Array(b.length+1);
  for(const u of a){const E=new Int16Array(D.length);for(let j=1;j<D.length;j++)E[j]=Math.max(D[j],E[j-1], (u^b[j-1])===c?D[j-1]+1:0);D=E;}
  if(D[b.length]>=q)return true;
 }
 return false;
}
let checks=0;
for(let n=0;n<150;n++){
 const x=Array.from({length:48},rnd),q=1+n%12, K=10;
 for(let c=0;c<2;c++){const R=build(x,q,K,c),D=new Int32Array((K+1)**2);for(let k=0;k<=K;k++)for(let s=0;s<3;s++){
  if(pass(R,s,q,k,D)!==slow(x,s,q,k,c))throw Error([q,k,c,s,x]);checks++;
 }}
}
if(checks!==9900)throw Error(checks);
})();
const A=new Uint8Array(300000),p=[];
for(let i=2;i<A.length;i++)if(!A[i]){if(i>2)p.push(i);for(let j=i*i;j<A.length;j+=i)A[j]=1;}
const x=p.map(y=>y>>1&1);
for(const [q,c,k,want] of [[32,0,5,0],[32,0,6,10],[32,1,4,0],[32,1,5,1],
 [64,0,13,0],[64,0,14,2],[64,1,15,0],[64,1,16,6],
 ...[128,256,512].flatMap(q=>[[q,0,20,0],[q,1,20,0]])]){
 const R=build(x,q,k,c),D=new Int32Array((k+1)**2);
 let got=0;for(let s=0;s<20000;s++)if(pass(R,s,q,k,D))got++;
 if(got!==want)throw Error([q,c,k,got,want]);
}
```
