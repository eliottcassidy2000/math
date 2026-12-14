# The first cyclic cap jumps to 15 and then 29

Use [Shannon's depth-one marked graph](https://github.com/eliottcassidy2000/math/blob/b1da087d8eeb7af81e2a91633136a82540c1b903/research/gilbreath_depth_one_joint_wheel_gap_cap_frontier_20261214.md), in which divided gaps stay in 1,…,C and consecutive heights differ by exactly one. Use a single common normalized position modulo the product of the missing primes. This is the same graph, streamed by implicitly generating the two possible outgoing and incoming neighbors.

| Missing primes | Last acyclic cap | Max gaps at that cap | First cyclic cap | One cycle's gaps |
|---|---:|---:|---:|---:|
| 5,7,11,13,17 | 14 | 3,705 | 15 | 10,674 |
| 5,7,11,13,17,19 | 28 | 110,193 | 29 | 124,842 |

Both recorded cycles advance by exactly one wheel circumference. They need not be shortest. The last acyclic caps have respectively 340,110 and 11,737,485 valid states. Other values for the six-prime wheel: caps 15 through 28 give maxima 896, 896, 1173, 1330, 3465, 3465, 18352, 19986, 61163, 61351, 61367, 61375, 61375, 110193.

These are exact wheel maxima. Thus for actual consecutive prime packets above 19 with all six primes missing from the run modulus, a depth-one unit-toll run under cap 28 has at most 110,193 gaps. There is no assertion that the maximizing wheel path or a cycle gives prime packets.

## State and checks

A state (r,g) represents a gap from the normalized unit r to the normalized unit r+g. Index only r among units. Its successor is (r+g,g−1) or (r+g,g+1), when valid. The predecessor height h must be g−1 or g+1 and the predecessor's start is r−h. This makes both degree and edges computable without a stored adjacency list. Topological elimination tests acyclicity, and dynamic programming gives the exact longest path counted in states. If vertices remain, follow predecessors within the uneliminated set to obtain a cycle and independently check every transition, unit constraint, and closure. Monotonicity in cap turns each adjacent pair into an exact first cyclic cap.

There is also a simple qualitative converse to the [fixed-wheel tent construction](https://github.com/eliottcassidy2000/math/blob/1215566594ea878eb8f79b5a8a5865fc53cad54d/research/gilbreath_bounded_periodic_two_toll_tents_for_every_fixed_prime_wheel_20261214.md). Fix a cap C first and choose C distinct missing odd primes p_j. CRT gives a residue t mod Q=product p_j such that t+j is divisible by p_j for all j=1,…,C. The resulting forbidden strip of C consecutive positions repeats every Q and cannot be crossed by a gap of size at most C. Any admissible packet has at most Q−C unit sites between strips, hence at most Q−C−1 gaps. This holds even without the ±1 transition requirement. The order of quantifiers is crucial: every fixed cap can be blocked by some wheel, whereas every fixed wheel has cycles at some cap.

## Replay (packed arrays)

```js
function wheel(primes,C,a=1){
 const Q=primes.reduce((p,q)=>p*q,1),isUnit=new Uint8Array(Q);
 isUnit.fill(1);for(const p of primes)for(let j=0;j<Q;j+=p)isUnit[j]=0;
 const units=[],idx=new Int32Array(Q);idx.fill(-1);
 for(let r=0;r<Q;r++)if(isUnit[r]){idx[r]=units.length;units.push(r);}
 const F=units.length,N=F*C,ind=new Uint8Array(N),dp=new Uint32Array(N),queue=new Int32Array(N);
 ind.fill(255);let n=0,back=0,head=0,longest=0;
 const enc=(r,g)=>(g-1)*F+idx[r];
 const mod=r=>r<0?r+Q:r>=Q?r-Q:r;
 for(let g=1;g<=C;g++)for(let j=0;j<F;j++){
  const r=units[j];if(!isUnit[mod(r+g)])continue;
  const v=(g-1)*F+j;let i=0;
  for(let h=g-a;h<=g+a;h+=2*a)if(h>=1&&h<=C&&isUnit[mod(r-h)])i++;
  ind[v]=i;dp[v]=1;n++;if(!i)queue[back++]=v;
 }
 for(;head<back;head++){
  const v=queue[head],g=Math.floor(v/F)+1,r=mod(units[v%F]+g),d=dp[v];
  if(d>longest)longest=d;
  for(let h=g-a;h<=g+a;h+=2*a)if(h>=1&&h<=C){
   const w=enc(r,h);if(ind[w]===255)continue;
   if(dp[w]<d+1)dp[w]=d+1;
   if(--ind[w]===0)queue[back++]=w;
  }
 }
 if(back===n)return {longest,n};
 let v=ind.findIndex(d=>d>0&&d<255),seen=new Map(),s=[];
 while(!seen.has(v)){
  seen.set(v,s.length);s.push(v);
  const g=Math.floor(v/F)+1,r=units[v%F];
  const older=[g-a,g+a].filter(h=>h>=1&&h<=C&&isUnit[mod(r-h)]).map(h=>enc(mod(r-h),h)).find(w=>ind[w]>0&&ind[w]<255);
  if(older===undefined)throw Error("no predecessor");v=older;
 }
 s=s.slice(seen.get(v)).reverse();
 const start=units[s[0]%F],word=s.map(v=>Math.floor(v/F)+1);
 let r=start;for(let j=0;j<word.length;j++){if(!isUnit[r]||Math.abs(word[j]-word[(j+1)%word.length])!==a)throw Error("cycle");r=mod(r+word[j]);}
 if(r!==start)throw Error("closure");
 return {n,start,word,length:word.length};
}
for(const [p,c,n,L,K,M] of [
 [[5,7,11,13,17],14,340110,3705,10674,85085],
 [[5,7,11,13,17,19],28,11737485,110193,124842,1616615]
]){
 const a=wheel(p,c),b=wheel(p,c+1);
 if(a.n!==n||a.longest!==L||b.length!==K||b.word.reduce((i,j)=>i+j)!==M)throw Error([p,c,a,b.length]);
 console.log(p,c,a.longest,c+1,b.length);
}
```
