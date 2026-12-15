# A shared-block wheel reset using binary square-sum trades

The [square-root bridge](https://github.com/eliottcassidy2000/math/blob/a7add9a37113ecb9532a5d1d1fa8105968a358ef/research/gilbreath-wheel-square-root-phase-independent-reset.md) uses separate intervals for the linear and quadratic endpoint. They can instead share one interval: take a few reserved trades for the quadratic coordinate and use all remaining positions to set the linear coordinate. This yields a constructive universal reset of length
```
(5/2) sqrt(D) + O(log D)
```
for every odd D, all entrance phases, with no assumption on factors. The explicit compiler uses 279 steps at D=10005 and 2106 at D=1000001. This is an upper bound, not a claim of optimal length. It comes substantially closer to the [2 sqrt(D) lower scale](https://github.com/eliottcassidy2000/math/blob/f552b8238d01432275d2d2edaa0129710583d393/research/gilbreath-wheel-shortest-reset-and-edit-tradeoff.md).

## Reserve the binary edits

In the subset endpoint coordinates (sum t, sum t²), a trade between (z+s,z+t) and (z,z+s+t) leaves the sum unchanged and changes its square sum by 2st. For each binary place i≥1 with i<k=ceil(log₂ D), choose the distinct powers s,t with st=2^i closest to one another (for even i, exponents i/2−1 and i/2+1). Its span is at most (5/2)√(2^i). At i=0 use the two triples {0,4,6} and {1,2,7}, which have equal sum and differ by two in square sum. All trades have equal cardinality on both sides and remain linear-neutral in any translated phase. Since 2 is invertible, their binary square differences 2,4,…,2^k span every second residue.

Pack trades by translation, allowing their intervals to overlap but not their chosen sites. Previous sites of count 6+4(i−1) forbid at most 16i+8 translations for a new four-site trade, so one of the first 16i+9 translations works. Thus the total reserved sites are T=4k+2 and their largest occupied index is at most (5/2)√D+16k+O(1).

## Use the holes between the reserved sites for the linear coordinate

Within the same block, reserve a consecutive filler run of g=2 ceil(sqrt(T+5))+4 unoccupied sites. It is guaranteed when L>T+(T+1)(g−1), and in practice usually appears earlier. Select a fixed floor(g/2) of its sites, providing an uninterrupted interval of floor(g²/4)+1 possible sums. On the other m=L−T−g available sites in increasing order, select floor(m/2). There is a monotone path of fixed-size subsets from the smallest to the largest: increase one index at a time whenever the next order index is vacant. The sum changes by at most T+g+1 at each move, since at most T+g sites were removed. The filler interval overlaps every consecutive sum interval along that path. The path's total span is at least floor(m²/4), as the allowed positions are distinct integers. Thus m≥ceil(2√(D−1)) suffices to cover every first residue, after allowing for the fixed sums of the binary trades.

Take L to be the maximum of these sufficient thresholds and the occupied span. The reserved count is O(log D), the filler is O(sqrt(log D)), and its existence threshold is O((log D)^(3/2)), which for large D is below 2√D. This proves the bound. Having fixed the first sum, choose the binary trades to correct the second, never touching the first. Both controls use one signed word, not independently chosen residues on different wheels.

The replay tests all entrance phases and endpoints on eight odd wheels (52,884 cases). Intermediate labels may be composite.

```js
const md=(a,D)=>(a%D+D)%D;
function layout(D){
 const k=Math.ceil(Math.log2(D)),tr=[[[0,4,6],[1,2,7]]],busy=new Set(tr[0].flat());
 for(let i=1;i<k;i++){const s=2**(Math.floor(i/2)-(i%2===0?1:0)),t=2**i/s;let z=0;
  while([z,z+s,z+t,z+s+t].some(a=>busy.has(a)))z++;
  if(z>16*i+8)throw Error("packing");
  tr.push([[z+s,z+t],[z,z+s+t]]);for(const a of tr.at(-1).flat())busy.add(a);
 }
 const t=busy.size,g=2*Math.ceil(Math.sqrt(t+5))+4,m0=Math.ceil(2*Math.sqrt(D-1));
 let L=Math.max(Math.max(...busy)+1,m0+t+g),start=-1;
 for(;start<0;L++){
  let run=0;
  for(let i=0;i<L;i++){run=busy.has(i)?0:run+1;if(run===g){start=i+1-g;break;}}
 }
 L--;
 if(L>Math.max(Math.max(...busy)+1,m0+t+g,t+(t+1)*(g-1)+1))throw Error("length");
 const U=Array.from({length:L},(_,i)=>i).filter(i=>!busy.has(i)&&(i<start||i>=start+g));
 return {L,tr,g,start,U};
}
function reset(D,P,s,a,b){
 const {tr,start,g,U}=P,k=U.length>>1,h=g>>1,idx=Array.from({length:k},(_,i)=>i);
 const base=tr.flatMap(z=>z[0]), T0=base.reduce((r,x)=>r+x+1+s,0);
 const F0=h*(start+1+s)+h*(h-1)/2;
 let sum=idx.reduce((r,i)=>r+U[i]+1+s,0);
 const target=sum+md(a-T0-F0-sum,D);
 let delta=target-sum;
 while(delta>h*(g-h)){
  let i=k-1;while(i>=0&&idx[i]===(i===k-1?U.length-1:idx[i+1]-1))i--;
  if(i<0)throw Error("path");
  let step=U[idx[i]+1]-U[idx[i]];idx[i]++;delta-=step;
 }
 if(delta<0)throw Error("gap");
 const F=Array.from({length:h},(_,i)=>start+i);
 for(let i=h-1;i>=0;i--){const t=Math.min(delta,g-h);F[i]+=t;delta-=t;}
 const A=idx.map(i=>U[i]).concat(F),S=A.concat(base).reduce((r,x)=>r+(x+1+s)**2,0);
 const bits=md((b-S)*((D+1)/2),D);
 const Z=A.concat(tr.flatMap((t,i)=>t[Math.floor(bits/2**i)%2]));
 if(new Set(Z).size!==Z.length||md(Z.reduce((r,x)=>r+x+1+s,0)-a,D)||md(Z.reduce((r,x)=>r+(x+1+s)**2,0)-b,D))throw Error("target");
}
let tests=0;
for(const D of [3,5,7,9,11,17,25,31]){const P=layout(D);for(let s=0;s<D;s++)for(let a=0;a<D;a++)for(let b=0;b<D;b++){reset(D,P,s,a,b);tests++;}}
console.log({tests,L:[101,10005,1000001].map(D=>[D,layout(D).L])});
```
