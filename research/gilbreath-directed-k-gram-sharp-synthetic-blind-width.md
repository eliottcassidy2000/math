# Exact blind width of a directed k-gram inventory for the local Gilbreath wall

The [actual-prime directed bigram alias](https://github.com/eliottcassidy2000/math/blob/784fa6c29e3ab39a2ebb25b0e1e55d4dcde76a92/research/gilbreath-consecutive-prime-directed-bigram-order-alias.md) asks how much extra order a longer inventory retains. For each k≥2 and **synthetic positive half-gap tapes**, the exact shortest length at which the directed k-gram multiset plus both pinned k-letter ends can miss the first failed leading one is **2k+2**. The delay itself can be arbitrarily large. This does not settle the actual-prime version.

## Sharp construction

Start with (1,2,2,…,2) on indices 0,…,w−1 and replace one 2 by 3. Place the pulse at j with k≤j≤w−k−1. None of the k-grams containing the pulse sees the initial 1 or either outside boundary. Each possible position of the 3 inside its k-gram occurs exactly once; all other k-grams are unchanged in total multiplicity. The first and last k entries, the total span, and every directed k-gram count are therefore independent of j.

The leading absolute difference is 1 at each depth <j, since its dependency cone has not found the pulse. At depth j, its two parents are 1 and 1: the left is the unperturbed leading entry, while the right has the last entry of a constant-2 row raised by one. Repeated absolute differences carry that single unit at the right endpoint to the final one-cell row. The leading value at depth j is therefore 0. With w=2k+2 the two pulse locations k and k+1 give the shortest possible alias. Indeed w≤2k is covered by the pinned ends, and at w=2k+1 the sole unknown entry is recovered from the sum of all numbers in the k-gram multiset. Taking wider tapes separates j values by any requested amount. Replacing the 3 by 2+M with M≥3 also makes the two tapes agree **entrywise mod M**; the first different value is then M−1.

## Actual primes: a bounded negative search

The synthetic construction should not be treated as primality evidence. For k≥3 its first three half-gaps are (1,2,2), whose prefix offsets cover all three classes mod 3. There is no actual-prime realization starting above 3. Independently, I sieved all windows ending at most 60 million and found no first-failure alias with k=3 and widths 7–14, or k=4 and widths 9–16, when both k-letter ends are pinned. These are finite ranges only. The scan examined 280,558 possible starts at twin gaps; starts with another first gap already fail at depth zero. I used a directed de Bruijn graph: two distinct walks with fixed initial (k−1)-tuple and fixed directed edge multiset must have a vertex with at least two distinct outgoing edges. Without branching there is no ambiguity, so those windows can be discarded safely. The remaining count uses exact sorted encoded k-grams.

## Exact finite replay

```js
function primes(N){const C=new Uint8Array(N+1);for(let p=3;p*p<=N;p+=2)if(!C[p])for(let q=p*p;q<=N;q+=2*p)C[q]=1;let P=[3];for(let p=5;p<=N;p+=2)if(!C[p])P.push(p);return P;}
function scan(P,W,K,end=K){
const G=P.slice(1).map((p,i)=>(p-P[i])/2),start=[];let max=0;
for(let i=0;i<G.length;i++){if(G[i]===1)start.push(i);max=Math.max(G[i],max);}
const base=max+1,C=new Float64Array(G.length+1-K);for(let i=0;i<C.length;i++)for(let j=0;j<K;j++)C[i]=C[i]*base+G[i+j];
const H=a=>{a=a.slice();let h=[];for(let n=a.length;n>0;n--){h.push(a[0]);for(let j=1;j<n;j++)a[j-1]=Math.abs(a[j]-a[j-1]);}return h;};
let ans=[],sum=0;
for(const w of W){const map=new Map;let hit=0;
 for(const i of start){
  if(i+w>G.length)break;
  let branch=false;for(let j=i;j<i+w-K+1&&!branch;j++)for(let k=j+1;k<i+w-K+1;k++)if(C[j]!==C[k]&&Math.floor(C[j]/base)===Math.floor(C[k]/base)){branch=true;break;}
  if(!branch)continue;
  let a=G.slice(i,i+w), h=H(a),d=h.findIndex(x=>x!==1);if(d<0)d=w;
  let key=[...a.slice(0,end),...a.slice(-end),...C.slice(i,i+w-K+1).sort()].join(',');
  let q=map.get(key);if(q&&q[1]!==d){hit++;if(hit<5)ans.push([w,K,P[q[0]],P[i],G.slice(q[0],q[0]+w),a,H(G.slice(q[0],q[0]+w)),h]);}
  if(!q)map.set(key,[i,d]);
 }
 sum+=hit;if(hit)break;
}
return {seen:start.length,max,ans,sum};
}
const P=primes(60000000);
for(const [w,k] of [[[7,8,9,10,11,12,13,14],3],[[9,10,11,12,13,14,15,16],4]]){
 const r=scan(P,w,k);if(r.seen!==280558||r.sum)throw Error("unexpected window");
}
```
