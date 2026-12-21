# A Petersen slab with one wrong answer and one missing edge

Combine [Littlewood's actual-edge questions](https://github.com/eliottcassidy2000/math/blob/d31a7ffde009ab8d22c1f99e822f5c9228f28ef8/research/littlewood-petersen-slab-hidden-coordinate-one-lie.md), [Shannon's two simplex frames](https://github.com/eliottcassidy2000/math/blob/a04a0bdd8c8f0fe560151437249d77bbb8bb6a0f/research/shannon-petersen-regular-gauge-twelve-simplex-frames-rook-read-budget.md), and Parmenides' degree-parity test. A missing answer is flagged (an erasure) and still spends that physical edge. A wrong answer can occur on a different edge. The exact budgets under these simultaneous allowances are:

| Register | Fixed | Adaptive |
|---|---:|---:|
| Six coordinate gauges | 8 | 7 |
| Six coordinate gauges and global sign | 10 | 8 |
| All twelve regular gauges | not priced here | 8 |
| All twelve regular gauges and global sign | not priced here | 9 |

In the twelve-gauge cases, the task is to identify the projective gauge, not an arbitrary one of the 512 switches, and the sign of each queried edge is compared against the reference Petersen matrix. For the six-gauge projection one may use the fifteen two-name questions with their three distinct physical realizations. When both simplex frames are allowed, use all 45 physical edges with no rereads, not the relative-vertex probes in Shannon's note.

## Fixed banks: degree parity beats enumeration

A fixed bank correcting one error and one erasure needs minimum Hamming distance four. Across the six coordinate incidence words each edge contributes 2·4=8 to the sum over all fifteen unordered word distances. Hence unsigned needs at least eight queries. The simple K_(2,4) bank attains eight. In the signed case at nine queries the six coordinate distances must be in {4,5}: otherwise a pair or its complement is too close. Their sum is 72, requiring twelve distances of five. But an odd distance connects opposite degree parities, and a bipartition of six vertices has at most nine cross pairs. Ten suffice by taking a star plus a 5-cycle on its leaves (distances four or six). Any shorter signed bank would extend to nine by querying additional physical edges, so the lower bound excludes them too.

The same sum also completes Parmenides' shorter proof that **eight signed reads cannot tolerate one lie even without erasure**. The distances then lie in {3,4,5}; same-parity ones equal four. The excess over a base sum of 60 is four. For a vertex of degree d, the sum of its five distances is 16+2d, so it has an excess of 2d−4 over twenty. The number of odd-degree vertices is even, and cannot be zero or six (no excess). If two are odd, each even vertex has just two cross distances, giving its excess in [−2,2] and divisible by four. Thus all four even vertices have degree two. Each odd vertex has four cross distances and degree at most three, so the degree sum is at most fourteen, not sixteen. If four vertices are odd, their total excess is four (each cross pair counts once) and they have degrees (1,3,3,3); the other two have degrees (2,4). The degree-one vertex has no edge to the other odd names (same-parity distance four) or to the degree-two vertex (minimum distance three), so its only neighbor is the degree-four vertex. That vertex also needs one edge to its even partner and at least one to each of the three degree-three names (distance at most five), contradicting degree four. This works with parallel questions as well.

## Adaptive budgets

Erase the first answer. With k remaining queries, every one of N states needs k+1 distinct no-lie or one-lie bit transcripts. Thus a necessary condition is N(k+1)≤2^k. At N=6,12,24 this forces k≥6,7,8 respectively. The following replay attains each lower bound, maintaining separate banks for no lie and one lie spent. The erase branch keeps both banks unchanged while consuming the edge. For the full atlas, reconstruct the query mask from the XOR of the two vertex-switch signs; multiplying by the known reference sign is just a relabeling of the replies. In the signed problems the additional copy of the label set complements each reply.

The replay checks all schedules of at most one lie and at most one erasure (342, 876, 876 and 2184 trials, including faults after an early stop). The search uses the same sphere inequality to reject intermediate states, and the final replay verifies the produced policy independently of the pruning. This is a named-edge result, distinct from [Hardy's triangle register distance](https://github.com/eliottcassidy2000/math/blob/980d26bb18e8a399b020564ce33fa757066eff8e/research/hardy-five-cube-two-graph-gauge-and-reading-distance.md): triangle signs erase the choice of switch and cannot recover it.

```js
const G=[0,110,117,158,179,201,285,299,338,420,455,504];
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,k)=>[i,i+k+1])).flat();
const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
function check(m,n,q,limit){
 const all=(1<<n)-1,memo=new Map(),w=m.map((_,i)=>1n<<BigInt(2*i));
 function go(a,b,k,c,e){
  if(pc(a|b)<=1)return a|b;
  const h=k-e;if(h<=0||pc(a)*(h+1)+pc(b)>2**h)return null;
  const key=[a,b,k,c,e].join(",");if(memo.has(key))return memo.get(key);
  const opts=[];
  for(let i=0;i<m.length;i++)if(Number((c>>BigInt(2*i))&3n)<limit){
   const yes=m[i],no=all^yes,A=a&no,B=(b&no)|(a&yes),C=a&yes,E=(b&yes)|(a&no);
   const score=Math.max(pc(A)*h+pc(B),pc(C)*h+pc(E));
   if(score<=2**(h-1))opts.push([score,i,A,B,C,E]);
  }
  opts.sort((x,y)=>x[0]-y[0]);
  for(const [,i,A,B,C,E] of opts){
   const c1=c+w[i],x=go(A,B,k-1,c1,e);if(x===null)continue;
   const y=go(C,E,k-1,c1,e);if(y===null)continue;
   const z=e?go(a,b,k-1,c1,0):null;if(e&&z===null)continue;
   const hit=[i,x,y,z];memo.set(key,hit);return hit;
  } memo.set(key,null);return null;
 }
 const tree=go(all,0,q,0n,1);if(tree===null)throw Error("no tree");
 let trials=0;
 for(let label=0;label<n;label++)for(let lie=-1;lie<q;lie++)for(let erase=-1;erase<q;erase++){
  if(lie>=0&&lie===erase)continue;
  let T=tree,d=0;const seen=new Uint8Array(m.length);
  while(Array.isArray(T)){
   const i=T[0];if(++seen[i]>limit)throw Error("reread");
   const bit=((m[i]>>label)&1)^+(d===lie);
   T=T[d===erase?3:1+bit];d++;
  }
  if(T!==(1<<label)||d>q)throw Error("wrong decoding");trials++;
 }
 return trials;
}
const inner=pairs(6).map(([i,j])=>(1<<i)|(1<<j));
const both=pairs(10).map(([i,j])=>G.reduce((s,d,k)=>s|(((((d<<1)>>i)^((d<<1)>>j))&1)<<k),0));
const sign=(m,n)=>m.map(x=>x|((((1<<n)-1)^x)<<n));
const results=[check(inner,6,7,3),check(sign(inner,6),12,8,3),check(both,12,8,1),check(sign(both,12),24,9,1)];
if(results.join()!=="342,876,876,2184")throw Error("case count");
```
