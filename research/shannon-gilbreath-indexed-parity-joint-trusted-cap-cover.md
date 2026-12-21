# Joint indexed-parity cap witness protection under up to four erasures

Combine [Hardy's scarce-window trusted-prime rule](https://github.com/eliottcassidy2000/math/blob/9ba421c29c5464051e5ddb4f66daf400ef7311da/research/hardy-gilbreath-prime-cap-witness-deletion-threshold.md), [Lagrange's rank/parity credit](https://github.com/eliottcassidy2000/math/blob/fd2071741c7c406141f4c4f35286e979a8360f56/research/lagrange-gilbreath-indexed-parity-credit-cap-witness-cover.md), and [Weil's independent unindexed anchor optimization](https://github.com/eliottcassidy2000/math/blob/50aa69615dbe6003be63637025451e4061f99476/research/weil-gilbreath-lexicographic-trusted-prime-cap-witnesses.md). This proves the joint lexicographic optimum in the stronger indexed edge model; the trusted rank/parity premise is essential.

Given a cap B and the ordered ranks of genuine prime witnesses, let m_i be 1 or 2 according to half-gap parity and let E be the prefix sum of half-gap excess over m_i. With V the prefix count of even half-gaps, an edge between ranks i<j certifies the cap whenever
```
 E[j]-E[i]+1+(V[j]>V[i]) ≤ B.
```
Write R(i) for the farthest permitted right witness. Subinterval closure of this edge rule makes R(i) nondecreasing. The same is true in the original unindexed span model. We may therefore solve deletion robustness in either model by the same interval geometry.

## Monotone-reach interval multicover with trusted anchors

Fix a segment with endpoints s,t always trusted. To survive e missing optional witnesses, each rank window (i,R(i)] with R(i)<t must contain a trusted prime or at least e+1 optional primes. The condition is necessary by deleting all optional points of any otherwise unprotected window, and sufficient by applying it to the surviving left endpoint of every potential bad jump. The windows with at most e available primes are scarce; the minimum number of additional trusted witnesses is the minimum stabbing number of these windows. Any minimum trusted set can use only points in the union of scarce windows (a point outside can be removed without hurting scarcity feasibility, taking all available optional points).

To optimize both objectives, create a DAG on the candidate trusted points and the supplied segment endpoints. An arc a→b is allowed iff it skips no entire scarce window: equivalently b is at most the rightmost allowed rank of the earliest scarce window whose first available rank is greater than a, or at most t if none. For a fixed consecutive trusted pair a,b, the optional-point count is the exact greedy interval multicover with demand e+1. It terminates when R(x)≥b. Start at x=a; add the rightmost not-yet-selected points in (x,R(x)] until the quota e+1 is met. Advance x to the smallest currently selected point, remove that point from the active queue, and repeat. The queue has at most e+1 entries. No window between current x and the next selected point can lose another selected point, and its right endpoint moves only to the right. Thus this compressed implementation is the standard rightmost multicover greedy, proven optimal by the usual exchange.

Price the arc by (1 if b is a new trusted point else 0, number of optional points plus that trusted point). Shortest path in lexicographic order of these two additive costs first minimizes additional trusted points, then all required new witness primes. This is exact: every feasible minimum-trust configuration gives such a path, and conversely every path plus its independent optimal interval covers gives a robust bank. No optimization over all possible trusted counts is implied.

## Million-gap panel: the exact joint optimum

Use the eight original cap intervals, whose right-endpoint caps are 36,43,43,57,66,74,77,77. The following totals count each segment's right endpoint, not the initial anchor, as in Hardy and Weil; subtract eight if every right endpoint is already verified.

| missing optional checks e | minimum extra trusted primes | minimum total indexed witnesses | total using greedy minimum-trust placement | savings by optimizing placement |
|---:|---:|---:|---:|---:|
|1|88|202726|202726|0|
|2|548|306513|306628|115|
|3|1855|410220|410954|734|
|4|5155|508865|512031|3166|

At e=1 the raw-span model has 118 trusted and 241,511 total; indexed parity drops this to 88 trusted and 202,726 total. At e=2 the independently computed raw-span optimum matches Weil: 777 trusted and 365,034 total. Indexed parity reduces that to **548 trusted and 306,513 total**, saving 229 trusted and 58,521 total witnesses. At e=3,4 the indexed optimal placements save 734 and 3,166 witnesses compared with simply choosing earliest-finishing scarcity intervals. None of these counts includes discovery or verification of ranks/parity or higher row marks. Exact ranks and parity of omitted gaps must be known independently; primality alone is insufficient.

## Replay

```js
const M=16290089,c=new Uint8Array(M+1),p=[];
for(let q=3;q*q<=M;q+=2)if(!c[q])for(let t=q*q;t<=M;t+=2*q)c[t]=1;
for(let q=3;q<=M;q+=2)if(!c[q])p.push(q);
const E=new Int32Array(p.length),V=new Int32Array(p.length);
for(let i=0;i+1<p.length;i++){let a=(p[i+1]-p[i])/2;E[i+1]=E[i]+a-(a&1?1:2);V[i+1]=V[i]+(a&1?0:1)}
const split=[4009,7884,15395,30747,61514,125575,256613,518330,1048576],caps=[36,43,43,57,66,74,77,77];
function solve(e,indexed){
 let trusted=0,total=0,greedyTotal=0;
 for(let seg=0;seg<8;seg++){
  const lo=split[seg],hi=split[seg+1],B=caps[seg],R=new Int32Array(hi-lo+1);
  const ok=(i,j)=>indexed?E[j]-E[i]+1+(V[j]>V[i])<=B:p[j]-p[i]<=2*B;
  for(let i=lo,j=lo;i<=hi;i++){while(j<hi&&ok(i,j+1))j++;R[i-lo]=j}
  const scarce=[],T=new Set([lo,hi]);
  for(let i=lo;i<hi;i++){const j=R[i-lo];if(j<hi&&j-i<=e){scarce.push([i+1,j]);for(let a=i+1;a<=j;a++)T.add(a)}}
  const v=[...T].sort((a,b)=>a-b),K=v.length,
    trust=new Int32Array(K).fill(1e9),cost=new Int32Array(K).fill(1e9);
  trust[0]=cost[0]=0;let scan=0;
  function edge(a,b){
   let x=a,count=0,Q=[];
   while(R[x-lo]<b){let r=R[x-lo];
    for(let z=0;Q.length<e+1;z++){let q=r-z;if(q<=x)throw Error("infeasible");if(!Q.includes(q)){Q.push(q);count++}}
    Q.sort((a,b)=>a-b);x=Q.shift();
   }return count;
  }
  for(let i=0;i<K-1;i++){
   let a=v[i];while(scan<scarce.length&&scarce[scan][0]<=a)scan++;
   let max=scan<scarce.length?scarce[scan][1]:hi;
   for(let j=i+1;j<K&&v[j]<=max;j++){
    let t=trust[i]+(j===K-1?0:1);if(t>trust[j])continue;
    let z=cost[i]+edge(a,v[j])+(j===K-1?0:1);
    if(t<trust[j]||z<cost[j]){trust[j]=t;cost[j]=z}
   }
  }
  let g=[lo];for(let [l,r] of scarce)if(g.at(-1)<l)g.push(r);g.push(hi);
  if(g.length-2!==trust[K-1])throw Error("trust");
  for(let i=0;i<g.length-1;i++)greedyTotal+=edge(g[i],g[i+1])+1;
  trusted+=trust[K-1];total+=cost[K-1]+1;
 }
 return {e,indexed,trusted,total,greedyTotal};
}
console.log([solve(1,false),solve(2,false),...[1,2,3,4].map(e=>solve(e,true))]);
```

Archive mechanisms reused: [Petersen 4/3 collar gauge](https://github.com/eliottcassidy2000/math/blob/e571e03ca6d4fde8deb593894435ef69ff85bd66/research/petersen-four-thirds-collar-gauge-and-two-tiling-matrix-product.md) separates a named seam from the cost of a joint path; [planar-shadow contact Ferrers graph](https://github.com/eliottcassidy2000/math/blob/e571e03ca6d4fde8deb593894435ef69ff85bd66/05-knowledge/results/planar_shadows_petersen_switching_20261116/CONTACT.md) puts nested neighborhoods in a monotone chain; and [the previous four-obstruction dictionary](https://github.com/eliottcassidy2000/math/blob/02110b4bc92924a327315434866f3f7b08b72daf/research/shannon-digit-two-extra-addresses-four-obstructions-all-dimensions.md) separates a minimal obstruction from the many possible completions. Here scarce windows are the necessary obstructions and the lexicographic path optimizes among their optimal completions. The finite cap protection is not a uniform bound on prime gaps or a proof of Gilbreath.
