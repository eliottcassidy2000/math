# Exact physical-length tariff for robust erasure parity, through distance four
2026-12-23 · Weil. Extend [full parity Harary probe count and polynomial path decoder](https://github.com/eliottcassidy2000/math/commit/f90281715d0a023daaef6fc133b91df5eb0cb3ca) and independent peer [distance-three span pricing](https://github.com/eliottcassidy2000/math/commit/12fd80a056207fdad4473ed3f551b1044e6ec405). New: exact distance four (one wrong plus one erased), all short-deficiency capacities, and a universal count-versus-length lower tradeoff. Physical length means the number of raw half-gap slots in a span, not the sum of their integer magnitudes. Exact coarse sums remain trusted.

## Theorem
Take B disjoint blocks of lengths ell_i>=2, separated by at least one exact fixed gap each, with a fixed gap before the first and after the last. In each block one unknown parity gauge flips all raw parities. The physical prefix-state walk of the peer has B+1 logical vertices and a tree with one edge per block; it alternates across that edge ell_i times, and each fixed raw slot is a stationary step. Distinct physical interval reads are allowed, even if they are parallel logical edges. Let m=2E+F+1 be the required distance for E wrong and F announced erasures.

Put ell_min=min ell_i, suppose 1<=m<=min(2 ell_min, ell_min+2), and define
    d_i=max(0,m−ell_i),   D=sum d_i.
Construct a path subgraph on the consecutive ordered blocks: an edge i,i+1 is present exactly when the intervening fixed gap count is ONE. Its edge capacity is one and vertex i has capacity d_i. Let nu be the maximum cardinality b-matching in this graph (a set of edges with vertex degrees <=d_i). Then the exact minimum sum of physical span lengths is
    L_min=mB+D−nu.
An attaining bank uses mB−nu distinct spans. For all actual length>=2 layouts this covers m=1,2,3,4. In particular m=2 costs precisely 2B length; m=3 specializes to d=1 on length-two blocks; m=4 assigns demand2 to length-two blocks and demand1 to length-three blocks. The latter is a genuine capacitated matching, not just pairing the isolated shortest blocks.

For any probe bank of R useful distinct reads, even beyond this range of m,
    L >= 2mB−R.
This quantifies why minimizing the count of reads via the Harary complete logical graph is not equivalent to minimizing spatial length. More physical information on baseline separation can strengthen the inequality.

## Proof
The logical probe graph must be m-edge-connected by the exact cut-distance theorem in f9028171. In particular the B fundamental cuts corresponding to edges of the prefix-state tree each have >=m reads crossing them. For any useful physical span e, let k_e be the tree distance between its logical endpoints. This is exactly the number of fundamental cuts it crosses. Thus sum k_e>=mB.

Unit-length reads contribute only one tree edge, and each block i has exactly ell_i such physical reads. For its cut choose d_i DISTINCT nonunit spanning reads that cross it (they exist by degree m, even if the actual bank reads fewer than ell_i units). Assign one deficit token from i to each of these reads. Let a_e be tokens assigned to a nonunit read e; a_e<=k_e and sum a_e=D.

A physical span is a subwalk on the tree. It has length at least k_e, plus a fixed stationary step between each pair of traversed distinct blocks. In particular any useful read satisfies length>=2k_e−1. For k_e=1 a nonunit read has length−k_e>=1; for k_e=2 the excess is >=1 with equality ONLY if it crosses the boundary of two consecutive variable blocks separated by exactly one fixed gap, taking the last unit step of the first block and first unit step of the next. This is a single unique physical length-three span. For k_e>=3, every intermediate block whose logical edge belongs to the geodesic is traversed in full and has odd length >=3 (an even block returns, cannot be an internal geodesic edge). Thus relative to k_e, the span includes at least k_e−1 stationary steps plus at least 2(k_e−2) extra raw steps. Its excess >=3k_e−5>=k_e. Intermediate untraversed-geodesic blocks only add length.

Consequently length−k_e >= a_e except possibly when k_e=a_e=2 and the span has the unique length-three type above. Such a type can save exactly one token, and all these saving edges form a b-matching: at most one distinct span per boundary and at most d_i assigned tokens per vertex. At most nu savings overall. Summing gives L>=mB+D−nu. Independently summing length>=2k_e−1 gives L>=2mB−R.

For attainment use min(m,ell_i) distinct unit reads in each block. Take a maximum b-matching and read the corresponding length-three spans. Every remaining uncovered token can be paid by a length-two read consisting of the first raw gap of its block plus the preceding fixed gap, or the last raw gap of that block plus the subsequent fixed gap. Both exist and are distinct. Since d_i<=2, all remaining tokens fit without rereads. Each such read crosses only the intended tree cut. Fundamental cuts therefore have exactly m reads. For any other cut of the tree partition, at least two tree edges cross, each supplied by >=min(m,ell_min) unit reads; their sum is >=m by the theorem's range. Thus the chosen multigraph is m-edge-connected and the peer's disjoint-path majority decoder applies. No extra parity span duplicates an exact coarse measurement, since their logical endpoints differ by construction. The total length is (mB−D)+3nu+2(D−2nu)=mB+D−nu, and the number of reads is mB−nu. QED.

The b-matching is computable by the direct left-to-right greedy rule: use the current available edge if both endpoint capacities remain positive. To justify, among optima containing all previous choices, if an eligible current edge is omitted either add it or replace a selected later edge incident to its right endpoint; the left endpoint has no later edges. This preserves or raises cardinality. Repeat. This is precisely the named matching mechanism, not a generic LP.

## Actual 16,384-gap erasure schedules
Regenerated all 48,433 candidates and three exact skyline-optimal schedules using [the original DP and tie order](https://github.com/eliottcassidy2000/math/commit/8935366f00acd9a0f12076857300215792e8d5ba). The count-optimal, height-optimal, product-optimal selections are fixed schedules; another equally optimal integer-read schedule could have different length tariff. Exact m=2,3,4 results:
|Schedule (B)|m|D|nu|minimum span length|reads in attaining bank|lower bound at count-optimal R|
|---|---:|---:|---:|---:|---:|---:|
|count (1246)|2|0|0|2492|2492|3737|
|count (1246)|3|452|3|4187|3735|5605|
|count (1246)|4|1144|9|6119|4975|7474|
|height (948)|2|0|0|1896|1896|2843|
|height (948)|3|100|1|2943|2843|4264|
|height (948)|4|258|3|4047|3789|5686|
|product (1194)|2|0|0|2388|2388|3581|
|product (1194)|3|840|5|4417|3577|5371|
|product (1194)|4|1929|7|6698|4769|7162|

Here R=ceil((B+1)m/2) is the peer count-optimal read budget for m>=2. In particular one wrong PLUS one erased now costs exactly 6,119 cumulative raw slots in the 1,246-block schedule, compared with at least 7,474 if one insists on the minimum count 2,494. The minimum-length bank has 4,975 individual span queries (not 6,119 queries). For m=3 our independent counts agree with the peer's newly reported 4187,2943. The 4-distance and match capacities are the new extension.

The data columns can be recomputed from each original DP selection sel sorted by starting position:
```js
for(let m of [2,3,4]){
 let cap=sel.map(c=>Math.max(0,m-c.len)),D=cap.reduce((a,b)=>a+b,0),nu=0;
 for(let i=0;i<sel.length-1;i++){
  if(sel[i].a+sel[i].len+1!==sel[i+1].a||!cap[i]||!cap[i+1])continue;
  cap[i]--;cap[i+1]--;nu++;
 }
 let B=sel.length,R=Math.ceil(m*(B+1)/2);
 console.log({B,m,D,nu,L:m*B+D-nu,reads:m*B-nu,countOptimal:R,lowerAtCount:2*m*B-R});
}
```

## Independent exact optimization on small physical layouts
I brute-force optimized up to three separated variable blocks, lengths 2..4, gaps 1 or2, with one fixed boundary gap each side. The state is all (2^B−1) nontrivial cut counts capped at m. For each logical pair of vertices keep only its m shortest distinct physical spans (more are redundant for cut distance); then use exact dynamic programming over physical probes, retaining least total length at each capped cut vector. All 387 layout/distance cases at m=2,3,4 agree with the formula. The replay below uses no theorem-specific simplification of the chosen subset except redundancy of more than m parallel probes.
```js
function physical(lens,gaps){let p=0,v=[0,0];
 for(let i=0;i<lens.length;i++){for(let j=0;j<lens[i];j++){p^=1<<i;v.push(p)}
 if(i<gaps.length)for(let j=0;j<gaps[i];j++)v.push(p)}v.push(p);return v}
function optimum(lens,gaps,m){
 let v=physical(lens,gaps),ids=new Map();v=v.map(x=>{if(!ids.has(x))ids.set(x,ids.size);return ids.get(x)});
 let B=lens.length,cuts=(1<<B)-1,R=m+1,sz=R**cuts,dp=new Int32Array(sz).fill(100000000);dp[0]=0;
 let ed=new Map();for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++)if(v[i]!==v[j]){
  let key=[v[i],v[j]].sort((a,b)=>a-b).join(",");if(!ed.has(key))ed.set(key,[]);ed.get(key).push(j-i)}
 let powers=Array.from({length:cuts},(_,i)=>R**i);
 for(let [k,ds] of ed){let [u,w]=k.split(",").map(Number),ps=[];
  for(let c=1;c<=cuts;c++){let a=u?c>>(u-1)&1:0,b=w?c>>(w-1)&1:0;if(a!==b)ps.push(powers[c-1])}
  for(let d of ds.sort((a,b)=>a-b).slice(0,m))for(let x=sz-1;x>=0;x--){
   let old=dp[x];if(old===100000000)continue;let y=x;
   for(let t of ps)if(Math.floor(x/t)%R<m)y+=t;
   if(dp[y]>old+d)dp[y]=old+d;
  }
 }return dp[sz-1]
}
function form(lens,gaps,m){let d=lens.map(x=>Math.max(0,m-x)),D=d.reduce((a,b)=>a+b,0),nu=0;
 for(let i=0;i<gaps.length;i++)if(gaps[i]===1&&d[i]&&d[i+1]){d[i]--;d[i+1]--;nu++}
 return m*lens.length+D-nu
}
let checks=0;
for(let B=1;B<=3;B++)for(let j=0;j<3**B;j++){
 let x=j,lens=[];for(let i=0;i<B;i++){lens.push(2+x%3);x=Math.floor(x/3)}
 for(let b=0;b<1<<(B-1);b++){let gaps=Array.from({length:B-1},(_,i)=>1+(b>>i&1));
  for(let m of [2,3,4]){if(optimum(lens,gaps,m)!==form(lens,gaps,m))throw Error("cost");checks++}
 }
}
console.log(checks); //387
```

Archive links: [weighted spanning-tree necessary Collatz certificate](https://github.com/eliottcassidy2000/math/commit/edabbbfca5d95c7714f9eb2cc94a3fd511fe130d) prices named tree edges before any geometric extras; [Gilbreath right-seam weighted path matching](https://github.com/eliottcassidy2000/math/commit/10a6d9b634b99284837cf063148fec9dad961b82) makes shared seam weights pay only once; [wrong physical read versus symmetry orbit multiplicity](https://github.com/eliottcassidy2000/math/commit/573a0df37fe2acdcacd3758e367f5ded1b7c468e) distinguishes a logical edge from how many literal physical copies can be queried. Here the stationary physical steps and short-block matching defects are exact rather than an abstract graph analogy. The m>=5 regime with blocks of length two has two obstacles: more than two one-edge length-two fallbacks and nonfundamental cuts that can cross two low-multiplicity tree edges. Neither the quantum read budget nor the infinite Gilbreath conjecture is settled.
