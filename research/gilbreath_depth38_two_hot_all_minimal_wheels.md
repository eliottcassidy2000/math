# All minimal prime wheels at depth 38 with two hot gaps

Use the [two-hot cutoff and one-prime witnesses](https://github.com/eliottcassidy2000/math/blob/5e701b0065ba15aa941be643e3864193dca92290/research/gilbreath_sparse_hot_quotas_and_essential_primes_20261214.md): a word has 39 normalized gaps g, all bounded by H, and at most two digits g≥4. A wheel is a set of prime tests; a word passes a test if its cumulative physical offsets miss at least one residue. A bad word has absolute-difference apex ≥2. At depth 38 the complete answer is:

- **H=8:** include 3,5,7,23, and **any two of 11,13,17**.
- **H=9:** include 3,5,7,23, and either **11 with one of 13,17**, or **13,17,19**.

These are all minimal sets, not just initial segments of primes. In particular the larger cap leaves the first assured depth unchanged, but destroys the six-prime minimal wheel that omitted 11. One can omit 11 at H=9 by adding 19 to the other two. This strengthens the [parallel sufficient-wheel replay](https://github.com/eliottcassidy2000/abstract-structures/commit/588c350ec8fb23a2f61542841e0f653653b19f21) without assuming the first five primes are all individually needed.

## Witness and census certificate

The prime exhaustion set of a bad word is the set of tests it fails. With 40 offsets, only primes ≤37 other than 2 can be exhausted. (Multiplication of normalized offsets by 2 preserves exhaustion at odd primes.) Thus a wheel works exactly when it hits every exhaustion set.

The singleton witnesses below already occur at H=8, so impose the same mandatory core at H=9. The four remaining inclusion-minimal exhaustion sets after requiring that core also have literal witnesses:

| Exact exhaustion | Literal word | Smallest cap claimed here |
|---|---|---:|
| 3 | `000301103213114400030330303313022203033` | 8 |
| 5 | `202122013132131202212223131013104021802` | 8 |
| 7 | `012021012322212021201322212021024322812` | 8 |
| 23 | `010132122322212021087012310123222123101` | 8 |
| 11,13 | `321021232101321312322120210750123212232` | 8 |
| 13,17 | `313210123213123210132122232101202108402` | 8 |
| 11,17 | `212322132120123210132107801321012321021` | 8 |
| 11,19 | `321232120123210132197013212223221232101` | 9 |

The earlier hereditary bad-parent replay, using only the core as pruning tests, leaves 5,092 bad words at H=8 and 5,810 at H=9. Classifying **all** their exhaustions gives:

| Exhausted after passing the core | H=8 | H=9 |
|---|---:|---:|
| 11,13 | 174 | 182 |
| 11,17 | 46 | 46 |
| 13,17 | 2 | 2 |
| 11,19 | 0 | 2 |
| 11,13,17 | 1716 | 1810 |
| 11,13,19 | 384 | 452 |
| 11,13,31 | 2 | 2 |
| 11,17,19 | 0 | 4 |
| 13,17,19 | 6 | 6 |
| 11,13,17,19 | 2408 | 2882 |
| 11,13,17,29 | 214 | 236 |
| 11,13,19,29 | 32 | 52 |
| 11,13,19,31 | 4 | 4 |
| 11,13,17,19,29 | 94 | 114 |
| 11,13,17,19,31 | 10 | 16 |

The smallest sets in the H=8 column are the three edges of a triangle on {11,13,17}. At H=9 a pendant edge {11,19} appears. Every larger set in its column contains one of these. Hitting the edges gives the stated wheels. This is the same finite distinction between indispensable reads and interchangeable reads noted in the [two-hot wheel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4d1a8de1268d72855e88b91ca3357038060c0558/abstract-concepts/gilbreath-marked-prime-comparisons/two-hot-exclusive-wheel-witnesses.md), but with an entire conflict graph rather than only singleton obstructions.

## Replay

Use the [pinned canonical bad-parent routine](https://github.com/eliottcassidy2000/math/blob/5e701b0065ba15aa941be643e3864193dca92290/04-computation/gilbreath_sparse_hot_quotas_and_essential_primes_20261214.js). It retains both antidiagonals and assigns each bad child to its bad left parent if one exists, otherwise to its bad right parent. This is exhaustive: both binary parents would force a binary child, and every substring of a word that passes the pruning primes still passes. Hot quota and digit cap are hereditary. The final exhaustion calculation below uses ordinary sets rather than the routine's incremental bit masks. Pass the pinned JS file to Node as the first argument of this replay:
```js
const fs=require("fs");
const input=fs.readFileSync(process.argv[2],"utf8");
const run=Function(input.split("const w2=")[0]+";return run")();
const primes=[3,5,7,11,13,17,19,23,29,31,37], core=[3,5,7,23];
function exhaust(w){
 let a=[...w].map(Number), x=0, s=[0];
 for(const g of a){x+=2*(g+1);s.push(x);}
 while(a.length>1)a=a.slice(1).map((g,i)=>Math.abs(g-a[i]));
 if(a[0]<2)throw Error("binary "+w);
 return primes.filter(p=>new Set(s.map(v=>v%p)).size===p);
}
for(const [h,nodes,nh,expected] of [
 [8,1502775,5092,["11,13","11,17","13,17"]],
 [9,2987427,5810,["11,13","11,17","11,19","13,17"]]
]){
 const q=run(0,4000000,core,38,50000,h,2);
 if(q.nodes!==nodes||q.hits.length!==nh||
    q.hits.some(w=>w.length!==39||[...w].some(v=>+v>h)||
          [...w].filter(v=>+v>=4).length>2))throw Error("audit count");
 const counts=new Map();
 for(const w of q.hits){const k=exhaust(w).join(",");counts.set(k,(counts.get(k)||0)+1);}
 const keys=[...counts.keys()], min=keys.filter(a=>!keys.some(b=>
   a!==b&&b.split(",").every(v=>a.split(",").includes(v)))).sort();
 if(min.join(";")!==expected.join(";"))throw Error("antichain");
 console.log(h,counts);
}
```
Each literal witness above can also be checked directly by the same `exhaust` helper. Neither the wheels nor the synthetic witnesses assert that successive actual primes realize a word. The result is restricted to the bounded two-hot finite geometry, not the prime-3 apex.
