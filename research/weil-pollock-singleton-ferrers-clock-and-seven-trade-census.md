# Exact seven-trade census and the singleton Ferrers clock

[Heraclitus's arity theorem](https://github.com/eliottcassidy2000/math/blob/4793284ff066dd74f906974a8aea00f18d01b1cf/research/heraclitus-pollock-balanced-arity-five-cycle-threshold.md) gives four possible spectra of signed-magnitude-balanced trades for three-factor majority banks. The presence of a directed 7-cycle is the remaining distinction once a directed 5-cycle exists. Here is a linear-time readout from the Ferrers layers when a factor is a singleton, and an exact census for larger factors. We use [the common Ferrers orders](https://github.com/eliottcassidy2000/math/blob/8cc6ff3d1ff4cd72d92eb882dbb338057784bc6a/research/cauchy-pollock-cross-ferrers-majority-bank-exact-census.md) and [the singleton cut parametrization](https://github.com/eliottcassidy2000/math/blob/5da6241908ca5795fb7f358527710a06503867ad/research/hardy-pollock-singleton-third-factor-two-independent-ferrers-cuts.md).

## Exact singleton clock

Let c be the sole marked magnitude in the third factor, and assume the preference graph has no directed 4-cycle. The two other parts form a bipartite orientation without a 4-cycle and hence acyclic. Its maximal source layers alternate in color, since removing a source layer of one color leaves vertices of that color still blocked by vertices of the other color. If two colors were present in one source layer they would have an edge, impossible. Every cross edge between different layers goes forward, since its head cannot be removed while its tail remains. Consequently all directed paths visit layers in strictly increasing order.

Every simple cycle contains c. For each side P record the first layer with a vertex v of P satisfying c→v; for each side Q record the last layer with a vertex w of Q satisfying w→c. Keep missing entries as missing. Let D be the maximum of (last Q) − (first P) over the two ordered pairs of **different** sides, ignoring missing entries. If D is missing or negative there is no cycle. Otherwise the simple directed cycle lengths are exactly 3,5,…,D+2.

Indeed, the part of a cycle from v to w is a directed path in the two old sides. If both endpoints were on the same side, their layer distance would be at least two and the next layer after v would supply a two-edge path from v to w, forming a directed 4-cycle through c. Thus the endpoints have different colors. The distance between those layers is odd. The maximum path length is precisely that distance, achieved by selecting one vertex per intermediate layer, and every smaller positive odd path length occurs by omitting pairs of intermediate layers. This proves the rule and takes one pass through the already supplied layer list. In particular, the common-cut obstruction is only the first test: layer differences 1, 3 and 5 are the respective thresholds for triangular, pentagonal and heptagonal cycles. This is a theorem about directed cycles or signed-magnitude balance, not all congruence solutions.

## Exact marked census

With all axes oriented positively, the columns below count labeled orientations by their **balanced** spectra. The rows are factor sizes, not moduli.

| Sizes | Acyclic | Cyclic, no 5 | 5 but no 7 | 7 |
|--|--:|--:|--:|--:|
| (2,2,2) | 426 | 586 | 168 | 0 |
| (3,2,2) | 2286 | 3942 | 1544 | 96 |
| (3,3,1) | 1902 | 2234 | 792 | 72 |
| (3,3,3) | 122190 | 372062 | 223992 | 70632 |
| (4,4,4) | 90768378 | 532261234 | 472760520 | 339448032 |

For the replay, sort vertices in each part by inclusion of their full outgoing neighborhoods, from small to large. In that order each pairwise block has rows which are prefixes and prefix lengths which increase. Conversely, three such blocks automatically give the common neighborhood nesting and thus no 4-cycle: an incomparable same-part pair is precisely the opposite pair of a directed 4-cycle. Once all three blocks are fixed there is exactly one sorted board per color-preserving relabeling orbit. Its multiplicity is the product, over parts, of the part factorial divided by all same-part twin-class factorials. Strict inclusions force preservation of their order by any color-preserving automorphism. Vertices tied in both blocks are interchangeable, not merely tied in one seam. The simple-cycle search then needs only lengths 3, 5 and 7 by Heraclitus's theorem.

```js

function count(sizes) {
 const n=sizes.reduce((a,b)=>a+b), starts=[0,sizes[0],sizes[0]+sizes[1]];
 const fact=n=>n<2?1:n*fact(n-1);
 function stairs(a,b){
  const L=[];
  function make(k,row){
   if(row.length===a){L.push(row);return;}
   for(let j=k;j<=b;j++)make(j,[...row,j]);
  }
  make(0,[]);return L;
 }
 const charts=[[0,1],[0,2],[1,2]].map(([i,j])=>stairs(sizes[i],sizes[j]));
 const stats=[0,0,0,0], unweighted=[0,0,0,0], out=new Int32Array(n);
 for(const ab of charts[0])for(const ac of charts[1])for(const bc of charts[2]){
  out.fill(0);
  for(const [i,j,R] of [[0,1,ab],[0,2,ac],[1,2,bc]]){
   for(let a=0;a<sizes[i];a++)for(let b=0;b<sizes[j];b++){
    const u=starts[i]+a,v=starts[j]+b;
    if(b<R[a])out[u]|=1<<v;else out[v]|=1<<u;
   }
  }
  let wt=1;
  for(let i=0;i<3;i++){
   let w=fact(sizes[i]), run=1;
   for(let k=1;k<=sizes[i];k++){
    if(k<sizes[i]&&out[starts[i]+k]===out[starts[i]+k-1])run++;
    else{w/=fact(run);run=1;}
   }
   wt*=w;
  }
  function has(k){
   function D(v,s,used,d){
    if(d===k)return !!(out[v]&1<<s);
    let a=out[v]&~used&~((1<<(s+1))-1);
    while(a){const t=a&-a;a-=t;if(D(31-Math.clz32(t),s,used|t,d+1))return true;}
    return false;
   }
   for(let s=0;s<=n-k;s++)if(D(s,s,1<<s,1))return true;
   return false;
  }
  const h=(n>=7&&has(7))?3:has(5)?2:has(3)?1:0;
  stats[h]+=wt;unweighted[h]++;
 }
 return {stats,unweighted};
}
for(const s of [[2,2,2],[3,2,2],[3,3,1],[3,3,3],[4,4,4]])console.log(s,count(s));
```

The archive comparisons retain distinct marks. The [two-factor Ferrers formula](https://github.com/eliottcassidy2000/math/blob/eb9695ce7a61099dfc1a9e7c055d1b3cf7d9d8af/research/pollock-zero-target-half-density-ferrers-crt-classification.md) provides the ordered layers, but cannot distinguish the two possible cuts induced by c. The [Codazzi twin criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/36cbbbb28839e6c5d8ac5c697b86994b9bbaf8df/abstract-concepts/regular-graph-codazzi-hidden-minima-twin-criterion.md) uses duplicates in one undirected neighborhood for a spectral tie; here equal full directed neighborhoods, not merely equal rows in a single chart, give the factorials. Finally the [signed Collatz table construction](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md) keeps the endpoint mark distinct from a local overlap. In the singleton clock the endpoint marks precisely control the maximum span, not how many local Ferrers entries overlap. None of these results gives a positive-index Pollock representation.
