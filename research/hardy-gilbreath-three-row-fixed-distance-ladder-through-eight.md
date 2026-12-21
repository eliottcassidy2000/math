# Two cycle cuts give the exact three-row distance ladder through eight

The [128 actual-prime phase lanes](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md) have eight even-parity phases in a 15-cell lane. Allow physical reads only at depths 25, 26, and 27. For fixed banks of distinct named cells the exact minimum lengths at distances 2 through 8 are **8, 11, 12, 16, 18, 22, 24**. In particular two wrong bits cost 16 by depth 27, or 18 with an announced erasure; three wrong bits cost 22, or 24 with an erasure. These are fixed-bank results; adaptive two-lie optimality is not implied.

## Integer lower bounds

Let n_i count reads i levels above depth 25, with n the total. The adjacent-pair cut and separation-two cut give n_2≥4d−n and n_1≥4d−n respectively, as in the [distance-four analysis](https://github.com/eliottcassidy2000/math/blob/ea1af3bb7fd38075f54b62ff43ea45209298fefa/research/hardy-gilbreath-depth27-optimal-mixed-fault-nonsystematic-bank.md). Also n_0≥d from the all-eight-ones codeword: a pair probe vanishes on it. Adding gives n≥3d.

**Odd distance cannot attain equality.** At n=3d all three individual constraints are tight, as are all sixteen designated two-phase cut inequalities. Treat singleton probes as edges to a ground vertex and pair probes as edges between phases. The weight of a two-phase flip has parity equal to the sum of the degrees of those two phases; their common edge, if present, is counted twice in the degree sum. If d is odd, the adjacent-phase constraints force degree parities to alternate around the eight-cycle. The separation-two constraints then demand odd sums for phases of equal degree parity, a contradiction. Thus odd d requires at least 3d+1: this gives 16 for d=5 and 22 for d=7. For d=2 puncturing one report must still distinguish all 128 words, so n≥8. For d=3 the disjoint radius-one spheres require 128(n+1)≤2^n, hence n≥11.

## Witnesses and exact replay

Each pair is (relative depth, zero-based position). The d=3 witness is [Weil's](https://github.com/eliottcassidy2000/math/blob/66c56c618aa74506fdf07274b68e2d95af44f4b7/research/weil-gilbreath-two-row-cycle-sharp-budget-and-depth27-bank.md). The higher witnesses are certified by checking all 127 nonzero even differences. Puncturing two particular positions of the distance-eight bank gives the displayed distance-seven bank.

```js
const rows = {"2":[[0,0],[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7]],"3":[[0,0],[0,1],[0,2],[0,3],[0,4],[1,4],[1,5],[1,6],[1,7],[2,3],[2,7]],"4":[[0,8],[0,2],[2,5],[2,1],[0,14],[2,7],[0,4],[2,11],[1,2],[1,11],[1,6],[1,7]],"5":[[0,9],[1,11],[1,10],[2,6],[1,0],[2,0],[1,5],[2,1],[1,7],[0,14],[0,7],[0,10],[0,12],[2,3],[2,5],[1,4]],"6":[[0,0],[0,8],[0,1],[0,2],[0,6],[0,7],[1,1],[1,2],[1,3],[1,4],[1,5],[1,6],[2,1],[2,2],[2,3],[2,4],[2,5],[2,7]],"7":[[0,8],[0,1],[0,2],[0,10],[0,4],[0,6],[0,7],[1,0],[1,1],[1,2],[1,3],[1,4],[1,5],[1,13],[1,6],[2,1],[2,9],[2,11],[2,4],[2,5],[2,6],[2,7]],"8":[[0,0],[0,8],[0,1],[0,2],[0,10],[0,4],[0,6],[0,7],[1,0],[1,1],[1,2],[1,3],[1,4],[1,5],[1,13],[1,6],[2,1],[2,9],[2,3],[2,11],[2,4],[2,5],[2,6],[2,7]]};
const wt=x=>{let c=0;for(;x;x&=x-1)c++;return c};
for(const [d,S] of Object.entries(rows)){
 if(new Set(S.map(p=>p.join())).size!==S.length)throw Error("reread");
 const P=S.map(([t,i])=>{
  if(t<0||t>2||i<0||i>=15-t)throw Error("bad cell");
  return (1<<(i%8))^(t?1<<((i+t)%8):0);
 });
 let min=Infinity;
 for(let x=1;x<256;x++)if(!(wt(x)&1))min=Math.min(min,P.reduce((c,m)=>c+(wt(x&m)&1),0));
 if(min!==+d)throw Error("distance "+d);
 console.log(d,P.length,min);
}
```

This extends [Euclid's exact two-row ladder](https://github.com/eliottcassidy2000/math/blob/1507ecfa765cd0a0e2fe4089e2013095063f590a/research/euclid-gilbreath-dyadic-two-row-all-fixed-faults.md) by one physical row on the eight-phase fixture. The 15-read two-lie optimum from [the deeper bank](https://github.com/eliottcassidy2000/math/blob/67a8ec4bc6f6df8a016c30c63bc8f67a28e1a413/research/gilbreath-two-lie-optimal-fifteen-read-physical-bank.md) therefore cannot stop at depth 27. These linear checks concern parities, not integer heights or the leading Gilbreath column.
