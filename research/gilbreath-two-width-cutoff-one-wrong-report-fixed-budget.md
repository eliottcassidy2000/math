# Sharp fixed one-error budgets at the palindromic two-width cutoff

Keep all width-u and width-v reports with coprime 3≤u<v, on N=u+v−3 cells. Let M=N+1 be the prefix vertex count. At most one report is incorrect, at an unknown position. The exact numbers of **additional distinct fixed intervals** are:

| Recovery target | v≥u+2 | v=u+1 |
|---|---:|---:|
| Entire row | 2+ceil(M/2) | 2+ceil(M/2) |
| Every palindromic linear target | 2+floor(M/2) | 1+(M−1)/2 |

The results extend the [one-erasure repair at this cutoff](https://github.com/eliottcassidy2000/math/blob/9870f3f245d2fa80600fa0f91c62afe660f61c76/research/gilbreath-two-width-cutoff-one-erasure-two-bridges.md). They specialize the [charged-cut criterion](https://github.com/eliottcassidy2000/math/blob/4767d2729512ee10645c81305daf3ce01a0615c8/research/gilbreath-staggered-loss-endpoint-graph.md) with all old reports mandatory, unlike a design from scratch. All statements are over unrestricted integer rows (they also hold for the entire target family modulo any modulus >1).

## Lower bounds

A cut that separates a required pair must have at least three reports to correct one arbitrary corruption: a nonzero prefix shift on one shore changes only the cut reports, so if there are at most two, a midpoint received word is within one error of two rows. Conversely any two candidate rows that disagree on a target differ in prefix values; a level set of the difference has a charged cut. A cut of size at least three forces at least three report differences, so one-error balls are disjoint. For the family of palindromic targets the required pairs are exactly reflected prefix vertices, as in the [reflection criterion](https://github.com/eliottcassidy2000/math/blob/e1506dd325c520ede9d12f18705f45ed9af438c2/research/gilbreath-two-width-palindromic-prefix-cutoff-27-127.md).

For full recovery every vertex must reach degree three. The old graph has M−2 edges, so at least ceil((M+4)/2) additional intervals are needed. For palindromic targets, every nonfixed vertex must reach degree three. With v≥u+2 the old graph is two paths, the four leaves are nonfixed, and the possible fixed vertex has degree two. This gives 2+floor(M/2). For consecutive widths the nonfixed vertices form one path on M−1 vertices, whose two ends require two extra incidences each and all others one. This gives 1+(M−1)/2.

## Constructions

Use two difference-width intervals to turn the graph into one cycle for full recovery. Any cut with only two cycle edges consists of a contiguous arc and its complement. Add a nearly antipodal chord bank: if the cycle has M=2m vertices, pair i with i+m for 0≤i<m; if M=2m+1, join i to i+m for 0≤i≤m. Every vertex is incident to a chord of cyclic distance m. The shorter shore of a two-edge cut has at most m vertices, so no chord can have both ends in that shore. This covers every two-edge cut and creates no repeated interval.

For the palindromic-only problem, first use the same cycle if v≥u+2. If M is odd, omit the one fixed vertex from the chord bank and pair the M−1 remaining vertices antipodally in their induced cyclic order. A cut with two cycle edges that separates a reflected pair splits those M−1 vertices into two nonempty arcs. A matching chord crosses the cut. Thus the neutral fixed vertex does not need a chord. If M is even, use the full construction unchanged. When v=u+1, leave the isolated fixed vertex alone and close the other path using one width-two report. Its cycle has M−1 vertices; the antipodal matching protects it.

## Widths 27 and 127

At N=151 there are M=152 prefix vertices and the exact fixed augmentation is **78 intervals**, for either target. The adaptive binary-search idea in the [series-class repair](https://github.com/eliottcassidy2000/abstract-structures/blob/e9f10c6816ea41b08cd0a7dd7f36b69e27d53eda/abstract-concepts/gilbreath-adaptive-third-width-series-class.md) also gives an upper bound of **10** additions here: two width-100 intervals first close the cycle. Zero syndrome means no error is present in the cycle. Otherwise the one error has been spent and comparisons of arc sums with fresh intervals halve the 152 candidate edge positions in at most eight queries. This is exact only for binary search after the cycle has been read; no claim of an optimal adaptive protocol starting with the original two paths is made.

A readout guarantee, not a bound on the actual prime wall.

```js
for(let M=5;M<=200;M++){
 const m=M>>1, C=[];
 for(let i=0;i<(M%2?m+1:m);i++) C.push([i,i+m]);
 if(C.length!==Math.ceil(M/2)||new Set(C.flat()).size!==M)throw Error(M);
 const dist=(i,j)=>Math.min(Math.abs(i-j),M-Math.abs(i-j));
 if(C.some(([a,b])=>dist(a,b)!==m))throw Error('distance');
 for(let left=0;left<M;left++)for(let len=1;len<=m;len++){
  const inside=v=>(v-left+M)%M<len;
  if(!C.some(([a,b])=>inside(a)!==inside(b)))throw Error([M,left,len]);
 }
}

```
