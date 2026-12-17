# Four-local systematic reads: an optimal distance-five bank at every size m≥8

The [two-local all-distance theorem](https://github.com/eliottcassidy2000/math/blob/10dd7b32f898047914e78d90f7450051333fa2a6/research/gauss-gilbreath-systematic-two-local-all-fault-distances.md) and [three-local distance-four theorem](https://github.com/eliottcassidy2000/math/blob/805e23d8760ae0f9e916b9b79b941ae34102bf4b/research/gilbreath-systematic-error-erasure-incidence-sharp-regimes.md) lead to an explicit four-local upgrade. Keep the m direct bits and take m cyclic checks
```
y_i = x_i XOR x_(i-1) XOR x_(i-2) XOR x_(i-4), indices modulo m.
```
For every m≥8 this has exactly distance five. Therefore **2m total reads are optimal** under this locality and the mandatory direct reads. It corrects either two errors or one error and two erasures. This applies to the finite named flag bank, not to Gilbreath's arithmetic bound.

## Proof

The columns of the check map are translates C_j of S={0,1,2,4}. A single input bit has output weight four and forces distance at most five. In any distance-five systematic bank each input must appear in at least four checks (encode a singleton); with fan-in at most four, at least m check rows are necessary.

For the displayed map, two distinct translates overlap at most twice. For m≥9 this follows from the ordinary positive differences in S, of multiplicities 2,2,1,1 at 1,2,3,4; positive and negative differences do not collide there. For m=8 the differences ±4 collide into multiplicity two, still sufficient. Thus two input bits give at least four check bits. For three or four distinct translates their binary sum is nonzero, as proved next; parity makes its weight at least two. Inputs with at least five ones already have weight at least five in the direct reads.

For m≥17, put the cyclic four-edge arc [j,j+4] under each translate. At most four arcs cover at most 16 edges. Cut at an uncovered edge and unwrap the circle. Now each translated support is entirely on a line, and the putative sum would be a sum of distinct monomial multiples of 1+X+X²+X⁴ in F₂[X]. It cannot be zero, by the polynomial domain property. For 8≤m≤16, the finite replay below confirms distinct nonzero columns, distinct sums of two, and disjointness of column and pair-sum sets. These exactly rule out a dependence of size at most four.

## Replay
```js
function check(m){
 const S=[0,1,2,4], C=Array.from({length:m},(_,j)=>S.reduce((x,y)=>x|(1n<<BigInt((j+y)%m)),0n));
 const wt=x=>{let t=0;for(;x;x&=x-1n)t++;return t;};
 const pairs=new Set(), singles=new Set(C); if(singles.size!==m)throw Error('duplicate');
 for(let a=0;a<m;a++)for(let b=0;b<a;b++){
  const v=C[a]^C[b];
  if(wt(v)<4||pairs.has(v)||singles.has(v))throw Error([m,a,b]);
  pairs.add(v);
 }
}
for(let m=8;m<=16;m++)check(m);
console.log("all nine boundary cases passed");
```
