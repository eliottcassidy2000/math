# Oriented overlap fibers can lose the Gilbreath parity bit

**Exact for nonnegative integer rows, with consecutive-prime examples.** This is about the apex of a supplied interval, not about a counterexample at prime 2. It separates the input information in [two-width linear pooling](https://github.com/eliottcassidy2000/math/blob/11d11d4faff67ab893faa240136588091eea6a35/research/ramanujan_gilbreath_two_width_overlaps_and_oriented_wall.md), [Pascal-weighted overlap reads](https://github.com/eliottcassidy2000/math/blob/83beb6dcc041ff2f088ce0fa5eee04684172bf65/research/gilbreath-staggered-overlap-minimal-interval-pooling.md), and the [oriented quadratic wall certificate](https://github.com/eliottcassidy2000/math/blob/3ba4809ce5172b1131454d316e1ebc690ba74830/research/gilbreath-staggered-quadratic-overlap-wall-certificate.md).

## Even oriented endpoints and two full overlap layers can collide

For a row a, let D(a) be its absolute-difference row; the linear overlap bank is m_i=min(a_i,a_{i+1}). Knowing all m_i determines every pooled sum of these overlaps. The pair of consecutive-prime half-gap words
```
[1,2,3,1,3,2], starting at 17,
[1,3,2,1,3,2], starting at 59
```
has the same mass 12, oriented endpoints (1,2), and individual minima (1,2,1,1,2), but the fifth apices are 0 and 1. They are not reversals.

There is a two-layer example as well:
```
[1,3,5,6,1,5,3], starting at 6269;
[1,3,6,5,1,5,3], starting at 70949.
```
Both masses are 24, both ordered endpoints are (1,3), and the minima are (1,3,5,1,1,3). Their first folds are (2,2,1,5,4,2) and (2,3,1,4,4,2). These again have equal mass, equal ordered endpoints and equal minima (2,1,1,4,2). The depth-six apices are 0 and 1. Thus the data lose parity even if one collects *all* staggered linear overlap totals and both ordered endpoints for each of the first two rows.

## Exact fiber test

For a supplied record of the r minima m, both ordered endpoints and the total mass, let b_i be the maximum of the incident minima, with only one minimum at each end. Write a_i=b_i+e_i. A candidate must have all e_i nonnegative. At each edge at least one endpoint with b_i=m_edge must have e_i=0. An edge with no such endpoint is impossible; an edge with just one forces that endpoint's surplus to be zero; an edge with two says their surpluses cannot both be positive. These last edges form a subgraph of the path. Fix the two endpoint surpluses as recorded, forbid their conflict neighbors when they are positive, and let F be the remaining free interior positions. The residual surplus H is prescribed by the total mass. The admissible surplus supports on F are *exactly* the independent sets of this conflict graph, with arbitrary positive integer weights adding to H. This is an equality of fibers; no probabilistic model or prime independence enters. The parity criterion below assumes the supplied record is feasible.

The apex parity is the sum of a_i over binary submasks i of r, because modulo 2 the fold is 1+shift and its rth power factors over the binary digits. Call these positions marked. The contribution of the baseline and the fixed endpoints is known.
* If H=0, the parity is fixed.
* If H is odd, both parities occur exactly when F has both a marked and an unmarked position: put all H at one or the other.
* If H is positive and even, both parities occur exactly when some marked and unmarked free positions do not conflict: put surplus 1 at the marked position and H−1 at the unmarked one, or put all H at a single position. In the absence of such a pair every feasible support is monochromatic and contributes even parity.

## Sharp extra interval-mass cost on the seed

Suppose the base record has been read and additional **nonadaptive contiguous seed mass** queries are allowed, exact or modulo 2. Let T count changes of the mark across adjacent *interior* seed positions. Exactly ceil(T/2) additional interval queries are necessary and sufficient in the worst case over nonnegative integer rows. For the upper bound query each marked run or each unmarked run, whichever is fewer, using known total mass and endpoints for complementation. For the lower bound use a row of ones with one extra unit at an arbitrary interior position. All these rows have the same overlap bank, mass and endpoints. Each transition of the mark has to be distinguished by a boundary of at least one queried interval, or the two neighbors straddling it have identical readouts, irrespective of the decoder. The cost argument does not assume a linear decoder and is not an adaptive bound. It does not impose a prime-realizability condition.

For depth 27, three runs of unmarked positions suffice and are necessary: [4,7], [12,15] and [20,23]. At depth 127 every position is marked, so the mass alone gives the parity. At a power of two exactly the two endpoints are marked, so again no additional read is needed.

**With faulty reports.** Allow e arbitrary wrong additional interval reports and s erasures, with a correct base record and with faults counted per report (not persistent faults in a seed cell). For the Pascal mark the interior indicator is symmetric under i↦r−i, so T is even. The exact fixed budget is then (2e+s+1)·T/2. In the one-extra-unit lower-bound family every adjacent opposite-mark pair must differ in at least 2e+s+1 reports: if not, erase s of the differing reports and split the remainder into at most e changes per candidate. Each report supplies at most two transition boundaries. For the upper bound simply repeat each optimal marked-run or unmarked-run report 2e+s+1 times and decode each by majority after erasures. This prices *additional seed mass reports*, not reports of transformed minima or additional guards.

A local complement to the separate quadratic certificate: if the exact quadratic overlap datum q_i=min(a_i,a_{i+1})·(max(a_i,a_{i+1})−1) is also read at every edge and m_i>0, then max(a_i,a_{i+1})=1+q_i/m_i. Hence on a seed of positive half-gaps, the two banks with one oriented endpoint reconstruct the *entire* row. This stronger integer read cannot be substituted for the linear bank; at a zero minimum even both edge values are insensitive to the other height.

## Prime-window replay

```js
const data = [
  { primes: [[17,19,23,29,31,37,41],[59,61,67,71,73,79,83]], layers: 1 },
  { primes: [[6269,6271,6277,6287,6299,6301,6311,6317],[70949,70951,70957,70969,70979,70981,70991,70997]], layers: 2 }
];
const prime = n => n>=2 && !Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(p=>n%p===0);
const fold = a => a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const signature = a => [a.reduce((x,y)=>x+y,0),a[0],a.at(-1),...a.slice(1).map((x,i)=>Math.min(x,a[i]))].join(",");
for(const {primes,layers} of data){
  const rows=primes.map(p=>{
    const actual=[];
    for(let n=p[0];n<=p.at(-1);n++)if(prime(n))actual.push(n);
    if(actual.join()!==p.join())throw Error("not consecutive primes");
    return p.slice(1).map((q,i)=>(q-p[i])/2);
  });
  for(let t=0;t<layers;t++){
    if(signature(rows[0])!==signature(rows[1]))throw Error("summaries differ");
    rows[0]=fold(rows[0]); rows[1]=fold(rows[1]);
  }
  while(rows[0].length>1){rows[0]=fold(rows[0]);rows[1]=fold(rows[1]);}
  if(rows.map(x=>x[0]).join()!=="0,1")throw Error("apices");
}
```
