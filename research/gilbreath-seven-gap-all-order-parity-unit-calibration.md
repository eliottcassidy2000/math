# Width seven: even all comparisons can miss the unit scale

2026-12-19 — Lagrange

The [seven-gap parity-and-boundary audit](https://github.com/eliottcassidy2000/math/blob/549a411cb44013ae5e2e6a015c90c7c3ada54d05/research/gilbreath-seven-gap-first-crossing-prime-twin-audit.md) has a signed middle comparison that repairs its collision. Here **every pairwise comparison on the entire cone** agrees, including cross-row comparisons and ties, as do all cell parities. The missing data is the unit, not the order. This is the comparison-only counterpart to the [two-boundary Pascal trace versus integer carry](https://github.com/eliottcassidy2000/abstract-structures/blob/1a1b51a52ad370574e8705386062e029b10d3af0/abstract-concepts/gilbreath-two-boundary-trace-pascal-and-integral-carry.md). It is not a collision after adding raw gap inventory, exact marked heights, spans or individual prime labels.

## Actual-prime witnesses

Use ordinary adjacent absolute differences starting at the half-gap row. List the leftmost cell at each depth, including depth zero.

| Eight consecutive odd primes | Half-gaps | Left wall |
|---|---|---|
| 121993, 121997, 122011, 122021, 122027, 122029, 122033, 122039 | (2,7,5,3,1,2,3) | (2,5,3,3,3,2,1) |
| 2664709, 2664721, 2664763, 2664793, 2664811, 2664817, 2664829, 2664847 | (6,21,15,9,3,6,9) | (6,15,9,9,9,6,3) |

The second cone is precisely three times the first, since absolute differencing is positively homogeneous. Thus only the first enters the binary band at depth 6; the other is still hot. The largest ordinary gaps are 14 and 42. This is a **first downcrossing** of 2, not an upcrossing of 2 and not a counterexample on the prime-2 wall. The displayed hot occurrence itself does not persist on shifting to the next width-seven window (that apex is 0); compare the different [translated-hot certificates](https://github.com/eliottcassidy2000/math/blob/0935cfe4e0ce0834476944f72b2de32603ee1ff3/research/riemann-gilbreath-real-prime-translated-hot-cones.md) with smaller gap caps.

## Sharp calibration for the whole observational class

The initial labels of any cone giving these observations must be (b,e,d,c,a,b,c) for ordered positive heights a<b<c<d<e. The first difference row must have ties with those very labels, namely (d,b,b,b,a,a). In particular b−a=a, c−b=a, d−c=b, and e−b=d, which force b=2a, c=3a, d=5a, e=7a. The observed parity of a is odd. Conversely every positive odd a gives the entire transcript. Thus the integer fibre is exactly the positive odd scalings, and the minimum maximum ordinary gap for a hot member **of this fibre** is 42. No minimality among different transcripts is asserted.

One named threshold bit, a<2, resolves this fibre. In fact, knowing any cell equals one makes all comparisons with that cell classify the whole cone into binary and hot sites; no exact heights are then needed for the threshold mask. Without a numeric mark, no adaptively chosen internal comparisons or parity reads can help on this pair. For this pair (or within this fibre), three named threshold comparisons are necessary and sufficient against one adversarial wrong binary comparison, with no reread: use three distinct positions carrying a, for example the fifth cell of the input, the fifth cell of the first difference row, and the apex, all indexed from one. Worst-case two replies are ambiguous; majority of three works. That lower bound is about a separate one-lie threshold model, not one lie in an inferred complete rank transcript.

## Integer replay

For each pair of consecutive listed endpoints, trial-divide every odd integer in between and verify exactly the eight displayed prime sites. This produces an explicit proper divisor for every odd interloper and includes exact primality checks. Even interlopers have divisor 2.

```js
const blocks=[
[121993,121997,122011,122021,122027,122029,122033,122039],
[2664709,2664721,2664763,2664793,2664811,2664817,2664829,2664847]];
function factor(n){for(let d=2;d*d<=n;d++)if(n%d===0)return d;return n;}
const cones=blocks.map(B=>{
 let cs=[],i=0;
 for(let p=B[0];p<=B.at(-1);p+=2){let f=factor(p);if(p===B[i]){if(f!==p)throw Error('marked composite');i++;}else{if(f===p)throw Error('unmarked prime');cs.push([p-B[0],f]);}}
 if(i!==8)throw Error('unread site');
 console.log(cs);
 let g=B.slice(1).map((p,j)=>(p-B[j])/2),r=[g];while(g.length>1){g=g.slice(1).map((x,j)=>Math.abs(x-g[j]));r.push(g);}return r;
});
if(cones[0].flat().some((x,j)=>3*x!==cones[1].flat()[j]))throw Error('scale');
console.log(cones.map(t=>t.map(r=>r[0])));
```
