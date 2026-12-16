# Fourteen-cycle: seven pooled cuts with feedback, eight without

Use the [one-lie distinct-cut model](https://github.com/eliottcassidy2000/math/blob/a9cffcb15f71e83913e52ad2b9e06db0eabb34e5/research/petersen-seven-adaptive-distinct-cuts-hamming-obstruction.md): the input has zero or two marked edges, each pooled parity measures a physical graph cut, and no cut may be reread on a branch. The ordinary 14-cycle has **exact adaptive cost seven**. Its fixed cost is [eight](https://github.com/eliottcassidy2000/math/blob/c492309d9698f911770a66ee0f4fbf8c1aad1775/research/ramanujan-moore-cycle-two-hole-hamming-exact-extra-cut.md). This is not the actual product-reading model.

## Lower bound: a 14-word prefix cannot close

Suppose six reads suffice. Follow the all-zero transcript for the first five; if necessary pad early leaves by arbitrary ignored dummy reports. The no-mark input has still spent no lie, so either sixth reply remains possible. Therefore every genuine two-mark word must already be at distance at least two from zero on the first five cuts. The fourteen edge signatures are an independent set of the binary 5-cube. Also their aggregate XOR is zero because each cycle cut crosses an even number of edges.

Any independent set of size fourteen in the 5-cube lies in a single parity shore. Otherwise project the smaller nonempty shore part to A in the 4-cube (delete any one coordinate); the forbidden vertices on the other shore project precisely to A and its external neighborhood. Since |A|≤7, that external neighborhood contains at least three vertices: removing at most two vertices does not disconnect the 4-cube, and at least one vertex would be outside A and its neighborhood if it had size at most two. To see the connectivity fact, split into two 3-cubes; a whole damaged half connects directly to an intact half, or when the damage is split use connectivity after one deletion and a surviving cross edge. Connectivity in a 3-cube after two deletions follows by the same split into squares. Thus the independent set would have size at most 16−3=13. On a single shore the XOR of all 16 words is zero; removing two distinct words leaves nonzero XOR. Contradiction.

## Upper bound: a fresh repair cut, not a repeat of the apparent bad coordinate

Use the fourteen words below for six fixed-prefix cuts. They are distinct even words and sum to zero, so all six coordinates correspond to physical cuts. For a zero prefix, every alternative differs in at least two bits and is excluded. For a prefix with two or more ones, the center is excluded. For a prefix with a single one at coordinate k, the center has spent its one lie; any viable two-mark input also spent its lie, because its true even prefix differs from the unit word in exactly one position. Such a true prefix is an even word of weight two containing coordinate k.

Build the possible-pair graph on edge names: connect edges whose prefix words differ by such a weight-two word. The k-th prefix signature colors each connected component bipartitely. Flipping whole components gives other bipartite colorings; choose one whose 1-set has even cardinality so it integrates to a physical cycle cut, and whose cut is not among the six already queried. The following masks provide one such choice for every k. The seventh bit then decides exactly.

The contrast with Petersen is local: the [Petersen obstruction](https://github.com/eliottcassidy2000/math/blob/a9cffcb15f71e83913e52ad2b9e06db0eabb34e5/research/petersen-seven-adaptive-distinct-cuts-hamming-obstruction.md) has a branch where the only valid cut repeats the observed parity. Here a component flip changes the physical cut while retaining all necessary pair separations.

```js
const words=[33,60,57,51,48,10,12,23,9,20,40,5,24,30];
const opening=[2445,8360,10946,13670,12958,1055], repair=[13938,8373,5557,2713,3425,15208];
const pop=x=>x.toString(2).replace(/0/g,"").length;
if(words.reduce((a,b)=>a^b,0)||new Set(words).size!==14||words.some(x=>pop(x)%2))throw Error("words");
if(new Set(opening).size!==6||[...opening,...repair].some(x=>!x||pop(x)%2)||repair.some(x=>opening.includes(x)))throw Error("physical cuts");
for(let i=0;i<14;i++)for(let j=i+1;j<14;j++){
 const d=words[i]^words[j];
 for(let k=0;k<6;k++)if(((d>>k)&1)&&pop(d)===2&&(((repair[k]>>i)^(repair[k]>>j))&1)!==1)throw Error("unresolved");
}
```
