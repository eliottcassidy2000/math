# The eighth interval erasure forces a fourth surviving report

In the final-prefix row-161 fixture at 2,097,152 half-gaps, keep the inherited ten prime tests and the ordinary bands and parities. No rereads, exact raw values, or extra divisibility tests. For **8≤e≤1,247,043** announced erasures, exactly **e+4** adaptive distinct interval attempts are necessary and sufficient to certify the observed binary row. Thus seven erasures need ten attempts by the [previous cross-interval strategy](https://github.com/eliottcassidy2000/math/blob/33f4ce893880060c5db4ec549205700c871e4b96/research/gilbreath-row161-four-through-seven-interval-erasures.md), but eight need twelve, not eleven. The upper endpoint of this proved range comes from the available anchors; the lower bound e+4 itself holds for every e≥8.

## The bottleneck is eight physical cross intervals

Use the [sixteen legal combinations of four pure witnesses](https://github.com/eliottcassidy2000/math/blob/107bf7f100463d3b36e9b57f0d7fdec1354661c0/research/erdos-gilbreath-row161-exact-sums-two-lies-nine-distinct.md). Each nonempty combination is bad. The four disjoint shifted-cut regions are
`{1094424}, {1319933,1319934,1319935}, {1319943}, {1319945}`.
On each region a witness shift in half-gap units is constant when switched on: −2 for the first two regions and +2 for the last two. Collapse all other cut layers to a neutral vertex. A shift is independently either zero or its stated nonzero value in each region.

The exact subtotal of an interval is unchanged precisely when the displacement labels at its two endpoint regions agree. There are only eight different *physical intervals* running between the two signs: four negative-region layers times two positive-region layers. Once none of these eight delivers a report, a graph of surviving comparisons uses only same-sign comparisons and comparisons to the neutral class. Three edges cannot connect all four region vertices to the neutral vertex. A disconnected component not containing neutral is then monochromatic in its **allowed nonzero shift**: if it had both signs there would be a crossing interval of the forbidden kind. Switching on exactly that component is a legal bad tape with all the same reported subtotals. This argument is valid even if the observed nonerased answers give full integer sums.

For an alleged e+3-attempt strategy, erase the first e−8 attempts, then erase every cross interval. In that last portion allow at most the first three non-cross intervals to survive and erase any further query. There are at most eleven queries in the last portion. Before three reports survive, at most eight erasures occur, since only the eight distinct cross intervals are being erased. Once three have survived, at most eight erasures occur simply by counting attempts. The adversary uses at most e erasures. On the actual yes-answer branch each transcript still has a bad witness by the graph argument, proving the e+4 lower bound.

## Upper bound from the existing singleton layers

Use the four marks 1094424, 1319933, 1319943, 1319945 from the [two-interval certificate](https://github.com/eliottcassidy2000/math/blob/ed8c50d4ba527e20570aa857e9fcb5ec776bf41f/research/shannon-gilbreath-two-million-optimal-two-interval-bit-certificate.md). Pin each to its true position by one surviving comparison with a forced singleton layer. A matching residue mod 3 pins the mark because its only possible shift is zero or ±2. Keep trying distinct singleton layers at the current mark until one answer survives. The same anchor can be reused for a *different mark* without repeating an interval, and the four marks are not themselves singleton layers. Thus four answers plus e erasures suffice whenever there are at least e+1 anchors.

The forward-only wheel census leaves 1,247,044 singleton layers including layer zero, ending at the inferred 34,136,077. It uses no actual gap magnitudes or endpoint reads. For a replay, generate the standard bands using `fixture` from the [pinned online proof](https://github.com/eliottcassidy2000/math/blob/a7dbf8f567c118b9b16f8c6bcfb00e721f47ee5f/research/shannon-gilbreath-online-wheel-stream-open-path-register-million-prefix.md), and use:
```js
const N=2097152,Q=[3,5,13,43,47,67,193,761,1223,1409];
const {lo,hi}=fixture(N);
let X=[3],anchors=1;
for(let j=0;j<N;j++){
 const Y=[];
 for(const p of X)for(const x of lo[j]===hi[j]?[lo[j]]:[lo[j],hi[j]]){
  const u=p+2*x;
  if(u!==Y.at(-1)&&Q.every(q=>u===q||u%q!==0))Y.push(u);
 }
 if(!Y.length)throw Error(j);
 X=Y;
 if(X.length===1)anchors++;
}
if(anchors!==1247044||X.join()!=="34136077")throw Error("anchor census");
```
These are finite interval observation budgets, not a bound on actual consecutive-prime behavior.
