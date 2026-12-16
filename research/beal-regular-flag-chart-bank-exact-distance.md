# The exact number of charts to read the Beal flags

The [regular-flag local result](https://github.com/eliottcassidy2000/math/blob/ae262e8ed27d3dbdef7499dcbba059c88fb9288c/research/beal-regular-flags-sharp-local-separation.md) maximizes the number of visible flags in **one** chart. Here the observable is the tuple of reductions of a *single input flag* across a fixed bank of charts; a bank has distance d if every two input flags differ on at least d of its reads. In the Beal hexagon the exact costs are **3d at 2, 2d at 3, and d at primes at least 5**. A single rational bank of size 3d meets distance d at every finite place and uses matrices whose determinants involve only 2 and 3. This is a marked decoding result, not a replacement for the height inequality.

## General regular polygon, exact local cost

For n≥2 write n=m p^a with p not dividing m and allow charts over any algebraic extension of Q_p. If a=0, one chart separates all n flags and the distance-d cost is d. If a≥1 the exact cost is d·n/p.

The n roots form n/p disjoint smallest parent clusters of p flags each. Within a smallest cluster any two distinct flags have the same distance δ=|1−ζ_p|, and distances between clusters are larger. These facts follow from the [cyclotomic distance formula in the one-chart result](https://github.com/eliottcassidy2000/math/blob/ae262e8ed27d3dbdef7499dcbba059c88fb9288c/research/beal-regular-flags-sharp-local-separation.md#count-in-one-ball). After an integral postcomposition, a chart is affine, (z−A)/B. That postcomposition only permutes residue values, since it sends the chart image of infinity to infinity and is unimodular. If a chart distinguishes any pair from a smallest cluster, one of the two must lie in the closed ball |z−A|≤|B|. Also |B|≤δ, since above that radius the pair either both lie outside or have identical finite residue. This ball can meet **only one** smallest cluster. Pick one prescribed pair inside each cluster. The same chart cannot distinguish two of those pairs, so distance d requires at least d charts per cluster.

For the matching upper bound, place one chart at each cluster, centered at a chosen flag and scaled by a difference of size δ. It sees the p flags as distinct finite residues and all other flags at infinity. This separates every pair of flags: use the chart of either one's cluster. Repeat d times. Distinct matrices rather than literal repeats are possible by postcomposing with distinct integral translations, without changing which flag pairs they distinguish. The extreme case n=p has a single cluster of p and no outside class. The proof counts whole-chart reads; it does not transfer to partial bits of a chart.

## One optimal rational bank at every rational prime

In the [Beal flag coordinate](https://github.com/eliottcassidy2000/math/blob/678b19680c14cadaef59352f62a94eee0ac9c8c2/research/beal-six-flags-level-five-stabilizer-and-lift.md), use the three charts
```
(w−4)/6,     (w−1)/2,     1/(2w).
```
At 2 the three collision pairs are {0,−2}, {−1,1}, {∞,−1/2}. Exactly one of the three charts exposes each pair, with different finite symbols, and sends the other four flags to infinity. At 3 the first chart distinguishes the three flags {−1/2,1,−2} that ordinarily collide. Either of the other two charts leaves the three remaining flags distinct and keeps them separate from the long triangle. At every prime p≥5 each chart is independently injective: the six original flags are distinct there and the three matrices are unimodular there. Thus the joint distance is exactly 1 at 2 and 3 and exactly 3 elsewhere. Repeating the bank d times gives the promised optimal simultaneous count. For separate distinct matrices, add distinct multiples of 6 to each chart's output.

In particular at most f wrong whole-chart answers and e known missing answers can be corrected with exactly 3(2f+e+1) simultaneous rational reads under the fixed-bank model. Necessity is the binary ambiguity between a closest pair of codewords after erasing e positions and splitting their remaining disagreements between the two error budgets. This statement uses arbitrary wrong chart symbols and concerns identification of one of the six flags, not recovery of a source point on either cover. For erasures only with e=1, six reads suffice and five do not.


## Adaptive contrast: one lie needs four reads, not nine

If the prime is known and the next chart may depend on the answers, the exact worst-case budget at either 2 or 3 is **four** for one wrong whole-chart answer. At any good prime the budget is three, since any chart in the explicit bank is injective, and two arbitrary queries cannot distinguish two inputs under one lie.

At 2 first read the ordinary w-chart, which names the pair without naming its member. Then read the chart for that claimed pair. An inside answer certifies the pair: otherwise both answers would have lied. Use up to two more member reads of that pair to get a majority. An outside answer proves the first two answers disagree about membership, spending the unique lie. Read the ordinary chart again, then the correct pair chart. Both paths take at most four.

At 3 call the two cluster-decoding charts A and B. Read A. If it reports a member of A, read A again. Two identical inside answers certify the flag; two different inside answers spend the lie, and the third A reading is decisive. If the second instead reports outside, the lie is spent. Read B; an inside report identifies the flag, while outside certifies the original member of A. If the *first* A read reports outside, read B second. If B reports inside, both readings name the B cluster, so the cluster is certain; use two more B reads if necessary for the member majority. If both report outside, the lie is spent and read A, then B if necessary. This covers every response, including an unused residue symbol: map any unused answer to one fixed valid answer before applying the strategy.

For the lower bound, the first chart at a bad prime cannot separate at least one sibling pair (there are at least two sibling clusters). Give its common truthful answer on those two possibilities. With only two further queries an adversary can keep the two labels compatible with at most one lie each: on the first query that separates them, use one label's true answer, and on a second separating query use the other's. When answers agree, use their common answer. This lower bound works even if the queries are over field extensions.

## Dictionary and replay

- The [residue-tree precision atlas](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) distinguishes collision excess from the ordering of digits. Here all hierarchy except the last branching layer is irrelevant to the global bank distance, though indispensable for the one-chart count.
- The [affine-line tournament read bank](https://github.com/eliottcassidy2000/math/commit/99973a284a95a6d388f2eeeee379040f538117db) also protects a global decision against a local collision. Its graph coupling solves a different decoder: the disjoint deepest cluster pairs here force repetition regardless of graph cut connectivity.
- The [shared odd-composite fold strip](https://github.com/eliottcassidy2000/math/blob/8c4ba32ba95d9188a6a8465afd8f91b8e56bc5b9/research/gilbreath_shared_composite_fold_strip_linear_depth_20261214.md) separates per-prime marks from a single simultaneous coordinate. The three explicit rational charts here solve the simultaneous requirement for flags, not for arbitrary prime-gap residues.

```js
const V=[[0,1],[1,-1],[1,0],[2,-1],[1,1],[1,-2]];
const M=[[[6,0],[-4,1]],[[2,0],[-1,1]],[[0,2],[1,0]]]; // [denominator,numerator]-coordinates.
const mod=(x,p)=>(x%p+p)%p;
function red(x,y,p){
 while(x%p===0&&y%p===0){x/=p;y/=p;}
 if(x%p===0)return "∞";
 for(let k=0;k<p;k++)if(!mod(k*x-y,p))return String(k);
}
for(const p of [2,3,5,7,11,13,17,19]){
 let W=V.map(v=>M.map(m=>red(...m.map(row=>row[0]*v[0]+row[1]*v[1]),p)));
 let d=Math.min(...W.flatMap((v,i)=>W.slice(i+1).map(w=>v.filter((c,j)=>c!==w[j]).length)));
 console.log(p,d,W.map(w=>w.join(",")).join(" | "));
 if(d!==(p<=3?1:3))throw Error("minimum distance");
}
```
