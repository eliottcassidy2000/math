# The mod-192 288-gap guard with multiple lies and erasures

**Finite result on the pinned raw chart.** Use the [545 one-unit placements](https://github.com/eliottcassidy2000/math/blob/ca1a4265a31628080a648e65857e6e64c394c73f/research/gilbreath_288_mod192_one_checksum_exact_hot_support.md) at integer recipient offsets −264…280. Only −135 and 104 fail. [Euler’s four-cut reduction](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md) yields five ordered, alternating verdict bands and named threshold queries. Let e count wrong replies and s count marked erasures; put D=2e+s+1.

## Repetition allowed: exact all-e budget and independent checks

Let T₅(e) be the minimum worst-case nonerased probes with no erasures and repeats allowed. Then
```
3e + 3 ≤ T₅(e) ≤ 4e + 3,
T₅(e) = 3e + 3 for e=0,…,13 (exact minimax replay).
```
The finite check is now superseded as an upper bound by two all-e proofs: [Tate’s three-capacity potential](https://github.com/eliottcassidy2000/math/blob/cf735b2b8f3cd2a221bd4e8f2ddaa6d8faf89f23/research/gilbreath_288_mod192_all_faults_three_capacity_potential_20261215.md) and [Hardy’s inner-cut strategy](https://github.com/eliottcassidy2000/math/blob/1953c91bb818cf47988a4bb6c67f5add82ce6dc6/research/gilbreath-288-mod192-all-lie-and-erasure-budgets.md) prove T₅(e)=3e+3 for all e. The elementary lower bound below and the small minimax replay are independent checks.

With s erasures the adaptive price is exactly T₅(e)+s: for the lower bound an adversary erases the first s queries; for the upper bound rerun each erased oracle query. The fixed price is always 4D, since the four adjacent opposite-verdict pairs require D tests of four separate cuts.

**Uniform adaptive lower bound.** Against the first cut choose an internal reference band whose two adjoining cuts do not include that first cut. Such a band exists among the three internal bands. Follow its honest transcript. Before any correct termination, each adjoining cut must be read e+1 times because its opposite neighbor differs at just that cut. The first query paid neither toll, so the zero-lie reference path takes at least q≥2(e+1)+1 reads. Take q to be its first point of certification and take an opposite candidate that ceases to be possible there. Follow the same first q−1 replies, then switch to that candidate’s honest replies. It is still feasible, while the reference is feasible for at least e more replies (it had spent no lies in the first q−1). Thus some branch needs at least q+e≥3e+3 reads. This works without locating the band and does not depend on the numerical sizes of the intervals.

**Uniform upper bound.** A three-band alternating guard costs exactly 3e+2. For the upper bound, query its first cut until one reply reaches e+1 copies. If the singleton side wins, stop. Otherwise, if l opposite replies were seen, they are spent lies; settle the remaining comparison in 2(e−l)+1 reads, for a total of 3e+2−l. The lower bound is the same delayed-switch argument at the central reference, without a first-cut waste. For five bands, first certify the comparison splitting two from three, then solve whichever problem remains using the residual lie budget. This gives at most 4e+3. For the matching five-band upper bound at arbitrary e use either of the two proofs above.

## Fresh physical labels: exact maximum retention for every fault budget

Two distinct placements j,j′ give honest replies that differ exactly at the |j−j′| physical thresholds between them. Thus any good placement guaranteed accepted under e lies and s erasures must have distance at least D to **each** bad placement. This holds even for adaptive queries: if the full distance is too small, a single full reply table can be made compatible with both, and no decision tree distinguishes it. Put `x₊=max(x,0)`. The maximum retained good count is
```
(130−D)₊ + (240−2D)₊ + (177−D)₊.
```
The retained intervals, dropping empty ones, are [−264,−135−D], [−135+D,104−D], [104+D,280]. Every other good placement falls too close to a bad one.

**Attainment, with exact read budgets.** For D≤119, all three intervals are present. Between adjacent promised bands there are at least D distinct physical thresholds implementing the same logical cut. Run any repetition-allowed decision tree using fresh thresholds in each block. If a block is exhausted, it has supplied at least 2e+1 nonerased replies, so its correct answer is known and further simulated copies cost nothing. This gives the same adaptive worst-case price 3e+3+s, and restricting back to five representatives proves its necessity. The fixed price is 4D. For 120≤D≤129 the central retained band is gone, so the two bad placements merge into a single rejecting band between the remaining accepted bands. The same argument gives exact costs 3e+2+s adaptive and 2D fixed. For 130≤D≤176 only the right accepted band remains; the exact price is D for either strategy. At D≥177 there is no guaranteed accepted placement and no read is needed to meet that empty-retention requirement. At D=3 the formula gives [535 kept placements](https://github.com/eliottcassidy2000/math/blob/2820bf7202db04abd708090baabf8802caaddc4d/research/gilbreath-288-edge-toll-mod164-and-fresh-guard-frontier.md), as in the one-lie calculation.

In each case correctness is guaranteed on the retained good placements and the two bad placements, not guaranteed acceptance on other placements. This is still an exact local certificate, not a leading-wall theorem.

**Archive routes.** The atlas’s [raw-lift decision/reconstruction split](https://github.com/eliottcassidy2000/abstract-structures/commit/b6085b94695a232f24f75c02082d5e831d757105) motivates not locating each good placement. The [named Frobenius hinge](https://github.com/eliottcassidy2000/math/commit/a166a85e6313ddb08b0be01e3f8be810d7ebf3e3) suggests the delayed switch from a reference transcript, but here a first cut can be wasted for a specifically chosen internal band. The [fault-tolerant root packets](https://github.com/eliottcassidy2000/math/commit/7b48dbcd6316652252562f1620d0a44022f0ab5a) and the unrelated [Nim deletion bank](https://github.com/eliottcassidy2000/math/commit/9583755d58cebdd62cb8a9e04e63c54ce563c5a2) suggest testing whether distinct physical labels can simulate copies without losing the fault guarantees. The resulting threshold game is specific to the Gilbreath chart.

## Exact replay (Node.js)

A state lists each band’s required lies; cap counts at e+1. For any two opposite candidates still possible, an adversary can keep both alive for the sum of their remaining budgets, so exceeding that budget is a necessary pruning test. The recursion tries every effective threshold and both replies. A constant cut is never required. The last assertions concern only the stated finite range of e.

```js
function assay(e,n=5){
 const verdict=i=>i%2, m=new Map();
 function f(v,r){
  let a=v.map((x,i)=>x<e+1?i:-1).filter(i=>i>=0);
  if(a.every(i=>verdict(i)===verdict(a[0])))return true;
  if(!r)return false;
  for(let j=1;j<a.length;j++)if(verdict(a[j])!==verdict(a[j-1])&&2*e-v[a[j]]-v[a[j-1]]+1>r)return false;
  const key=v.join(',')+';'+r;
  if(m.has(key))return m.get(key);
  for(let i=0;i<n-1;i++){
   const yes=v.map((x,j)=>Math.min(e+1,x+(j>i))), no=v.map((x,j)=>Math.min(e+1,x+(j<=i)));
   if(f(yes,r-1)&&f(no,r-1)){m.set(key,true);return true;}
  }
  m.set(key,false);return false;
 }
 let v=Array(n).fill(0), k=2*e+1;while(!f(v,k))k++;
 return [e,k,m.size,Array.from({length:n-1},(_,i)=>[v.map((x,j)=>x+(j>i)),v.map((x,j)=>x+(j<=i))].map(w=>{let d=0;while(!f(w,d))d++;return d;}))];
}
for(let e=0;e<=13;e++){
 const [_,k,,tails]=assay(e),m=3*e;
 if(k!==m+3||JSON.stringify(tails)!==JSON.stringify([[m,m+2],[m+1,m+2],[m+2,m+1],[m+2,m]]))throw Error('budget at '+e);
 console.log(e,k,tails);
}
```


## Entire retention-versus-budget frontier, all e and s

Let L=(130−D)₊, C=(240−2D)₊, R=(177−D)₊ denote sizes of the maximal fresh left, central and right blocks. For either strategy, choose a budget at least the price in its column and take the largest eligible retained count below:

| Retain | Count | Adaptive price | Fixed price |
|---|---:|---:|---:|
| none | 0 | 0 | 0 |
| either outer (best is right) | R | D | D |
| just central | C | 3e+2+s | 2D |
| both outer | L+R | 3e+2+s | 2D |
| central plus an outer (best is right) | C+R | 3e+2+s | 3D |
| all three | L+C+R | 3e+3+s | 4D |

Read the table with empty blocks dropped: a row naming an empty block reduces to the row for its remaining nonempty choices and uses the latter price. A row retaining nothing can always instead reject without reading. In particular, while all three blocks exist the middle adaptive plateau is `R+max(C,L)`, **switching from central-plus-right to both outer at D=110** (tie, then strictly outer for 111≤D≤119). A fixed two-cut budget always prefers both outer to central alone when those choices exist, since L+R−C=67 until the central block disappears.

Proof: any retained good subset can only use the three maximal distance-D intervals. Keeping even one placement from each chosen interval forces the same number of alternating promised bands as keeping the whole interval, so partial use cannot improve the budget. With one, two, three or four opposite-verdict joins the fixed price is respectively D,2D,3D,4D. With four **bands** the adaptive price equals the three-band price: the common internal-reference lower bound is still 3e+2; for the upper bound certify the cut splitting two bands from two (e+1+l queries), then pay 2(e−l)+1 for the remaining comparison. Erasures add s. Use the fresh block simulation above to realize the trees. This extends [Euler’s one-lie frontier](https://github.com/eliottcassidy2000/math/blob/48be7acda89d3513b02c5a1b41b8945bd000d728/research/gilbreath-288-fresh-one-lie-entire-retention-frontier.md).
