# The five-band mod-192 guard has exact budgets for every fault count

In the [actual mod-192 one-slack chart](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md), the 545 recipient placements reduce to five ordered pass/fail bands, with the four adjacent cuts available as named raw-label reads. With **repeats allowed**, for E wrong replies and S marked erasures the exact budgets are
```
adaptive    3(E+1)+S
fixed      4(2E+S+1).
```
The proof is for the guard predicate, not for locating the original recipient or controlling an infinite prime array. Distinct physical probes are a different menu: compare the [fresh-label obstruction](https://github.com/eliottcassidy2000/math/blob/2820bf7202db04abd708090baabf8802caaddc4d/research/gilbreath-288-edge-toll-mod164-and-fresh-guard-frontier.md). An off-alphabet arbitrary wrong value may be mapped to either bit without worsening the allowed lie count.

## Adaptive lower bound

Give a live answer candidate capacity r equal to one plus its remaining lie allowance; it dies when r reaches zero. For two opposite-verdict candidates of capacities a,b, a separating reply spends one unit on exactly one of them. An adversary can keep both alive for a+b−2 reads, so worst-case decision cost is a+b−1. Nonseparating reads cannot improve it.

For three alternating candidates of positive capacities a,b,c, on any informative read the adversary chooses the reply that spends one unit at a *single outside candidate*. On the first outside death the other two are opposite-verdict candidates. The previous paragraph then proves a lower bound a+b+c−1, even if the reader used additional uninformative cuts. Apply this after the first read of the five-band problem: one of its sides contains three consecutive bands, and the adversary can answer in favor of that side, leaving all three capacities E+1. The lower bound is 1+[3(E+1)−1]. Spend S erasures at the start to get the stated total.

## Adaptive upper bound: a finite certificate for an unbounded budget

Write the five capacities as r=(r0,…,r4), including zeros for dead bands, and let T be the sum of the three largest capacities. The potential is zero if all live bands agree. Otherwise it is T−1, except in the special case
```
0 < r0 = r1 = r3 = r4 <= r2 ,
```
where it is T. Every nonterminal state has a comparison that strictly decreases this potential on **both** replies. Choose such a comparison and ignore erasures, retrying when needed. Initially the special case holds, with potential 3(E+1).

Here the finite transition check applies to arbitrarily large capacities, not just small E. In the sorted list of distinct capacities together with 0, replace each successive gap by its minimum with 2. This preserves the order and equality relations both before and after decreasing any chosen entries by one and clipping at zero. It also preserves the numerical change in T: pick the top three entries in original order by value, breaking equalities in favor of smaller actual decrement. This selection is a top-three selection after the decrement too, since a difference of at least one can become a tie but cannot reverse. The change in T is precisely the number of decremented entries among those three. Thus zeros, terminal and special flags, and the change of potential for every cut and reply survive the compression. There are at most five positive gaps, so compressed coordinates lie in 0,…,10. The standalone transition check below exhausts that entire box.

## Fixed budget

For each adjacent pass/fail pair of representative placements exactly its separating cut can distinguish them. It must appear at least 2E+S+1 times or their noisy transcript sets intersect. Repeating each cut that many times and decoding its own majority attains the bound. This uses the marked order, not just the number of bands.

## Localization, even with arbitrary pooled binary reports

The adaptive upper bound already **identifies the band** if the stopping test is changed to at most one live band. No other step changes: the potential has the same formula on nonterminal states, and the compressed test also succeeds with this stricter stopping rule. [A different analytic strategy](https://github.com/eliottcassidy2000/math/blob/1953c91bb818cf47988a4bb6c67f5add82ce6dc6/research/gilbreath-288-mod192-all-lie-and-erasure-budgets.md) independently gives localization with the same named budget.

The matching lower bound for localization holds even when **any subset** of the five bands may be queried by one binary report. After the first informative query keep three untouched candidates on a larger answer side. On a universe of three distinct target identities, every nontrivial binary split is one versus two. The adversary can always choose the reply that charges just the singleton candidate, until one candidate dies. The other two then need their summed remaining capacities minus one. Hence the three-candidate tail costs at least 3(E+1)−1; including the first query and S erasures gives **3(E+1)+S**. This settles the [pooled localization conjecture](https://github.com/eliottcassidy2000/math/blob/a62d8a2e1f03a66bce9a8c8531a8f6a4cc38d2/research/gilbreath-mod192-paired-report-decision-localization-gap.md) for every budget, without settling pooled *decision*.

```js
function upper(r,locate){
 const I=r.map((x,i)=>x>0?i:-1).filter(i=>i>=0);if(locate?I.length<=1:I.every(i=>i%2===I[0]%2))return 0;
 const s=r.slice().sort((a,b)=>b-a).slice(0,3).reduce((a,b)=>a+b,0);
 const special=r[0]>0&&r[0]===r[1]&&r[0]===r[3]&&r[0]===r[4]&&r[2]>=r[0];
 return s-!special;
}
function test(r,locate){
 const I=r.map((x,i)=>x>0?i:-1).filter(i=>i>=0);
 if(locate?I.length<=1:I.every(i=>i%2===I[0]%2))return true;
 return [0,1,2,3].some(k=>I[0]<=k&&I.at(-1)>k&&[0,1].every(side=>upper(r.map((x,i)=>Math.max(0,x-+((i<=k)===(side===0)))),locate)<upper(r,locate)));
}
let checked=0;
for(let z=0;z<11**5;z++){
 const r=Array.from({length:5},(_,i)=>Math.floor(z/11**i)%11);
 if(!test(r,false)||!test(r,true))throw Error(r.join(","));
 checked++;
}
if(checked!==161051)throw Error("count");
console.log(checked+" compressed states: potential strictly decreases on both replies");
```
