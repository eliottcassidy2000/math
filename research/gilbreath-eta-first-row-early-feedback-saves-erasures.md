# Early feedback saves flagged erasure cost in first-row eta decoding

For actual consecutive prime blocks above 3 below 2^64, the [two-gap inverse](https://github.com/eliottcassidy2000/math/blob/45afe08d91dfa0f8df66d90b740842a032f0b7b5/research/gilbreath-eta-two-gap-unmarked-prime-reconstruction-through-64-bit.md) says that two adjacent fresh eta-gap reports fix the block. The [fixed/consecutive bound](https://github.com/eliottcassidy2000/math/blob/515741d6160f373b466c33f6fdc0aa05ae45fd94/research/gilbreath-eta-first-row-one-erasure-one-lie-and-alternating-alias.md) and [late-feedback bound](https://github.com/eliottcassidy2000/math/blob/912990e025994803417d08dccbaa46e000bc0064/research/heraclitus_gilbreath_eta_first_row_fault_budget.md) use a consecutive prefix. Allow early feedback at **flagged** erasures and a wider strip of available coordinates. Then with e≥1 substitutions and s erasures the whole block is recoverable in at most

    4e + s + floor(s/2) + 1

distinct reads. In particular one wrong value plus one erasure takes **six** queries, compared with the previous seven-query last-adaptive guarantee. This is an upper bound with adaptive relative positions, not a statement about six consecutive gaps, an optimum over arbitrary policies, or an inverse on deep eta rows.

## Harvest adjacent pairs using a three-site window

Reserve disjoint consecutive triples. In each triple read the center, then one neighbor if the center was not erased. If that neighbor was erased, try the other. Abandon a triple when the center is erased or both neighbors are erased. Stop as soon as 2e intact adjacent report pairs have been collected.

Each successful triple pays two reads plus any erasure in it. A center-erased failure costs only its one erasure. A double-side failure costs three reads for two erasures, so contributes one extra read. With E spent erasures and b double-side failures, this costs 4e+E+b, with b≤floor(E/2). There are at most 2e+s triples visited because each failure uses at least one erasure. Unused reports from failed triples can be discarded.

Each intact pair can agree with at most one candidate block by the adjacent inverse. A candidate consistent with e substitutions matches at least e of the 2e pairs. There are at most two candidates; when there are two, both have spent all e substitutions on disjoint pairs. Every clean future answer is now truthful, though up to s−E flagged erasures can remain. In each of s−E+1 disjoint future adjacent pairs the two candidates differ at a known site. Read only those sites until one is not erased. This needs at most s−E+1 more reads. The sum is 4e+s+b+1 as claimed. A strip of 3(2e+s)+2(s+1) coordinates suffices in the simple disjoint-window implementation; many available coordinates are not read. All coordinates are relative to the requested block, so no absolute index or starting prime is needed.

For e=0, harvest just one intact pair and stop. This gives 2+s+floor(s/2) reads; in particular one flagged erasure takes at most three adaptive reads, although four **fixed consecutive** reads are necessary in the prior model. For s=0 and e≥1 the new bound reduces to the older 4e+1 bound. The operational distinction is that an erasure is visible immediately, while a substituted number is not; that is the only feedback used before the final discrimination stage.

The [exact versus noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) and [Pascal twist repair](https://github.com/eliottcassidy2000/math/blob/23be2e19bade5399a0aaef37378010524bacd598/research/gilbreath_exact_temporal_pascal_twist_decoder_20261214.md) distinguish a physical read from a projected error. The present cost is for fresh named gap reports and does not treat correlated changes in deeper folds as independent faults.

## Exact branch-count replay

This checks the worst case of the displayed accounting strategy with two candidates at its final stage. It is not a lower bound for the underlying prime code.

```js
function inspect(k,s){
 const memo=new Map();
 function f(p,r){
   if(!p)return r+1; // at most r further erasures, then a distinguishing read
   const key=p+','+r;if(memo.has(key))return memo.get(key);
   const branches=[2+f(p-1,r)];
   if(r>=1)branches.push(1+f(p,r-1),3+f(p-1,r-1));
   if(r>=2)branches.push(3+f(p,r-2));
   const a=Math.max(...branches);memo.set(key,a);return a;
 }
 return f(k,s);
}
for(let k=1;k<=12;k++)for(let s=0;s<=24;s++)
 if(inspect(k,s)!==2*k+s+Math.floor(s/2)+1)throw Error([k,s]);
if(inspect(2,1)!==6)throw Error('mixed one/one');
console.log(Array.from({length:9},(_,s)=>inspect(2,s)));
```
