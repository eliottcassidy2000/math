# Minimum unindexed witness banks by min-plus rank-set transport

Extend the independently proved [11-witness lower bound](https://github.com/eliottcassidy2000/math/blob/2715d131ebb6e1fe75bc27816d2327284e050a55/research/gilbreath-peak-unindexed-eleven-global-minimum.md). Instead of enumerating missing-prime masks across increasing paths, scan the candidate values in increasing order. The hidden register is the set of all reachable counts of chosen values. The fixed parity word and the outer forced endpoints are the only indexed raw data.

If B_c marks positions in the fixed word having candidate c's parity, then from count-mask M, an optional candidate gives M ∪ ((M∩B_c)<<1). A required unindexed witness gives (M∩B_c)<<1. At any scan position keep only the cheapest witness bank reaching each mask. Exact induction: a mask records every and only legal subsequence length after scanning that prefix. Future updates depend only on the mask. The final count bit decides if a completion remains. For a fixed forbidden rank assignment, split at that rank: left and right completions are independent once that value is fixed, so minimum rejection cost is the smaller one-sided cost. The costly 14957573 assignment has no eligible intermediate witness on its left; on the right the 33-candidate, 23-rank instance needs just 153 subset states at peak and gives the same sharp 11 cost as the missing-mask proof.

## Recognizing the correct rank rather than rejecting one assignment

Maintain two masks G,H (paths which have not violated the named target vs paths that have). For a candidate whose value is forbidden at one distinguished rank, divert the transition consuming that rank from G to H. Other transitions remain in their old flag. Optional candidates preserve the old masks in addition to taking the transitions; mandatory candidates omit the old masks. The actual tape guarantees at least one accepted good path when all selected witness values are actual primes. At the end require the full count in G and not H. Min-plus shortest-path recursion over (G,H) gives the exact minimum over every possible witness bank.

On the forced block ranks968183..968209, the actual rank968185 value is14957633. Forbid subsets of rivals A=14957573, B=14957581, C=14957653. Exact costs:
- A: 11 (peak 446 states)
- B: 5 (peak 450 states)
- A+B: 11 (peak 446 states)
- C: 2 (peak 645 states)
- A+C: 12 (peak 617 states)
- B+C: 6 (peak 615 states)
- A+B+C: 12 (peak 617 states)

Hence **12 unindexed prime witnesses** are necessary and sufficient to force the actual named rank, rather than just 11 to reject the expensive assignment. The full optimization has 617 states at peak and 376 final. One sharp bank is:
14957573, 14957633, 14957653, 14957681, 14957729, 14957737, 14957771, 14957863, 14957947, 14958019, 14958049, 14958061

The forced exterior ranks make outside witnesses redundant. This is not a lower bound for another objective such as peak width of a fold, nor for adaptive indexed-bit queries.

## Self-contained integer replay
The word below is the literal indexed mod4 word, encoded as (p>>1)&1. The candidates are all odd values between the forced endpoints surviving wheel2909, and the witness menu consists of actual interior primes. These are the finite fixture, not a claimed inference of the indexed word.
```js
const seq=[14957561,14957573,14957581,14957633,14957653,14957681,14957699,14957729,14957737,14957741,14957759,14957771,14957801,14957809,14957821,14957827,14957837,14957849,14957863,14957893,14957897,14957947,14958007,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127,14958131];
const word=[0,0,0,0,0,0,1,0,0,0,1,0,0,1,0,1,0,0,1,0,1,0,1,1,1];
const truth=new Set([14957573,14957633,14957653,14957681,14957729,14957737,14957771,14957809,14957821,14957849,14957863,14957893,14957897,14957947,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127]);
const rivals=[14957573,14957581,14957653], T=1n<<1n,N=word.length;
const B=[0n,0n];for(let k=0;k<N;k++)B[word[k]]|=1n<<BigInt(k);
function opt(forbid){
 let M=new Map([["1,0",{g:1n,b:0n,cost:0,w:[]}]]),peak=0;
 for(let x of seq){
  let a=B[(x>>1)&1],next=new Map;
  function add(g,b,cost,w){let key=g+","+b,f=next.get(key);if(!f||f.cost>cost)next.set(key,{g,b,cost,w})}
  for(let o of M.values()){
   let d=forbid.has(x)?(o.g&a&T):0n,g=(o.g&a&~d)<<1n,b=((o.b&a)|d)<<1n;
   add(o.g|g,o.b|b,o.cost,o.w);
   if(truth.has(x))add(g,b,o.cost+1,[...o.w,x]);
  }
  M=next;peak=Math.max(peak,M.size);
 }
 let e=1n<<BigInt(N),ans=[...M.values()].filter(o=>(o.g&e)&&!(o.b&e)).sort((a,b)=>a.cost-b.cost);
 return {peak,final:M.size,cost:ans[0]?.cost,w:ans[0]?.w};
}
for(let mask=1;mask<8;mask++)console.log(mask,opt(new Set(rivals.filter((x,i)=>mask>>i&1))));
```

## Three archive transfers
- [Recamán normalizer inverse pair](https://github.com/eliottcassidy2000/math/blob/a06a1ef1d71f6e65adb282537e0871d59c3475c5/research/euclid-recaman-normalizer-one-pair-cube-seam.md): distinguish exact symmetry readout from generation; analogously target exclusion does not need full reconstruction.
- [P3×Pn multiset dimension strip automaton](https://github.com/eliottcassidy2000/math/blob/a06a1ef1d71f6e65adb282537e0871d59c3475c5/04-computation/experiments/s91_f1_local_densities_20261110/bridges/b4_strip_automaton.py): local observable conditions and min-plus transfer replace an exponential bank search. Here the exact sufficient seam is a rank-mask pair rather than two grid columns.
- [Weighted tournament subsequence deck](https://github.com/eliottcassidy2000/math/blob/a06a1ef1d71f6e65adb282537e0871d59c3475c5/05-knowledge/results/tournament_word_weighted_subsequence_exact_motif_threshold_20261211.md): the old motif test uses increasing subsequences with weighted pattern letters. Here marked physical witnesses constrain increasing subsequences and their cost is minimized by exact transport. This is an explicit common compiler, not an assertion that the two objectives coincide.
