# Exact adaptive price of a noisy sparse Pascal gate

Let I be a finite Boolean downset. The raw parity vector x on I has Hamming weight at most k, and the available named reads are individual coordinates of its Pascal/zeta transform y. Let u(j) count the supersets of j in I and let N=|{j:u(j)≤k}|. The [sparse Pascal audit theorem](https://github.com/eliottcassidy2000/math/blob/abb879e4ad524547f97b9e569f167ac2573524dd/research/ramanujan_gilbreath_sparse_pascal_audit_downsets_20261214.md) establishes two facts: the OR of these N required reads decides whether x≠0, and the promise allows a raw input whose transformed vector is a unit vector at each such read.

**Theorem.** With a global budget of L adversarial wrong answers and E marked erasures, the exact worst-case number of queries for an error-free adaptive gate is

    N(L+1)+L+E, if N≥1;
    0, if N=0.

Repeats are allowed; every erasure counts as one query. Noise is on answers, so even a repeated row can be reported incorrectly. Only the named coordinates may be queried, not arbitrary linear combinations or questions about groups of rows. This complements the exact fixed-schedule cost N(2L+E+1). The proof is really about noisy adaptive decision trees, as opposed to independent fixed-probability noise as in [the noisy decision-tree models surveyed by Goyal and Saks](https://sites.math.rutgers.edu/~saks/PUBS/rounds.soda.pdf) (reference for the model distinction, not for the stated bound).

## Upper bound: charge every losing vote to the same budget

For each required read in turn, retry until one of its two reported bits has appeared L+1 times, discarding marked erasures. The winning bit must be correct: there are only L lies globally. Stop as soon as a certified 1 appears, or after certifying all zeros. Across all completed reads, only the votes for the wrong bit and the erasures cost anything beyond L+1 per read. Their combined cost is at most L+E.

## Lower bound: corrupt the last coordinate to be cleared

On a transcript with zero as every answer and no erasures, the algorithm must query every required coordinate at least L+1 times. Otherwise its unit-vector rival could have falsified all answers at that coordinate within the budget. Let j be the last required coordinate to reach L+1 on this clean path. Follow that path until immediately before this query. Now j has been read L times, and all other required coordinates at least L+1 times.

Keep answering zero at every other coordinate. At j, answer with E erasures, then L ones. On the whole resulting transcript, both zero and the unit vector at j are still feasible: for zero, the L final ones are lies; for the rival, the L initial zeros at j are the lies. In particular the algorithm cannot avoid those E+L replies or stop on any shorter prefix of them. It must ask j one more time to distinguish them. The actual input can be zero throughout, and answering zero from then on uses no additional noise. The count forced is at least (N−1)(L+1)+L+E+L+1. Extra reads at other coordinates do not help. This proof remains valid if the optimizer may ask any named Pascal row, since the two rival transformed vectors differ only at j.

At width 27 with a promise of at most two odd inputs, the noiseless audit has ten required rows. With one possible incorrect reply and no erasure, the adaptive cost is exactly **21**, versus **30** for a fixed schedule. This certifies the all-even gate conditional on a sparse promise. It does not certify the divided XOR, the height cap, or the sparse promise on actual primes.

## Replay

The code solves finite minimax on just the zero and unit-vector rivals. Each candidate retains its remaining lie budget; erasures consume the global erasure budget. All 45 triples N=1,…,5, L=0,…,2, E=0,…,2 give the claimed threshold on this lower-bound subproblem.

```js
function feasible(N,L,E,T) {
 const memo=new Map();
 function win(rem,e,t) {
  if (rem[0]<0 || rem.slice(1).every(x=>x<0)) return true;
  if(t===0)return false;
  const key=rem.join(',')+';'+e+';'+t;
  if(memo.has(key))return memo.get(key);
  if(e>0&&!win(rem,e-1,t-1)){memo.set(key,false);return false;}
  for(let i=1;i<=N;i++) {
   const ans=b=>rem.map((s,j)=>Math.max(-1,s-((j===i?1:0)!==b)));
   if(win(ans(0),e,t-1)&&win(ans(1),e,t-1)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 return win(Array(N+1).fill(L),E,T);
}
let cases=0;
for(let N=1;N<=5;N++)for(let L=0;L<=2;L++)for(let E=0;E<=2;E++) {
 const t=N*(L+1)+L+E;
 if(feasible(N,L,E,t-1)||!feasible(N,L,E,t))throw Error("minimax");
 cases++;
}
if(cases!==45)throw Error("cases");
```
