# One erased calibration report: exact fixed and feedback budgets at the earliest horizon

**PROVED in the unknown-period Gilbreath calibration model.** Allow the shared background period to be 105k for some 1≤k≤K, and the separate period to be any multiple of 105. With one flagged erasure, no wrong reports, and no rereads, the [sharp last input](https://github.com/eliottcassidy2000/math/blob/38097a4b51b3146dbea1dd7dacc2bf121a7b3771/research/gilbreath-calibration-unknown-period-sharp-noisy-horizon.md) is 12+210K. At this horizon let

```
N = ceil(K/2)
P = floor(K/3) - floor(K/4).
```

The optimal fixed bank is **2N−P** addresses. The optimal adaptive worst-case depth is **N+1** if P=0, and **N−P+2** if P>0. For K=100 this is 92 fixed versus 44 adaptive reads. There are exactly 2^P · 3^(floor(2K/3)−floor(K/2)−P) minimum fixed banks. This is an exact value-query result, not the [terminal prime-address audit](https://github.com/eliottcassidy2000/math/blob/36d64ff9e2625fe2f7114ffd64b5d5dcac8c4bf5/research/gilbreath-69-audit-optimal-early-work-and-forced-nine-address-core.md) that inspired the objective.

## Divisibility partitions the physical addresses into singletons and pairs

Write j for the lane query 12+105j, so the horizon is 2K. For each k, the separate model is always zero on this lane, while the shared model is one at all positive multiples of k. There is an actual closest pair differing *only* on those multiples. All smaller k are covered if a strategy handles the maximal divisibility periods K/2<k≤K, since every smaller k divides one of them. Can ignore off-lane addresses for lower bounds: in the closest pairs they always carry exactly the same bit.

Each maximal k can be hit at k,2k and possibly 3k. Between different maximal periods the only overlap is 3a=2b, with even a in (K/2,2K/3], b=3a/2. Such pairs are disjoint: a≤2K/3 and b>3K/4. Each pair has one common address and no report can hit two different groups. There are P even a in the indicated interval.

A fixed bank needs two hits for each k, because the erasure can remove its only hit. A singleton uses two reads. A pair needs three: b has exactly two addresses, one of which is shared; one extra private read covers a. Each pair has two choices for that extra read. The three-address singletons are precisely the odd a in the small interval, and give three choices of bank. This proves both fixed formulas.

## Feedback

Read each singleton once and each pair's common location once. Stop on a reported one. On an erasure, use one private backup for the affected singleton, or one private backup per member of the affected pair. The all-live pass costs N−P, and the backups cost at most one if P=0 or two otherwise. The [trace versus noise ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) explains why this adds reports only after the marked erasure, rather than placing all the backup sites into every transcript.

For sharpness consider the all-zero transcript. A group requires at least one unerased test. If a pair's first test on this transcript is shared, erase it: that pair then needs two private tests and all other groups still need at least one. If no pair starts with its shared test, the no-erasure transcript costs at least N, already enough when P≥2. When P=1, either that pair needs at least three clean tests, or erase the second group test (which would otherwise cover the second member): the pair again costs at least three. With no pairs, erase the first relevant test to force N+1. At any unresolved group the canonical shared calibration for its uncovered period gives the same transcript as the separate calibration, so no earlier verdict is possible. The only branch in this proof that uses faulty data is a flagged erasure.

## Check the physical incidence decomposition

The proof is for all K; the following enumerates the incidence sets at the first two thousand sizes.

```js
for(let K=1;K<=2000;K++){
 const L=Array.from({length:Math.ceil(K/2)},(_,i)=>Math.floor(K/2)+1+i), N=L.length;
 const sites=L.map(k=>Array.from({length:Math.floor(2*K/k)},(_,i)=>(i+1)*k));
 const index=new Map();
 for(const [i,T] of sites.entries())for(const j of T)(index.get(j)??index.set(j,[]).get(j)).push(i);
 const P=[...index].filter(([_,I])=>I.length>1);
 if(P.length!==Math.floor(K/3)-Math.floor(K/4)||new Set(P.flatMap(x=>x[1])).size!==2*P.length)throw Error(K);
 for(const [j,[i,l]] of P)if(j!==3*L[i]||j!==2*L[l]||sites[i].length!==3||sites[l].length!==2)throw Error('pair');
 if(sites.filter((T,i)=>T.length===3&&!P.some(([_,I])=>I.includes(i))).length!==Math.floor(2*K/3)-Math.floor(K/2)-P.length)throw Error('count');
}
```
