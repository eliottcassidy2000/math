# The entire mixed-fault frontier for distinct four-toggle XORs

[Heraclitus's fixed pooled result](https://github.com/eliottcassidy2000/math/blob/e395ef865d52e259d1bd02d2e850ee55f1cf5663/research/heraclitus-gilbreath-pascal-pooled-noise-exact-griesmer.md) and [Hadamard's adaptive reread result](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md) let a probe be attempted again. Here each of the 15 nonzero parity masks on the four named toggles can be attempted at most once **per path**, counting an erased attempt as used. The reference has all four toggles. The bad family is all 299 weight-at-most-three toggle words in the 12-toggle tape. The target is centered certification, not reconstruction.

**Exact worst-case adaptive attempt counts**. Columns count announced erasures, rows count silent lies; dashes indicate impossibility, not missing computations.

| Lies / erasures | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
| 1 | 7 | 8 | 9 | 10 | 11 | 13 | — | — |
| 2 | 10 | 11 | 12 | 13 | — | — | — | — |
| 3 | 13 | 14 | — | — | — | — | — | — |

All fault budgets with 2t+e >= 8 are impossible. No physical 12-coordinate no-repeat lower bound follows. In fact [Lagrange](https://github.com/eliottcassidy2000/math/blob/b8af61ef0304ff18cbfd0e1163a4c8aea72190c5/research/lagrange-gilbreath-pascal-adaptive-pooled-noise.md) gets six against one lie by including an outside toggle in a previously used projected parity. That is a different mask on the actual 12-coordinate tape; the quotient surcharge of one is genuine.

## Why the reduction and the replay are exact

After normalizing each answer by its value on the reference, the reference is z=0. Every bad word projects to nonzero z because it misses at least one named toggle. All 15 nonzero z occur by deleting the corresponding nonempty subset of named toggles. Therefore there is neither a missing adversary nor a fictitious rival on this query menu. All 15 nonzero functionals are physically available by inverting the Pascal map. The zero functional can be omitted: a truthful normalized zero gives no information and does not force the adversary to spend anything.

A state stores the count of contradictory non-erased reports for each z, capped at t+1; the used-mask set; remaining depth; and remaining erasures. A successful leaf has either excluded the reference or excluded every nonzero z. At a nonterminal state a mask wins iff both bit children win and, when eligible, its erased child also wins. This recursion includes arbitrary branch-specific query order, and does not require the winning bank to be fixed. For a cheap exact failure prune, take any live pair (0,z). If either the number of remaining attempts or the number of unused masks separating that pair is at most their combined remaining lies plus the remaining erasures, the pair can keep a common transcript: erase a separating query or assign its conflicting bit to the hypothesis with a spare lie. Agreeing probes receive the common truthful bit. In particular from a fresh state there are only eight separating masks for any z≠0, proving the impossible region, even with unbounded time.

For t=0 there is also a non-computational upper bound: while the non-erased masks span a proper subspace, extend by one fresh mask outside the span. There are at least eight such masks before rank four, so at most seven erasures cannot exhaust them. An erased-first adversary plus the rank bound gives the matching lower bound. For one silent lie and zero erasures, a direct obstruction to six is instructive. The first five honest-zero masks must yield a binary [5,4,2] code or a rival survives with at most one spent lie and one query left. This is necessarily the even-parity code, so the first four masks are independent and the fifth is their sum. If the first four bits are zero and the fifth one, the reference (one lie spent) and four basis rivals (each one lie spent) are live. Only the fifth mask separates the reference from all four at once, and it is no longer available.

## Archive transfer

- [Tournament edit cube](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/cauchy_a000568_cross_field_dictionary_20261211.md): retain named edit directions. The four toggles form an actual deletion subcube, not a match based on counting 16 states. The projection is exact for the restricted probes only, much as an unlabeled tournament quotient forgets edit marks.
- [Pool compatibility and early feedback](https://github.com/eliottcassidy2000/math/blob/7b1feb113290d4ac45cbfef01adb8641c3d236e0/research/ramanujan-gilbreath-cap30-minimum-pool-compatibility-and-early-feedback.md): a live state needs a jointly available bank. This is why the replay retains the used-mask set as well as the posterior distances.
- [Marked row-deck completion](https://github.com/ascendnoosphere/Stuff/blob/80eba2dbf934d773e6c0e06b559bfb1aab9b7b06/Dec11/RowDeck.tex#L196-L370): keep the marked complement rather than identifying all completions of the read deck. Here the outside-toggle complement is useless for a fixed quotient but can give a new physical representative for a used functional. It does not imply the quotient and physical budgets are equal.

## Independent minimal replay

For each feasible table cell this checks attainability and failure one attempt below. The code uses distances and the set of spent masks, not any observed prime-gap values. It does not certify integer Gilbreath or a new finite prime horizon.

```js
function solve(t,E,B){
const parity=x=>{x^=x>>>2;x^=x>>>1;return x&1;};
const masks=Array.from({length:15},(_,j)=>Array.from({length:16},(_,x)=>parity((j+1)&x)));
const supports=Array.from({length:16},(_,x)=>masks.reduce((a,m,j)=>a|(m[x]<<j),0));
const pc=Array.from({length:32768},(_,x)=>{let n=0;for(;x;x&=x-1)n++;return n;});
const cache=new Map();let visits=0;
function go(s,b,e,seen) {
 if(s[0]>t||s.slice(1).every(x=>x>t))return true;
 if(!b||s.some((x,i)=>i>0&&x<=t&&Math.min(b,pc[supports[i]&~seen])<=2*t-s[0]-x+e))return false;
 const key=b+':'+e+':'+seen+':'+s.join(',');if(cache.has(key))return cache.get(key);visits++;
 for(let j=0;j<15;j++){
  if(seen>>>j&1)continue;
  const m=masks[j], next=seen|(1<<j);
  const a=s.map((x,i)=>Math.min(t+1,x+m[i])),c=s.map((x,i)=>Math.min(t+1,x+1-m[i]));
  if(go(a,b-1,e,next)&&go(c,b-1,e,next)&&(!e||go(s,b-1,e-1,next))){cache.set(key,true);return true;}
 }
 cache.set(key,false);return false;
}
return [go(Array(16).fill(0),B,E,0),visits];
}
const expected=[[4,5,6,7,8,9,10,11],[7,8,9,10,11,13],[10,11,12,13],[13,14]];
for (let t=0;t<expected.length;t++)
 for(let e=0;e<expected[t].length;e++){
  const b=expected[t][e];
  if(solve(t,e,b-1)[0]||!solve(t,e,b)[0])
   throw Error('frontier mismatch at '+[t,e,b]);
 }
console.log('All 20 feasible mixed-fault cells verified.');
```
