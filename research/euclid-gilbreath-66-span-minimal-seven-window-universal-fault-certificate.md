# Seven actual windows certify the entire 66-span fault hierarchy

Extends [the all-anchor three-star calculation](https://github.com/eliottcassidy2000/math/blob/7b65085be6c9abba3d2a01240029e009805fb382/research/euclid-gilbreath-66-span-all-anchor-three-star-nested-fault-banks.md) via [Hardy's minimal complete-row certificate](https://github.com/eliottcassidy2000/math/blob/6dada525b580a4226397d4270bb7e8e090c58f0d/research/hardy-gilbreath-mixed-path-minimum-prime-certificate-24-incidences.md). Unlike the span-140 target bank, every incidence used below is already a literal consecutive-prime window.

Number the 18 states in ascending tape b and phase r, using the previous table. The output is the integer half-gap apex, not the tape or phase. Reads are six raw residues mod35 and fifteen exact spans, as in the linked proof.

## Minimal exact fixed and adaptive certificates

The three inclusion-minimal disagreement supports are stars S1,S3,S5. The phase-preserving opposing-apex pairs that generate them are:
- S1: (b,r)=(2,24)/(3,24), or (4,22)/(5,22).
- S3: (1,9)/(3,9).
- S5: (2,31)/(6,31).

These six endpoints are all distinct regardless of the S1 choice. Hence the two six-state banks A=[4,5,6,7,8,14] and B=[4,6,7,10,12,14] preserve every fixed cost 2,3,6,9,12,15 and every corresponding optimal panel. Neither bank preserves the adaptive six-read lower bound for one lie plus one erasure: five suffice in each.

**Minimality for the whole fixed hierarchy:** let U be the union of the three stars, size 15. Every disagreement intersected with U either equals one of these stars (exactly the pairs above) or has size at least 8, by the finite direct enumeration below. If a star is absent, delete any one of its private reads from U. Every remaining pair still has separation at least six, giving a 14-read bank at the sixth distance. Thus preserving the sixth fixed cost alone forces all three stars. Exactly six states are necessary for the fixed hierarchy, and only A,B attain six.

**Minimality for the joint fixed and adaptive hierarchy:** extending A and B by one state yields 24 distinct seven-state subsets. The exact finite minimax gives one and only one on which five queries still fail with one lie and one erasure, namely A plus state 13. Three queries also fail with one lie alone since they already fail on A. The full inventory admits four and six reads respectively by the prior theorem, so the same upper bounds hold for the subset. It follows that seven actual windows are necessary and sufficient for simultaneously forcing all six fixed distances, every optimal fixed bank, and both adaptive lower bounds. The unique minimum comprises:

| tape b | phase r | first prime |
|---:|---:|---:|
|1|9|176129|
|2|24|8407199|
|2|31|1000121|
|3|9|5083619|
|3|24|14401859|
|6|1|2010401|
|6|31|497801|

All offsets in every window independently tested by trial division, including composites between designated primes. This is a certificate of required read costs, not a decoder for arbitrary prime arrays.

## Complete-row phase-bank variant (different resource)

The six two-phase rows form a six-cycle with consecutive vertices 2,9,24,31,1,22; the two remaining triple rows are pairwise disjoint private triples. To preserve the one-erasure phase-bank cost 10, both triple rows are needed (two each), and the chosen two-phase rows must touch all six cycle vertices. At least three two-phase rows are needed, and equality requires one of the two alternating perfect matchings. Exactly five complete rows, 12 incidences, certify this phase-bank bound (and clean cost 5). 

To certify *both* the entire all-anchor fault hierarchy and the phase-bank bounds with complete rows, rows 1,2,3,6 are forced by S3 and S5. They already force S1. Their union misses phase22, so add row 4 or 5, and add both triples 0 and7. Both resulting banks contain the unique seven-state adaptive certificate. Thus exactly seven complete rows and sixteen actual incidences are necessary and sufficient; only two complete-row choices attain sixteen. This distinction matters: a partial-row phase bank can artificially eliminate valid contacts, so its optimum must not be mistaken for a lower bound on the full allowed phase model.

## Reproduction

The earlier linked all-anchor proof defines states, Q, dif, mins and solve(C,D,used,e,k). Replace its final loop by the following, computing every opposite-apex pair with the same query inventory; the earlier code's pruning and out-of-alphabet branch are unchanged.

```js
let pairs=[];
for(let i=0;i<states.length;i++)for(let j=i+1;j<states.length;j++)
 if(states[i].ap!==states[j].ap){
  let m=0;for(let k=0;k<qs.length;k++)
   if(qs[k].f(states[i])!==qs[k].f(states[j]))m|=1<<k;
  pairs.push({i,j,m});
 }
const pop=x=>x.toString(2).replaceAll("0","").length;
const U=mins.reduce((a,b)=>a|b,0);
if(pairs.some(({m})=>!mins.includes(m&U)&&pop(m&U)<8))throw Error("support");
let six=[];
for(let S=0;S<ALL+1;S++)if(pop(S)===6&&mins.every(m=>
 pairs.some(p=>p.m===m&&(S>>p.i&1)&&(S>>p.j&1))))six.push(S);
if(six.length!==2)throw Error("fixed");
let seven=new Set();
for(let S of six){
 if(solve(S,0,0,0,3)||!solve(S,0,0,1,5))throw Error("six adaptive");
 for(let i=0;i<n;i++)if(!(S>>i&1))seven.add(S|1<<i);
}
let bad=[...seven].filter(S=>!solve(S,0,0,1,5));
const want=[4,5,6,7,8,13,14].reduce((m,i)=>m|1<<i,0);
if(seven.size!==24||bad.length!==1||bad[0]!==want)throw Error("seven");
```

## Three archive transfers and next use

- [S167 octonion transport](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session167_recurring_structures_20261103/octonion/NOTE.md): 16 product labels failed to determine 128 operators. Likewise the six fixed witnesses preserve every distance but miss an adaptive branch; a seventh sheet restores exactly that lost decision.
- [S184 odd-perfect prescribed-support no-wrap certificate](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session184_proof_frontiers_20261104/oddperfect/PROOF.md): retaining discrete choices rather than fractional mixtures is essential; here the exact candidate minimax retains state identities rather than substituting aggregate disagreement counts.
- [S246 shared-core negative-inertia exchange theorem](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-5122-shared-core-exchange-intervals-and-negative-inertia-capacity.md): a common deletion-core baseline is not enough for continuation-state equivalence. The two complete-row matching choices expose exactly the analogous distinction between phase coverage and adaptive continuation.

Hardy's span-140 complete rows are lower-bound targets conditional on finding all required actual incidences. A distinct question is whether fewer partial opposing-apex witnesses can certify a separately defined all-anchor observation bound on that fixture. The 66-span example proves these are genuinely different certificate tasks. Neither closes the Gilbreath leading-wall conjecture.
