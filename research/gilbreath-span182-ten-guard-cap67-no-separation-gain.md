# Span-182 four-gram pair: a cap of 67 does not buy a shorter ten-guard separation

The [sharp ten-guard theorem and cap-61 catalogue](https://github.com/eliottcassidy2000/math/blob/5b4c82a99ef8b09a06883bba8848447d19c7fcbd/research/gilbreath-fourgram-span-182-sharp-ten-shared-guards.md) provide the base-wheel lower bound and the covering algorithm. Hold fixed its span-182 words and the budget of **ten** shared guard prime names beyond the base wheel through 19. Allow the cap to increase from 61 to the next prime, 67. Exactly **four** prime-name sets can guard both windows, but **the shortest separation is unchanged in either order**. Merely replacing a guard by 67 does not bring the windows closer.

## Exact data

There are eleven primes in the cap window, so a ten-name set is uniquely specified by its missing prime. The columns are omitted prime, number of complete A residues, number of complete B residues, shortest disjoint A-first and B-first separations. Counts are modulo each row's own CRT modulus, not a common lifted wheel.

```
23 0 18 — —
29 0 160 — —
31 0 217 — —
37 0 10 — —
41 0 19 — —
43 3 298 118113894327514515690 489347399788395017610
47 0 237 — —
53 0 184 — —
59 4 24 3379925778469556336280 6745119029744783375610
61 3 99 238597126020599366280 307079372618614095240
67 4 104 36640348600459854510 199239637419495272340
```

In particular, only 43, 59, 61, or 67 can be omitted. The seven others are mandatory at this cap and budget. The old set (omit 67) still wins: 36,640,348,600,459,854,510 A-first, and 199,239,637,419,495,272,340 B-first. The best set that actually uses 67 is not the same on the two orientations: omit 43 for A-first, omit 61 for B-first, both worse than the old set.

## Exhaustiveness

The old proof gives exactly one A base phase and sixteen B base phases that can work with at most ten guards. Every tested name set has exactly ten guards, even when the cap increases, so this is still an exhaustive input list. For each omitted prime, run that proof's residue-cover enumeration on the other ten. The residue classes of A and B may differ, but the allowed names must agree. Once all extras are covered, unassigned guard residues must still be enumerated since they can shift the phase. For each pair of completed phases take the smallest positive difference in the specified direction congruent to their CRT difference, requiring disjoint intervals. Comparing all eleven finite catalogues yields the displayed frontier.

This is about composite guards. It does not verify that the required sites are prime. The next section treats spending eleven guard names at cap 67.

## Replay patch

```js
// In the pinned source change catalogue(data) to catalogue(data,P),
// and replace its local "const P=[...],M0=9699690n" by "const M0=9699690n".
// Also replace v1.map(String),v2.map(String) by v1?.map(String)??null,
// v2?.map(String)??null in the return object.
// Replace the final return by:
const PP=[23,29,31,37,41,43,47,53,59,61,67];
const expected=[[0,18],[0,160],[0,217],[0,10],[0,19],[3,298],
 [0,237],[0,184],[4,24],[3,99],[4,104]];
const rows=[];
for(const q of PP){
 const c=catalogue(data,PP.filter(p=>p!==q));
 rows.push([q,c.a,c.b.reduce((x,y)=>x+y,0),c.Afirst,c.Bfirst]);
}
if(JSON.stringify(rows.map(r=>r.slice(1,3)))!==JSON.stringify(expected))throw Error("counts");
for(const j of [3,4]){
 const min=rows.filter(r=>r[j]!=="null").reduce((a,b)=>BigInt(a[j])<BigInt(b[j])?a:b);
 if(min[0]!==67)throw Error("new cap improves separation");
}
return rows;
```


## Spending the eleventh guard instead

Using **all eleven names** through 67 changes the answer. There are 43 allowable A base phases and 148 B base phases under the at-most-eleven lower-bound filter; they produce **4,028** and **63,777** complete phases modulo 7858321551080267055879090. The exact minima are:

- **A first:** 2,177,079,885,733,740, from starts 1223302090746310065480257 and 1223302092923389951213997 (A then B). This is over 16,800 times shorter than at ten guards.
- **B first:** 16,199,482,720,841,160, from starts 3311004723104915671997417 and 3311004739304398392838577 (B then A).

The enumeration is the same, except that all allowable A base phases enter and the complete name list is fixed. For each A phase, the target B phase is the first B residue at or after A+183 in the periodically repeated sorted list; $183$ enforces disjoint span-182 intervals. Binary search plus wraparound suffices. Do the same with A and B exchanged. These starts also pass a direct check: every unwanted even offset hits a guard divisor, and every required offset avoids all guards. This does not certify the required sites as prime.

**Eleven-name replay changes:** In the pinned source use `if(k<=11)`, remove its assertion of the ten-budget base counts, use `P=[23,29,31,37,41,43,47,53,59,61,67]` inside `catalogue`, and replace `all(A,R[0])` by `R.flatMap(s=>all(A,s))`. Replace the nested phase-pair loops, starting at `let b1=null` and stopping before the return, by:

```js
function min(A,B){
 B=B.slice().sort((x,y)=>x<y?-1:x>y?1:0);let best=null,w;
 for(const a of A){let goal=a+183n,wrap=goal>=M;if(wrap)goal-=M;let lo=0,hi=B.length;
 while(lo<hi){const mid=(lo+hi)>>1;if(B[mid]<goal)lo=mid+1;else hi=mid}
 let b=B[lo===B.length?0:lo], d=(b-a+M)%M;if(d<183n)d+=M;
 if(best===null||d<best){best=d;w=[a,b];}}
 return [best,w];
}
const [b1,v1]=min(AA,B1),[b2,vv]=min(B1,AA),v2=vv?.slice().reverse();
```
