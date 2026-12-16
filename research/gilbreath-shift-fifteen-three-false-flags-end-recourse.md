# Three false flags end the shift-15 recourse saving

**Proved, with an exact finite profile check.** For the four sharp shift-15 completions, at most four actual lost odd-prime buckets, and at least three allowed false erasure flags, the optimum common reserve is **563 new primes**. At that budget zero reads suffice and the least reserve cap is **4337**. The result still holds if all physical flags may be read. At two false flags the exact optimum is 561 new primes, so this transition removes the entire storage saving.

## The one-bit transcript

Use the [exact two-false-flag frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md) to restrict any candidate with at most 562 reserves to its eleven profiles. Their coordinates are the counts of distinct new incidences at half-offsets 13,31,37,46,64,70,72,120,153,161. The order of the four CRT classes and the ordering of the eleven profiles are exactly those of that certified frontier.

Each entry in the next column is a half-offset for the respective CRT class. At that site exactly **four** primes supply the class, one of which is always **3**. For each of the four classes separately, take its indicated four-prime set as the actual loss world. All four worlds generate the same complete received word, “only prime 3 is lost,” with exactly three false negatives. Whatever class a reader chooses, one compatible world kills it. This argument does not require reserve labels to be the same at different coordinates or in different realizations of a count profile.

| Bank | Profile | Sites for classes 1–4 |
|---:|:---|:---|
| 561 | 1,0,2,2,3,3,4,4,4,2 | 13,13,13,37 |
| 562 | 1,0,2,2,3,3,4,4,4,3 | 13,13,13,37 |
| 562 | 1,0,2,2,3,4,4,4,4,2 | 13,13,13,37 |
| 562 | 1,0,2,2,4,3,4,4,4,2 | 13,13,13,37 |
| 562 | 1,0,3,2,3,3,4,4,4,2 | 13,13,13,64 |
| 561 | 2,0,2,1,3,3,4,4,4,2 | 46,64,37,37 |
| 562 | 2,0,2,1,3,3,4,4,4,3 | 46,64,37,37 |
| 562 | 2,0,2,1,3,4,4,4,4,2 | 46,64,37,37 |
| 562 | 2,0,2,1,4,3,4,4,4,2 | 46,70,46,46 |
| 562 | 2,0,2,2,3,3,4,4,4,2 | 70,64,37,37 |
| 562 | 2,0,3,1,3,3,4,4,4,2 | 46,64,46,46 |

Truncation in the inherited count profiles is harmless: each used site is below the saturation count for the indicated class. Thus none of these four-prime loss witnesses can acquire an invisible extra incidence through truncation.

The surviving upper bound is the [preselected-class reserve](https://github.com/eliottcassidy2000/math/blob/97696b2e789fa167f370b121b84ceb7ee5549203/research/gilbreath-shift-fifteen-recourse-subfamily-exact-cost.md). The 563rd prime strictly above 109 is 4337; the attained bank uses precisely the first 563. This is about divisibility certificates in the four completions, not prime endpoints, and does not show a global lower bound over other CRT classes.

## Append-only replay

In the two-false-flag frontier’s code, immediately after const candidate = optimize(4).ALL, insert the following. It checks all 44 site/class witnesses without a search over possible false transcripts.

```js
const sites=[13,37,64,46,70], key="ABCDE";
const qs=["AAAB","AAAB","AAAB","AAAB","AAAC","DCBB","DCBB","DCBB","DEDD","ECBB","DCDD"];
if(candidate.length!==qs.length)throw Error("profiles");
for(const [{a,cost},q] of candidate.map((x,i)=>[x,qs[i]])){
 for(let j=0;j<4;j++){
  const i=V.findIndex(([x])=>x===sites[key.indexOf(q[j])]);
  const b=V[i][1][j];
  if(!b.includes(3)||b.length+a[i]!==4)throw Error([a,cost,j,q,i,b]);
 }
}
```

The [exact/noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) distinguishes retrieving the full word from separating the decisions. Here even the full word loses: common support on one named prime acts as a center for the four conflicting worlds, irrespective of whether the other support labels agree.
