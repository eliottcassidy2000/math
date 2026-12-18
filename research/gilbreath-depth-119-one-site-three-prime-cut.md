# The failed depth-119 launch has a unique one-site repair

In the [depth-118 launch](https://github.com/eliottcassidy2000/math/blob/681533893b61bb86a960ecb3d12b72b3908e11a3/research/gilbreath-fourteen-flip-depth-118-launch-translation.md), a second prepend is vetoed by 5,7,13. These are not three independent defects. They all detect the *same appended rightmost site*. Deleting that site recovers a translate of the depth-118 layout; it is the **unique one-site deletion** that restores admissibility. Keeping the new endpoint requires at least two deletions.

Indeed each of 5,7,13 becomes fully covered. A single deleted label can open a hole only if it was the sole representative of one residue class. In each of these three prime charts the new label is the **only** singleton class, at residue 3 in the depth-119 vals coordinate. This proves necessity already one prime at a time. After removing the appended endpoint, the remaining 119 offsets miss a residue at every prime. Their common permissible translation class at 5,7,13 is z≡452 mod455 (since z≡−3 at each). There the new rightmost label, if restored, is divisible by all three primes, i.e. by 455.

This is a physical deletion statement about the failed template, not a license to omit a prime inside an actual consecutive prime window. It answers which part of the witness survives the launch: the full old layout, with the three apparent prime obstructions collapsed onto one named site. It complements the [Hardy–Littlewood launch-ratio calculation](https://github.com/eliottcassidy2000/math/blob/b9a4460f9b6141cda850c5b31958f6f08690d84d/research/gilbreath-depth-118-launch-singular-series-ratio.md) by explaining why the *next* ratio collapses to zero.

## Replay

Use vals and ob from the [positive inverse compiler](https://github.com/eliottcassidy2000/math/blob/c45f3453c5613bdaa756a417815394c4bf09c527/research/gilbreath-two-lower-inverse-flips-admissible-depth-72.md) and the word and flip exponents of the depth-117 witness as w,F:

```js
const tape=vals(119,"00"+w,F), old=tape.slice(1);
if(ob(tape).join()!=="5,7,13"||ob(old).length)throw Error("support");
for(const p of [5,7,13]){
 const P=BigInt(p), groups=Array.from({length:p},()=>[]);
 tape.forEach((x,i)=>groups[Number((x%P+P)%P)].push(i));
 const single=groups.filter(a=>a.length===1);
 if(single.length!==1||single[0][0]!==0||groups[3][0]!==0)
   throw Error("unique site");
}
if(old.some(x=>[5n,7n,13n].some(p=>(x+452n)%p===0n)))
 throw Error("joint translation");
```
