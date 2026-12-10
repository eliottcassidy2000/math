# Erdős #7: retuning the fixed board forces 47 at depth two

Assume the 3- and 5-towers are shallow, v₃(Q)≤2 and v₅(Q)≤1. There are two consequences of retuning the [fixed-board certificate](https://github.com/eliottcassidy2000/math/commit/850e216a78301c2862b8c8ddf46c02ffcd2fd8ed):

1. Some prime through 17 (and at least 7) must divide Q to exponent at least two, even **without** the cold-site correction in the cited proof. Keeping the two seed profiles separate and changing the handful of early thresholds suffices.
2. In the lone-seven branch, with all primes from 11 through 131 capped at one and v₇(Q)=2, **47 divides Q**. Combined with the [earlier prime prefix](https://github.com/eliottcassidy2000/math/commit/45cc11e248eea5203ee08e7d6fb6c0feaddf7429), every prime from 7 through 47 divides Q. No restriction on primes above 131.

The 169-board A/B assignment, hinge interpolation, comparison exponent distributions and analytic tail use the earlier proof unchanged. For either profile separately choose the threshold values displayed below; all lie in the allowed interval [0,1/2]. Thresholds need not agree across A and B because the profile dominates one entire fixed seed board, not a freely switching stage-by-stage mask. We use only the uncorrected loss computation. Subject to the specified omission, the bound using all allowed primes dominates the bound on actual primes since its loads and stages are nonnegative and monotone. Numeric optimization was used to choose schedules only; the certificate uses exact rounded integers.

| Branch | Profile | Scaled upper loss |
|---|---|---:|
| through17 | A | 990650970385402784938314 |
| through17 | B | 957737868044512116537798 |
| missing47 | A | 999629773665042262127525 |
| missing47 | B | 967952785371680587023335 |

For the first branch the hostile all-prime bound for each fixed profile is below 1, independently of the cold fraction. For the second branch, omission of 47 makes both profile bounds less than 1; the larger one is 0.999629773665043 rounded upward.

## Exact replay

Retain the fixed-board replay from the cited proof through the definitions of hA, hB and sch, and replace its final declarations starting at the original caps:

```js
const rows=[["through17","A","990650970385402784938314"],["through17","B","957737868044512116537798"],["missing47","A","999629773665042262127525"],["missing47","B","967952785371680587023335"]];
const tuned={7:290,11:280,13:310,17:250,19:330,23:350,29:290,31:270,37:330,41:310,43:290,47:350};
const lone={7:330,11:280,13:310,17:350,19:310,23:350,29:290,31:370,37:330,41:310,43:370};
for(const [branch,profile,expected] of rows){
  const first=branch==="through17";
  const thresholds=first?(profile==="A"?tuned:{...tuned,11:270,23:290}):lone;
  const caps=first?{7:1,11:1,13:1,17:1}:Object.fromEntries(primes.filter(p=>p>=7&&p<=131).map(p=>[p,p===7?2:1]));
  const value=run(first?0:47,caps,p=>thresholds[p]??sch(p),profile==="A"?hA:hB)[3];
  if(value!==expected||BigInt(value)>=W)throw Error(JSON.stringify([branch,profile,value,expected]));
}
```
