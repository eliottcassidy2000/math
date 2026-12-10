# Erdős #7: the lone-seven branch needs 24 or 26 primes in the 131-bank

Let Q be the lcm of a finite distinct odd covering system with moduli greater than one. Suppose v₃(Q)≤2 and v₅(Q)≤1 and at most one prime in [7,131] has its square dividing Q. By [the lone-seven reduction](https://github.com/eliottcassidy2000/math/commit/4da1455cd8e1ff1f9dd90153505d79c4a0115c2f), 7 is present at depth at least two, and every other prime in the bank has depth at most one.

**At least 24 of the 29 primes in [7,131] must divide Q. If v₇(Q)=2, at least 26 must divide Q.** There are no restrictions on primes above 131, and this does not exclude the branch.

This follows the disjoint-group method in [123877f](https://github.com/eliottcassidy2000/math/commit/123877fd8f02414b7d8dd86c08ecd83ca5953510) and the seminar's constant-band compression. The new step is to schedule distortion by the **ordinal position** of a retained prime in the full bank. The legal parameters are freely chosen after the list is fixed; they do not have to remain attached to numerical prime labels. This removes the need to compress several bands separately.

## Ordinal comparison

Let b₁=7<b₂<⋯<b₂₉=131 be the entire bank. If a hypothetical list has at most n of these primes, keep 7 and pad to n with arbitrary other bank primes, all at cap one. Give slot i the distortion parameter chosen for bᵢ in the compressed list. In the actual cover use the parameter attached to its prime in this padded list; distortion permits all these allowed assignments, and adding the padding can only increase the comparison.

If pᵢ is the prime in padded slot i, then pᵢ≥bᵢ. For slots i≥2 the capped Markov comparison multiplier is 2 with probability 1/[pᵢ(1−δᵢ)] and 1 otherwise. It is stochastically no larger than the compressed multiplier at bᵢ. The current stage uses the same δᵢ and local geometric sum 1/pᵢ≤1/bᵢ, hence its increasing hinge is also no larger. This applies on each fixed A or B seed profile of the [fixed-board analysis](https://github.com/eliottcassidy2000/math/commit/850e216a78301c2862b8c8ddf46c02ffcd2fd8ed). The first slot stays at 7 with its original cap; beyond the bank nothing changes, except that the compressed history remains stochastically larger. In particular the third moment used in the infinite-tail upper bound is increasing under the same coupling. If a bank prime is absent in the padded comparison it contributes neither its stage nor a future multiplier.

Thus only one list needs testing for each numerical cap: the first n bank primes, plus all allowed primes above 131. The compressed prefix at n=23 ends at 101, and at n=25 ends at 107.

## Exact integer replay

All entries below are upper bounds scaled by 10²⁴. “0” means no cap at 7, not depth zero.

| Cap at 7 | n | Fixed profile | Upper bound |
|---:|---:|:---|---:|
| 0 | 23 | A | 978995034957458579666956 |
| 0 | 23 | B | 946449040427241256394366 |
| 2 | 25 | A | 991197040849653467289727 |
| 2 | 25 | B | 959403438020974775407228 |

Use the fixed-board replay from the preceding link, replacing `pp!==missingPrime` inside the run loop with `!missingPrime.has(pp)`. Keep the rest through the definitions of hA, hB and sch. Replace the original final cases with:

```js
const rows=[[0,23,"A","978995034957458579666956"],[0,23,"B","946449040427241256394366"],[2,25,"A","991197040849653467289727"],[2,25,"B","959403438020974775407228"]];
const tune={"7":330,"11":280,"13":310,"17":350,"19":310,"23":350,"29":290,"31":370,"37":330,"41":310,"43":370};
const bank=primes.filter(q=>q>=7&&q<=131);
if(bank.length!==29)throw Error('bank length');
for(const [depth,n,profile,expected] of rows){
  const caps=Object.fromEntries(bank.filter(q=>q>=11).map(q=>[q,1]));
  if(depth)caps[7]=depth;
  const omitted=new Set(bank.slice(n));
  const actual=run(omitted,caps,q=>tune[q]??sch(q),profile==="A"?hA:hB)[3];
  if(actual!==expected||BigInt(actual)>=W)throw Error(JSON.stringify([depth,n,profile,actual,expected]));
}
```

The tail calculation is unchanged. Here every skipped prime lies below the cutoff, and the third moment supplied at the cutoff has already been recomputed using only the included stages. No bound on the number of remaining large primes is needed.
