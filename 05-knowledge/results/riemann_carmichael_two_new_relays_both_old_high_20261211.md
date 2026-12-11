# Two replacement relays for the both-high promoted-14197 totient branch

December 11, 2026. The [seven uncapped repairs](kaczynski_totient_promoted_branch_uncapped_donors_20261211.md) work when at least one old relay is at most simple. The two replacement relays
`1192549 = 1 + 4·3·7·14197`,  `397517 = 1 + 4·7·14197`
give the same repair options **even when both old relays are high**. In this note high means exponent at least two in the odd inverse root, not in the odd target.

## Statement within the promoted branch

As before, require 2029 and 42589 high and the six core terminals 37,109,229,547,3613,883 at most simple. Allow the exponent of 14197 to vary. Now partition by the high set H of the **four** relays
`R=(7155289,46509373,1192549,397517)`, with 3-debits `(2,2,1,0)`.
Also partition by the high set of the seven repairs
`Q=(163,487,379,264192517,20899,47629,95257)`, with total high debit 33 if all seven are high.

- If at least one relay and one repair are at most simple, all five forward dyadic retention inequalities hold on this piece at **unrestricted** v₃(D).
- If at least one relay is at most simple but every repair is high, the inequalities hold through **v₃(D) ≤ 45 + Σ_(r in H) v₃(r−1)**. In particular they hold through **49** if both old relays are high and at least one new one is simple. They hold through **50** if the only available relay is 397517.
- If all four relays are high, the inequalities hold through **14**, with no repair assumption. In particular the whole specified promoted slice, before imposing any relay restrictions, now works through 14.

The retention factors are 2/3,4/5,8/9,16/17,32/33, selected by the original length of the absent Fermat prefix, and the statements compare any two forward dyadic grades as in the earlier proof. These are results on a **specified slice** of inverse roots, not a global fourteenth rung and not a proof of Carmichael’s conjecture.

## Exact chart and partition proof

Use absorbers (3,7,43,1033,13,19,14197), the six core terminals, a single available relay, and optionally a single available repair. All other primes, including unused simple relays and repairs, are in the fixed exterior base. Freeze the exact powers of high primes and use the same partition at every grade. The 3-debit from 2029 and 42589 is always 3: if p is a high prime distinct from 3, then v₃ of its odd totient charge is v₃(p−1) regardless of its exact exponent.

The original audit verifies the old relay rows and their cap-nine baseline. Here are the new rows; every listed row count passes every free-prefix mask.

| Chosen relay | No repair, cap nine | 163 | 487 | 379 | 264192517 | 20899 | 47629 | 95257 |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 1192549 | 32400 | 77760 | 81000 | 82800 | 154440 | 101250 | 99000 | 99000 |
| 397517 | 32400 | 74520 | 77760 | 79200 | 148500 | 97200 | 95040 | 95040 |

The fourteen repair audits use fully saturated boxes, including the 3-coordinate (1,362,510 rows). To see why saturation is exact, choose the subset of distinct selected primes first and compute the vector of predecessor debits. In an absorber coordinate not selected, the residual must equal this debit. If selected, its exponent is uniquely determined and possible whenever the residual is at least that debit. Beyond one plus the maximum possible debit, raising the residual changes only forced absorber exponents and never changes the dyadic grade. This yields the finite signed-corner calculation. For each resulting odd-grade profile, add the free Fermat prefix and then the 2-power contribution, which replaces the count at grade g by that count plus its cumulative sum up to g. The maximum previous value checks all forward pairs.

If all repairs are high, freeze them and spend 33 at 3. Freeze the high relays as well, and spend 3 for the two original high terminals. The remaining cap is nine exactly at the stated bound, so use the tested chart with no repair. If all four relays are high, do not use a promoted chart: freeze 2029,42589 and all four relays, spending 3+2+2+1+0=8, and, where needed, fix the six simple core terminals externally. None of these primes is an absorber, terminal or free Fermat in the [disjoint six-stage ladder](kaczynski_dyadic_totient_frozen_terminal_ladder_20261211.md#sharpening-a-sixth-stage), so that proof works in the remaining budget ≤6. The fourth relay's zero 3-debit makes it useful as a simple option but gives no extra ladder budget when frozen.

Do not extend the no-repair cap blindly: at cap ten, 1192549 fails on residual (10,3,3,1,0,2,0), specifically the longest Fermat prefix. The alternative 397517 also has two failures at cap ten. These are failures of those particular charts, not inverse-totient counterexamples. Fixing any exterior base can only lower the residual budget. Removing its charge preserves the original missing Fermat prefix. Sum the inequalities on the disjoint pieces before rounding.

## Replay and dictionary

Use the audit function in the [original repair replay](../../04-computation/experiments/kaczynski_totient_promoted_branch_uncapped_donors_20261211.js), replacing its top-level invocations with this block. It checks primality by trial division, the two new factorizations, all sixteen positive tests, and the two cap-ten negative controls.

```js
const A=[3,7,43,1033,13,19,14197], C=[37,109,229,547,3613,883];
const Q=[163,487,379,264192517,20899,47629,95257];
const expected=[
 [1192549,1,77760,81000,82800,154440,101250,99000,99000],
 [397517,2,74520,77760,79200,148500,97200,95040,95040]];
for(const [p,k,...N] of expected){
 if(p!==(p===1192549?4*3*7*14197+1:4*7*14197+1))throw Error('relay arithmetic');
 for(let d=2;d*d<=p;d++)if(p%d===0)throw Error('not prime');
 const base=[...C,p];
 if(String(audit(base,9,A))!=='0,32400')throw Error('cap nine');
 if(String(audit(base,10,A))!==String([k,35640]))throw Error('cap ten control');
 for(const [i,q] of Q.entries()){
  if(String(audit([...base,q],-1,A))!==String([0,N[i]]))throw Error('uncapped chart');
 }
}
```

The positive chart table and the separate all-high fallback are two different finite-cover mechanisms. The recent [LRC collision-profile alias](riemann_lrc14_identical_collision_block_profiles_distinct_safety_20261211.md) also warns against dropping the marked object: total spent valuation does not reveal which terminal is still eligible, just as an unmarked wall block does not reveal whether it contains the observer. The [frontier-only repair lemma](kaczynski_erdos51_tenth_frozen_terminal_forward_20261211.md) explains why a positive-debit donor changes the all-high fallback but a zero-debit donor does not. The [two-freeze valuation-eleven audit](riemann_carmichael_two_freeze_branches_valuation_eleven_20261211.md) supplies the earlier negative lesson about checking all lower residual layers.
