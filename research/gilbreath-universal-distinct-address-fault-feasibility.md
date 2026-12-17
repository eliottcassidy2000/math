# With distinct palette addresses, the last bit decides fault feasibility at every width

In the guarded-product bank with width M≥1, use addresses 0≤s≤4M−1 and bits j=0,…,M−1. A query chooses a guard, and reports the product of max(1,s+1−4j) for guarded bits set in the unknown mask, modulo a chosen modulus q≥2. Count all query attempts, including marked erasures. An address can be used at most once along any branch, even with another guard or modulus.

The [four-bit depth thresholds](https://github.com/eliottcassidy2000/math/blob/604c10c9816b3b2c1801359e9f716ebe66e50694/research/gilbreath-four-mask-adaptive-distinct-address-four-reads.md) fix the number of reports. If that number is unrestricted, the existence question has this complete answer at **every width**, for fixed banks and adaptive strategies alike:

| Modulus choice | Recover with t errors and e erasures exactly when |
| --- | --- |
| Common modulus 2 or 3 | 2t+e≤1 |
| Common modulus at least 4 | 2t+e≤2 |
| Moduli may vary, capped at 2 | 2t+e≤1 |
| Moduli may vary, capped at least 3 | 2t+e≤2 |

In particular a single wrong answer first becomes correctable at common modulus **4**, or cap **3** if moduli may vary. That variation can be fixed in advance; no feedback is needed for the feasibility gain.

## Last-bit cut, including feedback

Choose two masks that differ only at j=M−1 and are both zero at all other sites. At every address below 4M−3 their answers agree. At the three remaining addresses that bit has factors 2,3,4. Modulo 2 or 3 at least one of these factors is congruent to 1, so the masks disagree at at most two usable addresses for each single modulus. With a choice of moduli they can disagree at at most three. This bound does not assume that both candidate masks take the same clean branch.

On a common transcript answer identically when their truth agrees. For distinct truthful responses at a newly visited address, first erase up to e such reports, then answer according to one hypothesis on up to t of them, and according to the other on up to t of them. If their total number of possible separating addresses is ≤2t+e, the full transcript is consistent with both masks within budget. Counts of distinct addresses, not the nominal number of calls, therefore bound feedback as well. The same impossibility holds if the task merely asks whether all bits are one: choose the all-one mask and its last-bit flip, since a factor neutral on the last bit cannot create a difference when multiplied by the others.

## Separated singleton blocks attain every feasible case

Give bit j the disjoint block of three addresses 4j+1, 4j+2, 4j+3. Guard that bit alone so the factors are 2,3,4. At any common q≥4 all three are nonneutral and each selected report directly reads the bit. At q=2 use factors 2,4; at q=3 use 2,3. With a mixed cap of 3 use moduli 3,2,2 respectively on factors 2,3,4. Take D=2t+e+1 usable reports per bit. A surviving majority at each bit is correct, since at most t reports are wrong and at most e erased, even with a global adversary. This uses DM distinct addresses and gives the advertised feasibility.

## Exact binary budgets in the feasible cases

The [binary all-fault theorem with repeated addresses](https://github.com/eliottcassidy2000/math/blob/a2e5c8d15b4844606408407ec968144c355d3535/research/ramanujan-binary-guarded-mask-adaptive-all-faults.md) charges singleton guards on the all-one transcript. Under distinct addresses the same argument yields exact worst-case lengths:
```
no faults:              M fixed, M adaptive
one marked erasure:     2M fixed, M+1 adaptive.
```
Indeed modulo two the effective guard is an OR, up to complement. The all-one mask and its j-th single flip differ only on effective singleton {j}. Any fixed bank tolerating one erasure must use at least two such queries for each j. An adaptive adversary can erase the first attempt and then answer honestly on the all-one input; every bit still needs one unerased effective singleton. The upper strategy asks the first binary singleton address for each bit and uses its second only if the first is erased. These caps also apply if only the all-one predicate is wanted. At maximum size the final register boundary imposes the obstruction; simply adding low addresses, larger guards, or feedback cannot repair it.

This counts abstract guarded-product reports. It does not assert that any prime phase mask occurs or settles an actual Gilbreath boundary.
