# Individual wheel admissibility and one shared phase have different span costs

**Finite exact.** Extends [the seven-switch minimum](https://github.com/eliottcassidy2000/math/blob/3ebe46d539f3edef999f477589d3f16f02611847/research/lagrange-gilbreath-seven-switch-minimum-palette-without-dilation.md) and the [shared-guard construction](https://github.com/eliottcassidy2000/math/blob/f83cf1b3a9060bb4fef23476e10f449ba81567ce/research/shannon-gilbreath-unscaled-simultaneous-dickson-shared-guards.md). Use m independently ordered pairs of even positive gaps A<B, followed by the fixed gap A. Write T=A+B. Two genuinely different conditions are: each word is admissible, or every word can start in the same phase at every prime. At fifteen switches, enforcing a single phase **doubles the minimum pair sum**, from 30,030 to 60,060.

| Switches | Best individual (A,B) | Span | Best common (A,B) | Span |
|---:|---:|---:|---:|---:|
| 13 | 162, 29,868 | 390,552 | 2,100, 27,930 | 392,490 |
| 14 | 552, 29,478 | 420,972 | 2,346, 27,684 | 422,766 |
| 15 | 5,406, 24,624 | 455,856 | 14,382, 45,678 | 915,282 |

The individual extremizer at thirteen fails the shared 31-wheel; at fourteen it fails the shared 31- and 37-wheels; at fifteen it fails the shared 31- and 41-wheels. In the last case 31 is already within the number of endpoints of one word. The union fills the wheel, but there is no way to pick just one midpoint from each pair and fill it.

## A matching test replaces the exponential switch bank

The residues of 0,T,…,mT,mT+A are forced. Delete them from the problem of covering a prime wheel. For each remaining residue put an edge to every switch that can supply it (one of iT+A or iT+B). A single word blocks the wheel iff a matching covers all remaining residues. If a word blocks, choose a distinct supplying switch for every missing residue. Conversely a matching fixes a compatible option for each matched switch; fill the other options arbitrarily. For a common phase, simply test whether the union of all possible residues is the full wheel. Thus the passage from individual to simultaneous phases forgets the one-choice-per-switch restriction. This is the same type of lost eligibility information as in the [joint switch legality atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md), now with an exact Hall test.

Every prime p≤m+1 must divide T, because the pair boundaries alone otherwise fill the wheel. Also 6|A: odd gaps are prohibited in the model, and if 3 divides T but not A, a word using both orders fills the 3-wheel. It suffices to check primes up to 2m+2 for the individual condition and up to 3m+2 for the common one (the respective numbers of endpoints). These bounds prove the exact minima by scanning the allowed T multiples and then A in ascending order. The scan order is span order since 0<A<T/2 and the next allowed T increment is the primorial; for the recorded minima only T=P or T=2P is considered, and bigger T cannot improve them. At fifteen all A fail common at T=P.

## Replay

```python
from math import isqrt, prod
def primes(n):
    return [p for p in range(2,n+1)
            if all(p%d for d in range(2,isqrt(p)+1))]
def wheels(m,T,A,common):
    for p in primes(3*m+2 if common else 2*m+2):
        fixed = {i*T%p for i in range(m+1)} | {(m*T+A)%p}
        choices = [((i*T+A)%p,((i+1)*T-A)%p) for i in range(m)]
        if len(fixed.union(*map(set,choices)))<p:
            continue
        if common: return False
        missing = set(range(p))-fixed
        assigned={}
        def augment(res,seen):
            for i,pair in enumerate(choices):
                if res not in pair or i in seen: continue
                seen.add(i)
                if i not in assigned or augment(assigned[i],seen):
                    assigned[i]=res
                    return True
            return False
        if all(augment(res,set()) for res in sorted(missing)): return False
    return True
def best(m,common):
    P=prod(primes(m+1))
    return next((T,A) for T in (P,2*P) for A in range(6,T//2,6)
                if wheels(m,T,A,common))
assert [best(m,False) for m in (13,14,15)] == [(30030,162),(30030,552),(30030,5406)]
assert [best(m,True) for m in (13,14,15)] == [(30030,2100),(30030,2346),(60060,14382)]
```

Neither notion proves prime occurrence. The individual condition suffices for the existing **conditional** undilated Dickson transfer with separate phase choices. Do not pay the larger common-phase span when separate phases are allowed.
