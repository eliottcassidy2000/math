# The exact depth-j canonical-fiber density and Collatz's critical-prefix margin

The [one-fiber calculation](https://github.com/eliottcassidy2000/math/blob/921070423677c9778279745e799caab855c7b8e1/research/shannon-collatz-critical-prefix-one-inverse-fiber.md) and the [single deleted three-step class](https://app.slack.com/archives/C0CR5PHT4LR/p1797896627425239?thread_ts=1797895199.864009&cid=C0CR5PHT4LR) can be replaced by an exact finite recursion at **every fixed depth j**. For example, depth two gives carry coefficient **61/768**, depth three **419/6144**, and depth ten **6409607/201326592** (about 0.03183686), rather than 3/32. The coefficients are exact for the depth-j canonical-representative relaxation, not sharpness claims about actual trajectories.

## One canonical address for each exact endpoint

Let U be the odd accelerated map. For each positive odd z prime to 3, choose the least positive odd x prime to 3 with U^j(x)=z. Every inverse step has the form x=(2^a z−1)/3 for a≥1. An allowed a can always be chosen ≤4: enforce the parity of a that makes the numerator divisible by three, and among the first two exponents of that parity at most one makes the result divisible by three. Thus a greedy chain uses total S≤4j.

For a fixed reverse word with total S the start is x=2^S(z−b)/3^j, where b is nonnegative and bounded above by (3/2)^j−1. Indeed iterating the affine inverse writes b as a sum with terms at most 3^i/2^(i+1), for i=0,...,j−1. When z>2((3/2)^j−1), a word with a strictly larger S cannot give a smaller x than a word with smaller S. Thus the canonical x at large z is obtained by minimizing S, then using the largest b among ties. Validity of every candidate word depends only on z modulo 3^(j+1): for a first inverse letter a, the quotient (2^a z−1)/3 is fixed modulo 3^j, and insisting it be a unit is exactly the next sieve condition. Positivity holds for all inverse words considered at sufficiently large z.

Write s_j(r) for that minimum total when r is a unit modulo 3^(j+1). With s_0=0 on the two units modulo 3, the exact recurrence is

    s_j(r) = min_a [ a + s_(j−1)(((2^a r−1)/3) mod 3^j) ],

where division is only performed when exact, the child must be a unit, and only 1≤a≤4j is needed. The tie-breaking b fixes the same affine progression throughout each residue class. Include the oddness of z: admissible positive z in a fixed r advance by 2·3^(j+1). Their named minimum starts consequently advance by **6·2^s_j(r)**. Two progressions cannot overlap except for finite initial discrepancies, since each x has one exact U^j(x). So the representative density and carry coefficient are

    delta_j = (1/6) Σ_(r unit mod 3^(j+1)) 2^(−s_j(r)),
    carry coefficient = delta_j/3.

For a nonrepeating orbit the j-step outputs from distinct odd inputs are distinct. Replace each input in the reciprocal carry by its own smaller representative. The sum over at most N such distinct integers is ≤delta_j log N + O_j(1), by summing the periodic set in increasing order. In a finite prefix drop the last j odd inputs if needed, costing O_j(1). Thus with D_N=N−s_N log₂3, any unbounded positive excursions of D_N−(delta_j/3) log₂ N force repetition, as in the one-step proof. This does not imply convergence to 1 or prove the existence of such excursions for arbitrary starts.

## Exact replay

```python
from fractions import Fraction
prev = [None,0,0]
for j in range(1,11):
    M = 3**(j+1)
    powers = [pow(2,a,M) for a in range(4*j+1)]
    current = [None]*M
    counts = [0]*(4*j+1)
    for r in range(1,M):
        if r%3 == 0:
            continue
        best = 4*j
        for a in range(1,4*j-(j-1)+1):
            if a+j-1 >= best:
                break
            u = powers[a]*r % M
            if u%3 == 1 and prev[(u-1)//3] is not None:
                best = min(best,a+prev[(u-1)//3])
        current[r] = best
        counts[best] += 1
    print(j,sum(Fraction(n,18*2**s) for s,n in enumerate(counts)))
    prev = current
```

The minimum representatives form nested sets as j increases, since a cheaper earlier-radius sibling is also a cheaper later-radius sibling. The displayed computations do not establish that their densities tend to zero. That is a separate question about inverse branching, not a consequence of finite collision counts.
