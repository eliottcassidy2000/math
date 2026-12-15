# Gilbreath right-edge holes: a greedy reflection and exact upper collar

This reformulates the [actual right-edge census](https://github.com/eliottcassidy2000/math/blob/9d4a548cfbf10a818a4cdb055a0606a78aa871db/research/gilbreath-actual-right-edge-basin-and-parity-bound.md) and the [two-omission holes](https://github.com/eliottcassidy2000/math/blob/1229e439be2a27f44e74a7565c8dd2e1b4338f6e/research/gilbreath-omission-basin-internal-gap-holes.md). Chase's [random analogue](https://people.maths.ox.ac.uk/~chase/gilbreath.pdf), Theorems 1–2, instead uses an early binary row in an independent bounded input model. No randomness, boundedness, or primality is needed below; the result applies to a single fixed, apex-one right edge.

Divide the even gap and all non-apex fold labels by two. In *inverse* order let the labels be r_1,...,r_m. Put S_0={0,1}, S_i={x>=0: |x-r_i| in S_(i-1)}, B_0=1 and B_i=B_(i-1)+r_i. The plus branch attains the maximum B_i. Put T_i=B_i-S_i (deficits below the maximum).

**Disjoint deficit blocks.** On [0,B_(i-1)] the set T_i is exactly T_(i-1). On the new block (B_(i-1),B_i] a deficit d survives iff 2B_(i-1)-d is in T_(i-1); a negative reflection automatically fails. Indeed an old input s yields x=r_i+s on the plus branch and deficit B_(i-1)-s. The minus branch x=r_i-s is nonnegative iff s<=r_i, and gives deficit B_(i-1)+s. Only s=0 can duplicate the plus branch. This establishes the stated equivalence on the entire new block, including its right endpoint.

Thus any one gap g can be checked without enumerating the admissible set. Start with d=B_m-g; reject if outside [0,B_m]. While d>1 find the *first* i with B_i>=d and replace d by 2B_(i-1)-d. A negative result rejects and d in {0,1} accepts. Every nonnegative reflection goes down to at most B_(i-1), so the next block index strictly falls, even if some labels are zero. Equivalently use a descending linear threshold scan (O(m) arithmetic operations), or use a table of prefixes and binary search between reflections when checking many queries. This gives an exact rejection certificate: the visited blocks and the final reflection below zero. The inverse order matters for the block labels.

**First hole, exactly.** Take j the first index with r_j>B_(j-1). If none exists there are no holes. Otherwise the nearest hole below the final maximum lies at deficit 2B_(j-1)+1, with every smaller deficit safe. Before j the full interval survives, by induction on the block formula. At j the newly added points fill up through 2B_(j-1) and no further. Later blocks cannot fill or move that hole *in deficit coordinates*. In ordinary gap coordinates the nearest hole is B_m-2B_(j-1)-1. This distinction is within a single inverse scan, not an invariant across different prime-prefix endpoints.

### Replays

Omit 23 and 41 and stop at 43. The divided fold labels in inverse order are (0,0,2,0,1,2,0,2,0,3). The first oversized fold sees B=1, so the highest omitted even gap is 2(11-3)=16. The actual next gap 4 has deficit 9 on the divided scale. Its certificate is 9 -> 7 -> 5 -> 3 -> -1. The full even basin is {2,6,10,14,18,20,22}.

Direct replay checked all 323,535 (word, target deficit) pairs for words of length at most five over {0,...,6}, comparing the reflection rule to explicit nonnegative set inversion and the first-hole formula to the smallest rejected deficit.

```python
from bisect import bisect_left
from itertools import product

checks = 0
for n in range(6):
    for word in product(range(7), repeat=n):
        B, S, first = [1], {0, 1}, None
        for r in word:
            if first is None and r > B[-1]:
                first = 2*B[-1]+1
            B.append(B[-1]+r)
            S = {r+s for s in S} | {r-s for s in S if s<=r}
        holes = []
        for d in range(B[-1]+1):
            x = d
            while x > 1:
                i = bisect_left(B, x)
                x = 2*B[i-1]-x
            assert (x >= 0) == (B[-1]-d in S)
            if x < 0:
                holes.append(d)
            checks += 1
        assert next(iter(holes), None) == first
assert checks == 323535
```

For actual consecutive primes the required new input is the *specific* next gap. Passing the reflection test for that input is weaker than all gaps being safe, and is still not established uniformly. In particular a lower bound on B_m only guarantees reach; it does not control the terminal negative reflection.
