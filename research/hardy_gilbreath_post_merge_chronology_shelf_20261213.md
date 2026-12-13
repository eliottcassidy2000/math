# The chronology of unit ticks gives a whole parity shelf, not holes

[Hadamard's chronology lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/c6210e646aba2e72982a585c38b1ba7bca20f637/abstract-concepts/gilbreath-post-merge-chronology-loss-and-signed-partition.md) computes the minimum final height when R units may be placed around a fixed ordered hot word. Keeping that hot order, one can compute the **entire** set including the worst placement: it is a single integer interval on the marked final parity. It need not be stored as an exponential set of histories.

**Proof of no holes.** Words with the same ordered hot drivers and R ones are connected by swaps of an adjacent 1 and hot driver c. If x is the current height, the two outcomes of such a swap differ by at most two: both are distance at most one from F_c(x), by |F_1(x)−x|=1 on nonnegative integers and the 1-Lipschitz property of F_c. Both have the same parity (the marked XOR read), and every fixed suffix is again nonexpansive. Thus a path of swaps from minimizing order to maximizing order can never skip a height of the final parity between them. This does not assume that endpoints of folded parity shelves are physical addresses without marks.

**Exact finite solver.** At hot prefix length i and unit count j, store the lowest and highest endpoints of the reachable shelf. Candidates come from folding the shelf at (i−1,j) about hot driver i, or from folding the shelf at (i,j−1) about 1. Take the smaller of their lower endpoints and the larger upper endpoint. A folded shelf has upper endpoint `max(|lo−c|,|hi−c|)` and lower endpoint equal to the distance of c to the parity shelf: it is `lo−c` below, `c−hi` above, and `(c−lo) mod 2` inside. The no-holes theorem ensures the resulting shelf is exact even when the two histories have very different tick orders. This takes O((H+1)(R+1)) arithmetic operations for H hot ticks, or O(R+1) space if only final endpoints matter. A desired endpoint can also be backtracked by selecting a predecessor shelf containing a valid preimage.

**Sharp upper width.** Delete the R units from any schedule: the endpoint changes by at most R via nonexpansiveness, so the entire shelf has diameter at most 2R. The bound is attained for any R using initial height x≥R and a single hot c≥max(2,x+R): all units early give c−x+R; all late give c−x−R. In the common skipped-prime obstruction with x=1, c=4 and R=3, the attainable shelf is exactly {0,2,4}; the actual obstruction lands at its middle point, 2. This counts possible schedules, not schedules realizable by prime gaps.

```python
def bounds(x, hot, R):
    def image(interval,c):
        lo,hi=interval
        a=lo-c if c<lo else c-hi if c>hi else (c-lo)%2
        return a,max(abs(c-lo),abs(c-hi))
    old=[(x,x)]
    for j in range(R):
        old.append(image(old[-1],1))
    for c in hot:
        new=[image(old[0],c)]
        for j in range(1,R+1):
            a,b=image(old[j],c),image(new[-1],1)
            new.append((min(a[0],b[0]),max(a[1],b[1])))
        old=new
    return old[R]
assert bounds(1,[4],3)==(0,4)
assert bounds(10,[20],8)==(2,18)
```
