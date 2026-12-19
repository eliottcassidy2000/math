# A four-step staircase transparency census for all 256 elementary rules

This extends the [exact Rule 30 staircase front](https://github.com/eliottcassidy2000/math/blob/a6c61ff7f53a972dfd671f71550858bf5edffe12/research/rule30-transparent-staircase-exact-defect-front.md) to all elementary rules. The two fixed initial tapes are the singleton at 0 and the half-line staircase with ones at 0,2,4,… and zeros elsewhere. Say a rule passes if their rows agree at every site **strictly left of x=t**, at every time t≥0.

**Exactly 96 pass.** Of the 160 failures, 120 first differ at time 2, 31 at time 3, and 9 at time 4; none at time 1 or beyond time 4. Thus four rows suffice to certify this particular infinite comparison, and three don't. Restricting to the 64 quiescent rules with f(1,0,0)=1 (so the singleton's right edge really is x=t), exactly 32 pass. Rule 30 passes; Rules 90 and 150 fail. Nonlinear Rule 120 passes with a trivial singleton trace: its formula is l XOR (c AND r), so a singleton shifts right unchanged forever. This separates the moving guard property from the Rule 30 prizes.

## Exact reduction

In coordinates j=x−t, the update at j is f(y_j,y_(j+1),y_(j+2)). For j≤−3, all three inputs are already strictly left of the seam. Precisely **two** cells need checking, at j=−2 and −1. Under the induction hypothesis let q,a be the shared values at these two sites. On j≥0 the singleton tape consists of b at j=0 and a uniform tail u on j≥1. On j≥0 the staircase tape is 2-periodic, with x,y as its even and odd values. These descriptions are closed under the update even for rules with f(0,0,0)=1.

From initial state (q,a,b,u,x,y)=(0,0,1,0,1,0), require

    f(q,a,b) = f(q,a,x),    f(a,b,u) = f(a,x,y).

The first failed equality marks the first time step breaking transparency, and identifies one of its sites. Otherwise update to

    ( f(q,a,b), f(a,b,u), f(b,u,u), f(u,u,u), f(x,y,x), f(y,x,y) ).

A repeated 6-bit state certifies the infinite comparison by induction. Checking only the outermost interior cell misses real failures in the other cell. A periodic initial tail of period p works by the same argument with p periodic bits instead of x,y: the exact test uses at most 2^(p+4) distinct states for this fixed-singleton comparison.

## Replay

Python 3, no dependencies:

```python
from collections import Counter
passes, failures = [], {}
for rule in range(256):
    def f(a,b,c):
        return (rule >> (4*a+2*b+c)) & 1
    state = (0,0,1,0,1,0)
    seen = set()
    while state not in seen:
        seen.add(state)
        q,a,b,u,x,y = state
        w,z = f(q,a,b), f(a,b,u)
        if w != f(q,a,x) or z != f(a,x,y):
            failures[rule] = len(seen)
            break
        state = w,z,f(b,u,u),f(u,u,u),f(x,y,x),f(y,x,y)
    else:
        passes.append(rule)
assert len(passes) == 96
assert Counter(failures.values()) == {2:120,3:31,4:9}
assert [r for r,t in failures.items() if t==4] == [3,5,67,69,71,141,143,205,207]
assert sum((r & 17)==16 for r in passes) == 32
```

Independent whole-row replay of both prescribed tapes through 64 updates (or first difference) agreed for every rule: 6,513 paired row comparisons. It used a left margin excluded by the light cone.

## What transfers

The [observer-boundary distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) says which tapes are actually being compared; the [sparse rooted read and common-frame cards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) suggest exposing exactly the reads on the seam and not changing coordinates between tapes. The [structural backfill](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/structural-backfill.md) describes turning a proposed link into a finite certification test. Here all three can be made literal.

For Gilbreath parity, the associated tilted update is D=1+S. In the corresponding one-sided frame its right dependence reaches one cell, hence only one interior cell needs checking. But along the normalized integer absolute-difference triangle, agreement of mod-2 tail registers does not suffice to compare absolute differences or protect the leading 1. The [free-input commutation theorem](https://github.com/eliottcassidy2000/math/blob/216763611453c0bc427b0689d33fe184b08016dd/research/littlewood-gilbreath-xor-commutation-all-depths.md) is separate from this two-input comparison. In particular, identical prefixes between the two fixed Rule 30 space-times do not show nonperiodicity or density of their common center.
