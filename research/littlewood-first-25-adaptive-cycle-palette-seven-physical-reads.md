# Seven adaptive physical reads suffice for the first-25 cycle palette

In the [reliable palette plus noisy physical edges](./littlewood-first-25-square-sum-noisy-palette-exact-budget.md) model, the four hidden bits required eight fixed edge reads to correct one wrong report. Feedback reduces the exact budget to **seven**, without reading an edge twice, or even reusing a response type along any branch. This differs from the [Hamilton-path observer](./heraclitus-first25-adaptive-physical-edge-touch-budgets.md), which has a different unknown state and cannot correct a wrong bit with one touch per physical edge.

Fix a representative of the reliable palette coset and subtract its predicted bit before each read. This leaves the same 16 states for every coset. A strategy of depth q needs at least 16(q+1) answer transcripts among 2^q: each of the 16 words produces a distinct transcript for no lie and for a lie at each of q positions. Different hidden words must have disjoint answer transcripts. A shorter strategy can be padded with arbitrary available unused edge reads, so q≤6 is impossible. The bound is tight at q=7.

Below are the nine response masks and physical representatives; bit zero in every mask is the zero invisible cycle, and bits 1–15 enumerate the nonzero invisible cycles in the numeric order of their fundamental-cycle coefficient masks. The first query returned is edge 2–14. The recurrence finds a tree and the final loop checks the no-lie and all seven lie positions for every hidden word.

```python
from functools import lru_cache
bank = [[21930,[2,14]],[26214,[4,5]],[27030,[1,15]],[38550,[4,12]],[39270,[3,6]],[43690,[2,23]],[52428,[3,22]],[61680,[4,21]],[65280,[2,7]]]
def step(a,b,z,v):
    return (a&z,(b&z)|(a&~z)) if v else (a&~z,(b&~z)|(a&z))
@lru_cache(None)
def pick(a,b,D,unused):
    if (a|b).bit_count() <= 1:
        return -2
    if D == 0 or (D+1)*a.bit_count()+b.bit_count() > 1<<D:
        return -1
    for i,(z,_) in enumerate(bank):
        if unused>>i&1 and all(
            pick(*step(a,b,z,v),D-1,unused^(1<<i)) != -1
            for v in (0,1)):
            return i
    return -1
assert pick(65535,0,7,511) == 0
for hidden in range(16):
    for lie in range(-1,7):
        a,b,D,available=65535,0,7,511
        for t in range(7):
            i=pick(a,b,D,available)
            if i == -2:  # pad a resolved transcript with an unused query
                i = (available & -available).bit_length()-1
            assert i>=0 and available>>i&1
            z,_=bank[i]
            a,b=step(a,b,z,((z>>hidden)&1)^(t==lie))
            D-=1
            available^=1<<i
        assert a|b == 1<<hidden
```

The upper bound uses no XOR measurements. The exact savings here are entirely from choosing the next physical edge based on the previous answers.
