# First equal-budget rival for a finite strict Collatz barrier

In the [equal-budget transfer note](riemann-principia-collatz-equal-budget-endpoint-transfers.md), the two overlapping unit moves have a useful global carry cancellation, but both candidate histories have early coefficient contractions. Here is a positive example with no early contraction on the *larger* start.

At depth twelve, use the words (indexing from the start)

    b = (1,1,1,1,1,1,1,1,1,2,6,1)
    a = (3,1,1,1,1,1,1,2,2,1,1,3).

Both have total valuation 18. For b every nonempty prefix satisfies 2^A_l<3^l. Its carry is 659441; a has carry 1722323, exactly 2·3^12 higher. Start 445439 follows b and reaches 903035, without dropping below its own start; 445437 follows a and reaches the same endpoint. On b the odd checkpoints obey strict ascent relative to the start by the affine formula with positive carry, and every intermediate even shortcut state in an accelerated block is at least that block's endpoint. Indeed this gives a whole rational congruence class of positive integer examples: for every sufficiently large odd z with 2^18 z ≡659441 mod 3^12, the two same-depth starts differ by exactly two. The competing word a need not be strict.

**Finite first-depth test.** No smaller depth has a strict larger start with a strictly smaller starting rival of the same depth and total budget. The following exact replay enumerates only possible totals for a strict word; its rival may be any positive composition of the same total.

```python
def words(r, A, j=0, t=0, c=0, strict=True):
    if j == r:
        if t == A:
            yield c, strict
        return
    for a in range(1, A-t-(r-j-1)+1):
        yield from words(r,A,j+1,t+a,3*c+2**t,
                         strict and 2**(t+a)<3**(j+1))
for r in range(1,13):
    M = 3**r
    hit, count = False, 0
    for A in range(r,2*r+1):
        if 2**A >= M: break
        rows = list(words(r,A))
        top = {}
        for c, strict in rows:
            top[c%M] = max(c,top.get(c%M,-1))
        for c, strict in rows:
            count += strict
            if strict and top[c%M]>c: hit = True
    assert hit == (r==12)
    print(r,count)
```

The counts are 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045. The endpoint test checks exact valuation letters by backward divisibility, not approximate table overlaps. This is a finite witness in the direction of [Principia's inverse-fiber gate](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md), not an inference for arbitrary record-atom words or an infinite barrier.
