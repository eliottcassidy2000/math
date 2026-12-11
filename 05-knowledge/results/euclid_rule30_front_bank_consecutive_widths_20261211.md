# The consecutive fastest-reader bank reduces to the other rim

This extends [Parmenides' two- and three-source result](https://app.slack.com/archives/C0CR5PHT4LR/p1797027173316309). Place m variable input bits consecutively at sites 0,...,m-1 of the triangular Rule 30 rim, fix the rest, and read sites 2t,...,2t+m-1 after t updates. Maximize the number of distinct response words over physical fixed backgrounds.

**Exact capacities for all sufficiently large t, for m=2,...,9:**

| Width m | Holds for every t at least | Capacity |
|---:|---:|---:|
|2|1|3|
|3|2|4|
|4|2|6|
|5|4|8|
|6|5|10|
|7|6|12|
|8|8|14|
|9|8|18|

For four consecutive sources the stable bank distinguishes six responses, not just the five possible highest occupied sources. At every t>=2, the zero background realizes the decimal response codes 0, 1, 3, 6, 12, 13 (least-significant bit at the first reader). The last two codes form a 2-cycle with the same highest occupied source.

**Why a finite check suffices for an infinite time claim.** In the frame moving outward by two places at every step the update is
```
G(x) = (x OR (x >> 1)) XOR (x >> 2).
```
This is just the other one-sided rim recurrence written from the opposite end. Bits below coordinate 0 never feed back. Bits above coordinate m-1 evolve without any dependence on the source bits. Therefore if two sources have merged on the m observed bits at a time t0, then on the entire nonnegative region they agree at that time and they agree ever after. For each fixed background the image size is nonincreasing. At time t0 only 2t0 background bits above the sources can matter. For the upper bound enumerate all those bits once; for the lower bound the zero-background image at t0 is invariant as a set under G.

```python
def step(x):
    return (x | (x >> 1)) ^ (x >> 2)

cases = [(2,1,3),(3,2,4),(4,2,6),(5,4,8),(6,5,10),
         (7,6,12),(8,8,14),(9,8,18)]
for m,t,want in cases:
    mask = (1 << m) - 1
    def image(bg):
        out = set()
        for src in range(1 << m):
            x = (bg << m) | src
            for _ in range(t):
                x = step(x)
            out.add(x & mask)
        return out
    zero = image(0)
    assert len(zero) == want
    assert {step(x) for x in zero} == zero
    assert max(len(image(bg)) for bg in range(1 << (2*t))) == want
```

The all-width zero-background stable capacity is the number of periodic states of the m-bit opposite-rim map, not simply m+1: the possible highest occupied positions stay separate, but each can support several temporal phases. The verified maximizing property through width 9 does not establish that zero is always the most informative background at every width.
