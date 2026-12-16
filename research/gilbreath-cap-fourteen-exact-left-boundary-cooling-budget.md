# A cap-14 extremizer has an exact Gilbreath boundary map

The [66 admissible 253-prime offset templates](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md) have [interior half-gap apices split 30–36](https://github.com/eliottcassidy2000/math/blob/3d71866a2b5728624ee7a3abda96295bcf93de09/research/prime-run-cap-fourteen-gilbreath-apex-split.md). This computes a different observable: what the template does to an **incoming odd left boundary**.

Let a be the row of 252 ordinary even gaps, not half-gaps, and let c_t=(D^t a)_0 for t=0,...,251. Prepending an abstract positive odd value h to a gives exact leading evolution h_0=h, h_(t+1)=|h_t−c_t|. Once the even tail has cooled to {0,2}, each 2 reduces the odd state by two unless it is already 1, and zeros leave it alone.

**Lemma.** For any even-control word `c` eventually in {0,2}, write E for the sum before cooling, L for the sum after cooling, and B=max c. If L≥B−1, then the complete boundary map is
```
F(h)=max(1,h−E−L)    (h positive odd).
```
If there is no reflection before cooling, the incoming value at cooling is h−E, and the tail gives the formula directly. If there is a first reflection before cooling, its output is at most B and stays at most B until cooling, since |x−c|≤max(x,c). The tail then spends enough to reach 1. At that first reflection h−E is already negative, because h is smaller than the sum of the controls through that step. Thus the same formula applies even in the reflecting case. This is why the correct boundary resource is the total left-edge mass, not the one terminal interior bit.

## Exact cap-14 consequence

For all 66 templates, B lies in [6,10], and L in [194,254], so the lemma holds with room to spare. Their total sums S=E+L range from **218 to 288**. Thus every template sends each incoming odd height h≤**219** to 1. This uniform bound is sharp: a template with S=218 sends h=221 to 3. Conversely no template can cool h≥291 to 1. The 219-input test reaches a value that stays at 1 by step 249 on all templates, out of 252 available steps.

Replay after constructing `winners` in the cited cap-14 census:
```python
bounds = []
stable = 0
for w in winners:
    a = [v-u for u,v in zip(w,w[1:])]
    c = []
    t0 = None
    while a:
        if t0 is None and max(a) <= 2:
            t0 = len(c)
        c.append(a[0])
        a = [abs(x-y) for x,y in zip(a,a[1:])]
    E,L = sum(c[:t0]),sum(c[t0:])
    B,S = max(c),sum(c)
    assert L >= B-1
    bounds.append((B,E,L,S))
    for h0 in range(1,S+10,2):
        h = h0
        last = 0 if h != 1 else -1
        for j,x in enumerate(c,1):
            h = abs(h-x)
            if h != 1:
                last = j
        assert h == max(1,h0-S)
        if h0 == 219:
            stable = max(stable,last+1)
assert len(bounds)==66
assert list(map(min,zip(*bounds)))==[6,22,194,218]
assert list(map(max,zip(*bounds)))==[10,36,254,288]
assert stable==249
```

This is an interface lemma: to use it for the Gilbreath wall one would need the appropriate actual even control rows and a bound on the incoming odd state. Prepending h is not asserting a prime immediately preceding the first element of an admissible template. In particular, neither a local interior apex of zero nor these strong cooling budgets by themselves settle what happens to the wall anchored at 2. The [bounded-run/Jacobsthal distinction](https://github.com/eliottcassidy2000/math/blob/6d9398c27b8bf2de6b81c82b90d6e44a1b6b20ca/research/prime-runs-jacobsthal-dickson-and-periodic-gap-bounds.md) is an independent upper bound on where such capped blocks can appear.
