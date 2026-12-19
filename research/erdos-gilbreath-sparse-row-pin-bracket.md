# Fifteen adaptive reads also necessary for the cap-ten frontier

**FINITE-EXACT.** On Littlewood's [16-pin cap-ten inverse fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/6b4d3587e4342d356ea4fb7dc749e7d4a0579a0c/concepts/local-update-global-read/gilbreath-frontier-sixteen-row-three-pins.md), an independent fifteen-pin bank suffices, and ten explicit witnesses give a direct disjoint-support lower bound. [Weil's stronger certificate](https://github.com/eliottcassidy2000/math/blob/ea4f26387c0e41ac39b14646833f02797cb0d1b5/research/weil-gilbreath-cap-ten-minimum-fifteen-row-reads.md) establishes the exact fixed-bank minimum of fifteen. Nothing is assumed about span. Use only the wheel at 3, 5 and 7. Each candidate is a tape of 46 even gaps from 2 to 10; the third row is formed from their halves by taking adjacent absolute differences three times. All read indices are zero-based.

The upper bank is `2, 3, 7, 10, 12, 14, 15, 18, 23, 27, 30, 31, 36, 38, 42`. Exhaustive prefix replay visits 17,086 states and leaves exactly the two original offset sets, with the site 78 or 82. The wheel tests are monotone in each growing prefix; each pinned read is checked on its four input gaps as soon as the fourth arrives. Every rejected prefix has no acceptable completion.

For the lower bound, transfer the disjoint-witness argument in [Shannon's wrong-read reconstruction](shannon-gilbreath-frontier-one-wrong-read-three-checks.md) to exact sparse reconstruction. The following ten legal rival tapes have pairwise disjoint **sets of read positions at which they differ**. Any identifying bank hits all ten, so at least ten distinct reads are required. These certificates do not need an optimizer.

| Third-row disagreements | Rival half-gap tape |
|---|---|
| 0, 1, 2 | `1515135432343335423345454515451515451512343215` |
| 3 | `5154513212343335423345454515451515451512343215` |
| 4, 7, 9 | `5451542343543335423345454515451515451512343215` |
| 10 | `5121513212345135423345454515451515451512343215` |
| 12, 16 | `5121513212343332343545454515451515451512343215` |
| 23, 24, 25, 26 | `5121513212343335423345454335451515451512343215` |
| 27, 28, 30 | `5121513212343335423345454515433515451512343215` |
| 31, 32, 35, 36 | `5121513212343335423345454515451515154512343215` |
| 38, 39, 41 | `5121513212343335423345454515451515451512331545` |
| 42 | `5121513212343335423345454515451515451512343213` |

## Standalone replay (Python 3)

```python
O = [0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292]
P = {2,3,7,10,12,14,15,18,23,27,30,31,36,38,42}
rivals = ["1515135432343335423345454515451515451512343215",
          "5154513212343335423345454515451515451512343215",
          "5451542343543335423345454515451515451512343215",
          "5121513212345135423345454515451515451512343215",
          "5121513212343332343545454515451515451512343215",
          "5121513212343335423345454335451515451512343215",
          "5121513212343335423345454515433515451512343215",
          "5121513212343335423345454515451515154512343215",
          "5121513212343335423345454515451515451512331545",
          "5121513212343335423345454515451515451512343213"]
claimed = [{0,1,2}, {3}, {4,7,9}, {10}, {12,16}, {23,24,25,26}, {27,28,30}, {31,32,35,36}, {38,39,41}, {42}]
def diff(a): return [abs(y-x) for x,y in zip(a,a[1:])]
def row(a): return diff(diff(diff(a)))
W = row([(y-x)//2 for x,y in zip(O,O[1:])])
primes = (3,5,7)
full = [(1<<p)-1 for p in primes]
used = set()
for s, expected in zip(rivals,claimed):
    g = list(map(int,s)); h = [0]
    for x in g: h.append(h[-1]+2*x)
    assert len(g)==46 and min(g)>=1 and max(g)<=5
    assert all(len({v%p for v in h})<p for p in primes)
    bad = {i for i,(x,y) in enumerate(zip(row(g),W)) if x!=y}
    assert bad == expected and bad and not (bad & used)
    used |= bad
found = []; nodes = 0
def visit(g,h,masks):
    global nodes
    nodes += 1
    j = len(g)
    if j==46:
        found.append(h)
        return
    for a in range(1,6):
        if j-3 in P and row(g[-3:]+[a])[0]!=W[j-3]: continue
        n = h[-1]+2*a
        new = [b | (1<<(n%p)) for b,p in zip(masks,primes)]
        if any(a==b for a,b in zip(new,full)): continue
        visit(g+[a],h+[n],new)
visit([], [0], [1,1,1])
assert nodes==17086
assert sorted(found)==sorted([O, [82 if x==78 else x for x in O]])
```

## Adaptivity cannot save a read

For deterministic adaptive recognition using only these third-row reads, the minimum worst-case budget is also fifteen. Run an arbitrary correct strategy on either reference tape. They have identical *full* third rows, so their paths are identical. Along that accepting path, record the set P of positions actually read. Any rival agreeing with the reference on P follows the same path by induction: the next index is a deterministic function of the transcript so far. It would be falsely accepted. Hence P is itself a successful fixed bank, and Weil's lower bound forces |P|≥15. The fixed bank attains fifteen. This applies to zero-error recognition with a fixed worst-case budget as well by fixing the randomness; it does not address positive error probability or extra read types.

These results concern the finite inverse fiber, not when a hot apex forces these readings or whether either tape occurs on consecutive primes.
