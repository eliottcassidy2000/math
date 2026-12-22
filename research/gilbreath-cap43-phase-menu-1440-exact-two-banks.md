# The cap-43 common-name phase-menu optimum is 1440

The [first-bank certificate](https://github.com/eliottcassidy2000/math/blob/172004fff35d5b85933b975add88ca90d691dc21/research/gilbreath-cap43-phase-menu-1440-certificate.md) attains 1440 and rules out smaller products on its own bank. On the second bank, (19,23,29,31,37,41,43), the two-extreme enumeration now also rules out all products below 1440. There are only these two seven-name banks at cap 43, so 1440 is exact over both.

## Independent replay details

Use the [1296 two-extreme replay](https://github.com/eliottcassidy2000/math/blob/efd67cba223e77df9f2172dde58534dc5c906643/research/gilbreath-cap43-two-extremes-menu-lower-1296.md) with 1296 replaced by 1440 and 1295 replaced by 1439. Generate the named extreme matchings as before and discard any repeated tuple of mandatory residue sets. Grouping prefixes by individual hitting-set constraints remains valid because each appearing residue must occur in at least one extendible set, and no feasible menu needs any other residue. All candidates pass through the same exact one-class-per-prime OR test after the inexpensive 896-bit union prefilter.

The second bank had 468 boundary-and-length cases, containing 615,800 joint menu tuples after the union prefilter, counting repeated tuples across different boundary cases. Every tuple failed. When the 128 masks are checked in increasing order, the first failures, with multiplicities, are:

```
1: 7500     2: 460650   4: 600      6: 48200    8: 6150
16: 7000    17: 27300   18: 300     19: 600     32: 52850
34: 3900    64: 150     66: 600
```

For a replay of these diagnostics, insert `stats=[0,0]` and `first={}` above the enumeration. Increment `stats[0]` on entry to `check(Q)`. Replace `assert not works(R)` at its leaf by
```python
stats[1]+=1
for w,row in enumerate(W):
    Z={0}
    for i,rr,c in R:
        Z={x|row[i][r] for x in Z for r in rr if row[i][r]>=0}
    if 127 not in Z:
        first[w]=first.get(w,0)+1
        break
else:
    raise AssertionError("unexpected survivor")
```
The same 13 failure words alone suffice once the two extreme matchings, per-prime necessary constraints and union filter are enforced. Masks 1 and 2 are not interchangeable as labeled constraints, consistent with the earlier named-versus-unmarked distinction. This minimum concerns seven optional holes only, not background guards or the simultaneous-primality step.
