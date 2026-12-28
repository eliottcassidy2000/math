"""Decode two unknown stars at degree seven and reject damaged exteriors."""
from itertools import combinations
from exterior import extend
from check_decode import hs, table

g = hs()
good = bad = 0
for root in range(50):
    full = table(g, root)
    for gone in combinations(range(7), 2):
        keep = [i for i in range(7) if i not in gone]
        data = {(i, j): full[keep[i], keep[j]] for i, j in combinations(range(5), 2)}
        ans = extend(7, 2, data)
        assert ans and all(ans[k] == data[k] for k in data)
        # Match new slot names to the old by their actual exterior neighborhoods.
        def columns(pm, shown, hidden):
            def at(i, j, a):
                return pm[i, j].index(a) if i < j else pm[j, i][a]
            return {frozenset(tuple(at(i, j, a) for i in shown)
                              for a in range(6)) for j in hidden}
        assert columns(ans, range(5), [5, 6]) == columns(full, keep, gone)
        good += 1
        changed = data[0, 1][:]
        changed[0], changed[1] = changed[1], changed[0]
        assert extend(7, 2, data | {(0, 1): changed}) is None
        bad += 1
print("Hoffman-Singleton two erased branches, complete recoveries", good)
print("Rejected exterior pair swaps", bad)
small = {(i, j): list(range(56)) for i, j in combinations(range(53), 2)}
assert extend(57, 4, small) is None
for d, r in [(7, 2), (57, 4)]:
    q, h = d-1, d-r
    gap = h-(r-1)**2
    assert gap > r*(r-1)**2
    assert h-3 > (r-1)**2-1+r-2
    assert q-2 > r*(r-1)
    print("d, r, spectral gap bound, max outside, inside, color thresholds",
          d, r, gap, (r-1)**2-1+r-2, h-3, r*(r-1), q-2)
