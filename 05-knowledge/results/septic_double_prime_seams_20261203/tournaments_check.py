"""Reproduce the seven-site path-cover identities and the two C7 prime thresholds."""
from collections import Counter
from itertools import combinations, permutations
from math import comb, gcd, isqrt
from pathlib import Path
import sys


def skeleton(n, mask):
    rows = [0] * n
    for k, (i, j) in enumerate(combinations(range(n), 2)):
        if mask >> k & 1:
            i, j = j, i
        rows[i] |= 1 << j
    return rows


def seven(mask):
    rows = [sum(1 << ((v + s) % 7) for s in (1, 2, 3)) for v in range(7)]
    for j in range(7):
        if mask >> j & 1:
            flip(rows, j, (j + 3) % 7)
    return rows


def flip(rows, i, j):
    rows[i] ^= 1 << j
    rows[j] ^= 1 << i


def profiles(rows):
    n = len(rows)
    descents = Counter(sum(1 - (rows[u] >> v & 1) for u, v in zip(word, word[1:]))
                       for word in permutations(range(n)))
    return tuple(sum(count * comb(n - 1 - d, k - 1 - d)
                     for d, count in descents.items() if d <= k - 1)
                 for k in range(1, n + 1))


def hamilton(rows):
    n = len(rows)
    dp = [[0]*n for _ in range(1 << n)]
    for i in range(n):
        dp[1 << i][i] = 1
    for mask in range(1, 1 << n):
        for i, count in enumerate(dp[mask]):
            if not count:
                continue
            candidates = rows[i] & ~mask
            while candidates:
                bit = candidates & -candidates
                candidates -= bit
                dp[mask | bit][bit.bit_length() - 1] += count
    return sum(dp[-1])


def strong(rows):
    def reach(arcs):
        seen = 1
        for _ in arcs:
            for v, neighbors in enumerate(arcs):
                if seen >> v & 1:
                    seen |= neighbors
        return seen == (1 << len(arcs)) - 1
    return reach(rows) and reach([~(r | 1<<v) & ((1 << len(rows)) - 1)
                                  for v, r in enumerate(rows)])


def context(rows):
    """Slot 0 represents the module. Count skeleton paths with k separated slot visits."""
    n = len(rows)
    if n == 1:
        return (1, 0, 0, 0, 0, 0, 0)
    coefficients = [0]*8
    for outside in permutations(range(1, n)):
        optional = (rows[0] >> outside[0] & 1) + (rows[outside[-1]] & 1)
        forced = 0
        for a, b in zip(outside, outside[1:]):
            through = bool((rows[a] & 1) and (rows[0] >> b & 1))
            if rows[a] >> b & 1:
                optional += through
            elif through:
                forced += 1
            else:
                break
        else:
            for k in range(max(forced, 1), min(forced+optional, 7) + 1):
                coefficients[k] += comb(optional, k-forced)
    return tuple(coefficients[1:])


def inflate(rows, local):
    """Put local at slot 0. Its labels come first, then the other skeleton vertices."""
    n = len(local)
    result = local[:]
    for i in range(len(result)):
        result[i] |= (rows[0] >> 1) << n
    for v in range(1, len(rows)):
        mask = (rows[v] >> 1) << n
        result.append(mask | (((1 << n)-1) if rows[v] & 1 else 0))
    return result


def threshold():
    norm = (25, 234, 954, 2160, 2880, 2160, 720)
    summary = {}
    for n in (1, 3, 4, 5):
        hist = Counter()
        for mask in range(1 << comb(n, 2)):
            rows = skeleton(n, mask)
            if strong(rows):
                coeff = context(rows)
                hist[sum(a*b for a,b in zip(coeff, norm))] += 1
        summary[n] = hist
    assert summary[1] == {25: 1} and summary[3] == {309: 2}
    assert summary[4] == {593: 12, 827: 12}
    assert min(summary[5]) == 927 and sum(summary[5].values()) == 544
    print("Normalized carousel minima for rooted strong quotients:", {n:min(c) for n,c in summary.items()})
    assert all(all(p % a for a in range(2,isqrt(p)+1)) for p in (593,827))
    witnesses = ((17,593,[(0,1),(2,3),(6,9),(7,9)]),
                 (4,827,[(0,1),(0,2),(0,3),(1,6),(1,9),(2,6)]))
    for mask, p, reversals in witnesses:
        host = inflate(skeleton(4, mask), seven(0))
        assert hamilton(host) == 7*p
        for i,j in reversals:
            flip(host, i, j)
        assert hamilton(host) == p
        print("Physical switch:",7*p,"to",p,"in",len(reversals),"reversals")


def at_root(rows, root):
    order = [root] + [v for v in range(len(rows)) if v != root]
    return [sum((rows[i] >> j & 1) << k for k,j in enumerate(order)) for i in order]


def five_row_padding(upper, edited):
    prior = Path(__file__).resolve().parent.parent / "five_site_fermat_lifts_20261203"
    sys.path.insert(0, str(prior))
    from synchronized_check import layers
    old_rows = list(layers(229379))
    new_rows = list(layers(229380))
    changes = []
    for old in old_rows:
        for new in new_rows:
            if max(sum(max(0,b-a) for a,b in zip(old,new)),
                   sum(max(0,a-b) for a,b in zip(old,new))) > 4:
                continue
            for assigned in set(permutations(new)):
                d = tuple(b-a for a,b in zip(old,assigned))
                if max(sum(max(x,0) for x in d),sum(max(-x,0) for x in d)) <= 4:
                    changes.append(Counter(zip(old,d)))
    assert (len(old_rows), len(new_rows), len(changes)) == (441,619,119)
    core = [(a.bit_count()+1,b.bit_count()-a.bit_count()) for a,b in zip(upper,edited)]
    assert sum(b.bit_count()**2-a.bit_count()**2 for a,b in zip(upper,edited)) == -24
    for needed in changes:
        largest = max(x for x,d in needed)
        for suffix in range(largest+1):
            stock = Counter((x+suffix,d) for x,d in core)
            stock.update((x,0) for x in range(1,suffix+1))
            stock.update((x,0) for x in range(suffix+len(core)+1,largest+1))
            assert needed-stock
    print("Five-row change records excluded under arbitrary ordinal chain padding:",len(changes))


def fermat_certificate():
    target = 65537
    local = seven(0)
    catalogue = Path(__file__).resolve().parents[3] / "session212/cycle-levels"
    for n, expected in enumerate((1,1,2,4,12,56,456), 1):
        lines = (catalogue / f"classes{n}.rows").read_text().splitlines()
        assert len(lines) == expected
        for line in lines:
            rows = list(map(int,line.split()))
            h = hamilton(rows)
            if (target - 25*h) % 18:
                continue
            for root in range(n):
                b = context(at_root(rows,root))
                assert sum(x*y for x,y in zip(b,(25,234,954,2160,2880,2160,720))) != target
    base = at_root((190,220,248,240,96,194,129,16),2)
    assert context(base) == (185,138,30,0,0,0,0)
    upper = inflate(base,local)
    assert hamilton(upper) == 7*target
    lower = upper[:]
    for i,j in ((0,3),(0,9),(4,10),(6,8),(7,12)):
        flip(lower,i,j)
    assert hamilton(lower) == target
    for goal, swaps in ((65539,((0,11),(0,12),(7,12),(2,3))),
                        (458761,((0,8),(5,12),(8,12),(2,3)))):
        edited = upper[:]
        for u,v in swaps:
            flip(edited,u,v)
        assert hamilton(edited) == goal
        if goal == 458761:
            five_row_padding(upper,edited)
    assert hamilton(inflate(base,seven(127))) == 7*(target+370)
    transitive = [(1 << i)-1 for i in range(7)]
    assert hamilton(inflate(base,transitive)) == 71753
    print("Minimum seven-symmetric Fermat order: 14; upper count:",7*target)


def main():
    all_profiles = [profiles(seven(mask)) for mask in range(128)]
    expected = (1638,6678,15120,20160,15120,5040)
    assert all_profiles[0] == (175, *expected) and all_profiles[-1] == (189, *expected)
    assert gcd(*all_profiles[-1]) == 63 and gcd(*all_profiles[0]) == 7
    assert all_profiles[25] == (155,1506,6306,14640,19920,15120,5040)
    assert all_profiles[9] == (157,*all_profiles[25][1:])
    unit = 0
    for m, lo in enumerate(all_profiles):
        for i in range(7):
            if m >> i & 1:
                continue
            hi = all_profiles[m | 1 << i]
            if lo[1:] == hi[1:] and abs(lo[0]-hi[0]) == 2:
                unit += 1
    assert unit == 28
    print("Universal ordinary 2H edges in the septic cube:",unit)
    threshold()
    fermat_certificate()
    group = [(a,b) for a in range(1,7) for b in range(7)]
    for S in [(1,2,3),(1,2,4)]:
        ss = set(S)
        anti = {(-d)%7 for d in ss}
        keep = [(a,b) for a,b in group if {a*d%7 for d in ss} == ss]
        blind = [(a,b) for a,b in group if {a*d%7 for d in ss} in (ss,anti)]
        paired = [(a,b) for a,b in keep if {b,(a+b)%7} == {0,1}]
        assert (42//len(keep),42//len(blind),42//len(paired)) == ((6,3,42) if 3 in S else (2,1,42))
    print("Orientations, converse pairs and oriented doubletons checked on all 42 affine maps.")


if __name__ == "__main__":
    main()
