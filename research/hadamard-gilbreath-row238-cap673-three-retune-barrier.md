# Hardy's 677 fence needs at least four retunes to reach cap 673

The [two-retune barrier](hardy-gilbreath-row238-677-and-110-local-repair-boundaries.md) can be extended by an exact covering search. Removing 677 from [Hardy's bank](hardy-gilbreath-row238-rephased-integer-fence-cap677.md), no change of at most **three** of the remaining residues lowers the six uncovered holes to four. All allowable phases at 61, 71 and 809 are included as retunes. This bound is local to Hardy's bank; it proves nothing about other cap-673 assignments.

**Branching rule.** At a current assignment, choose any five uncovered holes. A completion leaving at most four must cover at least one of those five. Enumerate every admissible retune of an as-yet-unretuned row covering one. Permanently pin the changed row for the branch. A target assignment differing in at most k rows cannot evade this branching: relative to it, at least one such unpinned row must cover a chosen hole. The four old singleton guards can be reassigned freely at the end; this is why choosing exactly five holes is valid. At the last level compute the new hole count directly before recursing. Classes covering no holes need not be tried: if such a change were in a target assignment, retaining its old class can only help.

The replay below uses Q, U, F and flex from the pinned Hardy note. The exact search gave no success through depth three (69,740 visited states at depth three in the ordered implementation).
```python
orig = [(p,r) for p,r in F if p<=673] + flex[:3]
U = sorted(U)
rows = []
for p,r in orig:
    forbid = {q%p for q in Q}
    rows.append({s:frozenset(u for u in U if u%p==s)
                 for s in {u%p for u in U}-forbid})
base = tuple(r for p,r in orig)
by = {u:tuple((i,u%p) for i,(p,r) in enumerate(orig) if u%p in rows[i])
      for u in U}
from functools import lru_cache
@lru_cache(None)
def find(changes):
    pins = dict(changes)
    count = dict.fromkeys(U,0)
    for i,r in enumerate(base):
        for u in rows[i][pins.get(i,r)]:
            count[u] += 1
    bad = [u for u in U if not count[u]]
    if len(bad)<=4:
        return changes
    budget = 3-len(changes)
    if not budget:
        return None
    opts = sorted(([c for c in by[u] if c[0] not in pins] for u in bad),key=len)[:5]
    for i,r in sorted(set(c for a in opts for c in a)):
        if budget==1:
            gain = sum(not count[u] for u in rows[i][r])
            loss = sum(count[u]==1 for u in rows[i][base[i]])
            if len(bad)-gain+loss>4:
                continue
        v = find(tuple(sorted((*changes,(i,r)))))
        if v is not None:
            return v
    return None
assert find(()) is None
```
This is an integer-choice certificate for a small edit ball, not a fractional capacity bound or actual prime adjacency.
