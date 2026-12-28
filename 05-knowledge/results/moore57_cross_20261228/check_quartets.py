"""Check signed decoding down the 26 ordinary charts."""
from itertools import permutations

edges = [(i, 13 + (i + a) % 13) for i in range(13) for a in (0, 1, 3, 9)]
assert len(set(edges)) == 52
assert all(sum(v in e for e in edges) == 4 for v in range(26))
count = 0
for omitted in [(), *edges]:
    cols = [set()] + [set(e) - set(omitted) for e in edges if e != omitted]
    seen = set()
    for a, b in permutations(cols, 2):
        key = frozenset(a - b), frozenset(b - a)
        assert any(key) and key not in seen
        seen.add(key)
    assert len(seen) == len(cols) * (len(cols) - 1)
    count += len(seen)
print("26 quartets, 52 single-branch omissions and one intact schedule")
print(count, "nonzero signed differences, no collision in any schedule")
