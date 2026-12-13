# Fifteen-vertex 51-edge cap-two witness with cyclic orientation

The [Petersen repair census](https://github.com/eliottcassidy2000/math/commit/3503f479069e7cba4e6a150c6d4ade9598e74f43) is specifically about changing three old edges of a given host. At the same order, this unrelated 3-partite construction reaches 51 edges, has 15 edges of codegree one and 36 of codegree two, and admits an orientation making every triangle cyclic. It is a finite lower bound, not an extremality claim or an Erdős #600 solution.

Parts are consecutive blocks of five, labeled 0 through 14. Lists show neighbors of larger label only:

```python
rows = [[5,6,7,8,11,12,14],[6,7,9,10,12,13],[5,6,7,8,11,12,14],[5,8,9,10,11,13,14],[5,8,9,10,11,13,14],[10,12,13],[10,11,13,14],[10,11,13,14],[10,12,13],[11,12,14],[],[],[],[],[]]
N = [set() for _ in rows]
for i,row in enumerate(rows):
    for j in row:
        assert i < j and i//5 != j//5
        N[i].add(j); N[j].add(i)
counts = [len(N[i] & N[j]) for i,row in enumerate(rows) for j in row]
assert len(counts) == 51 and set(counts) == {1,2}
assert [counts.count(i) for i in (1,2)] == [15,36]
```

Orient the cross edges in the cyclic order of parts. Every triangle has one vertex in each part and is therefore cyclic.